//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

#pragma once

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <unordered_map>

// Project includes
#include "includes/constitutive_law.h"
#include "includes/kratos_components.h"
#include "includes/model_part.h"
#include "solving_strategies/convergencecriterias/convergence_criteria.h"
#include "utilities/math_utils.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"

namespace Kratos
{

/**
 * @class ReferenceResidualCriteria
 * @ingroup KratosCore
 * @brief The residual of each degree of freedom is compared with the force that a reference stress makes in its node
 * @details The reference of a node is the minimum of the ones of its elements, which are (R5.03.01 of code_aster)
 *
 *     F_i = sigma_ref * integral of |grad N_i|
 *
 * So the tolerance is an error of the stress relative to the reference one, and it does not depend on the units, the load or the size of the step. With the sum of the elements, and not the minimum, the
 * criterion would be less strict. It is also valid if there are not external forces.
 *
 * "variables" has the variables of the degrees of freedom (DISPLACEMENT and not DISPLACEMENT_X) with one of these values:
 *     - "reference_stress" or "reference_flux": as in the formula. In 2D it is multiplied by THICKNESS (if the properties have it), in shells by THICKNESS, in beams and bars by CROSS_AREA, and in
 *       axisymmetric elements by 2 pi r. In the rotations, it is the moment of an elastic section with that stress in its surface.
 *     - "reference_moment": only for rotations. Moment by unit of length in shells, and moment in beams.
 *     - "reference_source": value by unit of volume (surface, length), and F_i is its integral with N_i. For multipliers and for equations without gradient. The conditions are used too.
 *     - "reference_force": F_i itself.
 *     - "ignore" : true, to not check it.
 * The degrees of freedom without reference, like the nodes that only have springs, use the minimum one of the model.
 *
 * The criterion is satisfied if the largest |R_i| / F_i is not over "tolerance". The residual of the slaves of the constraints goes to their masters.
 */
template<class TSparseSpace, class TDenseSpace>
class ReferenceResidualCriteria
    : public ConvergenceCriteria<TSparseSpace, TDenseSpace>
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(ReferenceResidualCriteria);

    using BaseType = ConvergenceCriteria<TSparseSpace, TDenseSpace>;
    using ClassType = ReferenceResidualCriteria<TSparseSpace, TDenseSpace>;
    using TDataType = typename BaseType::TDataType;
    using DofsArrayType = typename BaseType::DofsArrayType;
    using TSystemMatrixType = typename BaseType::TSystemMatrixType;
    using TSystemVectorType = typename BaseType::TSystemVectorType;

    explicit ReferenceResidualCriteria()
        : BaseType()
    {
        this->mActualizeRHSIsNeeded = true;
    }

    explicit ReferenceResidualCriteria(Parameters ThisParameters)
        : BaseType()
    {
        KRATOS_ERROR_IF(TSparseSpace::IsDistributed()) << "ReferenceResidualCriteria is not ready for MPI." << std::endl;
        ThisParameters = this->ValidateAndAssignParameters(ThisParameters, this->GetDefaultParameters());
        this->AssignSettings(ThisParameters);
        this->mActualizeRHSIsNeeded = true;
    }

    typename BaseType::Pointer Create(Parameters ThisParameters) const override
    {
        return Kratos::make_shared<ClassType>(ThisParameters);
    }

    Parameters GetDefaultParameters() const override
    {
        Parameters default_parameters(R"({
            "name"      : "reference_residual_criteria",
            "tolerance" : 1.0e-3,
            "variables" : {}
        })");
        default_parameters.RecursivelyAddMissingParameters(BaseType::GetDefaultParameters());
        return default_parameters;
    }

    static std::string Name()
    {
        return "reference_residual_criteria";
    }

    void InitializeSolutionStep(
        ModelPart& rModelPart,
        DofsArrayType& rDofSet,
        const TSystemMatrixType& rA,
        const TSystemVectorType& rDx,
        const TSystemVectorType& rb) override
    {
        BaseType::InitializeSolutionStep(rModelPart, rDofSet, rA, rDx, rb);
        mNormalizedError = -1.0;

        // The forces do not change much with the deformation
        const std::array<std::size_t, 3> sizes{rDofSet.size(), rModelPart.NumberOfElements(), rModelPart.NumberOfConditions()};
        if (sizes != mSizes || TSparseSpace::Size(rb) != mReferences.size()) {
            CalculateReferences(rModelPart, rDofSet, TSparseSpace::Size(rb));
            mSizes = sizes;
        }
    }

    bool PostCriteria(
        ModelPart& rModelPart,
        DofsArrayType& rDofSet,
        const TSystemMatrixType& rA,
        const TSystemVectorType& rDx,
        const TSystemVectorType& rb) override
    {
        const std::size_t size = TSparseSpace::Size(rb);
        if (size == 0) return true;
        KRATOS_ERROR_IF(size != mReferences.size()) << "The size of the system has changed in the step." << std::endl;

        std::vector<double> residual(size);
        IndexPartition<std::size_t>(size).for_each([&](const std::size_t i) { residual[i] = TSparseSpace::GetValue(rb, i); });
        std::vector<bool> is_slave;
        if (rModelPart.NumberOfMasterSlaveConstraints() > 0) MoveSlaveResiduals(rModelPart, residual, is_slave);

        const auto dofs_begin = rDofSet.begin();
        std::vector<double> ratios(rDofSet.size(), 0.0);
        const double maximum_residual = IndexPartition<std::size_t>(rDofSet.size()).template for_each<MaxReduction<double>>([&](const std::size_t Index) {
            const auto& r_dof = *(dofs_begin + Index);
            const std::size_t id = r_dof.EquationId();
            if (r_dof.IsFixed() || id >= size || mReferences[id] <= 0.0 || (!is_slave.empty() && is_slave[id])) return 0.0;
            ratios[Index] = std::abs(residual[id]) / mReferences[id];
            if (std::isnan(ratios[Index])) ratios[Index] = std::numeric_limits<double>::max();
            return std::abs(residual[id]);
        });
        const std::size_t index = std::distance(ratios.begin(), std::max_element(ratios.begin(), ratios.end()));
        const double ratio = ratios[index];
        mNormalizedError = ratio / mTolerance;

        rModelPart.GetProcessInfo()[CONVERGENCE_RATIO] = ratio;
        rModelPart.GetProcessInfo()[RESIDUAL_NORM] = maximum_residual;
        KRATOS_INFO_IF("REFERENCE RESIDUAL CRITERION", this->GetEchoLevel() > 0) << " :: [ Obtained ratio = " << ratio << "; Expected ratio = " << mTolerance << "; Node = " << (dofs_begin + index)->Id()
            << "; Variable = " << (dofs_begin + index)->GetVariable().Name() << "]" << std::endl;
        return ratio <= mTolerance;
    }

    TDataType GetNormalizedError() const override
    {
        return mNormalizedError;
    }

    /// One reference for each equation. It is zero in the degrees of freedom that are not checked
    Vector GetReferences() const
    {
        Vector result(mReferences.size());
        std::copy(mReferences.begin(), mReferences.end(), result.begin());
        return result;
    }

    std::string Info() const override
    {
        return "ReferenceResidualCriteria";
    }

    void PrintInfo(std::ostream& rOStream) const override
    {
        rOStream << Info();
    }

    void PrintData(std::ostream& rOStream) const override
    {
        rOStream << Info();
    }

protected:
    void AssignSettings(const Parameters ThisParameters) override
    {
        BaseType::AssignSettings(ThisParameters);
        mTolerance = ThisParameters["tolerance"].GetDouble();
        KRATOS_ERROR_IF(mTolerance <= 0.0) << "The tolerance must be positive." << std::endl;

        const std::vector<std::pair<std::string, ReferenceType>> types{{"reference_stress", ReferenceType::Flux}, {"reference_flux", ReferenceType::Flux}, {"reference_moment", ReferenceType::Moment},
            {"reference_source", ReferenceType::Source}, {"reference_force", ReferenceType::Force}};
        mVariables.clear();
        Parameters variables = ThisParameters["variables"];
        for (auto it_variable = variables.begin(); it_variable != variables.end(); ++it_variable) {
            const std::string name = it_variable.name();
            KRATOS_ERROR_IF(std::distance(variables[name].begin(), variables[name].end()) != 1) << "The variable " << name << " must have exactly one reference." << std::endl;
            if (variables[name].Has("ignore")) {
                if (variables[name]["ignore"].GetBool()) mVariables[name] = {ReferenceType::Ignore, 0.0};
                continue;
            }
            const auto it_type = std::find_if(types.begin(), types.end(), [&](const auto& rType) { return variables[name].Has(rType.first); });
            KRATOS_ERROR_IF(it_type == types.end()) << "The reference of " << name << " is not valid: " << variables[name] << std::endl;
            const double value = variables[name][it_type->first].GetDouble();
            KRATOS_ERROR_IF(value <= 0.0) << "The reference of " << name << " must be positive." << std::endl;
            mVariables[name] = {it_type->second, value};
        }
        KRATOS_ERROR_IF(mVariables.empty()) << "ReferenceResidualCriteria needs the references of \"variables\"." << std::endl;
    }

private:
    enum class ReferenceType {Flux, Moment, Source, Force, Ignore};

    struct Reference
    {
        ReferenceType Type = ReferenceType::Ignore;
        double Value = 0.0;
    };

    double mTolerance = 1.0e-3;
    std::unordered_map<std::string, Reference> mVariables;
    std::vector<double> mReferences;
    std::array<std::size_t, 3> mSizes{0, 0, 0};
    double mNormalizedError = -1.0;

    const Reference* pGetReference(const Dof<double>& rDof) const
    {
        const auto& r_variable = rDof.GetVariable();
        auto it_reference = mVariables.find(r_variable.Name());
        if (it_reference == mVariables.end() && r_variable.IsComponent()) it_reference = mVariables.find(r_variable.GetSourceVariable().Name());
        return it_reference == mVariables.end() ? nullptr : &it_reference->second;
    }

    static double GetProperty(
        const Properties& rProperties,
        const std::string& rName,
        const double Default)
    {
        // Some of them are in the applications
        if (!KratosComponents<Variable<double>>::Has(rName)) return Default;
        const auto& r_variable = KratosComponents<Variable<double>>::Get(rName);
        return rProperties.Has(r_variable) ? rProperties[r_variable] : Default;
    }

    /// References of the equations of an entity
    template<class TEntity>
    std::vector<std::pair<std::size_t, double>> CalculateEntityReferences(
        const TEntity& rEntity,
        const ProcessInfo& rProcessInfo) const
    {
        constexpr bool is_element = std::is_same_v<TEntity, Element>;
        std::vector<std::pair<std::size_t, double>> result;
        typename TEntity::DofsVectorType dofs;
        rEntity.GetDofList(dofs, rProcessInfo);
        if (dofs.empty()) return result;

        const auto& r_geometry = rEntity.GetGeometry();
        const std::size_t number_of_nodes = r_geometry.size();
        const std::size_t local_dimension = r_geometry.LocalSpaceDimension();
        if (local_dimension == 0 || number_of_nodes < 2) return result;
        const auto& r_properties = rEntity.GetProperties();

        // Size of the directions that are not in the mesh, and factor to have the moment of a section with a stress
        double size = 1.0, moment_factor = 1.0;
        bool is_axisymmetric = false;
        if (local_dimension == 2) {
            size = GetProperty(r_properties, "THICKNESS", 1.0);
            moment_factor = size / 6.0;
            if (r_geometry.WorkingSpaceDimension() == 2 && r_properties.Has(CONSTITUTIVE_LAW) && r_properties[CONSTITUTIVE_LAW] != nullptr) {
                ConstitutiveLaw::Features features;
                r_properties[CONSTITUTIVE_LAW]->GetLawFeatures(features);
                is_axisymmetric = features.mOptions.Is(ConstitutiveLaw::AXISYMMETRIC_LAW);
                if (is_axisymmetric) size = 1.0;
            }
        } else if (local_dimension == 1) {
            size = GetProperty(r_properties, "CROSS_AREA", 1.0);
            const double inertia = std::max(GetProperty(r_properties, "I22", 0.0), GetProperty(r_properties, "I33", 0.0));
            // Modulus of a rectangular section with this area and inertia
            moment_factor = inertia > 0.0 ? std::sqrt(inertia / (3.0 * size)) : std::sqrt(size) / 6.0;
        }

        // Integrals of the shape functions and the norms of their gradients
        std::vector<double> gradients(number_of_nodes, 0.0), values(number_of_nodes, 0.0);
        const auto integration_method = r_geometry.GetDefaultIntegrationMethod();
        const auto& r_points = r_geometry.IntegrationPoints(integration_method);
        const auto& r_N = r_geometry.ShapeFunctionsValues(integration_method);
        const auto& r_DN_De = r_geometry.ShapeFunctionsLocalGradients(integration_method);
        Matrix jacobian, inverse, DN_DX(number_of_nodes, r_geometry.WorkingSpaceDimension());
        for (std::size_t q = 0; q < r_points.size(); ++q) {
            r_geometry.Jacobian(jacobian, q, integration_method);
            double determinant;
            MathUtils<double>::GeneralizedInvertMatrix(jacobian, inverse, determinant);
            double weight = r_points[q].Weight() * std::abs(determinant);
            if (is_axisymmetric) {
                double radius = 0.0;
                for (std::size_t i = 0; i < number_of_nodes; ++i) radius += r_N(q, i) * r_geometry[i].X();
                weight *= 2.0 * Globals::Pi * radius;
            }
            noalias(DN_DX) = prod(r_DN_De[q], inverse);
            for (std::size_t i = 0; i < number_of_nodes; ++i) {
                gradients[i] += weight * norm_2(row(DN_DX, i));
                values[i] += weight * r_N(q, i);
            }
        }

        for (const auto& rp_dof : dofs) {
            const auto p_reference = pGetReference(*rp_dof);
            if (p_reference == nullptr) continue;
            if (!is_element && p_reference->Type != ReferenceType::Source) continue;
            const auto it_node = std::find_if(r_geometry.begin(), r_geometry.end(), [&](const Node& rNode) { return rNode.Id() == rp_dof->Id(); });
            if (it_node == r_geometry.end()) continue;
            const std::size_t i = std::distance(r_geometry.begin(), it_node);
            const auto& r_variable = rp_dof->GetVariable();
            const bool is_rotation = (r_variable.IsComponent() ? r_variable.GetSourceVariable().Name() : r_variable.Name()) == "ROTATION";
            double value = 0.0;
            switch (p_reference->Type) {
                case ReferenceType::Flux: value = gradients[i] * size * (is_rotation ? moment_factor : 1.0); break;
                case ReferenceType::Moment: value = gradients[i]; break;
                case ReferenceType::Source: value = std::abs(values[i]) * size; break;
                default: continue;
            }
            if (value > 0.0) result.emplace_back(rp_dof->EquationId(), value * p_reference->Value);
        }
        return result;
    }

    void CalculateReferences(
        ModelPart& rModelPart,
        const DofsArrayType& rDofSet,
        const std::size_t SystemSize)
    {
        KRATOS_TRY

        const double no_value = std::numeric_limits<double>::max();
        mReferences.assign(SystemSize, no_value);
        const auto& r_process_info = rModelPart.GetProcessInfo();
        auto add = [&](auto& rEntities) {
            std::vector<std::vector<std::pair<std::size_t, double>>> references(rEntities.size());
            IndexPartition<std::size_t>(rEntities.size()).for_each([&](const std::size_t Index) {
                const auto& r_entity = *(rEntities.begin() + Index);
                if (r_entity.IsActive()) references[Index] = CalculateEntityReferences(r_entity, r_process_info);
            });
            for (const auto& r_references : references) {
                for (const auto& [id, value] : r_references) {
                    if (id < SystemSize) mReferences[id] = std::min(mReferences[id], value);
                }
            }
        };
        add(rModelPart.Elements());
        add(rModelPart.Conditions());

        // The ones without an element
        std::unordered_map<std::string, double> minimum;
        const auto get_name = [&](const Dof<double>& rDof) {
            const auto& r_variable = rDof.GetVariable();
            return mVariables.count(r_variable.Name()) > 0 || !r_variable.IsComponent() ? r_variable.Name() : r_variable.GetSourceVariable().Name();
        };
        for (const auto& r_dof : rDofSet) {
            const std::size_t id = r_dof.EquationId();
            if (id >= SystemSize || r_dof.IsFixed()) continue;
            const auto p_reference = pGetReference(r_dof);
            KRATOS_ERROR_IF(p_reference == nullptr) << "ReferenceResidualCriteria needs a reference for " << get_name(r_dof) << ", or \"ignore\"." << std::endl;
            if (p_reference->Type == ReferenceType::Ignore) mReferences[id] = 0.0;
            else if (p_reference->Type == ReferenceType::Force) mReferences[id] = p_reference->Value;
            else if (mReferences[id] != no_value) {
                const auto it_minimum = minimum.try_emplace(get_name(r_dof), no_value).first;
                it_minimum->second = std::min(it_minimum->second, mReferences[id]);
            }
        }
        for (const auto& r_dof : rDofSet) {
            const std::size_t id = r_dof.EquationId();
            if (id >= SystemSize || mReferences[id] != no_value) continue;
            const auto it_minimum = minimum.find(get_name(r_dof));
            KRATOS_ERROR_IF(it_minimum == minimum.end() && r_dof.IsFree()) << "There are no elements to compute the reference of " << get_name(r_dof) << ". Use \"reference_force\"." << std::endl;
            mReferences[id] = it_minimum == minimum.end() ? 0.0 : it_minimum->second;
        }

        KRATOS_CATCH("")
    }

    /// The equations of the slaves are not in the system. Their residuals are forces in the masters
    void MoveSlaveResiduals(
        const ModelPart& rModelPart,
        std::vector<double>& rResidual,
        std::vector<bool>& rIsSlave) const
    {
        const auto& r_process_info = rModelPart.GetProcessInfo();
        const std::vector<double> original = rResidual;
        rIsSlave.assign(rResidual.size(), false);
        MasterSlaveConstraint::EquationIdVectorType slaves, masters;
        Matrix relation;
        Vector constant;
        for (const auto& r_constraint : rModelPart.MasterSlaveConstraints()) {
            if (!r_constraint.IsActive()) continue;
            r_constraint.EquationIdVector(slaves, masters, r_process_info);
            r_constraint.CalculateLocalSystem(relation, constant, r_process_info);
            for (std::size_t i = 0; i < slaves.size(); ++i) {
                if (slaves[i] >= original.size()) continue;
                rIsSlave[slaves[i]] = true;
                for (std::size_t j = 0; j < masters.size(); ++j) {
                    if (masters[j] < original.size()) rResidual[masters[j]] += relation(i, j) * original[slaves[i]];
                }
            }
        }
    }
};

} // namespace Kratos
