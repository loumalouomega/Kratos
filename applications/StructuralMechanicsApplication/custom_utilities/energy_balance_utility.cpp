//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//

// System includes
#include <algorithm>
#include <cmath>
#include <unordered_set>

// Project includes
#include "containers/model.h"
#include "includes/global_variables.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"
#include "custom_utilities/element_results_utilities.h"
#include "custom_utilities/energy_balance_utility.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

namespace
{

/// 0, 1 and 2 for the displacements, 3, 4 and 5 for the rotations, and -1 for any other degree of freedom, whose work is not one of a force
int GetMechanicalComponent(const Node::DofType& rDof)
{
    const auto& r_variable = rDof.GetVariable();
    if (r_variable == DISPLACEMENT_X) return 0;
    if (r_variable == DISPLACEMENT_Y) return 1;
    if (r_variable == DISPLACEMENT_Z) return 2;
    if (r_variable == ROTATION_X) return 3;
    if (r_variable == ROTATION_Y) return 4;
    if (r_variable == ROTATION_Z) return 5;
    return -1;
}

/// Work of the mean of two forces
double CalculateWork(
    const Vector& rOldForce,
    const Vector& rNewForce,
    const Vector& rOldDisplacement,
    const Vector& rNewDisplacement)
{
    if (rOldForce.size() != rNewDisplacement.size() || rNewForce.size() != rNewDisplacement.size()) return 0.0;
    double work = 0.0;
    for (std::size_t i = 0; i < rNewForce.size(); ++i) work += 0.5 * (rOldForce[i] + rNewForce[i]) * (rNewDisplacement[i] - rOldDisplacement[i]);
    return work;
}

} // namespace

/***********************************************************************************/
/***********************************************************************************/

double EnergyBalanceUtility::Energies::Scale() const
{
    double scale = 0.0;
    for (const double value : {Kinetic, Internal, Strain, Dissipated, Damping, External, Contact}) scale = std::max(scale, std::abs(value));
    return scale;
}

/***********************************************************************************/
/***********************************************************************************/

Parameters EnergyBalanceUtility::GetDefaultParameters()
{
    return Parameters(R"({
        "contact_model_part_name" : ""
    })");
}

/***********************************************************************************/
/***********************************************************************************/

EnergyBalanceUtility::EnergyBalanceUtility(
    ModelPart& rModelPart,
    Parameters ThisParameters)
    : mrModelPart(rModelPart)
{
    ThisParameters.ValidateAndAssignDefaults(GetDefaultParameters());
    mContactModelPartName = ThisParameters["contact_model_part_name"].GetString();
}

/***********************************************************************************/
/***********************************************************************************/

template<class TEntity>
void EnergyBalanceUtility::CalculateForces(
    TEntity& rEntity,
    const bool IsElement,
    EntityData& rData,
    double& rKineticEnergy) const
{
    const auto& r_process_info = mrModelPart.GetProcessInfo();
    typename TEntity::DofsVectorType dofs;
    rEntity.GetDofList(dofs, r_process_info);
    const std::size_t size = dofs.size();

    rData.Displacement.resize(size, false);
    noalias(rData.Displacement) = ZeroVector(size);
    std::vector<int> components(size);
    for (std::size_t i = 0; i < size; ++i) {
        components[i] = GetMechanicalComponent(*dofs[i]);
        if (components[i] >= 0) rData.Displacement[i] = dofs[i]->GetSolutionStepValue();
    }

    rEntity.CalculateRightHandSide(rData.Force, r_process_info);
    KRATOS_ERROR_IF(rData.Force.size() != 0 && rData.Force.size() != size) << rEntity.Info() << " has " << size << " degrees of freedom and " << rData.Force.size() << " forces." << std::endl;

    // The elements give the body forces and the internal ones together. The first ones are the ones of the mass with the acceleration of the field
    const auto& r_geometry = rEntity.GetGeometry();
    Vector acceleration = ZeroVector(size), velocity = ZeroVector(size);
    bool has_acceleration = false, has_velocity = false;
    if (IsElement) {
        array_1d<double, 3> constant = ZeroVector(3);
        if (rEntity.GetProperties().Has(VOLUME_ACCELERATION)) constant = rEntity.GetProperties()[VOLUME_ACCELERATION];
        const bool has_nodal = r_geometry[0].SolutionStepsDataHas(VOLUME_ACCELERATION);
        for (std::size_t i = 0; i < size; ++i) {
            if (components[i] < 0 || components[i] > 2) continue;
            acceleration[i] = constant[components[i]];
            if (has_nodal) {
                for (const auto& r_node : r_geometry) {
                    if (r_node.Id() == dofs[i]->Id()) acceleration[i] += r_node.FastGetSolutionStepValue(VOLUME_ACCELERATION)[components[i]];
                }
            }
            has_acceleration |= acceleration[i] != 0.0;
        }
    }
    if (mIsDynamic) {
        for (std::size_t i = 0; i < size; ++i) {
            if (components[i] < 0) continue;
            for (const auto& r_node : r_geometry) {
                if (r_node.Id() != dofs[i]->Id()) continue;
                if (components[i] < 3) velocity[i] = r_node.FastGetSolutionStepValue(VELOCITY)[components[i]];
                else if (r_node.SolutionStepsDataHas(ANGULAR_VELOCITY)) velocity[i] = r_node.FastGetSolutionStepValue(ANGULAR_VELOCITY)[components[i] - 3];
            }
            has_velocity |= velocity[i] != 0.0;
        }
    }

    rData.BodyForce.resize(size, false);
    rData.DampingForce.resize(size, false);
    noalias(rData.BodyForce) = ZeroVector(size);
    noalias(rData.DampingForce) = ZeroVector(size);
    rKineticEnergy = 0.0;
    if (has_acceleration || has_velocity) {
        Matrix matrix;
        rEntity.CalculateMassMatrix(matrix, r_process_info);
        if (matrix.size1() == size) {
            noalias(rData.BodyForce) = prod(matrix, acceleration);
            rKineticEnergy = 0.5 * inner_prod(velocity, prod(matrix, velocity));
        }
        if (has_velocity) {
            rEntity.CalculateDampingMatrix(matrix, r_process_info);
            if (matrix.size1() == size) noalias(rData.DampingForce) = prod(matrix, velocity);
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

void EnergyBalanceUtility::Advance(const bool IsFirst)
{
    KRATOS_TRY

    const auto& r_process_info = mrModelPart.GetProcessInfo();
    const auto& r_communicator = mrModelPart.GetCommunicator().GetDataCommunicator();
    using ReductionType = CombinedReduction<SumReduction<double>, SumReduction<double>, SumReduction<double>, SumReduction<double>, SumReduction<double>, SumReduction<double>>;

    // Elements
    const auto it_element = mrModelPart.ElementsBegin();
    const auto [kinetic, internal, body, damping, strain, dissipated] = IndexPartition<std::size_t>(mElements.size()).for_each<ReductionType>([&](const std::size_t Index) {
        auto& r_element = *(it_element + Index);
        auto& r_data = mElements[Index];
        double kinetic_energy = 0.0, internal_work = 0.0, body_work = 0.0, damping_work = 0.0, strain_energy = 0.0, dissipated_energy = 0.0;
        if (r_element.IsActive()) {
            EntityData data;
            CalculateForces(r_element, true, data, kinetic_energy);
            if (!IsFirst) {
                body_work = CalculateWork(r_data.BodyForce, data.BodyForce, r_data.Displacement, data.Displacement);
                internal_work = body_work - CalculateWork(r_data.Force, data.Force, r_data.Displacement, data.Displacement);
                damping_work = CalculateWork(r_data.DampingForce, data.DampingForce, r_data.Displacement, data.Displacement);
            }
            data.InternalWork = r_data.InternalWork + internal_work;

            // Only the elements that give it in their points
            std::vector<double> values;
            r_element.CalculateOnIntegrationPoints(STRAIN_ENERGY, values, r_process_info);
            const auto weights = values.empty() ? std::vector<double>() : ElementResultsUtilities::CalculateWeights(r_element, r_process_info);
            if (!values.empty() && values.size() == weights.size()) {
                for (std::size_t i = 0; i < values.size(); ++i) strain_energy += weights[i] * values[i];
                data.InitialStrainEnergy = IsFirst ? strain_energy : r_data.InitialStrainEnergy;
                strain_energy -= data.InitialStrainEnergy;
                dissipated_energy = data.InternalWork - strain_energy;
            }
            r_data = std::move(data);
        } else {
            // It starts again without work if it becomes active
            r_data.Displacement.resize(0, false);
            r_data.Force.resize(0, false);
            dissipated_energy = r_data.InternalWork;
        }
        return std::make_tuple(kinetic_energy, internal_work, body_work, damping_work, strain_energy, dissipated_energy);
    });

    // Conditions
    const auto it_condition = mrModelPart.ConditionsBegin();
    const auto [condition_kinetic, load_work, contact_work, condition_damping] = IndexPartition<std::size_t>(mConditions.size()).for_each<CombinedReduction<SumReduction<double>, SumReduction<double>, SumReduction<double>, SumReduction<double>>>([&](const std::size_t Index) {
        auto& r_condition = *(it_condition + Index);
        auto& r_data = mConditions[Index];
        double kinetic_energy = 0.0, work = 0.0, damping_work = 0.0;
        if (r_condition.IsActive()) {
            EntityData data;
            CalculateForces(r_condition, false, data, kinetic_energy);
            if (!IsFirst) {
                work = CalculateWork(r_data.Force, data.Force, r_data.Displacement, data.Displacement);
                damping_work = CalculateWork(r_data.DampingForce, data.DampingForce, r_data.Displacement, data.Displacement);
            }
            r_data = std::move(data);
        } else {
            r_data.Displacement.resize(0, false);
            r_data.Force.resize(0, false);
        }
        return std::make_tuple(kinetic_energy, mIsContact[Index] ? 0.0 : work, mIsContact[Index] ? work : 0.0, damping_work);
    });

    // Reactions
    auto& r_nodes = mrModelPart.GetCommunicator().LocalMesh().Nodes();
    if (IsFirst) mReactions.assign(r_nodes.size(), {});
    KRATOS_ERROR_IF(mReactions.size() != r_nodes.size()) << "The energy balance needs the same nodes, elements and conditions in all the steps." << std::endl;
    const auto it_node = r_nodes.begin();
    const double reaction_work = IndexPartition<std::size_t>(mReactions.size()).for_each<SumReduction<double>>([&](const std::size_t Index) {
        const auto& r_dofs = (it_node + Index)->GetDofs();
        auto& r_old = mReactions[Index];
        const bool is_new = r_old.size() != r_dofs.size();
        if (is_new) r_old.assign(r_dofs.size(), {0.0, 0.0});
        double work = 0.0;
        for (std::size_t i = 0; i < r_dofs.size(); ++i) {
            const auto& r_dof = *r_dofs[i];
            if (GetMechanicalComponent(r_dof) < 0) continue;
            const double displacement = r_dof.GetSolutionStepValue();
            const double reaction = r_dof.IsFixed() && r_dof.HasReaction() ? r_dof.GetSolutionStepReactionValue() : 0.0;
            if (!is_new) work += 0.5 * (r_old[i][1] + reaction) * (displacement - r_old[i][0]);
            r_old[i] = {displacement, reaction};
        }
        return work;
    });

    const std::vector<double> sums = r_communicator.SumAll(std::vector<double>{kinetic + condition_kinetic, internal, body + load_work + (IsFirst ? 0.0 : reaction_work), damping + condition_damping, strain, dissipated, contact_work});
    if (IsFirst) {
        mEnergies = Energies();
        mInitialKineticEnergy = sums[0];
        return;
    }
    mEnergies.Kinetic = sums[0] - mInitialKineticEnergy;
    mEnergies.Internal += sums[1];
    mEnergies.External += sums[2];
    mEnergies.Damping += sums[3];
    mEnergies.Strain = sums[4];
    mEnergies.Dissipated = sums[5];
    mEnergies.Contact -= sums[6];

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void EnergyBalanceUtility::Initialize()
{
    KRATOS_TRY

    mIsDynamic = mrModelPart.HasNodalSolutionStepVariable(VELOCITY) && mrModelPart.HasNodalSolutionStepVariable(ACCELERATION);
    mElements.assign(mrModelPart.NumberOfElements(), EntityData());
    mConditions.assign(mrModelPart.NumberOfConditions(), EntityData());
    mIsContact.assign(mrModelPart.NumberOfConditions(), 0);
    if (!mContactModelPartName.empty()) {
        auto& r_model = mrModelPart.GetModel();
        std::unordered_set<std::size_t> ids;
        for (const auto& r_condition : r_model.GetModelPart(mContactModelPartName).Conditions()) ids.insert(r_condition.Id());
        const auto it_condition = mrModelPart.ConditionsBegin();
        IndexPartition<std::size_t>(mIsContact.size()).for_each([&](const std::size_t Index) { mIsContact[Index] = ids.count((it_condition + Index)->Id()); });
    }
    Advance(true);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

const EnergyBalanceUtility::Energies& EnergyBalanceUtility::Update()
{
    KRATOS_ERROR_IF(mElements.size() != mrModelPart.NumberOfElements() || mConditions.size() != mrModelPart.NumberOfConditions())
        << "The energy balance needs Initialize, and the same nodes, elements and conditions in all the steps." << std::endl;
    Advance(false);
    return mEnergies;
}

} // namespace Kratos
