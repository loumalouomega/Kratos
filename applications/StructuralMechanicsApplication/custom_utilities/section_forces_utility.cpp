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
#include <unordered_set>

// Project includes
#include "utilities/math_utils.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"
#include "custom_utilities/entity_forces_utilities.h"
#include "custom_utilities/section_forces_utility.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

namespace
{

bool IsSupportOfSection(const Node& rNode)
{
    const auto& r_dofs = rNode.GetDofs();
    return std::any_of(r_dofs.begin(), r_dofs.end(), [](const auto& rpDof) { return rpDof->IsFixed() && EntityForcesUtilities::GetMechanicalComponent(*rpDof) >= 0; });
}

} // namespace

Parameters SectionForcesUtility::GetDefaultParameters()
{
    return Parameters(R"({
        "point"                 : [],
        "normal"                : [1.0, 0.0, 0.0],
        "second_axis"           : [0.0, 1.0, 0.0],
        "use_deformed_position" : false
    })");
}

/***********************************************************************************/
/***********************************************************************************/

void SectionForcesUtility::Initialize(
    ModelPart& rModelPart,
    Parameters ThisParameters)
{
    KRATOS_TRY

    mpModelPart = &rModelPart;
    ThisParameters.ValidateAndAssignDefaults(GetDefaultParameters());
    mUseDeformedPosition = ThisParameters["use_deformed_position"].GetBool();
    mIsDynamic = rModelPart.HasNodalSolutionStepVariable(ACCELERATION) && rModelPart.HasNodalSolutionStepVariable(VELOCITY);

    auto get_vector = [&ThisParameters](const std::string& rName) {
        const Vector value = ThisParameters[rName].GetVector();
        KRATOS_ERROR_IF(value.size() != 3) << "\"" << rName << "\" of the section must have three components." << std::endl;
        return array_1d<double, 3>(value);
    };
    array_1d<double, 3> x = get_vector("normal");
    KRATOS_ERROR_IF(norm_2(x) < 1.0e-12) << "The normal of the section is zero." << std::endl;
    x /= norm_2(x);
    array_1d<double, 3> y = get_vector("second_axis");
    y -= inner_prod(x, y) * x;
    if (norm_2(y) < 1.0e-6) {
        // Any other direction
        y = ZeroVector(3);
        y[std::abs(x[0]) < 0.9 ? 0 : 1] = 1.0;
        y -= inner_prod(x, y) * x;
    }
    y /= norm_2(y);
    row(mAxes, 0) = x;
    row(mAxes, 1) = y;
    row(mAxes, 2) = MathUtils<double>::CrossProduct(x, y);
    if (ThisParameters["point"].size() > 0) mPoint = get_vector("point");

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

SectionForcesUtility::SectionForcesUtility(
    ModelPart& rSideModelPart,
    ModelPart& rNodesModelPart,
    Parameters ThisParameters)
{
    KRATOS_TRY

    Initialize(rSideModelPart, ThisParameters);

    KRATOS_ERROR_IF(rNodesModelPart.NumberOfNodes() == 0) << "The section has no nodes." << std::endl;
    for (auto it_node = rNodesModelPart.Nodes().ptr_begin(); it_node != rNodesModelPart.Nodes().ptr_end(); ++it_node) mNodes[(*it_node)->Id()] = *it_node;
    auto touches = [&](const auto& rEntity) {
        return std::any_of(rEntity.GetGeometry().begin(), rEntity.GetGeometry().end(), [&](const Node& rNode) { return mNodes.count(rNode.Id()) > 0; });
    };
    std::unordered_set<std::size_t> element_ids, touched;
    for (auto it_element = rSideModelPart.Elements().ptr_begin(); it_element != rSideModelPart.Elements().ptr_end(); ++it_element) {
        element_ids.insert((*it_element)->Id());
        if (!touches(**it_element)) continue;
        mElements.push_back(*it_element);
        for (const auto& r_node : (*it_element)->GetGeometry()) touched.insert(r_node.Id());
    }
    for (auto it_condition = rSideModelPart.Conditions().ptr_begin(); it_condition != rSideModelPart.Conditions().ptr_end(); ++it_condition) {
        if (touches(**it_condition)) mConditions.push_back(*it_condition);
    }
    std::unordered_set<std::size_t> others;
    for (const auto& r_element : rSideModelPart.GetRootModelPart().Elements()) {
        if (element_ids.count(r_element.Id()) > 0) continue;
        for (const auto& r_node : r_element.GetGeometry()) others.insert(r_node.Id());
    }
    for (const auto& [id, p_node] : mNodes) {
        KRATOS_ERROR_IF(touched.count(id) == 0) << "The node " << id << " of the section is not in the elements of its side, \"" << rSideModelPart.FullName() << "\"." << std::endl;
        const bool is_support = IsSupportOfSection(*p_node);
        if (others.count(id) == 0 && !is_support) mFreeNodeIds.push_back(id);
        if (others.count(id) > 0 && is_support) mSharedSupportNodeIds.push_back(id);
    }
    std::sort(mFreeNodeIds.begin(), mFreeNodeIds.end());
    std::sort(mSharedSupportNodeIds.begin(), mSharedSupportNodeIds.end());

    // By default, the mean of the nodes
    if (ThisParameters["point"].size() == 0) {
        mPoint = ZeroVector(3);
        for (const auto& r_node : rNodesModelPart.Nodes()) noalias(mPoint) += r_node.GetInitialPosition() / static_cast<double>(rNodesModelPart.NumberOfNodes());
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

SectionForcesUtility::SectionForcesUtility(
    ModelPart& rModelPart,
    Parameters ThisParameters)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(!ThisParameters.Has("point") || ThisParameters["point"].size() != 3) << "The definition of a section with a plane needs \"point\"." << std::endl;
    Initialize(rModelPart, ThisParameters);

    const array_1d<double, 3> normal = row(mAxes, 0);
    auto is_in_side = [&](const auto& rEntity) {
        array_1d<double, 3> center = ZeroVector(3);
        for (const auto& r_node : rEntity.GetGeometry()) noalias(center) += r_node.GetInitialPosition() / static_cast<double>(rEntity.GetGeometry().size());
        return inner_prod(center - mPoint, normal) < 0.0;
    };
    std::unordered_set<std::size_t> others;
    for (const auto& r_element : rModelPart.Elements()) {
        if (is_in_side(r_element)) continue;
        for (const auto& r_node : r_element.GetGeometry()) others.insert(r_node.Id());
    }
    auto touches = [&](const auto& rEntity) {
        return std::any_of(rEntity.GetGeometry().begin(), rEntity.GetGeometry().end(), [&](const Node& rNode) { return others.count(rNode.Id()) > 0; });
    };
    for (auto it_element = rModelPart.Elements().ptr_begin(); it_element != rModelPart.Elements().ptr_end(); ++it_element) {
        if (!is_in_side(**it_element) || !touches(**it_element)) continue;
        mElements.push_back(*it_element);
        auto& r_geometry = (*it_element)->GetGeometry();
        for (std::size_t i = 0; i < r_geometry.size(); ++i) {
            if (others.count(r_geometry[i].Id()) > 0) mNodes[r_geometry[i].Id()] = r_geometry(i);
        }
    }
    KRATOS_ERROR_IF(mNodes.empty()) << "The plane of the section does not separate the elements of \"" << rModelPart.FullName() << "\"." << std::endl;

    for (const auto& [id, p_node] : mNodes) {
        if (IsSupportOfSection(*p_node)) mSharedSupportNodeIds.push_back(id);
    }
    std::sort(mSharedSupportNodeIds.begin(), mSharedSupportNodeIds.end());

    // The loads of a condition with its center just in the plane, like the ones of the points, are of the other side
    for (auto it_condition = rModelPart.Conditions().ptr_begin(); it_condition != rModelPart.Conditions().ptr_end(); ++it_condition) {
        if (is_in_side(**it_condition) && touches(**it_condition)) mConditions.push_back(*it_condition);
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void SectionForcesUtility::Add(
    const Node& rNode,
    const int Component,
    const double Value,
    ResultantType& rResultant) const
{
    if (Component >= 3) {
        rResultant[Component] += Value;
        return;
    }
    array_1d<double, 3> force = ZeroVector(3);
    force[Component] = Value;
    array_1d<double, 3> arm = rNode.GetInitialPosition() - mPoint;
    if (mUseDeformedPosition) noalias(arm) += rNode.FastGetSolutionStepValue(DISPLACEMENT);
    const array_1d<double, 3> moment = MathUtils<double>::CrossProduct(arm, force);
    rResultant[Component] += Value;
    for (std::size_t i = 0; i < 3; ++i) rResultant[3 + i] += moment[i];
}

/***********************************************************************************/
/***********************************************************************************/

SectionForcesUtility::ResultantType SectionForcesUtility::Rotate(const ResultantType& rResultant) const
{
    ResultantType result = ZeroVector(6);
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            result[i] += mAxes(i, j) * rResultant[j];
            result[3 + i] += mAxes(i, j) * rResultant[3 + j];
        }
    }
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

SectionForcesUtility::ResultantType SectionForcesUtility::Calculate() const
{
    KRATOS_TRY

    const auto& r_process_info = mpModelPart->GetProcessInfo();
    auto calculate = [&](const auto& rEntities) {
        return IndexPartition<std::size_t>(rEntities.size()).template for_each<SumReduction<ResultantType>>([&](const std::size_t Index) {
            ResultantType resultant = ZeroVector(6);
            auto& r_entity = *rEntities[Index];
            if (!r_entity.IsActive()) return resultant;
            EntityForcesUtilities::EntityForces forces;
            EntityForcesUtilities::CalculateForces(r_entity, mIsDynamic, forces, r_process_info);
            for (std::size_t i = 0; i < forces.NodeIds.size(); ++i) {
                if (forces.Components[i] < 0) continue;
                const auto it_node = mNodes.find(forces.NodeIds[i]);
                if (it_node != mNodes.end()) Add(*it_node->second, forces.Components[i], forces.InertiaForce[i] + forces.DampingForce[i] - forces.Force[i], resultant);
            }
            return resultant;
        });
    };
    ResultantType resultant = calculate(mElements);
    resultant += calculate(mConditions);
    return Rotate(mpModelPart->GetCommunicator().GetDataCommunicator().SumAll(resultant));

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

Matrix SectionForcesUtility::CalculateModes(const Vector& rEigenvalues) const
{
    KRATOS_TRY

    const std::size_t number_of_modes = rEigenvalues.size();
    return CalculateFields(number_of_modes, [&](const Element& rElement, const Dof<double>& rDof, Vector& rDisplacements, Vector& rAccelerations) {
        for (const auto& r_node : rElement.GetGeometry()) {
            if (r_node.Id() != rDof.Id()) continue;
            const Matrix& r_modes = r_node.GetValue(EIGENVECTOR_MATRIX);
            const auto& r_node_dofs = r_node.GetDofs();
            KRATOS_ERROR_IF(r_modes.size1() < number_of_modes) << "The node " << r_node.Id() << " has " << r_modes.size1() << " modes, and " << number_of_modes << " are needed." << std::endl;
            for (std::size_t j = 0; j < r_node_dofs.size(); ++j) {
                if (r_node_dofs[j]->GetVariable() != rDof.GetVariable()) continue;
                for (std::size_t k = 0; k < number_of_modes; ++k) {
                    rDisplacements[k] = r_modes(k, j);
                    rAccelerations[k] = -rEigenvalues[k] * r_modes(k, j);
                }
                return;
            }
        }
    });

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

Matrix SectionForcesUtility::CalculateFields(
    const ModalBasisUtility& rBasis,
    const Matrix& rDisplacements,
    const Matrix& rAccelerations) const
{
    KRATOS_TRY

    const std::size_t number_of_fields = rDisplacements.size1();
    KRATOS_ERROR_IF(rDisplacements.size2() != rBasis.GetNumberOfDofs() || rAccelerations.size1() != number_of_fields || rAccelerations.size2() != rDisplacements.size2())
        << "The displacements and the accelerations must have a row for each field and " << rBasis.GetNumberOfDofs() << " columns." << std::endl;
    return CalculateFields(number_of_fields, [&](const Element&, const Dof<double>& rDof, Vector& rDofDisplacements, Vector& rDofAccelerations) {
        const std::size_t index = rBasis.GetDofIndex(rDof.Id(), static_cast<const Variable<double>&>(rDof.GetVariable()));
        noalias(rDofDisplacements) = column(rDisplacements, index);
        noalias(rDofAccelerations) = column(rAccelerations, index);
    });

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

Matrix SectionForcesUtility::CalculateFields(
    const std::size_t NumberOfFields,
    const std::function<void(const Element&, const Dof<double>&, Vector&, Vector&)>& rGetValues) const
{
    const auto& r_process_info = mpModelPart->GetProcessInfo();
    std::vector<ResultantType> resultants(NumberOfFields, ZeroVector(6));
    Element::DofsVectorType dofs;
    Matrix stiffness, mass;
    for (const auto& rp_element : mElements) {
        if (!rp_element->IsActive()) continue;
        rp_element->GetDofList(dofs, r_process_info);
        rp_element->CalculateLeftHandSide(stiffness, r_process_info);
        rp_element->CalculateMassMatrix(mass, r_process_info);
        const std::size_t size = dofs.size();
        KRATOS_ERROR_IF(stiffness.size1() != size) << rp_element->Info() << " does not give its stiffness matrix." << std::endl;

        Matrix displacements(size, NumberOfFields, 0.0), accelerations(size, NumberOfFields, 0.0);
        for (std::size_t i = 0; i < size; ++i) {
            Vector displacement = ZeroVector(NumberOfFields), acceleration = ZeroVector(NumberOfFields);
            rGetValues(*rp_element, *dofs[i], displacement, acceleration);
            row(displacements, i) = displacement;
            row(accelerations, i) = acceleration;
        }
        Matrix forces = prod(stiffness, displacements);
        if (mass.size1() == size) noalias(forces) += prod(mass, accelerations);
        for (std::size_t i = 0; i < size; ++i) {
            const int component = EntityForcesUtilities::GetMechanicalComponent(*dofs[i]);
            const auto it_node = mNodes.find(dofs[i]->Id());
            if (component < 0 || it_node == mNodes.end()) continue;
            for (std::size_t k = 0; k < NumberOfFields; ++k) Add(*it_node->second, component, forces(i, k), resultants[k]);
        }
    }
    Matrix result(NumberOfFields, 6);
    for (std::size_t k = 0; k < NumberOfFields; ++k) row(result, k) = Rotate(mpModelPart->GetCommunicator().GetDataCommunicator().SumAll(resultants[k]));
    return result;
}

} // namespace Kratos
