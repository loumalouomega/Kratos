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
#include <map>
#include <unordered_map>
#include <unordered_set>

// Project includes
#include "includes/kratos_components.h"
#include "utilities/reduction_utilities.h"
#include "utilities/atomic_utilities.h"
#include "utilities/math_utils.h"
#include "utilities/parallel_utilities.h"

// Application includes
#include "custom_conditions/absorbing_boundary_condition.h"
#include "custom_utilities/absorbing_boundary_utility.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

std::size_t AbsorbingBoundaryUtility::CreateConditions(
    ModelPart& rBoundary,
    ModelPart& rDomain,
    Properties::Pointer pProperties)
{
    KRATOS_TRY

    // The elements with a node in the boundary
    std::unordered_map<std::size_t, std::vector<Element*>> node_elements;
    for (const auto& r_node : rBoundary.Nodes()) node_elements[r_node.Id()];
    for (auto& r_element : rDomain.Elements()) {
        if (r_element.GetGeometry().LocalSpaceDimension() != r_element.GetGeometry().WorkingSpaceDimension()) continue;
        for (const auto& r_node : r_element.GetGeometry()) {
            const auto it_node = node_elements.find(r_node.Id());
            if (it_node != node_elements.end()) it_node->second.push_back(&r_element);
        }
    }

    std::size_t id = block_for_each<MaxReduction<std::size_t>>(rBoundary.GetRootModelPart().Conditions(), [](const Condition& rCondition) { return rCondition.Id(); });
    if (rBoundary.GetRootModelPart().NumberOfConditions() == 0) id = 0;
    ModelPart::ConditionsContainerType new_conditions;
    for (auto& r_condition : rBoundary.Conditions()) {
        const auto p_geometry = r_condition.pGetGeometry();
        if (p_geometry->LocalSpaceDimension() + 1 != p_geometry->WorkingSpaceDimension() || dynamic_cast<AbsorbingBoundaryCondition*>(&r_condition) != nullptr) continue;
        Element* p_parent = nullptr;
        for (Element* p_element : node_elements[(*p_geometry)[0].Id()]) {
            const auto& r_element_geometry = p_element->GetGeometry();
            if (std::all_of(p_geometry->begin(), p_geometry->end(), [&r_element_geometry](const Node& rNode) {
                return std::any_of(r_element_geometry.begin(), r_element_geometry.end(), [&rNode](const Node& rOther) { return rOther.Id() == rNode.Id(); });
            })) {
                p_parent = p_element;
                break;
            }
        }
        KRATOS_ERROR_IF(p_parent == nullptr) << "The condition " << r_condition.Id() << " of " << rBoundary.FullName() << " is not in the side of an element of " << rDomain.FullName() << "." << std::endl;
        auto p_new = Kratos::make_intrusive<AbsorbingBoundaryCondition>(++id, p_geometry, pProperties ? pProperties : p_parent->pGetProperties());

        // The side of the element
        array_1d<double, 3> first = (*p_geometry)[1].GetInitialPosition() - (*p_geometry)[0].GetInitialPosition(), second = ZeroVector(3);
        if (p_geometry->WorkingSpaceDimension() == 2) second[2] = 1.0;
        else second = (*p_geometry)[2].GetInitialPosition() - (*p_geometry)[0].GetInitialPosition();
        array_1d<double, 3> outward = ZeroVector(3);
        for (const auto& r_node : p_parent->GetGeometry()) outward += (*p_geometry)[0].GetInitialPosition() - r_node.GetInitialPosition();
        p_new->SetNormalIsInward(inner_prod(MathUtils<double>::CrossProduct(first, second), outward) < 0.0);
        new_conditions.push_back(p_new);
    }
    rBoundary.AddConditions(new_conditions.begin(), new_conditions.end());
    return new_conditions.size();

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void AbsorbingBoundaryUtility::SetFreeField(
    ModelPart& rBoundary,
    const FreeFieldMotion& rMotion,
    const double Time)
{
    KRATOS_TRY

    block_for_each(rBoundary.Conditions(), [&rMotion, Time](Condition& rCondition) {
        auto* p_condition = dynamic_cast<AbsorbingBoundaryCondition*>(&rCondition);
        if (p_condition != nullptr) p_condition->SetFreeField(rMotion, Time);
    });

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void AbsorbingBoundaryUtility::ReleaseSupports(
    ModelPart& rBoundary,
    const std::vector<ModelPart*>& rKeep)
{
    KRATOS_TRY

    std::unordered_map<std::size_t, std::size_t> number_of_conditions;
    std::vector<AbsorbingBoundaryCondition*> conditions;
    for (auto& r_condition : rBoundary.Conditions()) {
        auto* p_condition = dynamic_cast<AbsorbingBoundaryCondition*>(&r_condition);
        if (p_condition == nullptr) continue;
        conditions.push_back(p_condition);
        for (const auto& r_node : p_condition->GetGeometry()) ++number_of_conditions[r_node.Id()];
    }
    KRATOS_ERROR_IF(conditions.empty()) << "There are no absorbing conditions in " << rBoundary.FullName() << "." << std::endl;

    // The reaction is the force that the support does on the model
    static const std::array<const Variable<double>*, 3> displacements = {&DISPLACEMENT_X, &DISPLACEMENT_Y, &DISPLACEMENT_Z}, reactions = {&REACTION_X, &REACTION_Y, &REACTION_Z};
    const std::size_t dimension = conditions[0]->GetGeometry().WorkingSpaceDimension();
    const auto is_released = [&rKeep, dimension](const Node& rNode, const std::size_t Direction) {
        return rNode.IsFixed(*displacements[Direction]) && std::none_of(rKeep.begin(), rKeep.end(), [&rNode](const ModelPart* pModelPart) { return pModelPart->HasNode(rNode.Id()); });
    };
    block_for_each(conditions, [&](AbsorbingBoundaryCondition* pCondition) {
        const auto& r_geometry = pCondition->GetGeometry();
        Vector values, forces = ZeroVector(r_geometry.size() * dimension);
        pCondition->GetValuesVector(values);
        for (std::size_t i = 0; i < r_geometry.size(); ++i) {
            for (std::size_t d = 0; d < dimension; ++d) {
                if (is_released(r_geometry[i], d)) forces[i * dimension + d] = r_geometry[i].FastGetSolutionStepValue(*reactions[d]) / number_of_conditions.at(r_geometry[i].Id());
            }
        }
        pCondition->SetStaticState(values, forces);
    });
    block_for_each(rBoundary.Nodes(), [&](Node& rNode) {
        if (number_of_conditions.count(rNode.Id()) == 0) return;
        for (std::size_t d = 0; d < dimension; ++d) {
            if (!is_released(rNode, d)) continue;
            rNode.Free(*displacements[d]);
            rNode.FastGetSolutionStepValue(*reactions[d]) = 0.0;
        }
    });

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

DomainReductionUtility::DomainReductionUtility(
    ModelPart& rLayer,
    ModelPart& rInterior,
    ModelPart& rLoads,
    const bool UseLumpedMass)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(rLayer.NumberOfElements() == 0) << "There are no elements in the layer " << rLayer.FullName() << "." << std::endl;
    const ProcessInfo& r_process_info = rLayer.GetProcessInfo();
    mDimension = rLayer.ElementsBegin()->GetGeometry().WorkingSpaceDimension();
    std::unordered_set<std::size_t> interior_nodes, layer_elements;
    for (const auto& r_element : rLayer.Elements()) layer_elements.insert(r_element.Id());
    for (const auto& r_element : rInterior.Elements()) {
        if (layer_elements.count(r_element.Id()) > 0) continue;
        for (const auto& r_node : r_element.GetGeometry()) interior_nodes.insert(r_node.Id());
    }

    std::unordered_map<std::size_t, std::size_t> positions;
    std::vector<Node::Pointer> nodes;
    for (auto& r_element : rLayer.Elements()) {
        auto& r_geometry = r_element.GetGeometry();
        ElementData data;
        for (std::size_t i = 0; i < r_geometry.size(); ++i) {
            const auto [it_position, is_new] = positions.emplace(r_geometry[i].Id(), nodes.size());
            if (is_new) {
                nodes.push_back(r_geometry(i));
                mIsInner.push_back(interior_nodes.count(r_geometry[i].Id()) > 0);
            }
            data.Nodes.push_back(it_position->second);
        }
        const std::size_t size = mDimension * r_geometry.size();
        r_element.CalculateLeftHandSide(data.Stiffness, r_process_info);
        KRATOS_ERROR_IF(data.Stiffness.size1() != size) << "The elements of the layer must only have displacements, and " << r_element.Info() << " has " << data.Stiffness.size1() << " degrees of freedom." << std::endl;
        if (!UseLumpedMass) r_element.CalculateMassMatrix(data.Mass, r_process_info);
        r_element.CalculateDampingMatrix(data.Damping, r_process_info);
        mElements.push_back(std::move(data));
    }
    const std::size_t inner = std::count(mIsInner.begin(), mIsInner.end(), true);
    KRATOS_ERROR_IF(inner == 0 || inner == nodes.size()) << "The layer " << rLayer.FullName() << " must have nodes of the inside (" << inner << ") and nodes that are only in it (" << nodes.size() - inner << ")." << std::endl;

    // The loads
    auto& r_root = rLoads.GetRootModelPart();
    std::size_t id = 0;
    for (const auto& r_condition : r_root.Conditions()) id = std::max(id, r_condition.Id());
    const Condition& r_reference = KratosComponents<Condition>::Get(mDimension == 2 ? "PointLoadCondition2D1N" : "PointLoadCondition3D1N");
    ModelPart::ConditionsContainerType new_conditions;
    for (const auto& p_node : nodes) {
        Condition::NodesArrayType condition_nodes;
        condition_nodes.push_back(p_node);
        new_conditions.push_back(r_reference.Create(++id, condition_nodes, rLayer.ElementsBegin()->pGetProperties()));
        new_conditions.back().SetValue(POINT_LOAD, ZeroVector(3));
        mConditions.push_back(*(new_conditions.ptr_end() - 1));
        rLoads.AddNode(p_node);
    }
    rLoads.AddConditions(new_conditions.begin(), new_conditions.end());

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void DomainReductionUtility::Apply(
    const FreeFieldMotion& rMotion,
    const double Time)
{
    KRATOS_TRY

    std::vector<FreeFieldMotion::Values> motion(mConditions.size());
    IndexPartition<std::size_t>(mConditions.size()).for_each([&](const std::size_t Index) {
        mConditions[Index]->SetValue(POINT_LOAD, ZeroVector(3));
        motion[Index] = rMotion.Calculate(mConditions[Index]->GetGeometry()[0].GetInitialPosition().Coordinates(), Time);
    });
    block_for_each(mElements, [&](const ElementData& rElement) {
        const std::size_t size = rElement.Nodes.size() * mDimension;
        // The motion of the nodes b, and minus the one of the nodes e
        Vector displacement(size), velocity(size), acceleration(size);
        for (std::size_t i = 0; i < size; ++i) {
            const std::size_t node = rElement.Nodes[i / mDimension];
            displacement[i] = motion[node].Displacement[i % mDimension];
            velocity[i] = motion[node].Velocity[i % mDimension];
            acceleration[i] = motion[node].Acceleration[i % mDimension];
        }
        for (std::size_t i = 0; i < size; ++i) {
            const std::size_t node = rElement.Nodes[i / mDimension];
            double force = 0.0;
            for (std::size_t j = 0; j < size; ++j) {
                if (mIsInner[rElement.Nodes[j / mDimension]] == mIsInner[node]) continue;
                force += rElement.Stiffness(i, j) * displacement[j];
                if (rElement.Damping.size1() == size) force += rElement.Damping(i, j) * velocity[j];
                if (rElement.Mass.size1() == size) force += rElement.Mass(i, j) * acceleration[j];
            }
            AtomicAdd(mConditions[node]->GetValue(POINT_LOAD)[i % mDimension], mIsInner[node] ? -force : force);
        }
    });

    KRATOS_CATCH("")
}

} // namespace Kratos
