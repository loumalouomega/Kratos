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
#include <numeric>
#include <unordered_set>

// Project includes
#include "includes/kratos_components.h"
#include "utilities/parallel_utilities.h"
#include "utilities/atomic_utilities.h"
#include "utilities/reduction_utilities.h"
#include "utilities/variable_utils.h"

// Application includes
#include "custom_elements/fracture_elements/phase_field_damage_element.h"
#include "custom_utilities/phase_field_model.h"
#include "custom_utilities/phase_field_utility.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

PhaseFieldUtility::PhaseFieldUtility(
    ModelPart& rSolidModelPart,
    ModelPart& rPhaseFieldModelPart)
    : mrSolidModelPart(rSolidModelPart)
    , mrPhaseFieldModelPart(rPhaseFieldModelPart)
    , mNodeStates(rPhaseFieldModelPart.NumberOfNodes(), NodeState::Free)
    , mNodalScales(rPhaseFieldModelPart.NumberOfNodes())
{
    mSolidElements.reserve(rPhaseFieldModelPart.NumberOfElements());
    VariableUtils().SetNonHistoricalVariableToZero(CRACK_SURFACE_ENERGY, rPhaseFieldModelPart.Nodes());
    bool is_linear = true;
    for (auto& r_element : rPhaseFieldModelPart.Elements()) {
        mSolidElements.push_back(&rSolidModelPart.GetElement(r_element.Id()));
        const PhaseFieldModel model(r_element.GetProperties());
        is_linear = is_linear && model.IsLinear();
        auto& r_geometry = r_element.GetGeometry();
        for (auto& r_node : r_geometry) r_node.GetValue(CRACK_SURFACE_ENERGY) += model.GetSurfaceFactor() / model.GetLengthScale() * r_geometry.DomainSize() / r_geometry.size();
    }
    std::size_t i = 0;
    for (auto& r_node : rPhaseFieldModelPart.Nodes()) {
        mNodalScales[i] = r_node.GetValue(CRACK_SURFACE_ENERGY);
        // With PF_CZM the system is only positive definite if the free part is not much wider than a crack, so the free nodes are found from no one
        if (!is_linear && !(r_node.HasDofFor(CRACK_PHASE_FIELD) && r_node.IsFixed(CRACK_PHASE_FIELD))) mNodeStates[i] = NodeState::Active;
        ++i;
    }
}

/***********************************************************************************/
/***********************************************************************************/

std::size_t PhaseFieldUtility::CreateElements(
    ModelPart& rSolidModelPart,
    ModelPart& rPhaseFieldModelPart)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(rPhaseFieldModelPart.NumberOfElements() + rPhaseFieldModelPart.NumberOfNodes() > 0) << "The model part " << rPhaseFieldModelPart.FullName() << " must be empty." << std::endl;
    rPhaseFieldModelPart.SetProcessInfo(rSolidModelPart.pGetProcessInfo());
    rPhaseFieldModelPart.SetNodalSolutionStepVariablesList(rSolidModelPart.pGetNodalSolutionStepVariablesList());
    rPhaseFieldModelPart.SetBufferSize(rSolidModelPart.GetBufferSize());
    rPhaseFieldModelPart.SetProperties(rSolidModelPart.pProperties());

    std::vector<Node::Pointer> nodes;
    for (auto& r_element : rSolidModelPart.Elements()) {
        const Properties& r_properties = r_element.GetProperties();
        if (!r_properties.Has(CONSTITUTIVE_LAW) || !r_properties[CONSTITUTIVE_LAW] || !r_properties[CONSTITUTIVE_LAW]->Has(CRACK_DRIVING_ENERGY_HISTORY)) continue;
        rPhaseFieldModelPart.AddElement(Kratos::make_intrusive<PhaseFieldDamageElement>(r_element.Id(), r_element.pGetGeometry(), r_element.pGetProperties()));
        for (std::size_t i = 0; i < r_element.GetGeometry().size(); ++i) nodes.push_back(r_element.GetGeometry()(i));
    }
    std::sort(nodes.begin(), nodes.end(), [](const auto& rpA, const auto& rpB) { return rpA->Id() < rpB->Id(); });
    nodes.erase(std::unique(nodes.begin(), nodes.end(), [](const auto& rpA, const auto& rpB) { return rpA->Id() == rpB->Id(); }), nodes.end());
    for (auto& rp_node : nodes) rPhaseFieldModelPart.AddNode(rp_node);
    return rPhaseFieldModelPart.NumberOfElements();

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void PhaseFieldUtility::TransferDrivingEnergy(const bool UseHistory)
{
    KRATOS_TRY

    const ProcessInfo& r_process_info = mrSolidModelPart.GetProcessInfo();
    const auto it_begin = mrPhaseFieldModelPart.ElementsBegin();
    struct Storage { std::vector<double> Energy, History; };
    IndexPartition<std::size_t>(mSolidElements.size()).for_each(Storage(), [&](const std::size_t Index, Storage& rStorage) {
        mSolidElements[Index]->CalculateOnIntegrationPoints(CRACK_DRIVING_ENERGY, rStorage.Energy, r_process_info);
        if (UseHistory) {
            mSolidElements[Index]->CalculateOnIntegrationPoints(CRACK_DRIVING_ENERGY_HISTORY, rStorage.History, r_process_info);
            const double threshold = PhaseFieldModel(mSolidElements[Index]->GetProperties()).CalculateThresholdEnergy();
            for (std::size_t i = 0; i < rStorage.Energy.size(); ++i) rStorage.Energy[i] = std::max({rStorage.Energy[i], rStorage.History[i], threshold});
        }
        (it_begin + Index)->SetValuesOnIntegrationPoints(CRACK_DRIVING_ENERGY, rStorage.Energy, r_process_info);
    });

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void PhaseFieldUtility::ApplyActiveSet()
{
    const auto it_begin = mrPhaseFieldModelPart.NodesBegin();
    IndexPartition<std::size_t>(mNodeStates.size()).for_each([&](const std::size_t Index) {
        auto& r_node = *(it_begin + Index);
        auto& r_state = mNodeStates[Index];
        double& r_value = r_node.FastGetSolutionStepValue(CRACK_PHASE_FIELD);
        const double old_value = r_node.FastGetSolutionStepValue(CRACK_PHASE_FIELD, 1);
        if (r_state == NodeState::Active) {
            r_value = old_value;
            r_node.Fix(CRACK_PHASE_FIELD);
        } else {
            r_state = r_node.IsFixed(CRACK_PHASE_FIELD) ? NodeState::FixedByUser : NodeState::Free;
            if (r_state == NodeState::Free) r_value = std::max(r_value, old_value);
        }
    });
}

/***********************************************************************************/
/***********************************************************************************/

double PhaseFieldUtility::CalculateReactions()
{
    KRATOS_TRY

    const ProcessInfo& r_process_info = mrPhaseFieldModelPart.GetProcessInfo();
    VariableUtils().SetHistoricalVariableToZero(REACTION_CRACK_PHASE_FIELD, mrPhaseFieldModelPart.Nodes());
    block_for_each(mrPhaseFieldModelPart.Elements(), Vector(), [&](Element& rElement, Vector& rResidual) {
        rElement.CalculateRightHandSide(rResidual, r_process_info);
        for (std::size_t i = 0; i < rResidual.size(); ++i) AtomicAdd(rElement.GetGeometry()[i].FastGetSolutionStepValue(REACTION_CRACK_PHASE_FIELD), -rResidual[i]);
    });
    const auto it_begin = mrPhaseFieldModelPart.NodesBegin();
    return IndexPartition<std::size_t>(mNodeStates.size()).for_each<MaxReduction<double>>([&](const std::size_t Index) {
        const auto& r_node = *(it_begin + Index);
        return r_node.IsFixed(CRACK_PHASE_FIELD) ? 0.0 : std::abs(r_node.FastGetSolutionStepValue(REACTION_CRACK_PHASE_FIELD)) / mNodalScales[Index];
    });

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

std::size_t PhaseFieldUtility::UpdateActiveSet()
{
    const auto it_begin = mrPhaseFieldModelPart.NodesBegin();
    return IndexPartition<std::size_t>(mNodeStates.size()).for_each<SumReduction<std::size_t>>([&](const std::size_t Index) -> std::size_t {
        auto& r_node = *(it_begin + Index);
        auto& r_state = mNodeStates[Index];
        double& r_value = r_node.FastGetSolutionStepValue(CRACK_PHASE_FIELD);
        const double old_value = r_node.FastGetSolutionStepValue(CRACK_PHASE_FIELD, 1);
        if (r_state == NodeState::Active && r_node.FastGetSolutionStepValue(REACTION_CRACK_PHASE_FIELD) < -1.0e-9 * mNodalScales[Index]) {
            r_state = NodeState::Free;
            r_node.Free(CRACK_PHASE_FIELD);
            return 1;
        }
        if (r_state == NodeState::Free && r_value < old_value - 1.0e-10) {
            r_state = NodeState::Active;
            r_value = old_value;
            r_node.Fix(CRACK_PHASE_FIELD);
            return 1;
        }
        return 0;
    });
}

/***********************************************************************************/
/***********************************************************************************/

std::size_t PhaseFieldUtility::GetActiveSetSize() const
{
    return std::count(mNodeStates.begin(), mNodeStates.end(), NodeState::Active);
}

/***********************************************************************************/
/***********************************************************************************/

void PhaseFieldUtility::LimitPhaseField()
{
    block_for_each(mrPhaseFieldModelPart.Nodes(), [](Node& rNode) {
        double& r_value = rNode.FastGetSolutionStepValue(CRACK_PHASE_FIELD);
        if (!rNode.IsFixed(CRACK_PHASE_FIELD)) r_value = std::min(r_value, 1.0);
    });
}

/***********************************************************************************/
/***********************************************************************************/

void PhaseFieldUtility::ReleaseActiveSet()
{
    const auto it_begin = mrPhaseFieldModelPart.NodesBegin();
    IndexPartition<std::size_t>(mNodeStates.size()).for_each([&](const std::size_t Index) {
        if (mNodeStates[Index] != NodeState::Active) return;
        mNodeStates[Index] = NodeState::Free;
        (it_begin + Index)->Free(CRACK_PHASE_FIELD);
    });
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<double> PhaseFieldUtility::CalculateNodalSizes(
    const double TargetSize,
    const double PhaseFieldThreshold,
    const double EnergyRatio)
{
    const ProcessInfo& r_process_info = mrSolidModelPart.GetProcessInfo();
    std::vector<double> energies;
    std::unordered_set<std::size_t> nodes;
    bool is_fine = true;
    for (Element* p_element : mSolidElements) {
        const auto& r_geometry = p_element->GetGeometry();
        if (std::none_of(r_geometry.begin(), r_geometry.end(), [PhaseFieldThreshold](const Node& rNode) { return rNode.FastGetSolutionStepValue(CRACK_PHASE_FIELD) > PhaseFieldThreshold; })) {
            const double threshold = EnergyRatio * PhaseFieldModel(p_element->GetProperties()).CalculateThresholdEnergy();
            if (threshold <= 0.0) continue;
            p_element->CalculateOnIntegrationPoints(CRACK_DRIVING_ENERGY, energies, r_process_info);
            if (std::none_of(energies.begin(), energies.end(), [threshold](const double Energy) { return Energy > threshold; })) continue;
        }
        for (std::size_t i = 0; i < r_geometry.size(); ++i) {
            nodes.insert(r_geometry[i].Id());
            // The limit of SimplexMeshEditor
            for (std::size_t j = i + 1; j < r_geometry.size(); ++j) is_fine = is_fine && norm_2(r_geometry[i].GetInitialPosition() - r_geometry[j].GetInitialPosition()) <= 1.4 * TargetSize;
        }
    }
    std::vector<double> sizes;
    if (is_fine) return sizes;
    const auto& r_nodes = mrSolidModelPart.GetRootModelPart().Nodes();
    sizes.reserve(r_nodes.size());
    for (const auto& r_node : r_nodes) sizes.push_back(nodes.count(r_node.Id()) > 0 ? TargetSize : 1.0e30);
    return sizes;
}

/***********************************************************************************/
/***********************************************************************************/

std::array<double, 2> PhaseFieldUtility::CalculateEnergies()
{
    KRATOS_TRY

    const ProcessInfo& r_process_info = mrSolidModelPart.GetProcessInfo();
    using TLS = std::array<std::vector<double>, 2>;
    const auto add = [&r_process_info](ModelPart& rModelPart, const Variable<double>& rVariable) {
        return block_for_each<SumReduction<double>>(rModelPart.Elements(), TLS(), [&](Element& rElement, TLS& rStorage) {
            auto& [r_values, r_weights] = rStorage;
            rElement.CalculateOnIntegrationPoints(rVariable, r_values, r_process_info);
            rElement.CalculateOnIntegrationPoints(INTEGRATION_WEIGHT, r_weights, r_process_info);
            return std::inner_product(r_values.begin(), r_values.begin() + std::min(r_values.size(), r_weights.size()), r_weights.begin(), 0.0);
        });
    };
    return {add(mrSolidModelPart, STRAIN_ENERGY), add(mrPhaseFieldModelPart, CRACK_SURFACE_ENERGY)};

    KRATOS_CATCH("")
}

} // namespace Kratos
