// KRATOS    ______            __             __  _____ __                  __                   __
//          / ____/___  ____  / /_____ ______/ /_/ ___// /________  _______/ /___  ___________ _/ /
//         / /   / __ \/ __ \/ __/ __ `/ ___/ __/\__ \/ __/ ___/ / / / ___/ __/ / / / ___/ __ `/ / 
//        / /___/ /_/ / / / / /_/ /_/ / /__/ /_ ___/ / /_/ /  / /_/ / /__/ /_/ /_/ / /  / /_/ / /  
//        \____/\____/_/ /_/\__/\__,_/\___/\__//____/\__/_/   \__,_/\___/\__/\__,_/_/   \__,_/_/  MECHANICS
//
//  License:         BSD License
//                   license: ContactStructuralMechanicsApplication/license.txt
//

// System includes
#include <cmath>
#include <limits>
#include <tuple>

// External includes

// Project includes
#include "contact_structural_mechanics_application_variables.h"
#include "custom_utilities/uzawa_utilities.h"
#include "utilities/atomic_utilities.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"
#include "utilities/variable_utils.h"

namespace Kratos
{
namespace UzawaUtilities
{
void CalculateNodalGap(ModelPart& rModelPart)
{
    KRATOS_TRY

    ModelPart& r_contact_model_part = rModelPart.GetSubModelPart("Contact");
    const ProcessInfo& r_process_info = rModelPart.GetProcessInfo();

    auto& r_nodes = r_contact_model_part.Nodes();
    auto& r_pairs = rModelPart.GetSubModelPart("ComputingContact").Conditions();
    VariableUtils().SetNonHistoricalVariableToZero(NODAL_AREA, r_nodes);
    VariableUtils().SetNonHistoricalVariableToZero(NODAL_PAUX, r_nodes);
    block_for_each(r_pairs, [&](Condition& rCondition) {
        Vector pair_area, pair_gap;
        rCondition.Calculate(PAIR_NODAL_AREA, pair_area, r_process_info);
        rCondition.Calculate(PAIR_WEIGHTED_GAP, pair_gap, r_process_info);
        const bool has_offset = rCondition.Has(UZAWA_PAIR_GAP_OFFSET);
        auto& r_slave_geometry = rCondition.GetGeometry().GetGeometryPart(0);
        for (std::size_t i_node = 0; i_node < r_slave_geometry.size(); ++i_node) {
            const double offset = has_offset ? rCondition.GetValue(UZAWA_PAIR_GAP_OFFSET)[i_node] : 0.0;
            AtomicAdd(r_slave_geometry[i_node].GetValue(NODAL_AREA), pair_area[i_node]);
            AtomicAdd(r_slave_geometry[i_node].GetValue(NODAL_PAUX), pair_area[i_node] * (pair_gap[i_node] - offset));
        }
        rCondition.SetValue(PAIR_NODAL_AREA, pair_area);
        rCondition.SetValue(PAIR_WEIGHTED_GAP, pair_gap);
    });
    r_contact_model_part.GetCommunicator().AssembleNonHistoricalData(NODAL_AREA);
    r_contact_model_part.GetCommunicator().AssembleNonHistoricalData(NODAL_PAUX);
    block_for_each(r_nodes, [](Node& rNode) {
        const double nodal_area = rNode.GetValue(NODAL_AREA);
        if (nodal_area > 0.0) rNode.GetValue(NODAL_PAUX) /= nodal_area;
    });

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

UpdateMeasures UpdateNormalMultiplier(ModelPart& rModelPart)
{
    KRATOS_TRY

    ModelPart& r_contact_model_part = rModelPart.GetSubModelPart("Contact");
    const ProcessInfo& r_process_info = rModelPart.GetProcessInfo();
    const auto& r_data_communicator = rModelPart.GetCommunicator().GetDataCommunicator();

    CalculateNodalGap(rModelPart);

    // Update the multiplier
    using MeasuresReduction = CombinedReduction<SumReduction<double>, SumReduction<double>, MaxReduction<double>, SumReduction<double>, MaxReduction<double>, SumReduction<std::size_t>>;
    const double common_epsilon = r_process_info[INITIAL_PENALTY];
    double increment_norm, multiplier_norm, maximum_penetration, sum_penetration, maximum_pressure;
    std::size_t number_active_nodes;
    std::tie(increment_norm, multiplier_norm, maximum_penetration, sum_penetration, maximum_pressure, number_active_nodes) =
    block_for_each<MeasuresReduction>(r_contact_model_part.GetCommunicator().LocalMesh().Nodes(), [&](Node& rNode) {
        double& r_multiplier = rNode.FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER);
        const double old_multiplier = r_multiplier;
        const double nodal_area = rNode.GetValue(NODAL_AREA);

        double penetration = 0.0;
        if (rNode.Is(SLAVE) && nodal_area > 0.0) {
            const double epsilon = rNode.Has(INITIAL_PENALTY) ? rNode.GetValue(INITIAL_PENALTY) : common_epsilon;
            const double weighted_gap = rNode.FastGetSolutionStepValue(WEIGHTED_GAP);
            r_multiplier = std::min(0.0, old_multiplier + epsilon * rNode.GetValue(NODAL_PAUX));
            penetration = std::max(0.0, -weighted_gap)/nodal_area;
        } else { // Not in contact with anything
            r_multiplier = 0.0;
        }

        const std::size_t is_active = r_multiplier < 0.0 ? 1 : 0;
        return std::make_tuple(std::pow(r_multiplier - old_multiplier, 2), std::pow(r_multiplier, 2), penetration, penetration, -r_multiplier, is_active);
    });
    r_contact_model_part.GetCommunicator().SynchronizeVariable(UZAWA_NORMAL_MULTIPLIER);

    // Update the offset of each pair. The sum of the offsets of a node is zero, so with a zero weighted gap the pressure of all the pairs is the multiplier
    // NOTE: A node without multiplier but with penetration keeps the offsets. Otherwise, if the mean gap of its pairs is open, it would never be active
    block_for_each(rModelPart.GetSubModelPart("ComputingContact").Conditions(), [](Condition& rCondition) {
        const Vector& r_pair_area = rCondition.GetValue(PAIR_NODAL_AREA);
        Vector offset = rCondition.GetValue(PAIR_WEIGHTED_GAP);
        auto& r_slave_geometry = rCondition.GetGeometry().GetGeometryPart(0);
        for (std::size_t i_node = 0; i_node < r_slave_geometry.size(); ++i_node) {
            const Node& r_node = r_slave_geometry[i_node];
            const double nodal_area = r_node.GetValue(NODAL_AREA);
            if (nodal_area > 0.0 && (r_node.FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER) < 0.0 || r_node.FastGetSolutionStepValue(WEIGHTED_GAP) < 0.0)) {
                offset[i_node] -= r_pair_area[i_node]/nodal_area * r_node.FastGetSolutionStepValue(WEIGHTED_GAP);
            } else {
                offset[i_node] = 0.0;
            }
        }
        rCondition.SetValue(UZAWA_PAIR_GAP_OFFSET, offset);
    });

    increment_norm = std::sqrt(r_data_communicator.SumAll(increment_norm));
    multiplier_norm = std::sqrt(r_data_communicator.SumAll(multiplier_norm));
    const auto total_active_nodes = r_data_communicator.SumAll(static_cast<unsigned long>(number_active_nodes));

    UpdateMeasures measures;
    measures.MultiplierChange = increment_norm;
    measures.MultiplierNorm = multiplier_norm;
    measures.MultiplierRelativeChange = increment_norm > 0.0 ? increment_norm/std::max(multiplier_norm, std::numeric_limits<double>::min()) : 0.0;
    // The reductions start from the lowest representable number if there are not local nodes
    measures.MaximumPenetration = std::max(0.0, r_data_communicator.MaxAll(maximum_penetration));
    measures.MaximumPressure = std::max(0.0, r_data_communicator.MaxAll(maximum_pressure));
    measures.NumberOfActiveNodes = total_active_nodes;
    if (total_active_nodes > 0) measures.MeanPenetration = r_data_communicator.SumAll(sum_penetration)/static_cast<double>(total_active_nodes);

    return measures;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

TangentUpdateMeasures UpdateTangentMultiplier(ModelPart& rModelPart)
{
    KRATOS_TRY

    ModelPart& r_contact_model_part = rModelPart.GetSubModelPart("Contact");
    const ProcessInfo& r_process_info = rModelPart.GetProcessInfo();
    const auto& r_data_communicator = rModelPart.GetCommunicator().GetDataCommunicator();
    const double common_epsilon = r_process_info[INITIAL_PENALTY];
    const double tangent_factor = r_process_info[TANGENT_FACTOR];

    // The tangent component
    const auto tangent_component = [](const array_1d<double, 3>& rVector, const array_1d<double, 3>& rNormal) -> array_1d<double, 3> {
        return rVector - inner_prod(rVector, rNormal) * rNormal;
    };

    // Computes the area of each node and the resultants of the traction of the pairs
    auto& r_nodes = r_contact_model_part.Nodes();
    auto& r_pairs = rModelPart.GetSubModelPart("ComputingContact").Conditions();
    VariableUtils().SetNonHistoricalVariableToZero(NODAL_AREA, r_nodes);
    VariableUtils().SetNonHistoricalVariableToZero(NODAL_PAUX, r_nodes);
    VariableUtils().SetNonHistoricalVariableToZero(NODAL_VAUX, r_nodes);
    VariableUtils().SetNonHistoricalVariableToZero(WEIGHTED_SLIP, r_nodes); // The sum of the pairs. NOTE: The historical one is computed with a slightly different definition
    block_for_each(r_pairs, [&](Condition& rCondition) {
        Vector pair_area, pair_gap;
        Matrix pair_slip;
        rCondition.Calculate(PAIR_NODAL_AREA, pair_area, r_process_info);
        rCondition.Calculate(PAIR_WEIGHTED_GAP, pair_gap, r_process_info);
        rCondition.Calculate(PAIR_WEIGHTED_SLIP, pair_slip, r_process_info);
        const bool has_gap_offset = rCondition.Has(UZAWA_PAIR_GAP_OFFSET);
        const bool has_slip_offset = rCondition.Has(UZAWA_PAIR_SLIP_OFFSET);
        auto& r_slave_geometry = rCondition.GetGeometry().GetGeometryPart(0);
        for (std::size_t i_node = 0; i_node < r_slave_geometry.size(); ++i_node) {
            Node& r_node = r_slave_geometry[i_node];
            const double epsilon = r_node.Has(INITIAL_PENALTY) ? r_node.GetValue(INITIAL_PENALTY) : common_epsilon;
            const double gap_offset = has_gap_offset ? rCondition.GetValue(UZAWA_PAIR_GAP_OFFSET)[i_node] : 0.0;
            const double normal_pressure = r_node.FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER) + epsilon * (pair_gap[i_node] - gap_offset);

            array_1d<double, 3> traction = r_node.FastGetSolutionStepValue(UZAWA_TANGENT_MULTIPLIER);
            for (std::size_t i_dim = 0; i_dim < 3; ++i_dim) {
                const double slip_offset = has_slip_offset ? rCondition.GetValue(UZAWA_PAIR_SLIP_OFFSET)(i_node, i_dim) : 0.0;
                traction[i_dim] += tangent_factor * epsilon * (pair_slip(i_node, i_dim) - slip_offset);
            }
            traction = tangent_component(traction, r_node.FastGetSolutionStepValue(NORMAL));
            const double limit = r_node.GetValue(FRICTION_COEFFICIENT) * std::max(0.0, - normal_pressure);
            const double norm_traction = norm_2(traction);
            if (norm_traction > limit) traction *= limit/norm_traction;

            AtomicAdd(r_node.GetValue(NODAL_AREA), pair_area[i_node]);
            AtomicAdd(r_node.GetValue(NODAL_PAUX), pair_area[i_node] * normal_pressure);
            const array_1d<double, 3> force = pair_area[i_node] * traction;
            AtomicAdd(r_node.GetValue(NODAL_VAUX), force);
            const array_1d<double, 3> slip = row(pair_slip, i_node);
            AtomicAdd(r_node.GetValue(WEIGHTED_SLIP), slip);
        }
        rCondition.SetValue(PAIR_NODAL_AREA, pair_area);
        rCondition.SetValue(PAIR_WEIGHTED_SLIP, pair_slip);
    });
    r_contact_model_part.GetCommunicator().AssembleNonHistoricalData(NODAL_AREA);
    r_contact_model_part.GetCommunicator().AssembleNonHistoricalData(NODAL_PAUX);
    r_contact_model_part.GetCommunicator().AssembleNonHistoricalData(NODAL_VAUX);
    r_contact_model_part.GetCommunicator().AssembleNonHistoricalData(WEIGHTED_SLIP);

    // Update the multiplier
    double increment_norm, maximum_stick_slip;
    std::size_t number_slip_nodes;
    std::tie(increment_norm, maximum_stick_slip, number_slip_nodes) =
    block_for_each<CombinedReduction<SumReduction<double>, MaxReduction<double>, SumReduction<std::size_t>>>(r_contact_model_part.GetCommunicator().LocalMesh().Nodes(), [&](Node& rNode) {
        array_1d<double, 3>& r_multiplier = rNode.FastGetSolutionStepValue(UZAWA_TANGENT_MULTIPLIER);
        const array_1d<double, 3> old_multiplier = r_multiplier;
        const double nodal_area = rNode.GetValue(NODAL_AREA);

        double stick_slip = 0.0;
        std::size_t is_slip = 0;
        noalias(r_multiplier) = ZeroVector(3);
        if (rNode.Is(SLAVE) && nodal_area > 0.0 && rNode.GetValue(NODAL_PAUX) < 0.0) {
            const double limit = - rNode.GetValue(FRICTION_COEFFICIENT) * rNode.GetValue(NODAL_PAUX)/nodal_area;
            noalias(r_multiplier) = rNode.GetValue(NODAL_VAUX)/nodal_area;
            const double norm_multiplier = norm_2(r_multiplier);
            if (norm_multiplier > limit) r_multiplier *= limit/norm_multiplier;

            const double epsilon = rNode.Has(INITIAL_PENALTY) ? rNode.GetValue(INITIAL_PENALTY) : common_epsilon;
            const array_1d<double, 3> slip = rNode.GetValue(WEIGHTED_SLIP)/nodal_area;
            const array_1d<double, 3> trial = tangent_component(old_multiplier, rNode.FastGetSolutionStepValue(NORMAL)) + tangent_factor * epsilon * rNode.GetValue(WEIGHTED_SLIP);
            if (norm_2(trial) > limit) {
                is_slip = 1;
            } else {
                stick_slip = norm_2(slip);
            }
        }
        rNode.Set(SLIP, is_slip == 1);

        const array_1d<double, 3> increment = r_multiplier - old_multiplier;
        return std::make_tuple(inner_prod(increment, increment), stick_slip, is_slip);
    });
    r_contact_model_part.GetCommunicator().SynchronizeVariable(UZAWA_TANGENT_MULTIPLIER);

    // Update the offset of each pair. The sum of the offsets of a node is zero
    block_for_each(r_pairs, [](Condition& rCondition) {
        const Vector& r_pair_area = rCondition.GetValue(PAIR_NODAL_AREA);
        Matrix offset = rCondition.GetValue(PAIR_WEIGHTED_SLIP);
        auto& r_slave_geometry = rCondition.GetGeometry().GetGeometryPart(0);
        for (std::size_t i_node = 0; i_node < r_slave_geometry.size(); ++i_node) {
            const Node& r_node = r_slave_geometry[i_node];
            const double nodal_area = r_node.GetValue(NODAL_AREA);
            const array_1d<double, 3>& r_slip = r_node.GetValue(WEIGHTED_SLIP);
            for (std::size_t i_dim = 0; i_dim < 3; ++i_dim) {
                if (r_node.GetValue(NODAL_PAUX) < 0.0 && nodal_area > 0.0) {
                    offset(i_node, i_dim) -= r_pair_area[i_node]/nodal_area * r_slip[i_dim];
                } else {
                    offset(i_node, i_dim) = 0.0;
                }
            }
        }
        rCondition.SetValue(UZAWA_PAIR_SLIP_OFFSET, offset);
    });

    TangentUpdateMeasures measures;
    measures.MultiplierChange = std::sqrt(r_data_communicator.SumAll(increment_norm));
    measures.MaximumStickSlip = std::max(0.0, r_data_communicator.MaxAll(maximum_stick_slip)); // The reduction starts from the lowest representable number if there are not local nodes
    measures.NumberOfSlipNodes = r_data_communicator.SumAll(static_cast<unsigned long>(number_slip_nodes));

    return measures;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void ExtrapolateNormalMultiplier(
    ModelPart& rModelPart,
    const double Momentum
    )
{
    KRATOS_TRY

    const bool has_tangent_multiplier = rModelPart.HasNodalSolutionStepVariable(UZAWA_TANGENT_MULTIPLIER);
    block_for_each(rModelPart.GetSubModelPart("Contact").Nodes(), [&](Node& rNode) {
        double& r_multiplier = rNode.FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER);
        const double updated_multiplier = r_multiplier;
        if (Momentum > 0.0) r_multiplier = std::min(0.0, updated_multiplier + Momentum * (updated_multiplier - rNode.GetValue(UZAWA_NORMAL_MULTIPLIER)));
        rNode.SetValue(UZAWA_NORMAL_MULTIPLIER, updated_multiplier);

        if (has_tangent_multiplier) {
            array_1d<double, 3>& r_tangent_multiplier = rNode.FastGetSolutionStepValue(UZAWA_TANGENT_MULTIPLIER);
            const array_1d<double, 3> updated_tangent_multiplier = r_tangent_multiplier;
            if (Momentum > 0.0) noalias(r_tangent_multiplier) += Momentum * (updated_tangent_multiplier - rNode.GetValue(UZAWA_TANGENT_MULTIPLIER));
            rNode.SetValue(UZAWA_TANGENT_MULTIPLIER, updated_tangent_multiplier);
        }
    });

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

PenaltyScaler::PenaltyScaler(ModelPart& rModelPart)
    : mrModelPart(rModelPart),
      mOriginalPenalty(rModelPart.GetProcessInfo()[INITIAL_PENALTY])
{
    auto& r_nodes = mrModelPart.GetSubModelPart("Contact").Nodes();
    mOriginalNodalPenalty.resize(r_nodes.size(), false);
    const auto it_node_begin = r_nodes.begin();
    IndexPartition<std::size_t>(r_nodes.size()).for_each([&](const std::size_t Index) {
        const auto it_node = it_node_begin + Index;
        mOriginalNodalPenalty[Index] = it_node->Has(INITIAL_PENALTY) ? it_node->GetValue(INITIAL_PENALTY) : 0.0;
    });
}

/***********************************************************************************/
/***********************************************************************************/

PenaltyScaler::~PenaltyScaler()
{
    if (mIsScaled) Scale(1.0);
}

/***********************************************************************************/
/***********************************************************************************/

void PenaltyScaler::Scale(const double Factor)
{
    mrModelPart.GetProcessInfo()[INITIAL_PENALTY] = Factor * mOriginalPenalty;
    const auto it_node_begin = mrModelPart.GetSubModelPart("Contact").NodesBegin();
    IndexPartition<std::size_t>(mOriginalNodalPenalty.size()).for_each([&](const std::size_t Index) {
        const auto it_node = it_node_begin + Index;
        if (it_node->Has(INITIAL_PENALTY)) it_node->SetValue(INITIAL_PENALTY, Factor * mOriginalNodalPenalty[Index]);
    });
    mIsScaled = true;
}

/***********************************************************************************/
/***********************************************************************************/

double CalculateMeanSlaveSize(ModelPart& rModelPart)
{
    KRATOS_TRY

    ModelPart& r_contact_model_part = rModelPart.GetSubModelPart("Contact");
    const auto& r_data_communicator = rModelPart.GetCommunicator().GetDataCommunicator();

    double total_size;
    std::size_t number_conditions;
    std::tie(total_size, number_conditions) = block_for_each<CombinedReduction<SumReduction<double>, SumReduction<std::size_t>>>(r_contact_model_part.GetCommunicator().LocalMesh().Conditions(), [](Condition& rCondition) {
        const bool is_slave = rCondition.Is(SLAVE);
        return std::make_tuple(is_slave ? rCondition.GetGeometry().Length() : 0.0, static_cast<std::size_t>(is_slave ? 1 : 0));
    });
    total_size = r_data_communicator.SumAll(total_size);
    const auto total_conditions = r_data_communicator.SumAll(static_cast<unsigned long>(number_conditions));

    return total_conditions > 0 ? total_size/static_cast<double>(total_conditions) : 0.0;

    KRATOS_CATCH("")
}

} // namespace UzawaUtilities
} // namespace Kratos
