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
UpdateMeasures UpdateNormalMultiplier(ModelPart& rModelPart)
{
    KRATOS_TRY

    ModelPart& r_contact_model_part = rModelPart.GetSubModelPart("Contact");
    const ProcessInfo& r_process_info = rModelPart.GetProcessInfo();
    const auto& r_data_communicator = rModelPart.GetCommunicator().GetDataCommunicator();

    // Compute the area of each node, and the resultant of the gaps that generate pressure in each pair (the ones without the offset of the previous update)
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
            r_multiplier = std::min(0.0, old_multiplier + epsilon * rNode.GetValue(NODAL_PAUX)/nodal_area);
            penetration = std::max(0.0, -weighted_gap)/nodal_area;
        } else { // Not in contact with anything
            r_multiplier = 0.0;
        }

        const std::size_t is_active = r_multiplier < 0.0 ? 1 : 0;
        return std::make_tuple(std::pow(r_multiplier - old_multiplier, 2), std::pow(r_multiplier, 2), penetration, penetration, -r_multiplier, is_active);
    });
    r_contact_model_part.GetCommunicator().SynchronizeVariable(UZAWA_NORMAL_MULTIPLIER);

    // Update the offset of each pair. The sum of the offsets of a node is zero, so with a zero weighted gap the pressure of all the pairs is the multiplier
    block_for_each(r_pairs, [](Condition& rCondition) {
        const Vector& r_pair_area = rCondition.GetValue(PAIR_NODAL_AREA);
        Vector offset = rCondition.GetValue(PAIR_WEIGHTED_GAP);
        auto& r_slave_geometry = rCondition.GetGeometry().GetGeometryPart(0);
        for (std::size_t i_node = 0; i_node < r_slave_geometry.size(); ++i_node) {
            const Node& r_node = r_slave_geometry[i_node];
            if (r_node.FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER) < 0.0) {
                offset[i_node] -= r_pair_area[i_node]/r_node.GetValue(NODAL_AREA) * r_node.FastGetSolutionStepValue(WEIGHTED_GAP);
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

void ExtrapolateNormalMultiplier(
    ModelPart& rModelPart,
    const double Momentum
    )
{
    KRATOS_TRY

    block_for_each(rModelPart.GetSubModelPart("Contact").Nodes(), [&Momentum](Node& rNode) {
        double& r_multiplier = rNode.FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER);
        const double updated_multiplier = r_multiplier;
        if (Momentum > 0.0) r_multiplier = std::min(0.0, updated_multiplier + Momentum * (updated_multiplier - rNode.GetValue(UZAWA_NORMAL_MULTIPLIER)));
        rNode.SetValue(UZAWA_NORMAL_MULTIPLIER, updated_multiplier);
    });

    KRATOS_CATCH("")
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
