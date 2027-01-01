// KRATOS    ______            __             __  _____ __                  __                   __
//          / ____/___  ____  / /_____ ______/ /_/ ___// /________  _______/ /___  ___________ _/ /
//         / /   / __ \/ __ \/ __/ __ `/ ___/ __/\__ \/ __/ ___/ / / / ___/ __/ / / / ___/ __ `/ / 
//        / /___/ /_/ / / / / /_/ /_/ / /__/ /_ ___/ / /_/ /  / /_/ / /__/ /_/ /_/ / /  / /_/ / /  
//        \____/\____/_/ /_/\__/\__,_/\___/\__//____/\__/_/   \__,_/\___/\__/\__,_/_/   \__,_/_/  MECHANICS
//
//  License:         BSD License
//                   license: ContactStructuralMechanicsApplication/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

// System includes
#include <unordered_map>

// External includes

// Project includes
#include "custom_utilities/active_set_utilities.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"
#include "contact_structural_mechanics_application_variables.h"
#include "utilities/atomic_utilities.h"
#include "custom_frictional_laws/frictional_law.h"

namespace Kratos
{
namespace ActiveSetUtilities
{
namespace
{
/// The paired conditions which contribute to the weighted gap and slip of a slave node
struct NodalContributions
{
    double Number = 0.0; /// The number of conditions
    double Weight = 0.0; /// The sum of the weights of the slip
};

/**
 * @brief This method adds the paired conditions which contribute to the weighted gap and slip of each slave node
 * @param rModelPart The model part containing the ComputingContact submodelpart
 * @return The contributions, for each Id of node
 */
std::unordered_map<IndexType, NodalContributions> CountContributions(ModelPart& rModelPart)
{
    std::unordered_map<IndexType, NodalContributions> contributions;
    if (rModelPart.HasSubModelPart("ComputingContact")) {
        const ProcessInfo& r_process_info = rModelPart.GetProcessInfo();
        Vector weights;
        for (auto& r_cond : rModelPart.GetSubModelPart("ComputingContact").Conditions()) {
            const auto& r_geometry = r_cond.GetGeometry();
            if (r_cond.IsNot(ISOLATED) && r_geometry.NumberOfGeometryParts() > 0) { // The conditions without integration area are set as ISOLATED
                const auto& r_slave_geometry = r_geometry.GetGeometryPart(0);
                weights = ScalarVector(r_slave_geometry.size(), 1.0); // Only the frictional conditions compute it
                r_cond.Calculate(SLIP_WEIGHTS, weights, r_process_info);
                for (IndexType i_node = 0; i_node < r_slave_geometry.size(); ++i_node) {
                    auto& r_contributions = contributions[r_slave_geometry[i_node].Id()];
                    r_contributions.Number += 1.0;
                    r_contributions.Weight += weights[i_node];
                }
            }
        }
    }
    return contributions;
}

/***********************************************************************************/
/***********************************************************************************/

/**
 * @brief This method returns the contributions of a node, at least one with unitary weight
 * @param rContributions The contributions, for each Id of node
 * @param rNode The node
 * @return The contributions of the node
 */
NodalContributions GetNodalContributions(
    const std::unordered_map<IndexType, NodalContributions>& rContributions,
    const Node& rNode
    )
{
    const auto it_find = rContributions.find(rNode.Id());
    return it_find != rContributions.end() ? it_find->second : NodalContributions{1.0, 1.0};
}

/***********************************************************************************/
/***********************************************************************************/

/**
 * @brief This method calls the frictional law of a node
 * @param rNode The node
 * @param rCurrentProcessInfo The current process info
 * @param NormalPressure The normal pressure, as a traction
 * @param rTrialTraction The trial tangential traction
 * @param rContributions The conditions contributing to the weighted slip of the node
 * @return The data of the node, with the threshold and the traction computed
 */
FrictionalLaw::Values EvaluateFrictionalLaw(
    const Node& rNode,
    const ProcessInfo& rCurrentProcessInfo,
    const double NormalPressure,
    const array_1d<double, 3>& rTrialTraction,
    const NodalContributions& rContributions
    )
{
    FrictionalLaw::Values values(rNode, nullptr, rCurrentProcessInfo);
    values.NormalPressure = NormalPressure;
    noalias(values.WeightedSlip) = rNode.FastGetSolutionStepValue(WEIGHTED_SLIP)/rContributions.Number;
    values.SlipNorm = norm_2(values.WeightedSlip);
    values.Weight = rContributions.Weight/rContributions.Number;
    noalias(values.TrialTraction) = rTrialTraction;
    noalias(values.Normal) = rNode.FastGetSolutionStepValue(NORMAL);
    FrictionalLaw::GetLaw(rNode).CalculateTraction(values);
    return values;
}

/***********************************************************************************/
/***********************************************************************************/

/**
 * @brief This method updates the state of a node with its frictional law
 * @param rNode The node
 * @param rCurrentProcessInfo The current process info
 * @param NormalPressure The normal pressure, as a traction
 * @param rTrialTraction The trial tangential traction
 * @param rContributions The conditions contributing to the weighted slip of the node
 */
void FinalizeFrictionalLaw(
    Node& rNode,
    const ProcessInfo& rCurrentProcessInfo,
    const double NormalPressure,
    const array_1d<double, 3>& rTrialTraction,
    const NodalContributions& rContributions
    )
{
    auto values = EvaluateFrictionalLaw(rNode, rCurrentProcessInfo, NormalPressure, rTrialTraction, rContributions);
    const auto& r_law = FrictionalLaw::GetLaw(rNode);
    if (rNode.IsNot(SLIP)) { // The penalty conditions have a small slip in stick, which is not a real one
        values.WeightedSlip = ZeroVector(3);
        values.SlipNorm = 0.0;
        r_law.CalculateTraction(values);
    }
    const double slip = values.SlipNorm/values.Weight;
    const double accumulated_slip = rNode.GetValue(ACCUMULATED_SLIP) + slip;
    const double frictional_work = rNode.GetValue(FRICTIONAL_WORK) + values.Threshold * slip;
    r_law.FinalizeNodeState(rNode, values);

    // The friction between materials can depend on them with any law. The laws which use them store the same values
    rNode.SetValue(ACCUMULATED_SLIP, accumulated_slip);
    rNode.SetValue(FRICTIONAL_WORK, frictional_work);
}
} // namespace

/***********************************************************************************/
/***********************************************************************************/

std::size_t ComputePenaltyFrictionlessActiveSet(ModelPart& rModelPart)
{
    // Defining the convergence
    IndexType is_converged = 0;

    // We get the process info
    const ProcessInfo& r_process_info = rModelPart.GetProcessInfo();

    // We check the active/inactive set during the first non-linear iteration or for the general semi-smooth case
    if (rModelPart.Is(INTERACTION) || r_process_info[NL_ITERATION_NUMBER] == 1) {
        const double common_epsilon = r_process_info[INITIAL_PENALTY];
        is_converged = block_for_each<SumReduction<IndexType>>(rModelPart.GetSubModelPart("Contact").Nodes(), [&](Node& rNode) {
            if (rNode.Is(SLAVE)) {
                const double epsilon = rNode.Has(INITIAL_PENALTY) ? rNode.GetValue(INITIAL_PENALTY) : common_epsilon;
                const double augmented_normal_pressure = epsilon * rNode.FastGetSolutionStepValue(WEIGHTED_GAP);

                rNode.SetValue(AUGMENTED_NORMAL_CONTACT_PRESSURE, augmented_normal_pressure); // NOTE: This value is purely for debugging interest (to see the "effective" pressure)

                if (augmented_normal_pressure < 0.0) { // NOTE: This could be conflictive (< or <=)
                    if (rNode.IsNot(ACTIVE)) {
                        rNode.Set(ACTIVE, true);
                        return 1;
                    }
                } else {
                    if (rNode.Is(ACTIVE)) {
                        rNode.Set(ACTIVE, false);
                        return 1;
                    }
                }
            }
            return 0;
        });
    }

    return is_converged;
}

/***********************************************************************************/
/***********************************************************************************/

array_1d<std::size_t, 2> ComputePenaltyFrictionalActiveSet(
    ModelPart& rModelPart,
    const bool PureSlip,
    const SizeType EchoLevel
    )
{
    // Auxiliary zero array
    const array_1d<double, 3> zero_array = ZeroVector(3);

    // Defining the convergence
    array_1d<std::size_t, 2> is_converged;
    is_converged[0] = 0;
    is_converged[1] = 0;

    const std::size_t aux_1_index = 1; 
    std::size_t& is_converged_0 = is_converged[0];
    std::size_t& is_converged_1 = is_converged[1];

    // We get the process info
    const ProcessInfo& r_process_info = rModelPart.GetProcessInfo();

    // We check the active/inactive set during the first non-linear iteration or for the general semi-smooth case
    if (rModelPart.Is(INTERACTION) || r_process_info[NL_ITERATION_NUMBER] == 1) {
        const double common_epsilon = r_process_info[INITIAL_PENALTY];
        const double tangent_factor = r_process_info[TANGENT_FACTOR];

        auto& r_nodes_array = rModelPart.GetSubModelPart("Contact").Nodes();

        // The frictional law is evaluated with the averages of the contributions of the paired conditions
        const auto nodal_contributions = CountContributions(rModelPart);

        block_for_each(r_nodes_array, [&](Node& rNode) {
            if (rNode.Is(SLAVE)) {
                const bool is_slip = rNode.Is(SLIP);
                const double epsilon = rNode.Has(INITIAL_PENALTY) ? rNode.GetValue(INITIAL_PENALTY) : common_epsilon;

                const double augmented_normal_pressure = epsilon * rNode.FastGetSolutionStepValue(WEIGHTED_GAP);

//                 // BEGIN Adding debugging value of NORMAL_GAP
//                 rNode.SetValue(NORMAL_GAP, rNode.FastGetSolutionStepValue(WEIGHTED_GAP)/rNode.GetValue(NODAL_AREA));
//                 // END Adding debugging value of NORMAL_GAP

                rNode.SetValue(AUGMENTED_NORMAL_CONTACT_PRESSURE, augmented_normal_pressure);

                if (augmented_normal_pressure < 0.0) { // NOTE: This could be conflictive (< or <=)
                    // The weighted slip
                    const array_1d<double, 3>& r_gt = rNode.FastGetSolutionStepValue(WEIGHTED_SLIP);

//                     // BEGIN Adding debugging value of TANGENT_SLIP
//                     rNode.SetValue(TANGENT_SLIP, r_gt/rNode.GetValue(NODAL_AREA));
//                     // END Adding debugging value of TANGENT_SLIP

                    // Computing the augmented tangent pressure
                    const array_1d<double,3> augmented_tangent_pressure_components = tangent_factor * epsilon * r_gt;

                    // The threshold of the frictional law. The node accumulates the pressure and slip of its conditions, so it is the sum of the thresholds of the conditions
                    const auto contributions = GetNodalContributions(nodal_contributions, rNode);
                    const auto law_values = EvaluateFrictionalLaw(rNode, r_process_info, augmented_normal_pressure/contributions.Number, augmented_tangent_pressure_components/contributions.Number, contributions);
                    const double threshold = contributions.Number * law_values.Threshold;
                    const double stick_threshold = contributions.Number * FrictionalLaw::GetLaw(rNode).CalculateStickThreshold(law_values);

                    // Finally we assign and compute the norm
                    rNode.SetValue(AUGMENTED_TANGENT_CONTACT_PRESSURE, augmented_tangent_pressure_components);
                    const double augmented_tangent_pressure = norm_2(augmented_tangent_pressure_components);

                    // We activate the deactivated nodes and add the contribution
                    if (rNode.IsNot(ACTIVE)) {
                        rNode.Set(ACTIVE, true);
                        AtomicAdd(is_converged_0, aux_1_index);
                    }

//                     // BEGIN Adding debugging value of TANGENTIAL_CONTACT_STRESS
//                     rNode.SetValue(TANGENTIAL_CONTACT_STRESS, augmented_tangent_pressure);
//                     // END Adding debugging value of TANGENTIAL_CONTACT_STRESS

                    // Check for the slip/stick state
                    if (augmented_tangent_pressure <= stick_threshold && FrictionalLaw::GetLaw(rNode).HasStickState()) { // STICK CASE // TODO: Check the <=
//                         KRATOS_WARNING_IF("ComputePenaltyFrictionalActiveSet", norm_2(r_gt) > Tolerance) << "In case of stick should be zero, if not this means that is not properly working. Node ID: " << rNode.Id() << std::endl;
//                         noalias(rNode.FastGetSolutionStepValue(WEIGHTED_SLIP)) = zero_array; // NOTE: In case of stick should be zero, if not this means that is not properly working
                        KRATOS_WARNING_IF("ComputePenaltyFrictionalActiveSet", PureSlip && EchoLevel > 0) << "This node is supposed to be on STICK state. Currently working on pure slip. Node ID: " << rNode.Id() << "\tTangent pressure: " << augmented_tangent_pressure << "\tThreshold: " << threshold << std::endl;
                        if (is_slip && !PureSlip) {
                            rNode.Set(SLIP, false);
                            AtomicAdd(is_converged_1, aux_1_index);
                        }
                    } else { // SLIP CASE
                        const array_1d<double,3> augmented_contact_tangent_pressure = - contributions.Number * law_values.Traction;
                        rNode.SetValue(AUGMENTED_TANGENT_CONTACT_PRESSURE, augmented_contact_tangent_pressure);
                        if (!is_slip && !PureSlip) {
                            rNode.Set(SLIP, true);
                            AtomicAdd(is_converged_1, aux_1_index);
                        } else if (PureSlip) {
                            rNode.Set(SLIP, true);
                        }
                    }
                } else {
                    noalias(rNode.FastGetSolutionStepValue(WEIGHTED_SLIP)) = zero_array;
                    if (rNode.Is(ACTIVE)) {
                        rNode.Set(ACTIVE, false);
                        rNode.Reset(SLIP);
                        AtomicAdd(is_converged_0, aux_1_index);
                    }
                }
            }
        });
    }

    return is_converged;
}

/***********************************************************************************/
/***********************************************************************************/

std::size_t ComputeALMFrictionlessActiveSet(ModelPart& rModelPart)
{
    // Defining the convergence
    IndexType is_converged = 0;

    // We get the process info
    const ProcessInfo& r_process_info = rModelPart.GetProcessInfo();

    // We check the active/inactive set during the first non-linear iteration or for the general semi-smooth case
    if (rModelPart.Is(INTERACTION) || r_process_info[NL_ITERATION_NUMBER] == 1) {
        const double common_epsilon = r_process_info[INITIAL_PENALTY];
        const double scale_factor = r_process_info[SCALE_FACTOR];
        is_converged = block_for_each<SumReduction<IndexType>>(rModelPart.GetSubModelPart("Contact").Nodes(), [&](Node& rNode) {
            if (rNode.Is(SLAVE)) {
                const double epsilon = rNode.Has(INITIAL_PENALTY) ? rNode.GetValue(INITIAL_PENALTY) : common_epsilon;
                const double weighted_gap = rNode.FastGetSolutionStepValue(WEIGHTED_GAP);
                double &r_LM = rNode.FastGetSolutionStepValue(LAGRANGE_MULTIPLIER_CONTACT_PRESSURE);
                const double augmented_normal_pressure = scale_factor * r_LM + epsilon * weighted_gap;

                rNode.SetValue(AUGMENTED_NORMAL_CONTACT_PRESSURE, augmented_normal_pressure); // NOTE: This value is purely for debugging interest (to see the "effective" pressure)

                if (augmented_normal_pressure < 0.0) { // NOTE: This could be conflictive (< or <=)
                    if (rNode.IsNot(ACTIVE)) {
                        r_LM = augmented_normal_pressure / (scale_factor);
                        rNode.Set(ACTIVE, true);
                        return 1;
                    }
                } else {
                    if (rNode.Is(ACTIVE)) {
                        rNode.Set(ACTIVE, false);
                        return 1;
                    }
                }
            }
            return 0;
        });
    }

    return is_converged;
}

/***********************************************************************************/
/***********************************************************************************/

std::size_t ComputeALMFrictionlessComponentsActiveSet(ModelPart& rModelPart)
{
    // Defining the convergence
    IndexType is_converged = 0;

    // We get the process info
    const ProcessInfo& r_process_info = rModelPart.GetProcessInfo();

    // We check the active/inactive set during the first non-linear iteration or for the general semi-smooth case
    if (rModelPart.Is(INTERACTION) || r_process_info[NL_ITERATION_NUMBER] == 1) {
        const double common_epsilon = r_process_info[INITIAL_PENALTY];
        const double scale_factor = r_process_info[SCALE_FACTOR];

        is_converged = block_for_each<SumReduction<IndexType>>(rModelPart.GetSubModelPart("Contact").Nodes(), [&](Node& rNode) {
            if (rNode.Is(SLAVE)) {
                const double epsilon = rNode.Has(INITIAL_PENALTY) ? rNode.GetValue(INITIAL_PENALTY) : common_epsilon;

                const array_1d<double,3>& r_lagrange_multiplier = rNode.FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER);
                const array_1d<double,3>& r_nodal_normal = rNode.FastGetSolutionStepValue(NORMAL);
                const double normal_r_lagrange_multiplier = inner_prod(r_nodal_normal, r_lagrange_multiplier);

                const double augmented_normal_pressure = scale_factor * normal_r_lagrange_multiplier + epsilon * rNode.FastGetSolutionStepValue(WEIGHTED_GAP);

                rNode.SetValue(AUGMENTED_NORMAL_CONTACT_PRESSURE, augmented_normal_pressure); // NOTE: This value is purely for debugging interest (to see the "effective" pressure)

                if (augmented_normal_pressure < 0.0) { // NOTE: This could be conflictive (< or <=)
                    if (rNode.IsNot(ACTIVE)) {
                        noalias(rNode.FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER)) = r_nodal_normal * augmented_normal_pressure/scale_factor;
                        rNode.Set(ACTIVE, true);
                        return 1;
                    }
                } else {
                    if (rNode.Is(ACTIVE)) {
                        rNode.Set(ACTIVE, false);
                        return 1;
                    }
                }
            }
            return 0;
        });
    }

    return is_converged;
}

/***********************************************************************************/
/***********************************************************************************/

array_1d<std::size_t, 2> ComputeALMFrictionalActiveSet(
    ModelPart& rModelPart,
    const bool PureSlip,
    const SizeType EchoLevel
    )
{
    // Auxiliary zero array
    const array_1d<double, 3> zero_array = ZeroVector(3);

    // Defining the convergence
    array_1d<std::size_t, 2> is_converged;
    is_converged[0] = 0;
    is_converged[1] = 0;

    const std::size_t aux_1_index = 1; 
    std::size_t& is_converged_0 = is_converged[0];
    std::size_t& is_converged_1 = is_converged[1];

    // We get the process info
    const ProcessInfo& r_process_info = rModelPart.GetProcessInfo();

    // We check the active/inactive set during the first non-linear iteration or for the general semi-smooth case
    if (rModelPart.Is(INTERACTION) || r_process_info[NL_ITERATION_NUMBER] == 1) {
        const double common_epsilon = r_process_info[INITIAL_PENALTY];
        const double scale_factor = r_process_info[SCALE_FACTOR];
        const double tangent_factor = r_process_info[TANGENT_FACTOR];

        // Slip convergence enhancers
        const double slip_threshold = r_process_info.Has(SLIP_THRESHOLD) ? r_process_info[SLIP_THRESHOLD] : 0.0;
        const double slip_augmentation_coefficient = r_process_info.Has(SLIP_AUGMENTATION_COEFFICIENT) ? r_process_info[SLIP_AUGMENTATION_COEFFICIENT] : 0.0;

        auto& r_nodes_array = rModelPart.GetSubModelPart("Contact").Nodes();

        // The frictional law is evaluated with the averages of the contributions of the paired conditions
        const auto nodal_contributions = CountContributions(rModelPart);

        block_for_each(r_nodes_array, [&](Node& rNode) {
            if (rNode.Is(SLAVE)) {
                const bool is_slip = rNode.Is(SLIP);
                const double epsilon = rNode.Has(INITIAL_PENALTY) ? rNode.GetValue(INITIAL_PENALTY) : common_epsilon;

                const array_1d<double,3>& r_lagrange_multiplier = rNode.FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER);
                const array_1d<double,3>& r_nodal_normal = rNode.FastGetSolutionStepValue(NORMAL);
                const double normal_lagrange_multiplier = inner_prod(r_nodal_normal, r_lagrange_multiplier);

                const double augmented_normal_pressure = scale_factor * normal_lagrange_multiplier + epsilon * rNode.FastGetSolutionStepValue(WEIGHTED_GAP);

                rNode.SetValue(AUGMENTED_NORMAL_CONTACT_PRESSURE, augmented_normal_pressure);

                if (augmented_normal_pressure < 0.0) { // NOTE: This could be conflictive (< or <=)
                    // The weighted slip
                    const array_1d<double, 3>& r_gt = rNode.FastGetSolutionStepValue(WEIGHTED_SLIP);

                    // Computing the augmented tangent pressure
                    const array_1d<double, 3> tangent_lagrange_multiplier = r_lagrange_multiplier - normal_lagrange_multiplier * r_nodal_normal;
                    const array_1d<double, 3> augmented_tangent_pressure_components = is_slip ? scale_factor * tangent_lagrange_multiplier + slip_augmentation_coefficient * tangent_factor * epsilon * r_gt : scale_factor * tangent_lagrange_multiplier + tangent_factor * epsilon * r_gt;

                    // The threshold of the frictional law
                    const auto law_values = EvaluateFrictionalLaw(rNode, r_process_info, augmented_normal_pressure, augmented_tangent_pressure_components, GetNodalContributions(nodal_contributions, rNode));
                    const double threshold = law_values.Threshold;
                    const double stick_threshold = FrictionalLaw::GetLaw(rNode).CalculateStickThreshold(law_values);

                    // Finally we assign and compute the norm
                    rNode.SetValue(AUGMENTED_TANGENT_CONTACT_PRESSURE, augmented_tangent_pressure_components);
                    const double augmented_tangent_pressure = norm_2(augmented_tangent_pressure_components);

                    // We activate the deactivated nodes and add the contribution
                    if (rNode.IsNot(ACTIVE)) {
                        noalias(rNode.FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER)) = r_nodal_normal * augmented_normal_pressure/scale_factor + (FrictionalLaw::IsFrictionlessNode(rNode, r_process_info) ? zero_array : augmented_tangent_pressure_components/scale_factor);
                        rNode.Set(ACTIVE, true);
                        AtomicAdd(is_converged_0, aux_1_index);
                    }

                    // Check for the slip/stick state
                    const double threshold_value = is_slip ? 1.0 - slip_threshold : 1.0;
                    const bool slip_check = augmented_tangent_pressure/stick_threshold > threshold_value || !FrictionalLaw::GetLaw(rNode).HasStickState();
                    if (!slip_check) { // STICK CASE
//                     if (augmented_tangent_pressure <= threshold) { // STICK CASE // TODO: Check the <=
//                             KRATOS_WARNING_IF("ComputeALMFrictionalActiveSet", norm_2(r_gt) > Tolerance) << "In case of stick should be zero, if not this means that is not properly working. Node ID: " << rNode.Id() << std::endl;
//                             noalias(rNode.FastGetSolutionStepValue(WEIGHTED_SLIP)) = zero_array; // NOTE: In case of stick should be zero, if not this means that is not properly working
                        KRATOS_WARNING_IF("ComputeALMFrictionalActiveSet", PureSlip && EchoLevel > 0) << "This node is supposed to be on STICK state. Currently working on pure slip. Node ID: " << rNode.Id() << "\tTangent pressure: " << augmented_tangent_pressure << "\tThreshold: " << threshold << std::endl;
                        if (is_slip && !PureSlip) {
                            rNode.Set(SLIP, false);
                            AtomicAdd(is_converged_1, aux_1_index);
                        }
                    } else { // SLIP CASE
                        const array_1d<double, 3> tangent_direction = tangent_lagrange_multiplier/norm_2(tangent_lagrange_multiplier);
                        const array_1d<double, 3> augmented_contact_tangent_pressure = norm_2(law_values.Traction) * tangent_direction;
                        rNode.SetValue(AUGMENTED_TANGENT_CONTACT_PRESSURE, augmented_contact_tangent_pressure);
//                         noalias(rNode.FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER)) = normal_lagrange_multiplier * r_nodal_normal + augmented_contact_tangent_pressure/scale_factor;

                        if (!is_slip && !PureSlip) {
                            rNode.Set(SLIP, true);
                            AtomicAdd(is_converged_1, aux_1_index);
                        } else if (PureSlip) {
                            rNode.Set(SLIP, true);
                        }
                    }
                } else {
                    noalias(rNode.FastGetSolutionStepValue(WEIGHTED_SLIP)) = zero_array;
                    if (rNode.Is(ACTIVE)) {
                        rNode.Set(ACTIVE, false);
                        rNode.Reset(SLIP);
                        AtomicAdd(is_converged_0, aux_1_index);
                    }
                }
            }
        });
    }

    return is_converged;
}

/***********************************************************************************/
/***********************************************************************************/

void FinalizePenaltyFrictionalLaws(ModelPart& rModelPart)
{
    const ProcessInfo& r_process_info = rModelPart.GetProcessInfo();
    const double common_epsilon = r_process_info[INITIAL_PENALTY];
    const double tangent_factor = r_process_info[TANGENT_FACTOR];
    const auto nodal_contributions = CountContributions(rModelPart);

    block_for_each(rModelPart.GetSubModelPart("Contact").Nodes(), [&](Node& rNode) {
        if (rNode.Is(SLAVE) && rNode.Is(ACTIVE)) {
            const double epsilon = rNode.Has(INITIAL_PENALTY) ? rNode.GetValue(INITIAL_PENALTY) : common_epsilon;
            const auto contributions = GetNodalContributions(nodal_contributions, rNode);
            const double normal_pressure = epsilon * rNode.FastGetSolutionStepValue(WEIGHTED_GAP)/contributions.Number;
            const array_1d<double, 3> trial_traction = tangent_factor * epsilon * rNode.FastGetSolutionStepValue(WEIGHTED_SLIP)/contributions.Number;
            FinalizeFrictionalLaw(rNode, r_process_info, normal_pressure, trial_traction, contributions);
        }
    });
}

/***********************************************************************************/
/***********************************************************************************/

void FinalizeALMFrictionalLaws(ModelPart& rModelPart)
{
    const ProcessInfo& r_process_info = rModelPart.GetProcessInfo();
    const double common_epsilon = r_process_info[INITIAL_PENALTY];
    const double tangent_factor = r_process_info[TANGENT_FACTOR];
    const double scale_factor = r_process_info[SCALE_FACTOR];
    const auto nodal_contributions = CountContributions(rModelPart);

    block_for_each(rModelPart.GetSubModelPart("Contact").Nodes(), [&](Node& rNode) {
        if (rNode.Is(SLAVE) && rNode.Is(ACTIVE)) {
            const double epsilon = rNode.Has(INITIAL_PENALTY) ? rNode.GetValue(INITIAL_PENALTY) : common_epsilon;
            const array_1d<double, 3>& r_lagrange_multiplier = rNode.FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER);
            const array_1d<double, 3>& r_nodal_normal = rNode.FastGetSolutionStepValue(NORMAL);
            const double normal_lagrange_multiplier = inner_prod(r_nodal_normal, r_lagrange_multiplier);
            const double normal_pressure = scale_factor * normal_lagrange_multiplier + epsilon * rNode.FastGetSolutionStepValue(WEIGHTED_GAP);
            const array_1d<double, 3> trial_traction = scale_factor * (r_lagrange_multiplier - normal_lagrange_multiplier * r_nodal_normal) + tangent_factor * epsilon * rNode.FastGetSolutionStepValue(WEIGHTED_SLIP);
            FinalizeFrictionalLaw(rNode, r_process_info, normal_pressure, trial_traction, GetNodalContributions(nodal_contributions, rNode));
        }
    });
}

} // namespace ActiveSetUtilities
} // namespace Kratos
