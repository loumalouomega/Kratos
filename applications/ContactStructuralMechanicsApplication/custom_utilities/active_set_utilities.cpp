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

// External includes

// Project includes
#include "custom_utilities/active_set_utilities.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"
#include "contact_structural_mechanics_application_variables.h"
#include "utilities/atomic_utilities.h"
#include "custom_utilities/frictional_law_utilities.h"

namespace Kratos
{
namespace ActiveSetUtilities
{
namespace
{

/**
 * @brief Treats the nodes that alternate between two contact states during the iterations
 * @details The augmentation factor does not change the solution of the augmented Lagrangian formulations, but it decides the
 * state predicted in each iteration. From the third change of a node between stick and slip, or between open and closed, its
 * factor is first doubled repeatedly until 1e8 times the initial value, and then halved until 1e-8 times. The factor that
 * stops the cycle is kept. The mortar conditions read the number of open/closed changes to average their tangents.
 * @param rNode The node
 * @param WasActive The state before the update
 * @param WasSlip The state before the update
 * @param rCurrentProcessInfo The current instance of the process info
 */
void ControlCycling(
    Node& rNode,
    const bool WasActive,
    const bool WasSlip,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    constexpr double maximum_factor = 1.0e8;
    constexpr double allowed_changes = 2.0;

    if (!rNode.Has(ACTIVE_SET_CYCLING)) {
        array_1d<double, 3> initial_cycling = ZeroVector(3);
        initial_cycling[2] = 1.0;
        rNode.SetValue(ACTIVE_SET_CYCLING, initial_cycling);
    }
    array_1d<double, 3>& r_cycling = rNode.GetValue(ACTIVE_SET_CYCLING);
    if (rCurrentProcessInfo[NL_ITERATION_NUMBER] <= 1) {
        // The first iteration can change the state of any node
        r_cycling[0] = 0.0;
        r_cycling[1] = 0.0;
        return;
    }

    const bool is_active = rNode.Is(ACTIVE);
    const bool active_change = is_active != WasActive;
    const bool slip_change = is_active && WasActive && rNode.Is(SLIP) != WasSlip;
    if (slip_change) r_cycling[0] += 1.0;
    if (active_change) r_cycling[1] += 1.0;
    if ((slip_change && r_cycling[0] > allowed_changes) || (active_change && r_cycling[1] > allowed_changes)) {
        const double old_factor = r_cycling[2];
        if (old_factor >= 1.0) {
            r_cycling[2] = 2.0 * old_factor > maximum_factor ? 0.5 : 2.0 * old_factor;
        } else {
            r_cycling[2] = 0.5 * old_factor < 1.0 / maximum_factor ? 1.0 : 0.5 * old_factor;
        }
        const double epsilon = rNode.Has(INITIAL_PENALTY) ? rNode.GetValue(INITIAL_PENALTY) : rCurrentProcessInfo[INITIAL_PENALTY];
        rNode.SetValue(INITIAL_PENALTY, epsilon * r_cycling[2] / old_factor);
    }
}

/**
 * @brief Checks if a slipping point whose traction is inverted must go through stick
 * @details The solution may be between both directions, and then the point would alternate between them. This is limited to
 * some times per step, as other points can also be responsible of the change
 * @param rNode The node
 * @param IsInverted If the point is slipping and its traction is inverted
 * @param rCurrentProcessInfo The current instance of the process info
 * @return If the point must stick
 */
bool StickAfterInversion(
    Node& rNode,
    const bool IsInverted,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    constexpr double maximum_inversions = 2.0;

    if (!rNode.Has(SLIP_INVERSIONS)) rNode.SetValue(SLIP_INVERSIONS, 0.0);
    double& r_inversions = rNode.GetValue(SLIP_INVERSIONS);
    if (rCurrentProcessInfo[NL_ITERATION_NUMBER] <= 1) r_inversions = 0.0;
    if (IsInverted) r_inversions += 1.0;
    return IsInverted && r_inversions <= maximum_inversions;
}

/**
 * @brief Delays the deactivation of an open point of the penalty formulation until it is open in two consecutive iterations
 * @details The gap that gives the contact pressure is usually smaller than the error of one Newton iteration. Then points in
 * contact open after an iteration, penetrate after the next one without contact, and so on. The points that alternate anyway
 * are on the border of the contact area, with a pressure close to zero. Their penalty is reduced to half in each change, and
 * it is recovered in the next step
 * @param rNode The node
 * @param IsOpen If the point is open
 * @param rCurrentProcessInfo The current instance of the process info
 * @return If the point must continue active
 */
bool DelayDeactivation(
    Node& rNode,
    const bool IsOpen,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    constexpr double allowed_changes = 2.0;

    if (!rNode.Has(ACTIVE_SET_CYCLING)) {
        array_1d<double, 3> initial_cycling = ZeroVector(3);
        initial_cycling[2] = 1.0;
        rNode.SetValue(ACTIVE_SET_CYCLING, initial_cycling);
    }

    // The consecutive iterations open, the number of changes, and the factor of the penalty
    array_1d<double, 3>& r_cycling = rNode.GetValue(ACTIVE_SET_CYCLING);
    const double old_factor = r_cycling[2];
    if (rCurrentProcessInfo[NL_ITERATION_NUMBER] <= 1) {
        r_cycling[0] = 0.0;
        r_cycling[1] = 0.0;
        r_cycling[2] = 1.0;
    }

    const bool is_active = rNode.Is(ACTIVE);
    r_cycling[0] = IsOpen && is_active ? r_cycling[0] + 1.0 : 0.0;
    const bool delay = r_cycling[0] > 0.5 && r_cycling[0] < 1.5;

    if (!delay && IsOpen == is_active) {
        r_cycling[1] += 1.0;
        if (r_cycling[1] > allowed_changes) r_cycling[2] *= 0.5;
    }
    if (r_cycling[2] != old_factor) {
        const double epsilon = rNode.Has(INITIAL_PENALTY) ? rNode.GetValue(INITIAL_PENALTY) : rCurrentProcessInfo[INITIAL_PENALTY];
        rNode.SetValue(INITIAL_PENALTY, epsilon * r_cycling[2] / old_factor);
    }

    return delay;
}

} // namespace

std::size_t ComputePenaltyFrictionlessActiveSet(ModelPart& rModelPart)
{
    // Defining the convergence
    IndexType is_converged = 0;

    // We get the process info
    const ProcessInfo& r_process_info = rModelPart.GetProcessInfo();

    // We check the active/inactive set during the first non-linear iteration or for the general semi-smooth case
    if (rModelPart.Is(INTERACTION) || r_process_info[NL_ITERATION_NUMBER] == 1) {
        const double common_epsilon = r_process_info[INITIAL_PENALTY];
        const bool cycling_control = r_process_info.Has(CYCLING_CONTROL) ? r_process_info[CYCLING_CONTROL] : false;
        is_converged = block_for_each<SumReduction<IndexType>>(rModelPart.GetSubModelPart("Contact").Nodes(), [&](Node& rNode) {
            if (rNode.Is(SLAVE)) {
                const double epsilon = rNode.Has(INITIAL_PENALTY) ? rNode.GetValue(INITIAL_PENALTY) : common_epsilon;
                const double augmented_normal_pressure = epsilon * rNode.FastGetSolutionStepValue(WEIGHTED_GAP);

                rNode.SetValue(AUGMENTED_NORMAL_CONTACT_PRESSURE, augmented_normal_pressure); // NOTE: This value is purely for debugging interest (to see the "effective" pressure)

                // The point is checked again in the next iteration
                if (cycling_control && DelayDeactivation(rNode, augmented_normal_pressure >= 0.0, r_process_info)) {
                    return 1;
                }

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

    // The effective friction coefficient of the nodes with a frictional law
    FrictionalLawUtilities::UpdatePenaltyFrictionCoefficients(rModelPart);

    // We check the active/inactive set during the first non-linear iteration or for the general semi-smooth case
    if (rModelPart.Is(INTERACTION) || r_process_info[NL_ITERATION_NUMBER] == 1) {
        const double common_epsilon = r_process_info[INITIAL_PENALTY];
        const bool cycling_control = r_process_info.Has(CYCLING_CONTROL) ? r_process_info[CYCLING_CONTROL] : false;
        const double tangent_factor = r_process_info[TANGENT_FACTOR];

        auto& r_nodes_array = rModelPart.GetSubModelPart("Contact").Nodes();

        block_for_each(r_nodes_array, [&](Node& rNode) {
            if (rNode.Is(SLAVE)) {
                const bool is_slip = rNode.Is(SLIP);
                const double epsilon = rNode.Has(INITIAL_PENALTY) ? rNode.GetValue(INITIAL_PENALTY) : common_epsilon;

                const double augmented_normal_pressure = epsilon * rNode.FastGetSolutionStepValue(WEIGHTED_GAP);

//                 // BEGIN Adding debugging value of NORMAL_GAP
//                 rNode.SetValue(NORMAL_GAP, rNode.FastGetSolutionStepValue(WEIGHTED_GAP)/rNode.GetValue(NODAL_AREA));
//                 // END Adding debugging value of NORMAL_GAP

                rNode.SetValue(AUGMENTED_NORMAL_CONTACT_PRESSURE, augmented_normal_pressure);

                // The point is checked again in the next iteration
                if (cycling_control && DelayDeactivation(rNode, augmented_normal_pressure >= 0.0, r_process_info)) {
                    AtomicAdd(is_converged_0, aux_1_index);
                    return;
                }

                if (augmented_normal_pressure < 0.0) { // NOTE: This could be conflictive (< or <=)
                    // The friction coefficient
                    const double mu = rNode.GetValue(FRICTION_COEFFICIENT);

                    // The contact pressure and the trial tangential traction, which continues from the one of the previous step
                    const array_1d<double, 3>& r_contributions = rNode.GetValue(FRICTIONAL_CONTRIBUTIONS);
                    const bool has_contributions = r_contributions[0] > 0.0;
                    const double normal_pressure = has_contributions ? epsilon * r_contributions[1] / r_contributions[0] : augmented_normal_pressure;
                    array_1d<double, 3> augmented_tangent_pressure_components = tangent_factor * epsilon * rNode.FastGetSolutionStepValue(WEIGHTED_SLIP);
                    if (has_contributions) {
                        const array_1d<double, 3>& r_normal = rNode.FastGetSolutionStepValue(NORMAL);
                        array_1d<double, 3>& r_previous_traction = rNode.GetValue(PREVIOUS_TANGENT_TRACTION);
                        noalias(r_previous_traction) -= inner_prod(r_previous_traction, r_normal) * r_normal;
                        noalias(augmented_tangent_pressure_components) = r_previous_traction + (tangent_factor * epsilon / r_contributions[0]) * rNode.GetValue(AREA_WEIGHTED_SLIP);
                    }

                    // If the traction of a slipping node is inverted the solution may be between both directions, which is stick
                    const bool is_inverted = cycling_control && StickAfterInversion(rNode, is_slip && inner_prod(rNode.GetValue(AUGMENTED_TANGENT_CONTACT_PRESSURE), augmented_tangent_pressure_components) < 0.0, r_process_info);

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
                    if (is_inverted || augmented_tangent_pressure <= - mu * normal_pressure) { // STICK CASE // TODO: Check the <=
//                         KRATOS_WARNING_IF("ComputePenaltyFrictionalActiveSet", norm_2(r_gt) > Tolerance) << "In case of stick should be zero, if not this means that is not properly working. Node ID: " << rNode.Id() << std::endl;
//                         noalias(rNode.FastGetSolutionStepValue(WEIGHTED_SLIP)) = zero_array; // NOTE: In case of stick should be zero, if not this means that is not properly working
                        KRATOS_WARNING_IF("ComputePenaltyFrictionalActiveSet", PureSlip && EchoLevel > 0) << "This node is supposed to be on STICK state. Currently working on pure slip. Node ID: " << rNode.Id() << "\tTangent pressure: " << augmented_tangent_pressure << "\tNormal x friction coeff.: " << mu * std::abs(normal_pressure)  << std::endl;
                        if (is_slip && !PureSlip) {
                            rNode.Set(SLIP, false);
                            AtomicAdd(is_converged_1, aux_1_index);
                        }
                    } else { // SLIP CASE
                        // The traction keeps the direction of the trial one
                        rNode.SetValue(AUGMENTED_TANGENT_CONTACT_PRESSURE, (std::max(- mu * normal_pressure, 0.0) / augmented_tangent_pressure) * augmented_tangent_pressure_components);
                        if (!is_slip && !PureSlip) {
                            rNode.Set(SLIP, true);
                            AtomicAdd(is_converged_1, aux_1_index);
                        } else if (PureSlip) {
                            rNode.Set(SLIP, true);
                        }
                    }
                } else {
                    noalias(rNode.FastGetSolutionStepValue(WEIGHTED_SLIP)) = zero_array;
                    rNode.SetValue(AUGMENTED_TANGENT_CONTACT_PRESSURE, zero_array);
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
        const bool cycling_control = r_process_info.Has(CYCLING_CONTROL) ? r_process_info[CYCLING_CONTROL] : false;
        is_converged = block_for_each<SumReduction<IndexType>>(rModelPart.GetSubModelPart("Contact").Nodes(), [&](Node& rNode) {
            if (rNode.Is(SLAVE)) {
                const bool was_active = rNode.Is(ACTIVE);
                const double epsilon = rNode.Has(INITIAL_PENALTY) ? rNode.GetValue(INITIAL_PENALTY) : common_epsilon;
                const double weighted_gap = rNode.FastGetSolutionStepValue(WEIGHTED_GAP);
                double &r_LM = rNode.FastGetSolutionStepValue(LAGRANGE_MULTIPLIER_CONTACT_PRESSURE);
                const double augmented_normal_pressure = scale_factor * r_LM + epsilon * weighted_gap;

                rNode.SetValue(AUGMENTED_NORMAL_CONTACT_PRESSURE, augmented_normal_pressure); // NOTE: This value is purely for debugging interest (to see the "effective" pressure)

                if (augmented_normal_pressure < 0.0) { // NOTE: This could be conflictive (< or <=)
                    if (rNode.IsNot(ACTIVE)) {
                        r_LM = augmented_normal_pressure / (scale_factor);
                        rNode.Set(ACTIVE, true);
                        if (cycling_control) ControlCycling(rNode, was_active, false, r_process_info);
                        return 1;
                    }
                } else {
                    if (rNode.Is(ACTIVE)) {
                        rNode.Set(ACTIVE, false);
                        if (cycling_control) ControlCycling(rNode, was_active, false, r_process_info);
                        return 1;
                    }
                }
                if (cycling_control) ControlCycling(rNode, was_active, false, r_process_info);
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
        const bool cycling_control = r_process_info.Has(CYCLING_CONTROL) ? r_process_info[CYCLING_CONTROL] : false;

        is_converged = block_for_each<SumReduction<IndexType>>(rModelPart.GetSubModelPart("Contact").Nodes(), [&](Node& rNode) {
            if (rNode.Is(SLAVE)) {
                const bool was_active = rNode.Is(ACTIVE);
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
                        if (cycling_control) ControlCycling(rNode, was_active, false, r_process_info);
                        return 1;
                    }
                } else {
                    if (rNode.Is(ACTIVE)) {
                        rNode.Set(ACTIVE, false);
                        if (cycling_control) ControlCycling(rNode, was_active, false, r_process_info);
                        return 1;
                    }
                }
                if (cycling_control) ControlCycling(rNode, was_active, false, r_process_info);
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

    // The effective friction coefficient of the nodes with a frictional law
    FrictionalLawUtilities::UpdateALMFrictionCoefficients(rModelPart);

    // We check the active/inactive set during the first non-linear iteration or for the general semi-smooth case
    if (rModelPart.Is(INTERACTION) || r_process_info[NL_ITERATION_NUMBER] == 1) {
        const double common_epsilon = r_process_info[INITIAL_PENALTY];
        const double scale_factor = r_process_info[SCALE_FACTOR];
        const double tangent_factor = r_process_info[TANGENT_FACTOR];
        const bool cycling_control = r_process_info.Has(CYCLING_CONTROL) ? r_process_info[CYCLING_CONTROL] : false;

        // Slip convergence enhancers
        const double slip_threshold = r_process_info.Has(SLIP_THRESHOLD) ? r_process_info[SLIP_THRESHOLD] : 0.0;
        const double slip_augmentation_coefficient = r_process_info.Has(SLIP_AUGMENTATION_COEFFICIENT) ? r_process_info[SLIP_AUGMENTATION_COEFFICIENT] : 0.0;

        auto& r_nodes_array = rModelPart.GetSubModelPart("Contact").Nodes();

        block_for_each(r_nodes_array, [&](Node& rNode) {
            if (rNode.Is(SLAVE)) {
                const bool is_slip = rNode.Is(SLIP);
                const bool was_active = rNode.Is(ACTIVE);
                const double epsilon = rNode.Has(INITIAL_PENALTY) ? rNode.GetValue(INITIAL_PENALTY) : common_epsilon;

                const array_1d<double,3>& r_lagrange_multiplier = rNode.FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER);
                const array_1d<double,3>& r_nodal_normal = rNode.FastGetSolutionStepValue(NORMAL);
                const double normal_lagrange_multiplier = inner_prod(r_nodal_normal, r_lagrange_multiplier);

                const double augmented_normal_pressure = scale_factor * normal_lagrange_multiplier + epsilon * rNode.FastGetSolutionStepValue(WEIGHTED_GAP);

                rNode.SetValue(AUGMENTED_NORMAL_CONTACT_PRESSURE, augmented_normal_pressure);

                if (augmented_normal_pressure < 0.0) { // NOTE: This could be conflictive (< or <=)
                    // The friction coefficient
                    const double mu = rNode.GetValue(FRICTION_COEFFICIENT);

                    // The weighted slip
                    const array_1d<double, 3>& r_gt = rNode.FastGetSolutionStepValue(WEIGHTED_SLIP);

                    // Computing the augmented tangent pressure
                    const array_1d<double, 3> tangent_lagrange_multiplier = r_lagrange_multiplier - normal_lagrange_multiplier * r_nodal_normal;
                    array_1d<double, 3> augmented_tangent_pressure_components = is_slip ? scale_factor * tangent_lagrange_multiplier + slip_augmentation_coefficient * tangent_factor * epsilon * r_gt : scale_factor * tangent_lagrange_multiplier + tangent_factor * epsilon * r_gt;

                    // NOTE: The state of the nodes that are closed now is predicted with the slip and the penetration, so both need the same factor. With a smaller one the nodes that slide are predicted as stick, this can put them in tension, and they open and close again and again
                    if (!was_active && slip_augmentation_coefficient > 0.0) {
                        noalias(augmented_tangent_pressure_components) = scale_factor * tangent_lagrange_multiplier + std::max(tangent_factor, 1.0) * epsilon * r_gt;
                    }

                    // Finally we assign and compute the norm
                    rNode.SetValue(AUGMENTED_TANGENT_CONTACT_PRESSURE, augmented_tangent_pressure_components);
                    const double augmented_tangent_pressure = norm_2(augmented_tangent_pressure_components);

                    // We activate the deactivated nodes and add the contribution
                    if (rNode.IsNot(ACTIVE)) {
                        // The initial traction respects the friction limit
                        const double maximum_tangent_pressure = - mu * augmented_normal_pressure;
                        const double reduction = slip_augmentation_coefficient > 0.0 && augmented_tangent_pressure > maximum_tangent_pressure ? maximum_tangent_pressure/augmented_tangent_pressure : 1.0;
                        noalias(rNode.FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER)) = r_nodal_normal * augmented_normal_pressure/scale_factor + (mu < std::numeric_limits<double>::epsilon() ? zero_array : array_1d<double, 3>(reduction * augmented_tangent_pressure_components/scale_factor));
                        rNode.Set(ACTIVE, true);
                        AtomicAdd(is_converged_0, aux_1_index);
                    }

                    // Check for the slip/stick state
                    // NOTE: If the traction of a slipping node is opposed to the one that its slip requires the solution may be between both directions, which is stick
                    const bool is_inverted = slip_augmentation_coefficient > 0.0 && StickAfterInversion(rNode, is_slip && inner_prod(tangent_lagrange_multiplier, r_gt) < 0.0, r_process_info);
                    const double threshold_value = is_slip ? 1.0 - slip_threshold : 1.0;
                    const bool slip_check = !is_inverted && augmented_tangent_pressure/(- mu * augmented_normal_pressure) > threshold_value;
                    if (!slip_check) { // STICK CASE
//                     if (augmented_tangent_pressure <= - mu * augmented_normal_pressure) { // STICK CASE // TODO: Check the <=
//                             KRATOS_WARNING_IF("ComputeALMFrictionalActiveSet", norm_2(r_gt) > Tolerance) << "In case of stick should be zero, if not this means that is not properly working. Node ID: " << rNode.Id() << std::endl;
//                             noalias(rNode.FastGetSolutionStepValue(WEIGHTED_SLIP)) = zero_array; // NOTE: In case of stick should be zero, if not this means that is not properly working
                        KRATOS_WARNING_IF("ComputeALMFrictionalActiveSet", PureSlip && EchoLevel > 0) << "This node is supposed to be on STICK state. Currently working on pure slip. Node ID: " << rNode.Id() << "\tTangent pressure: " << augmented_tangent_pressure << "\tNormal x friction coeff.: " << mu * std::abs(augmented_normal_pressure)  << std::endl;
                        if (is_slip && !PureSlip) {
                            rNode.Set(SLIP, false);
                            AtomicAdd(is_converged_1, aux_1_index);
                        }
                    } else { // SLIP CASE
                        const array_1d<double, 3> tangent_direction = slip_augmentation_coefficient > 0.0 ? augmented_tangent_pressure_components/augmented_tangent_pressure : tangent_lagrange_multiplier/norm_2(tangent_lagrange_multiplier);
                        const array_1d<double, 3> augmented_contact_tangent_pressure = - mu * augmented_normal_pressure * tangent_direction;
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
                    rNode.SetValue(AUGMENTED_TANGENT_CONTACT_PRESSURE, zero_array);
                    if (rNode.Is(ACTIVE)) {
                        rNode.Set(ACTIVE, false);
                        rNode.Reset(SLIP);
                        AtomicAdd(is_converged_0, aux_1_index);
                    }
                }

                if (cycling_control) ControlCycling(rNode, was_active, is_slip, r_process_info);
            }
        });
    }

    return is_converged;
}

/***********************************************************************************/
/***********************************************************************************/

void ComputeALMSlipDirection(ModelPart& rModelPart)
{
    const ProcessInfo& r_process_info = rModelPart.GetProcessInfo();
    const double slip_augmentation_coefficient = r_process_info.Has(SLIP_AUGMENTATION_COEFFICIENT) ? r_process_info[SLIP_AUGMENTATION_COEFFICIENT] : 0.0;
    if (slip_augmentation_coefficient < std::numeric_limits<double>::epsilon()) return;

    const double common_epsilon = r_process_info[INITIAL_PENALTY];
    const double scale_factor = r_process_info[SCALE_FACTOR];
    const double tangent_factor = r_process_info[TANGENT_FACTOR];

    block_for_each(rModelPart.GetSubModelPart("Contact").Nodes(), [&](Node& rNode) {
        if (rNode.Is(SLAVE) && rNode.Is(ACTIVE) && rNode.Is(SLIP)) {
            const double epsilon = rNode.Has(INITIAL_PENALTY) ? rNode.GetValue(INITIAL_PENALTY) : common_epsilon;
            const array_1d<double, 3>& r_normal = rNode.FastGetSolutionStepValue(NORMAL);
            array_1d<double, 3> traction = scale_factor * rNode.FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER) + slip_augmentation_coefficient * tangent_factor * epsilon * rNode.FastGetSolutionStepValue(WEIGHTED_SLIP);
            noalias(traction) -= inner_prod(traction, r_normal) * r_normal;
            const double norm_traction = norm_2(traction);
            if (norm_traction > std::numeric_limits<double>::epsilon()) {
                rNode.SetValue(TANGENT_XI, traction / norm_traction);
            }
        }
    });
}

} // namespace ActiveSetUtilities
} // namespace Kratos
