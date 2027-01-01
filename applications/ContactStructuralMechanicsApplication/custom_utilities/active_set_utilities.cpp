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
#include <algorithm>
#include <limits>

// External includes

// Project includes
#include "custom_utilities/active_set_utilities.h"
#include "custom_utilities/uzawa_utilities.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"
#include "utilities/variable_utils.h"
#include "contact_structural_mechanics_application_variables.h"
#include "utilities/atomic_utilities.h"

namespace Kratos
{
namespace
{

/// The number of openings of a node in the same step after which a small tension is accepted (penalty frictional)
constexpr int MaximumContactOpenings = 2;

/**
 * @brief In the Uzawa outer loop the force of a node is the sum of the ones of its pairs, so the node is active if that force is in compression. This is the sign of the updated multiplier, and avoids a jump of the force when the state changes
 * @param rNode The slave node, with the values computed by UzawaUtilities::CalculateNodalGap
 * @param Epsilon The penalty of the node
 */
double UzawaAugmentedNormalPressure(
    const Node& rNode,
    const double Epsilon
    )
{
    const double gap = rNode.Has(NODAL_AREA) && rNode.GetValue(NODAL_AREA) > 0.0 ? rNode.GetValue(NODAL_PAUX) : rNode.FastGetSolutionStepValue(WEIGHTED_GAP);
    return rNode.FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER) + Epsilon * gap;
}

/**
 * @brief Computes the resultants of the pairs of each slave node, divided by the area of the node. The weighted gap is stored in NODAL_PAUX and the tangent component of the weighted slip in NODAL_VAUX
 * @details The force of a node is the sum of the forces of its pairs, so with these values the force is continuous when the stick/slip state of the node changes. That is not true with WEIGHTED_GAP and WEIGHTED_SLIP, which are the sum of the pairs without their areas
 * @param rModelPart The model part of the problem
 */
void CalculateNodalGapAndSlip(ModelPart& rModelPart)
{
    ModelPart& r_contact_model_part = rModelPart.GetSubModelPart("Contact");
    const ProcessInfo& r_process_info = rModelPart.GetProcessInfo();

    UzawaUtilities::CalculateNodalGap(rModelPart); // It also computes NODAL_AREA, and PAIR_NODAL_AREA in the conditions

    auto& r_nodes = r_contact_model_part.Nodes();
    VariableUtils().SetNonHistoricalVariableToZero(NODAL_VAUX, r_nodes);
    block_for_each(rModelPart.GetSubModelPart("ComputingContact").Conditions(), [&](Condition& rCondition) {
        Matrix pair_slip;
        rCondition.Calculate(PAIR_WEIGHTED_SLIP, pair_slip, r_process_info);
        const Vector& r_pair_area = rCondition.GetValue(PAIR_NODAL_AREA);
        auto& r_slave_geometry = rCondition.GetGeometry().GetGeometryPart(0);
        for (std::size_t i_node = 0; i_node < r_slave_geometry.size(); ++i_node) {
            const array_1d<double, 3> slip = r_pair_area[i_node] * row(pair_slip, i_node);
            AtomicAdd(r_slave_geometry[i_node].GetValue(NODAL_VAUX), slip);
        }
    });
    r_contact_model_part.GetCommunicator().AssembleNonHistoricalData(NODAL_VAUX);
    block_for_each(r_nodes, [](Node& rNode) {
        const double nodal_area = rNode.GetValue(NODAL_AREA);
        if (nodal_area > 0.0) rNode.GetValue(NODAL_VAUX) /= nodal_area;
    });
}

} // namespace

namespace ActiveSetUtilities
{
std::size_t ComputePenaltyFrictionlessActiveSet(ModelPart& rModelPart)
{
    // Defining the convergence
    IndexType is_converged = 0;

    // We get the process info
    const ProcessInfo& r_process_info = rModelPart.GetProcessInfo();

    // We check the active/inactive set during the first non-linear iteration or for the general semi-smooth case
    if (rModelPart.Is(INTERACTION) || r_process_info[NL_ITERATION_NUMBER] == 1) {
        const double common_epsilon = r_process_info[INITIAL_PENALTY];
        const bool consider_uzawa_multiplier = rModelPart.HasNodalSolutionStepVariable(UZAWA_NORMAL_MULTIPLIER);
        if (consider_uzawa_multiplier && rModelPart.HasSubModelPart("ComputingContact")) UzawaUtilities::CalculateNodalGap(rModelPart);
        is_converged = block_for_each<SumReduction<IndexType>>(rModelPart.GetSubModelPart("Contact").Nodes(), [&](Node& rNode) {
            if (rNode.Is(SLAVE)) {
                const double epsilon = rNode.Has(INITIAL_PENALTY) ? rNode.GetValue(INITIAL_PENALTY) : common_epsilon;
                const double augmented_normal_pressure = consider_uzawa_multiplier ? UzawaAugmentedNormalPressure(rNode, epsilon) : epsilon * rNode.FastGetSolutionStepValue(WEIGHTED_GAP);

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

void InitializePenaltyFrictionalTraction(ModelPart& rModelPart)
{
    if (rModelPart.HasNodalSolutionStepVariable(UZAWA_NORMAL_MULTIPLIER) || !rModelPart.HasNodalSolutionStepVariable(AUGMENTED_TANGENT_CONTACT_PRESSURE)) return;

    const ProcessInfo& r_process_info = rModelPart.GetProcessInfo();
    const double common_epsilon = r_process_info[INITIAL_PENALTY];
    const double tangent_factor = r_process_info[TANGENT_FACTOR];

    block_for_each(rModelPart.GetSubModelPart("Contact").Nodes(), [&](Node& rNode) {
        if (rNode.IsNot(SLAVE)) return;

        const array_1d<double, 3>& r_stored_traction = rNode.FastGetSolutionStepValue(AUGMENTED_TANGENT_CONTACT_PRESSURE, 1);
        const double tangent_epsilon = tangent_factor * (rNode.Has(INITIAL_PENALTY) ? rNode.GetValue(INITIAL_PENALTY) : common_epsilon);
        array_1d<double, 3> equivalent_slip = ZeroVector(3);
        if (tangent_epsilon > 0.0) noalias(equivalent_slip) = r_stored_traction/tangent_epsilon;
        rNode.SetValue(AUGMENTED_TANGENT_CONTACT_PRESSURE, r_stored_traction);
        rNode.SetValue(TANGENT_SLIP, equivalent_slip);
    });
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
        const bool consider_uzawa_multiplier = rModelPart.HasNodalSolutionStepVariable(UZAWA_NORMAL_MULTIPLIER);
        const bool has_pairs = rModelPart.HasSubModelPart("ComputingContact");
        const bool has_stored_traction = !consider_uzawa_multiplier && rModelPart.HasNodalSolutionStepVariable(AUGMENTED_TANGENT_CONTACT_PRESSURE);
        if (has_pairs) {
            if (consider_uzawa_multiplier) UzawaUtilities::CalculateNodalGap(rModelPart);
            else CalculateNodalGapAndSlip(rModelPart);
        }

        auto& r_nodes_array = rModelPart.GetSubModelPart("Contact").Nodes();

        // The maximum pressure of the active nodes, to know if the tension of a node is small
        double maximum_pressure = 0.0;
        if (has_pairs) {
            maximum_pressure = block_for_each<MaxReduction<double>>(rModelPart.GetSubModelPart("Contact").GetCommunicator().LocalMesh().Nodes(), [&](Node& rNode) {
                if (rNode.IsNot(SLAVE) || rNode.IsNot(ACTIVE) || rNode.GetValue(NODAL_AREA) <= 0.0) return 0.0;
                const double epsilon = rNode.Has(INITIAL_PENALTY) ? rNode.GetValue(INITIAL_PENALTY) : common_epsilon;
                return - (consider_uzawa_multiplier ? UzawaAugmentedNormalPressure(rNode, epsilon) : epsilon * rNode.GetValue(NODAL_PAUX));
            });
            maximum_pressure = std::max(0.0, rModelPart.GetCommunicator().GetDataCommunicator().MaxAll(maximum_pressure));
        }

        block_for_each(r_nodes_array, [&](Node& rNode) {
            if (rNode.Is(SLAVE)) {
                const bool is_slip = rNode.Is(SLIP);
                const double epsilon = rNode.Has(INITIAL_PENALTY) ? rNode.GetValue(INITIAL_PENALTY) : common_epsilon;

                // The node is active if its force is in compression, which is not always the sign of the weighted gap. Otherwise the force jumps when the state changes, and the active set can cycle
                const bool has_resultants = has_pairs && rNode.GetValue(NODAL_AREA) > 0.0;
                const double augmented_normal_pressure = consider_uzawa_multiplier ? UzawaAugmentedNormalPressure(rNode, epsilon) : epsilon * (has_resultants ? rNode.GetValue(NODAL_PAUX) : rNode.FastGetSolutionStepValue(WEIGHTED_GAP));

                // The force of a node with pairs in compression and in tension jumps when its state changes. Then it can be in compression if it is not active, and in a small tension if it is active, so there is no solution and the iterations cycle. After some openings in the same step the node is kept in contact, without friction, if the tension is negligible. In the Uzawa outer loop the openings are the ones of the inner problem, and the friction is the one of the stored multiplier
                bool is_kept_active = false;
                if (has_pairs) {
                    const double maximum_relative_tension = 1.0e-2;
                    int openings = r_process_info[NL_ITERATION_NUMBER] <= 1 ? 0 : rNode.GetValue(CONTACT_OPENINGS);
                    if (rNode.Is(ACTIVE) && augmented_normal_pressure >= 0.0) {
                        is_kept_active = openings >= MaximumContactOpenings && augmented_normal_pressure < maximum_relative_tension * maximum_pressure;
                        if (!is_kept_active) ++openings;
                    }
                    rNode.SetValue(CONTACT_OPENINGS, openings);
                }

                // In the Uzawa outer loop the slip/stick state is decided inside of the conditions, and the SLIP flag is assigned when the multiplier is updated
                if (consider_uzawa_multiplier) {
                    rNode.SetValue(AUGMENTED_NORMAL_CONTACT_PRESSURE, augmented_normal_pressure);
                    const bool is_active = augmented_normal_pressure < 0.0 || is_kept_active;
                    if (rNode.Is(ACTIVE) != is_active) {
                        rNode.Set(ACTIVE, is_active);
                        AtomicAdd(is_converged_0, aux_1_index);
                    }
                    return;
                }

//                 // BEGIN Adding debugging value of NORMAL_GAP
//                 rNode.SetValue(NORMAL_GAP, rNode.FastGetSolutionStepValue(WEIGHTED_GAP)/rNode.GetValue(NODAL_AREA));
//                 // END Adding debugging value of NORMAL_GAP

                rNode.SetValue(AUGMENTED_NORMAL_CONTACT_PRESSURE, augmented_normal_pressure);

                if (augmented_normal_pressure < 0.0 || is_kept_active) { // NOTE: This could be conflictive (< or <=)
                    // The friction coefficient
                    const double mu = rNode.GetValue(FRICTION_COEFFICIENT);

                    // The weighted slip and the Coulomb limit
                    array_1d<double, 3> gt = has_resultants ? rNode.GetValue(NODAL_VAUX) : rNode.FastGetSolutionStepValue(WEIGHTED_SLIP);
                    const double tangent_epsilon = tangent_factor * epsilon;
                    if (has_stored_traction && tangent_epsilon > 0.0) { // The traction of the previous step is considered as an additional slip
                        const array_1d<double, 3>& r_stored_traction = rNode.FastGetSolutionStepValue(AUGMENTED_TANGENT_CONTACT_PRESSURE, 1);
                        const array_1d<double, 3>& r_normal = rNode.FastGetSolutionStepValue(NORMAL);
                        noalias(gt) += (r_stored_traction - inner_prod(r_normal, r_stored_traction) * r_normal)/tangent_epsilon;
                    }

                    // The penetration of a node that was not active, and then its Coulomb limit, can be several orders of magnitude larger than the converged one, so these nodes have no friction in their first iteration. This does not change the solution, as another iteration is always computed if the active set changes
                    const double limit = is_kept_active || (has_pairs && rNode.IsNot(ACTIVE)) ? 0.0 : - mu * augmented_normal_pressure;

                    // Computing the augmented tangent pressure
                    const array_1d<double,3> augmented_tangent_pressure_components = tangent_epsilon * gt;

                    // Finally we assign and compute the norm. NOTE: TANGENT_SLIP and AUGMENTED_TANGENT_CONTACT_PRESSURE are considered by the conditions
                    const array_1d<double, 3> previous_tangent_pressure_components = rNode.GetValue(AUGMENTED_TANGENT_CONTACT_PRESSURE);
                    const bool was_stick = norm_2(previous_tangent_pressure_components) >= (1.0 - 1.0e-12) * tangent_epsilon * norm_2(rNode.GetValue(TANGENT_SLIP));
                    rNode.SetValue(TANGENT_SLIP, gt);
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

                    // If the slip changes repeatedly to the opposite direction in the same step the solution is between both directions, so the node is considered in stick. Otherwise the iterations cycle
                    bool is_reversed = false;
                    if (has_pairs) {
                        const int maximum_reversals = 4; // NOTE: The first changes are usually due to the changes of the active set
                        int reversals = r_process_info[NL_ITERATION_NUMBER] <= 1 ? 0 : rNode.GetValue(SLIP_REVERSALS);
                        if (r_process_info[NL_ITERATION_NUMBER] > 1 && (is_slip || PureSlip) && augmented_tangent_pressure > limit && inner_prod(augmented_tangent_pressure_components, previous_tangent_pressure_components) < 0.0) {
                            ++reversals;
                            is_reversed = reversals >= maximum_reversals;
                        }
                        rNode.SetValue(SLIP_REVERSALS, reversals);
                    }
                    if (is_reversed && PureSlip) AtomicAdd(is_converged_1, aux_1_index); // The SLIP flag does not change

                    // Check for the slip/stick state
                    if (augmented_tangent_pressure <= limit || is_reversed) { // STICK CASE // TODO: Check the <=
//                         KRATOS_WARNING_IF("ComputePenaltyFrictionalActiveSet", norm_2(r_gt) > Tolerance) << "In case of stick should be zero, if not this means that is not properly working. Node ID: " << rNode.Id() << std::endl;
//                         noalias(rNode.FastGetSolutionStepValue(WEIGHTED_SLIP)) = zero_array; // NOTE: In case of stick should be zero, if not this means that is not properly working
                        KRATOS_WARNING_IF("ComputePenaltyFrictionalActiveSet", PureSlip && EchoLevel > 0) << "This node is supposed to be on STICK state. Currently working on pure slip. Node ID: " << rNode.Id() << "\tTangent pressure: " << augmented_tangent_pressure << "\tNormal x friction coeff.: " << limit << std::endl;
                        if (is_slip && !PureSlip) {
                            rNode.Set(SLIP, false);
                            AtomicAdd(is_converged_1, aux_1_index);
                        }
                    } else { // SLIP CASE
                        const array_1d<double,3> tangent_direction = augmented_tangent_pressure_components/augmented_tangent_pressure;
                        rNode.SetValue(AUGMENTED_TANGENT_CONTACT_PRESSURE, limit * tangent_direction);

                        // The system has been solved with the traction of the previous iteration, so it must not change, and the node must not have been in stick
                        if (has_pairs && (is_slip || PureSlip)) {
                            const double tolerance = 1.0e-4;
                            const array_1d<double, 3> difference = limit * tangent_direction - previous_tangent_pressure_components;
                            if (was_stick || norm_2(difference) > tolerance * limit) AtomicAdd(is_converged_1, aux_1_index);
                        }
                        if (!is_slip && !PureSlip) {
                            rNode.Set(SLIP, true);
                            AtomicAdd(is_converged_1, aux_1_index);
                        } else if (PureSlip) {
                            rNode.Set(SLIP, true);
                        }
                    }
                } else {
                    noalias(rNode.FastGetSolutionStepValue(WEIGHTED_SLIP)) = zero_array;
                    rNode.SetValue(TANGENT_SLIP, zero_array);
                    rNode.SetValue(AUGMENTED_TANGENT_CONTACT_PRESSURE, zero_array);
                    if (rNode.Is(ACTIVE)) {
                        rNode.Set(ACTIVE, false);
                        rNode.Reset(SLIP);
                        AtomicAdd(is_converged_0, aux_1_index);
                    }
                }

                // It is the initial traction of the next step
                if (has_stored_traction) noalias(rNode.FastGetSolutionStepValue(AUGMENTED_TANGENT_CONTACT_PRESSURE)) = rNode.GetValue(AUGMENTED_TANGENT_CONTACT_PRESSURE);
            }
        });
    }

    return is_converged;
}

/***********************************************************************************/
/***********************************************************************************/

std::size_t NumberOfPenaltyFrictionalNodesInTension(ModelPart& rModelPart)
{
    ModelPart& r_contact_model_part = rModelPart.GetSubModelPart("Contact");
    const std::size_t number_of_nodes = block_for_each<SumReduction<std::size_t>>(r_contact_model_part.GetCommunicator().LocalMesh().Nodes(), [](Node& rNode) -> std::size_t {
        return rNode.Is(SLAVE) && rNode.Is(ACTIVE) && rNode.GetValue(CONTACT_OPENINGS) >= MaximumContactOpenings && rNode.GetValue(AUGMENTED_NORMAL_CONTACT_PRESSURE) >= 0.0;
    });
    return r_contact_model_part.GetCommunicator().GetDataCommunicator().SumAll(static_cast<unsigned long>(number_of_nodes));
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
                    // The friction coefficient
                    const double mu = rNode.GetValue(FRICTION_COEFFICIENT);

                    // The weighted slip
                    const array_1d<double, 3>& r_gt = rNode.FastGetSolutionStepValue(WEIGHTED_SLIP);

                    // Computing the augmented tangent pressure
                    const array_1d<double, 3> tangent_lagrange_multiplier = r_lagrange_multiplier - normal_lagrange_multiplier * r_nodal_normal;
                    const array_1d<double, 3> augmented_tangent_pressure_components = is_slip ? scale_factor * tangent_lagrange_multiplier + slip_augmentation_coefficient * tangent_factor * epsilon * r_gt : scale_factor * tangent_lagrange_multiplier + tangent_factor * epsilon * r_gt;

                    // Finally we assign and compute the norm
                    rNode.SetValue(AUGMENTED_TANGENT_CONTACT_PRESSURE, augmented_tangent_pressure_components);
                    const double augmented_tangent_pressure = norm_2(augmented_tangent_pressure_components);

                    // We activate the deactivated nodes and add the contribution
                    if (rNode.IsNot(ACTIVE)) {
                        noalias(rNode.FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER)) = r_nodal_normal * augmented_normal_pressure/scale_factor + (mu < std::numeric_limits<double>::epsilon() ? zero_array : augmented_tangent_pressure_components/scale_factor);
                        rNode.Set(ACTIVE, true);
                        AtomicAdd(is_converged_0, aux_1_index);
                    }

                    // Check for the slip/stick state
                    const double threshold_value = is_slip ? 1.0 - slip_threshold : 1.0;
                    const bool slip_check = augmented_tangent_pressure/(- mu * augmented_normal_pressure) > threshold_value ? true : false;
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
                        const array_1d<double, 3> tangent_direction = tangent_lagrange_multiplier/norm_2(tangent_lagrange_multiplier);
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

array_1d<std::size_t, 2> CheckFrictionDirection(
    ModelPart& rModelPart,
    std::unordered_set<IndexType>* pCorrectedNodes
    )
{
    array_1d<std::size_t, 2> number_of_nodes;
    number_of_nodes[0] = 0;
    number_of_nodes[1] = 0;

    // NOTE: Only called once the step has converged, and it modifies the set, so it is not parallel
    for (auto& r_node : rModelPart.GetSubModelPart("Contact").Nodes()) {
        if (r_node.IsNot(SLAVE) || r_node.IsNot(ACTIVE) || r_node.IsNot(SLIP)) continue;
        if (r_node.GetValue(FRICTION_COEFFICIENT) < std::numeric_limits<double>::epsilon()) continue;

        // The direction of a negligible slip is not reliable (same threshold as in MortarUtilities::ComputeTangentNodeWithLMAndSlip)
        const array_1d<double, 3>& r_gt = r_node.FastGetSolutionStepValue(WEIGHTED_SLIP);
        if (norm_2(r_gt) <= 1.0e-5 * r_node.FastGetSolutionStepValue(NODAL_H) * r_node.GetValue(NODAL_AREA)) continue;

        array_1d<double, 3>& r_lagrange_multiplier = r_node.FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER);
        const array_1d<double, 3>& r_nodal_normal = r_node.FastGetSolutionStepValue(NORMAL);
        const array_1d<double, 3> tangent_lagrange_multiplier = r_lagrange_multiplier - inner_prod(r_nodal_normal, r_lagrange_multiplier) * r_nodal_normal;

        // The tangent multiplier has the same sign as the slip when the friction is opposed to it
        if (inner_prod(tangent_lagrange_multiplier, r_gt) < 0.0) {
            if (pCorrectedNodes != nullptr && pCorrectedNodes->insert(r_node.Id()).second) {
                noalias(r_lagrange_multiplier) -= 2.0 * tangent_lagrange_multiplier;
                ++number_of_nodes[0];
            } else {
                ++number_of_nodes[1];
            }
        }
    }

    return number_of_nodes;
}

} // namespace ActiveSetUtilities
} // namespace Kratos
