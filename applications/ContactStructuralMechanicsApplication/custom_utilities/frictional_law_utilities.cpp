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
#include "utilities/parallel_utilities.h"
#include "contact_structural_mechanics_application_variables.h"
#include "custom_utilities/frictional_law_utilities.h"

namespace Kratos::FrictionalLawUtilities
{
namespace
{

/// If the tangential tractions come from a penalty of the slip
bool IsFrictionalPenalty(const ModelPart& rModelPart)
{
    return rModelPart.HasNodalSolutionStepVariable(WEIGHTED_SLIP) && !rModelPart.HasNodalSolutionStepVariable(VECTOR_LAGRANGE_MULTIPLIER);
}

} // namespace

void ResetContributions(ModelPart& rModelPart)
{
    ModelPart* p_model_part = &rModelPart;
    while (!p_model_part->HasSubModelPart("Contact")) {
        if (!p_model_part->IsSubModelPart()) return;
        p_model_part = &(p_model_part->GetParentModelPart());
    }

    // The penalty formulation needs the contributions in all the nodes, as the tractions are not unknowns
    const bool is_penalty = IsFrictionalPenalty(*p_model_part);
    const array_1d<double, 3> zero_array = ZeroVector(3);
    block_for_each(p_model_part->GetSubModelPart("Contact").Nodes(), [&zero_array, is_penalty](Node& rNode) {
        if (is_penalty || rNode.Has(FRICTIONAL_LAW)) {
            rNode.SetValue(FRICTIONAL_CONTRIBUTIONS, zero_array);
        }
        if (is_penalty) {
            rNode.SetValue(AREA_WEIGHTED_SLIP, zero_array);
            if (!rNode.Has(PREVIOUS_TANGENT_TRACTION)) rNode.SetValue(PREVIOUS_TANGENT_TRACTION, zero_array);
        }
    });
}

/***********************************************************************************/
/***********************************************************************************/

void UpdateFrictionCoefficient(
    Node& rNode,
    const double Pressure,
    const bool PressureIsLinearised,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    if (!rNode.Has(FRICTIONAL_LAW) || Pressure <= 0.0) return;

    FrictionalState state;
    state.Pressure = Pressure;
    const double area = rNode.GetValue(FRICTIONAL_CONTRIBUTIONS)[0];
    const double delta_time = rCurrentProcessInfo.Has(DELTA_TIME) ? rCurrentProcessInfo[DELTA_TIME] : 0.0;
    if (area > 0.0 && delta_time > 0.0) {
        state.SlipVelocity = norm_2(rNode.FastGetSolutionStepValue(WEIGHTED_SLIP)) / (area * delta_time);
    }
    if (rNode.SolutionStepsDataHas(TEMPERATURE)) {
        state.Temperature = rNode.FastGetSolutionStepValue(TEMPERATURE);
    } else if (rNode.Has(TEMPERATURE)) {
        state.Temperature = rNode.GetValue(TEMPERATURE);
    }
    state.PressureSlipIntegral = rNode.GetValue(PRESSURE_SLIP_INTEGRAL);

    const FrictionalThreshold threshold = rNode.GetValue(FRICTIONAL_LAW)->CalculateThreshold(state, rNode, rCurrentProcessInfo);
    const double mu = threshold.Value / Pressure;
    rNode.SetValue(FRICTION_COEFFICIENT, mu);

    array_1d<double, 3> derivatives = ZeroVector(3);
    if (PressureIsLinearised) derivatives[0] = (threshold.PressureDerivative - mu) / Pressure;
    derivatives[1] = threshold.VelocityDerivative / Pressure;
    rNode.SetValue(FRICTION_COEFFICIENT_DERIVATIVES, derivatives);

    array_1d<double, 3> nodal_state;
    nodal_state[0] = Pressure;
    nodal_state[1] = state.SlipVelocity;
    nodal_state[2] = threshold.Value;
    rNode.SetValue(FRICTIONAL_STATE, nodal_state);
}

/***********************************************************************************/
/***********************************************************************************/

void UpdatePenaltyFrictionCoefficients(ModelPart& rModelPart)
{
    const ProcessInfo& r_process_info = rModelPart.GetProcessInfo();
    const double common_epsilon = r_process_info[INITIAL_PENALTY];

    block_for_each(rModelPart.GetSubModelPart("Contact").Nodes(), [&](Node& rNode) {
        if (rNode.Is(SLAVE) && rNode.Has(FRICTIONAL_LAW)) {
            // The traction of each condition is the penalty times its own weighted gap, so the nodal pressure is the average with the area of each condition
            const array_1d<double, 3>& r_contributions = rNode.GetValue(FRICTIONAL_CONTRIBUTIONS);
            if (r_contributions[0] > 0.0) {
                const double epsilon = rNode.Has(INITIAL_PENALTY) ? rNode.GetValue(INITIAL_PENALTY) : common_epsilon;
                UpdateFrictionCoefficient(rNode, - epsilon * r_contributions[1] / r_contributions[0], true, r_process_info);
            }
        }
    });
}

/***********************************************************************************/
/***********************************************************************************/

void UpdateALMFrictionCoefficients(ModelPart& rModelPart)
{
    const ProcessInfo& r_process_info = rModelPart.GetProcessInfo();
    const double common_epsilon = r_process_info[INITIAL_PENALTY];
    const double scale_factor = r_process_info[SCALE_FACTOR];

    block_for_each(rModelPart.GetSubModelPart("Contact").Nodes(), [&](Node& rNode) {
        if (rNode.Is(SLAVE) && rNode.Has(FRICTIONAL_LAW)) {
            // The pressure is the multiplier, which is local to the node. The gap is only used when there is no multiplier yet
            const double lagrange_multiplier = scale_factor * inner_prod(rNode.FastGetSolutionStepValue(NORMAL), rNode.FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER));
            if (lagrange_multiplier < 0.0) {
                UpdateFrictionCoefficient(rNode, - lagrange_multiplier, true, r_process_info);
            } else {
                const double epsilon = rNode.Has(INITIAL_PENALTY) ? rNode.GetValue(INITIAL_PENALTY) : common_epsilon;
                UpdateFrictionCoefficient(rNode, - lagrange_multiplier - epsilon * rNode.FastGetSolutionStepValue(WEIGHTED_GAP), false, r_process_info);
            }
        }
    });
}

/***********************************************************************************/
/***********************************************************************************/

void FinalizeSolutionStep(ModelPart& rModelPart)
{
    const ProcessInfo& r_process_info = rModelPart.GetProcessInfo();
    const double delta_time = r_process_info.Has(DELTA_TIME) ? r_process_info[DELTA_TIME] : 0.0;

    const bool is_penalty = IsFrictionalPenalty(rModelPart);

    block_for_each(rModelPart.GetSubModelPart("Contact").Nodes(), [&delta_time, is_penalty](Node& rNode) {
        if (is_penalty && rNode.Is(SLAVE)) {
            const array_1d<double, 3> traction = rNode.Is(ACTIVE) ? rNode.GetValue(AUGMENTED_TANGENT_CONTACT_PRESSURE) : ZeroVector(3);
            rNode.SetValue(PREVIOUS_TANGENT_TRACTION, traction);
        }
        if (rNode.Is(SLAVE) && rNode.Has(FRICTIONAL_LAW) && rNode.Is(ACTIVE) && rNode.Is(SLIP)) {
            const array_1d<double, 3>& r_state = rNode.GetValue(FRICTIONAL_STATE);
            rNode.GetValue(PRESSURE_SLIP_INTEGRAL) += r_state[0] * r_state[1] * delta_time;
        }
    });
}

} // namespace Kratos::FrictionalLawUtilities
