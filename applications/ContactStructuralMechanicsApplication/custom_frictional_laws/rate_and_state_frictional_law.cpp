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
#include <cmath>

// External includes

// Project includes
#include "includes/variables.h"
#include "contact_structural_mechanics_application_variables.h"
#include "custom_frictional_laws/rate_and_state_frictional_law.h"

namespace Kratos
{
FrictionalLaw::Pointer RateAndStateFrictionalLaw::Clone() const
{
    return Kratos::make_shared<RateAndStateFrictionalLaw>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

void RateAndStateFrictionalLaw::CalculateThreshold(Values& rValues) const
{
    const double reference_mu = GetParameter(FRICTION_COEFFICIENT, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double a = GetParameter(RATE_STATE_DIRECT_EFFECT, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double b = GetParameter(RATE_STATE_EVOLUTION_EFFECT, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double reference_velocity = GetParameter(REFERENCE_SLIP_VELOCITY, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double critical_slip = GetParameter(FRICTION_CRITICAL_SLIP, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double minimum_velocity = GetParameter(MINIMUM_SLIP_VELOCITY, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double delta_time = GetTimeStep(rValues.mrCurrentProcessInfo);
    const double previous_state = GetState(RATE_STATE_VARIABLE, rValues.mrNode);

    // The regularised velocity. NOTE: The derivative must not vanish without slip, otherwise the Newton method oscillates
    const double velocity = rValues.SlipNorm/(rValues.Weight * delta_time) + minimum_velocity;

    // The state, with backward Euler
    const double initial_state = previous_state > 0.0 ? previous_state : critical_slip/reference_velocity;
    const double state = (initial_state + delta_time)/(1.0 + velocity * delta_time/critical_slip);
    const double relative_state_derivative = - delta_time/(critical_slip + velocity * delta_time);

    // The friction coefficient. NOTE: asinh(exp(x)) = x + ln(1 + sqrt(1 + exp(-2x))), which does not overflow but is not accurate for negative values
    const double exponent = std::log(0.5 * velocity/reference_velocity) + (reference_mu + b * std::log(reference_velocity * state/critical_slip))/a;
    const double root = std::sqrt(1.0 + std::exp(- 2.0 * exponent));
    const double inverse_sinh = exponent > 0.0 ? exponent + std::log(1.0 + root) : std::asinh(std::exp(exponent));
    const double mu = a * inverse_sinh;
    const double mu_derivative = (a/velocity + b * relative_state_derivative)/root;

    rValues.Threshold = - mu * rValues.NormalPressure;
    rValues.DThresholdDNormalPressure = - mu;
    rValues.DThresholdDSlipNorm = - mu_derivative * rValues.NormalPressure/(rValues.Weight * delta_time);
}

/***********************************************************************************/
/***********************************************************************************/

bool RateAndStateFrictionalLaw::IsFrictionless(
    const Node& rNode,
    const Properties* pProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    return GetParameter(FRICTION_COEFFICIENT, rNode, pProperties, rCurrentProcessInfo) < ZeroTolerance;
}

/***********************************************************************************/
/***********************************************************************************/

void RateAndStateFrictionalLaw::FinalizeNodeState(
    Node& rNode,
    const Values& rValues
    ) const
{
    const double critical_slip = GetParameter(FRICTION_CRITICAL_SLIP, rNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double reference_velocity = GetParameter(REFERENCE_SLIP_VELOCITY, rNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double minimum_velocity = GetParameter(MINIMUM_SLIP_VELOCITY, rNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double delta_time = GetTimeStep(rValues.mrCurrentProcessInfo);
    const double velocity = rValues.SlipNorm/(rValues.Weight * delta_time) + minimum_velocity;
    const double previous_state = GetState(RATE_STATE_VARIABLE, rNode);
    const double initial_state = previous_state > 0.0 ? previous_state : critical_slip/reference_velocity;
    rNode.SetValue(RATE_STATE_VARIABLE, (initial_state + delta_time)/(1.0 + velocity * delta_time/critical_slip));
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<const Variable<double>*> RateAndStateFrictionalLaw::GetParameterVariables() const
{
    return {&FRICTION_COEFFICIENT, &RATE_STATE_DIRECT_EFFECT, &RATE_STATE_EVOLUTION_EFFECT, &REFERENCE_SLIP_VELOCITY, &FRICTION_CRITICAL_SLIP, &MINIMUM_SLIP_VELOCITY};
}

/***********************************************************************************/
/***********************************************************************************/

int RateAndStateFrictionalLaw::Check(
    const Properties& rMaterialProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    CheckParameter(FRICTION_COEFFICIENT, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::POSITIVE);
    CheckParameter(RATE_STATE_DIRECT_EFFECT, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::POSITIVE);
    CheckParameter(RATE_STATE_EVOLUTION_EFFECT, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::NOT_NEGATIVE);
    CheckParameter(REFERENCE_SLIP_VELOCITY, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::POSITIVE);
    CheckParameter(FRICTION_CRITICAL_SLIP, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::POSITIVE);
    CheckParameter(MINIMUM_SLIP_VELOCITY, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::POSITIVE);

    return BaseType::Check(rMaterialProperties, rCurrentProcessInfo);
}

}  // namespace Kratos.
