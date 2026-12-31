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
#include "custom_frictional_laws/slip_weakening_frictional_law.h"

namespace Kratos
{
FrictionalLaw::Pointer SlipWeakeningFrictionalLaw::Clone() const
{
    return Kratos::make_shared<SlipWeakeningFrictionalLaw>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

void SlipWeakeningFrictionalLaw::CalculateThreshold(Values& rValues) const
{
    const double static_mu = GetParameter(STATIC_FRICTION_COEFFICIENT, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double dynamic_mu = GetParameter(DYNAMIC_FRICTION_COEFFICIENT, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double critical_slip = GetParameter(FRICTION_CRITICAL_SLIP, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double previous_slip = GetState(ACCUMULATED_SLIP, rValues.mrNode);
    const double decay = (static_mu - dynamic_mu) * std::exp(- (previous_slip + rValues.SlipNorm/rValues.Weight)/critical_slip);

    rValues.Threshold = - (dynamic_mu + decay) * rValues.NormalPressure;
    rValues.DThresholdDNormalPressure = - (dynamic_mu + decay);
    rValues.DThresholdDSlipNorm = decay * rValues.NormalPressure/(critical_slip * rValues.Weight);
}

/***********************************************************************************/
/***********************************************************************************/

bool SlipWeakeningFrictionalLaw::IsFrictionless(
    const Node& rNode,
    const Properties* pProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    return GetParameter(STATIC_FRICTION_COEFFICIENT, rNode, pProperties, rCurrentProcessInfo) < ZeroTolerance
        && GetParameter(DYNAMIC_FRICTION_COEFFICIENT, rNode, pProperties, rCurrentProcessInfo) < ZeroTolerance;
}

/***********************************************************************************/
/***********************************************************************************/

void SlipWeakeningFrictionalLaw::FinalizeNodeState(
    Node& rNode,
    const Values& rValues
    ) const
{
    rNode.SetValue(ACCUMULATED_SLIP, GetState(ACCUMULATED_SLIP, rNode) + rValues.SlipNorm/rValues.Weight);
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<const Variable<double>*> SlipWeakeningFrictionalLaw::GetParameterVariables() const
{
    return {&STATIC_FRICTION_COEFFICIENT, &DYNAMIC_FRICTION_COEFFICIENT, &FRICTION_CRITICAL_SLIP};
}

/***********************************************************************************/
/***********************************************************************************/

int SlipWeakeningFrictionalLaw::Check(
    const Properties& rMaterialProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    CheckParameter(STATIC_FRICTION_COEFFICIENT, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::NOT_NEGATIVE);
    CheckParameter(DYNAMIC_FRICTION_COEFFICIENT, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::NOT_NEGATIVE);
    CheckParameter(FRICTION_CRITICAL_SLIP, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::POSITIVE);

    return BaseType::Check(rMaterialProperties, rCurrentProcessInfo);
}

}  // namespace Kratos.
