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
#include "custom_frictional_laws/static_dynamic_coulomb_frictional_law.h"

namespace Kratos
{
FrictionalLaw::Pointer StaticDynamicCoulombFrictionalLaw::Clone() const
{
    return Kratos::make_shared<StaticDynamicCoulombFrictionalLaw>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

void StaticDynamicCoulombFrictionalLaw::CalculateThreshold(Values& rValues) const
{
    const double static_mu = GetParameter(STATIC_FRICTION_COEFFICIENT, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double dynamic_mu = GetParameter(DYNAMIC_FRICTION_COEFFICIENT, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double decay_coefficient = GetParameter(FRICTION_DECAY_COEFFICIENT, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double delta_time = GetTimeStep(rValues.mrCurrentProcessInfo);
    const double decay = (static_mu - dynamic_mu) * std::exp(- decay_coefficient * rValues.SlipNorm/(rValues.Weight * delta_time));

    rValues.Threshold = - (dynamic_mu + decay) * rValues.NormalPressure;
    rValues.DThresholdDNormalPressure = - (dynamic_mu + decay);
    rValues.DThresholdDSlipNorm = decay_coefficient * decay * rValues.NormalPressure/(rValues.Weight * delta_time);
}

/***********************************************************************************/
/***********************************************************************************/

bool StaticDynamicCoulombFrictionalLaw::IsFrictionless(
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

std::vector<const Variable<double>*> StaticDynamicCoulombFrictionalLaw::GetParameterVariables() const
{
    return {&STATIC_FRICTION_COEFFICIENT, &DYNAMIC_FRICTION_COEFFICIENT, &FRICTION_DECAY_COEFFICIENT};
}

/***********************************************************************************/
/***********************************************************************************/

int StaticDynamicCoulombFrictionalLaw::Check(
    const Properties& rMaterialProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    CheckParameter(STATIC_FRICTION_COEFFICIENT, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::NOT_NEGATIVE);
    CheckParameter(DYNAMIC_FRICTION_COEFFICIENT, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::NOT_NEGATIVE);
    CheckParameter(FRICTION_DECAY_COEFFICIENT, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::NOT_NEGATIVE);

    return BaseType::Check(rMaterialProperties, rCurrentProcessInfo);
}

}  // namespace Kratos.
