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
#include <cmath>

// External includes

// Project includes
#include "includes/variables.h"
#include "contact_structural_mechanics_application_variables.h"
#include "custom_frictional_laws/wanheim_bay_frictional_law.h"

namespace Kratos
{
FrictionalLaw::Pointer WanheimBayFrictionalLaw::Clone() const
{
    return Kratos::make_shared<WanheimBayFrictionalLaw>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

void WanheimBayFrictionalLaw::CalculateThreshold(Values& rValues) const
{
    const double friction_factor = GetParameter(FRICTION_FACTOR, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double shear_yield_stress = GetParameter(FRICTION_SHEAR_YIELD_STRESS, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);

    // The limit of proportionality
    const double root = std::sqrt(1.0 - friction_factor);
    const double limit_pressure = shear_yield_stress * (1.0 + 0.5 * Globals::Pi + std::acos(friction_factor) + std::sqrt(1.0 - friction_factor * friction_factor))/(1.0 + root);
    const double limit_threshold = shear_yield_stress * (1.0 - root);
    const double mu = limit_threshold/limit_pressure;

    // The exponential transition
    const double transition = shear_yield_stress * root * (1.0 - root);
    const double decay = std::exp(std::min(0.0, limit_pressure + rValues.NormalPressure) * mu/std::max(transition, ZeroTolerance * shear_yield_stress));

    rValues.Threshold = - rValues.NormalPressure < limit_pressure ? - mu * rValues.NormalPressure : limit_threshold + transition * (1.0 - decay);
    rValues.DThresholdDNormalPressure = - mu * decay;
    rValues.DThresholdDSlipNorm = 0.0;
}

/***********************************************************************************/
/***********************************************************************************/

bool WanheimBayFrictionalLaw::IsFrictionless(
    const Node& rNode,
    const Properties* pProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    return GetParameter(FRICTION_FACTOR, rNode, pProperties, rCurrentProcessInfo) < ZeroTolerance;
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<const Variable<double>*> WanheimBayFrictionalLaw::GetParameterVariables() const
{
    return {&FRICTION_FACTOR, &FRICTION_SHEAR_YIELD_STRESS};
}

/***********************************************************************************/
/***********************************************************************************/

int WanheimBayFrictionalLaw::Check(
    const Properties& rMaterialProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    CheckParameter(FRICTION_FACTOR, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::NOT_NEGATIVE);
    CheckParameter(FRICTION_SHEAR_YIELD_STRESS, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::POSITIVE);
    KRATOS_ERROR_IF(rMaterialProperties.Has(FRICTION_FACTOR) && rMaterialProperties.GetValue(FRICTION_FACTOR) > 1.0) << Info() << ": FRICTION_FACTOR is bigger than one in the properties " << rMaterialProperties.Id() << ": " << rMaterialProperties.GetValue(FRICTION_FACTOR) << std::endl;

    return BaseType::Check(rMaterialProperties, rCurrentProcessInfo);
}

}  // namespace Kratos.
