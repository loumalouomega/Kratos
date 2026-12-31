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
#include "custom_frictional_laws/thermal_coulomb_frictional_law.h"

namespace Kratos
{
FrictionalLaw::Pointer ThermalCoulombFrictionalLaw::Clone() const
{
    return Kratos::make_shared<ThermalCoulombFrictionalLaw>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

void ThermalCoulombFrictionalLaw::CalculateThreshold(Values& rValues) const
{
    const double reference_mu = GetParameter(FRICTION_COEFFICIENT, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double reference_temperature = GetParameter(FRICTION_REFERENCE_TEMPERATURE, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double limit_temperature = GetParameter(FRICTION_LIMIT_TEMPERATURE, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double exponent = GetParameter(FRICTION_TEMPERATURE_EXPONENT, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double temperature = GetState(TEMPERATURE, rValues.mrNode);
    const double ratio = std::min(1.0, std::max(0.0, (temperature - reference_temperature)/(limit_temperature - reference_temperature)));
    const double mu = reference_mu * (1.0 - std::pow(ratio, exponent));

    rValues.Threshold = - mu * rValues.NormalPressure;
    rValues.DThresholdDNormalPressure = - mu;
    rValues.DThresholdDSlipNorm = 0.0;
}

/***********************************************************************************/
/***********************************************************************************/

bool ThermalCoulombFrictionalLaw::IsFrictionless(
    const Node& rNode,
    const Properties* pProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    return GetParameter(FRICTION_COEFFICIENT, rNode, pProperties, rCurrentProcessInfo) < ZeroTolerance;
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<const Variable<double>*> ThermalCoulombFrictionalLaw::GetParameterVariables() const
{
    return {&FRICTION_COEFFICIENT, &FRICTION_REFERENCE_TEMPERATURE, &FRICTION_LIMIT_TEMPERATURE, &FRICTION_TEMPERATURE_EXPONENT};
}

/***********************************************************************************/
/***********************************************************************************/

int ThermalCoulombFrictionalLaw::Check(
    const Properties& rMaterialProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    CheckParameter(FRICTION_COEFFICIENT, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::NOT_NEGATIVE);
    CheckParameter(FRICTION_REFERENCE_TEMPERATURE, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::ANY);
    CheckParameter(FRICTION_LIMIT_TEMPERATURE, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::ANY);
    CheckParameter(FRICTION_TEMPERATURE_EXPONENT, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::POSITIVE);
    KRATOS_ERROR_IF(rMaterialProperties.Has(FRICTION_LIMIT_TEMPERATURE) && rMaterialProperties.Has(FRICTION_REFERENCE_TEMPERATURE) && rMaterialProperties.GetValue(FRICTION_LIMIT_TEMPERATURE) <= rMaterialProperties.GetValue(FRICTION_REFERENCE_TEMPERATURE)) << Info() << ": FRICTION_LIMIT_TEMPERATURE must be bigger than FRICTION_REFERENCE_TEMPERATURE in the properties " << rMaterialProperties.Id() << std::endl;

    return BaseType::Check(rMaterialProperties, rCurrentProcessInfo);
}

}  // namespace Kratos.
