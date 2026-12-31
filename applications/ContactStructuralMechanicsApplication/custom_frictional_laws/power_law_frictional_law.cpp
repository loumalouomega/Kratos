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
#include "custom_frictional_laws/power_law_frictional_law.h"

namespace Kratos
{
FrictionalLaw::Pointer PowerLawFrictionalLaw::Clone() const
{
    return Kratos::make_shared<PowerLawFrictionalLaw>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

void PowerLawFrictionalLaw::CalculateThreshold(Values& rValues) const
{
    const double coefficient = GetParameter(FRICTION_POWER_COEFFICIENT, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double exponent = GetParameter(FRICTION_POWER_EXPONENT, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double reference_pressure = GetParameter(FRICTION_REFERENCE_PRESSURE, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double secant_coefficient = coefficient * std::pow(std::max(- rValues.NormalPressure, reference_pressure), exponent - 1.0);

    rValues.Threshold = - secant_coefficient * rValues.NormalPressure;
    rValues.DThresholdDNormalPressure = - rValues.NormalPressure > reference_pressure ? - exponent * secant_coefficient : - secant_coefficient;
    rValues.DThresholdDSlipNorm = 0.0;
}

/***********************************************************************************/
/***********************************************************************************/

bool PowerLawFrictionalLaw::IsFrictionless(
    const Node& rNode,
    const Properties* pProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    return GetParameter(FRICTION_POWER_COEFFICIENT, rNode, pProperties, rCurrentProcessInfo) < ZeroTolerance;
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<const Variable<double>*> PowerLawFrictionalLaw::GetParameterVariables() const
{
    return {&FRICTION_POWER_COEFFICIENT, &FRICTION_POWER_EXPONENT, &FRICTION_REFERENCE_PRESSURE};
}

/***********************************************************************************/
/***********************************************************************************/

int PowerLawFrictionalLaw::Check(
    const Properties& rMaterialProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    CheckParameter(FRICTION_POWER_COEFFICIENT, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::NOT_NEGATIVE);
    CheckParameter(FRICTION_POWER_EXPONENT, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::POSITIVE);
    CheckParameter(FRICTION_REFERENCE_PRESSURE, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::POSITIVE);

    return BaseType::Check(rMaterialProperties, rCurrentProcessInfo);
}

}  // namespace Kratos.
