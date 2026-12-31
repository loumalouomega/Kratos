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
#include "custom_frictional_laws/smooth_capped_coulomb_frictional_law.h"

namespace Kratos
{
FrictionalLaw::Pointer SmoothCappedCoulombFrictionalLaw::Clone() const
{
    return Kratos::make_shared<SmoothCappedCoulombFrictionalLaw>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

void SmoothCappedCoulombFrictionalLaw::CalculateThreshold(Values& rValues) const
{
    const double mu = GetParameter(FRICTION_COEFFICIENT, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double cohesion = GetParameter(FRICTION_COHESION, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double maximum_threshold = GetParameter(TRESCA_FRICTION_THRESHOLD, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double ratio = std::tanh((cohesion - mu * rValues.NormalPressure)/maximum_threshold);

    rValues.Threshold = maximum_threshold * ratio;
    rValues.DThresholdDNormalPressure = - mu * (1.0 - ratio * ratio);
    rValues.DThresholdDSlipNorm = 0.0;
}

/***********************************************************************************/
/***********************************************************************************/

bool SmoothCappedCoulombFrictionalLaw::IsFrictionless(
    const Node& rNode,
    const Properties* pProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    return GetParameter(FRICTION_COEFFICIENT, rNode, pProperties, rCurrentProcessInfo) < ZeroTolerance
        && GetParameter(FRICTION_COHESION, rNode, pProperties, rCurrentProcessInfo) < ZeroTolerance;
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<const Variable<double>*> SmoothCappedCoulombFrictionalLaw::GetParameterVariables() const
{
    return {&FRICTION_COEFFICIENT, &FRICTION_COHESION, &TRESCA_FRICTION_THRESHOLD};
}

/***********************************************************************************/
/***********************************************************************************/

int SmoothCappedCoulombFrictionalLaw::Check(
    const Properties& rMaterialProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    CheckParameter(FRICTION_COEFFICIENT, rMaterialProperties, rCurrentProcessInfo, false, ParameterRange::NOT_NEGATIVE);
    CheckParameter(FRICTION_COHESION, rMaterialProperties, rCurrentProcessInfo, false, ParameterRange::NOT_NEGATIVE);
    CheckParameter(TRESCA_FRICTION_THRESHOLD, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::POSITIVE);

    return BaseType::Check(rMaterialProperties, rCurrentProcessInfo);
}

}  // namespace Kratos.
