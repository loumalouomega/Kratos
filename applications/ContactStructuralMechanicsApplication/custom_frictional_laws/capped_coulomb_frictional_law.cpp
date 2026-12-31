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

// External includes

// Project includes
#include "includes/variables.h"
#include "contact_structural_mechanics_application_variables.h"
#include "custom_frictional_laws/capped_coulomb_frictional_law.h"

namespace Kratos
{
FrictionalLaw::Pointer CappedCoulombFrictionalLaw::Clone() const
{
    return Kratos::make_shared<CappedCoulombFrictionalLaw>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

void CappedCoulombFrictionalLaw::CalculateThreshold(Values& rValues) const
{
    const double mu = GetParameter(FRICTION_COEFFICIENT, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double cohesion = GetParameter(FRICTION_COHESION, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double maximum_threshold = GetParameter(TRESCA_FRICTION_THRESHOLD, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double coulomb_threshold = cohesion - mu * rValues.NormalPressure;

    rValues.Threshold = std::min(coulomb_threshold, maximum_threshold);
    rValues.DThresholdDNormalPressure = coulomb_threshold < maximum_threshold ? - mu : 0.0;
    rValues.DThresholdDSlipNorm = 0.0;
}

/***********************************************************************************/
/***********************************************************************************/

bool CappedCoulombFrictionalLaw::IsFrictionless(
    const Node& rNode,
    const Properties* pProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    const bool is_coulomb_zero = GetParameter(FRICTION_COEFFICIENT, rNode, pProperties, rCurrentProcessInfo) < ZeroTolerance && GetParameter(FRICTION_COHESION, rNode, pProperties, rCurrentProcessInfo) < ZeroTolerance;
    return is_coulomb_zero || GetParameter(TRESCA_FRICTION_THRESHOLD, rNode, pProperties, rCurrentProcessInfo) < ZeroTolerance;
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<const Variable<double>*> CappedCoulombFrictionalLaw::GetParameterVariables() const
{
    return {&FRICTION_COEFFICIENT, &FRICTION_COHESION, &TRESCA_FRICTION_THRESHOLD};
}

/***********************************************************************************/
/***********************************************************************************/

int CappedCoulombFrictionalLaw::Check(
    const Properties& rMaterialProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    CheckParameter(FRICTION_COEFFICIENT, rMaterialProperties, rCurrentProcessInfo, false, ParameterRange::NOT_NEGATIVE);
    CheckParameter(FRICTION_COHESION, rMaterialProperties, rCurrentProcessInfo, false, ParameterRange::NOT_NEGATIVE);
    CheckParameter(TRESCA_FRICTION_THRESHOLD, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::POSITIVE); // Without maximum threshold there would not be friction at all

    return BaseType::Check(rMaterialProperties, rCurrentProcessInfo);
}

}  // namespace Kratos.
