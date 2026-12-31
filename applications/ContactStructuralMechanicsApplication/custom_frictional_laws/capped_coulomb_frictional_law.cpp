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

int CappedCoulombFrictionalLaw::Check(
    const Properties& rMaterialProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    // The friction coefficient and the cohesion are zero by default
    for (const auto* p_variable : {&FRICTION_COEFFICIENT, &FRICTION_COHESION}) {
        KRATOS_ERROR_IF(rMaterialProperties.Has(*p_variable) && rMaterialProperties.GetValue(*p_variable) < 0.0) << "CappedCoulombFrictionalLaw: " << p_variable->Name() << " is negative in the properties " << rMaterialProperties.Id() << ": " << rMaterialProperties.GetValue(*p_variable) << std::endl;
        KRATOS_ERROR_IF(rCurrentProcessInfo.Has(*p_variable) && rCurrentProcessInfo.GetValue(*p_variable) < 0.0) << "CappedCoulombFrictionalLaw: " << p_variable->Name() << " is negative in the process info: " << rCurrentProcessInfo.GetValue(*p_variable) << std::endl;
    }

    // Without maximum threshold there would not be friction at all, so it is mandatory
    KRATOS_ERROR_IF_NOT(rMaterialProperties.Has(TRESCA_FRICTION_THRESHOLD) || rCurrentProcessInfo.Has(TRESCA_FRICTION_THRESHOLD)) << "CappedCoulombFrictionalLaw: TRESCA_FRICTION_THRESHOLD (the maximum threshold) is not defined in the properties " << rMaterialProperties.Id() << " nor in the process info" << std::endl;
    const double maximum_threshold = rMaterialProperties.Has(TRESCA_FRICTION_THRESHOLD) ? rMaterialProperties.GetValue(TRESCA_FRICTION_THRESHOLD) : rCurrentProcessInfo.GetValue(TRESCA_FRICTION_THRESHOLD);
    KRATOS_ERROR_IF(maximum_threshold < ZeroTolerance) << "CappedCoulombFrictionalLaw: TRESCA_FRICTION_THRESHOLD (the maximum threshold) must be positive. Properties " << rMaterialProperties.Id() << ": " << maximum_threshold << std::endl;

    return BaseType::Check(rMaterialProperties, rCurrentProcessInfo);
}

}  // namespace Kratos.
