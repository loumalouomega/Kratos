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
#include "includes/variables.h"
#include "contact_structural_mechanics_application_variables.h"
#include "custom_frictional_laws/tresca_frictional_law.h"

namespace Kratos
{
FrictionalLaw::Pointer TrescaFrictionalLaw::Clone() const
{
    return Kratos::make_shared<TrescaFrictionalLaw>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

void TrescaFrictionalLaw::CalculateThreshold(Values& rValues) const
{
    const double tresca_threshold = GetParameter(TRESCA_FRICTION_THRESHOLD, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);

    rValues.Threshold = tresca_threshold;
    rValues.DThresholdDNormalPressure = 0.0;
    rValues.DThresholdDSlipNorm = 0.0;
}

/***********************************************************************************/
/***********************************************************************************/

bool TrescaFrictionalLaw::IsFrictionless(
    const Node& rNode,
    const Properties* pProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    return GetParameter(TRESCA_FRICTION_THRESHOLD, rNode, pProperties, rCurrentProcessInfo) < ZeroTolerance;
}

/***********************************************************************************/
/***********************************************************************************/

int TrescaFrictionalLaw::Check(
    const Properties& rMaterialProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    KRATOS_ERROR_IF_NOT(rMaterialProperties.Has(TRESCA_FRICTION_THRESHOLD) || rCurrentProcessInfo.Has(TRESCA_FRICTION_THRESHOLD)) << "TrescaFrictionalLaw: TRESCA_FRICTION_THRESHOLD is not defined in the properties " << rMaterialProperties.Id() << " nor in the process info" << std::endl;
    KRATOS_ERROR_IF(rMaterialProperties.Has(TRESCA_FRICTION_THRESHOLD) && rMaterialProperties.GetValue(TRESCA_FRICTION_THRESHOLD) < 0.0) << "TrescaFrictionalLaw: TRESCA_FRICTION_THRESHOLD is negative in the properties " << rMaterialProperties.Id() << ": " << rMaterialProperties.GetValue(TRESCA_FRICTION_THRESHOLD) << std::endl;
    KRATOS_ERROR_IF(rCurrentProcessInfo.Has(TRESCA_FRICTION_THRESHOLD) && rCurrentProcessInfo.GetValue(TRESCA_FRICTION_THRESHOLD) < 0.0) << "TrescaFrictionalLaw: TRESCA_FRICTION_THRESHOLD is negative in the process info: " << rCurrentProcessInfo.GetValue(TRESCA_FRICTION_THRESHOLD) << std::endl;

    return BaseType::Check(rMaterialProperties, rCurrentProcessInfo);
}

}  // namespace Kratos.
