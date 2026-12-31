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

std::vector<const Variable<double>*> TrescaFrictionalLaw::GetParameterVariables() const
{
    return {&TRESCA_FRICTION_THRESHOLD};
}

/***********************************************************************************/
/***********************************************************************************/

int TrescaFrictionalLaw::Check(
    const Properties& rMaterialProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    CheckParameter(TRESCA_FRICTION_THRESHOLD, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::NOT_NEGATIVE);

    return BaseType::Check(rMaterialProperties, rCurrentProcessInfo);
}

}  // namespace Kratos.
