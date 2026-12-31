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
#include "custom_frictional_laws/coulomb_frictional_law.h"

namespace Kratos
{
FrictionalLaw::Pointer CoulombFrictionalLaw::Clone() const
{
    return Kratos::make_shared<CoulombFrictionalLaw>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

void CoulombFrictionalLaw::CalculateThreshold(Values& rValues) const
{
    const double mu = GetParameter(FRICTION_COEFFICIENT, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);

    rValues.Threshold = - mu * rValues.NormalPressure;
    rValues.DThresholdDNormalPressure = - mu;
    rValues.DThresholdDSlipNorm = 0.0;
}

/***********************************************************************************/
/***********************************************************************************/

bool CoulombFrictionalLaw::IsFrictionless(
    const Node& rNode,
    const Properties* pProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    return GetParameter(FRICTION_COEFFICIENT, rNode, pProperties, rCurrentProcessInfo) < ZeroTolerance;
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<const Variable<double>*> CoulombFrictionalLaw::GetParameterVariables() const
{
    return {&FRICTION_COEFFICIENT};
}

/***********************************************************************************/
/***********************************************************************************/

int CoulombFrictionalLaw::Check(
    const Properties& rMaterialProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    CheckParameter(FRICTION_COEFFICIENT, rMaterialProperties, rCurrentProcessInfo, false, ParameterRange::NOT_NEGATIVE);

    return BaseType::Check(rMaterialProperties, rCurrentProcessInfo);
}

}  // namespace Kratos.
