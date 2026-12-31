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
#include "custom_frictional_laws/wear_coulomb_frictional_law.h"

namespace Kratos
{
FrictionalLaw::Pointer WearCoulombFrictionalLaw::Clone() const
{
    return Kratos::make_shared<WearCoulombFrictionalLaw>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

void WearCoulombFrictionalLaw::CalculateThreshold(Values& rValues) const
{
    const double initial_mu = GetParameter(FRICTION_COEFFICIENT, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double worn_mu = GetParameter(WORN_FRICTION_COEFFICIENT, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double critical_work = GetParameter(FRICTION_CRITICAL_WORK, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double frictional_work = GetState(FRICTIONAL_WORK, rValues.mrNode);
    const double mu = worn_mu + (initial_mu - worn_mu) * std::exp(- frictional_work/critical_work);

    rValues.Threshold = - mu * rValues.NormalPressure;
    rValues.DThresholdDNormalPressure = - mu;
    rValues.DThresholdDSlipNorm = 0.0;
}

/***********************************************************************************/
/***********************************************************************************/

bool WearCoulombFrictionalLaw::IsFrictionless(
    const Node& rNode,
    const Properties* pProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    return GetParameter(FRICTION_COEFFICIENT, rNode, pProperties, rCurrentProcessInfo) < ZeroTolerance
        && GetParameter(WORN_FRICTION_COEFFICIENT, rNode, pProperties, rCurrentProcessInfo) < ZeroTolerance;
}

/***********************************************************************************/
/***********************************************************************************/

void WearCoulombFrictionalLaw::FinalizeNodeState(
    Node& rNode,
    const Values& rValues
    ) const
{
    const double slip = rValues.SlipNorm/rValues.Weight;
    const double wear_coefficient = GetParameter(ARCHARD_WEAR_COEFFICIENT, rNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    rNode.SetValue(FRICTIONAL_WORK, GetState(FRICTIONAL_WORK, rNode) + rValues.Threshold * slip);
    rNode.SetValue(WEAR_DEPTH, GetState(WEAR_DEPTH, rNode) - wear_coefficient * rValues.NormalPressure * slip);
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<const Variable<double>*> WearCoulombFrictionalLaw::GetParameterVariables() const
{
    return {&FRICTION_COEFFICIENT, &WORN_FRICTION_COEFFICIENT, &FRICTION_CRITICAL_WORK, &ARCHARD_WEAR_COEFFICIENT};
}

/***********************************************************************************/
/***********************************************************************************/

int WearCoulombFrictionalLaw::Check(
    const Properties& rMaterialProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    CheckParameter(FRICTION_COEFFICIENT, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::NOT_NEGATIVE);
    CheckParameter(WORN_FRICTION_COEFFICIENT, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::NOT_NEGATIVE);
    CheckParameter(FRICTION_CRITICAL_WORK, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::POSITIVE);
    CheckParameter(ARCHARD_WEAR_COEFFICIENT, rMaterialProperties, rCurrentProcessInfo, false, ParameterRange::NOT_NEGATIVE);

    return BaseType::Check(rMaterialProperties, rCurrentProcessInfo);
}

}  // namespace Kratos.
