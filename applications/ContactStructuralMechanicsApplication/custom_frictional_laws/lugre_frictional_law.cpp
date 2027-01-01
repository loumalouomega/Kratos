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
#include "custom_frictional_laws/lugre_frictional_law.h"

namespace Kratos
{
FrictionalLaw::Pointer LuGreFrictionalLaw::Clone() const
{
    return Kratos::make_shared<LuGreFrictionalLaw>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

bool LuGreFrictionalLaw::IsFrictionless(
    const Node& rNode,
    const Properties* pProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    return GetParameter(DYNAMIC_FRICTION_COEFFICIENT, rNode, pProperties, rCurrentProcessInfo) < ZeroTolerance;
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<const Variable<double>*> LuGreFrictionalLaw::GetParameterVariables() const
{
    return {&STATIC_FRICTION_COEFFICIENT, &DYNAMIC_FRICTION_COEFFICIENT, &STRIBECK_VELOCITY, &VISCOUS_FRICTION_COEFFICIENT, &BRISTLE_STIFFNESS, &BRISTLE_DAMPING};
}

/***********************************************************************************/
/***********************************************************************************/

int LuGreFrictionalLaw::Check(
    const Properties& rMaterialProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    CheckParameter(STATIC_FRICTION_COEFFICIENT, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::POSITIVE);
    CheckParameter(DYNAMIC_FRICTION_COEFFICIENT, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::POSITIVE);
    CheckParameter(STRIBECK_VELOCITY, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::POSITIVE);
    CheckParameter(VISCOUS_FRICTION_COEFFICIENT, rMaterialProperties, rCurrentProcessInfo, false, ParameterRange::NOT_NEGATIVE);
    CheckParameter(BRISTLE_STIFFNESS, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::POSITIVE);
    CheckParameter(BRISTLE_DAMPING, rMaterialProperties, rCurrentProcessInfo, false, ParameterRange::NOT_NEGATIVE);

    return FrictionalLaw::Check(rMaterialProperties, rCurrentProcessInfo);
}

/***********************************************************************************/
/***********************************************************************************/

LuGreFrictionalLaw::BristleData LuGreFrictionalLaw::CalculateBristleData(const Values& rValues) const
{
    const double static_mu = GetParameter(STATIC_FRICTION_COEFFICIENT, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double dynamic_mu = GetParameter(DYNAMIC_FRICTION_COEFFICIENT, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double stribeck_velocity = GetParameter(STRIBECK_VELOCITY, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double delta_time = GetTimeStep(rValues.mrCurrentProcessInfo);
    const double velocity = rValues.SlipNorm/(rValues.Weight * delta_time);
    const double decay = (static_mu - dynamic_mu) * std::exp(- (velocity/stribeck_velocity) * (velocity/stribeck_velocity));

    BristleData data;
    data.Stiffness = GetParameter(BRISTLE_STIFFNESS, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    data.Damping = GetParameter(BRISTLE_DAMPING, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo)/delta_time;
    data.Viscosity = GetParameter(VISCOUS_FRICTION_COEFFICIENT, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo)/delta_time;
    data.FrictionCoefficient = dynamic_mu + decay;
    data.DFrictionCoefficientDSlip = - 2.0 * decay * velocity/(stribeck_velocity * stribeck_velocity * delta_time);
    return data;
}

}  // namespace Kratos.
