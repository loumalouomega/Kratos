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
#include "custom_frictional_laws/dahl_frictional_law.h"

namespace Kratos
{
FrictionalLaw::Pointer DahlFrictionalLaw::Clone() const
{
    return Kratos::make_shared<DahlFrictionalLaw>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

void DahlFrictionalLaw::CalculateThreshold(Values& rValues) const
{
    this->CalculateTraction(rValues);
}

/***********************************************************************************/
/***********************************************************************************/

void DahlFrictionalLaw::CalculateTraction(Values& rValues) const
{
    const BristleData data = CalculateBristleData(rValues);
    const array_1d<double, 3> slip = rValues.WeightedSlip/rValues.Weight;
    const double norm_slip = norm_2(slip);
    const array_1d<double, 3> slip_direction = norm_slip > ZeroTolerance ? array_1d<double, 3>(slip/norm_slip) : array_1d<double, 3>(ZeroVector(3));

    // The previous deflection, in the current tangent plane
    const array_1d<double, 3> stored_deflection = rValues.mrNode.Has(BRISTLE_DEFLECTION) ? rValues.mrNode.GetValue(BRISTLE_DEFLECTION) : array_1d<double, 3>(ZeroVector(3));
    const double normal_deflection = inner_prod(stored_deflection, rValues.Normal);
    const array_1d<double, 3> previous_deflection = stored_deflection - normal_deflection * rValues.Normal;

    // The current deflection, with backward Euler
    const double denominator = 1.0 + data.Stiffness * norm_slip/data.FrictionCoefficient;
    const double denominator_derivative = data.Stiffness * (1.0 - norm_slip * data.DFrictionCoefficientDSlip/data.FrictionCoefficient)/data.FrictionCoefficient;
    const array_1d<double, 3> deflection = (previous_deflection + slip)/denominator;

    // The traction relative to the normal pressure
    const double tangent_stiffness = data.Stiffness + data.Damping;
    const array_1d<double, 3> traction = tangent_stiffness * deflection - data.Damping * previous_deflection + data.Viscosity * slip;
    const double pressure = - rValues.NormalPressure;

    noalias(rValues.Traction) = pressure * traction;
    noalias(rValues.DTractionDNormalPressure) = - traction;
    noalias(rValues.DTractionDSlip) = pressure/rValues.Weight * ((tangent_stiffness/denominator + data.Viscosity) * IdentityMatrix(3) - tangent_stiffness * denominator_derivative/denominator * outer_prod(deflection, slip_direction));
    noalias(rValues.DTractionDTrial) = ZeroMatrix(3, 3);
    noalias(rValues.DTractionDNormal) = - pressure * (tangent_stiffness/denominator - data.Damping) * (outer_prod(rValues.Normal, stored_deflection) + normal_deflection * IdentityMatrix(3));

    // The threshold is the norm of the traction
    const double norm_traction = norm_2(traction);
    const array_1d<double, 3> slip_derivative = prod(rValues.DTractionDSlip, slip_direction);
    rValues.Threshold = pressure * norm_traction;
    rValues.DThresholdDNormalPressure = - norm_traction;
    rValues.DThresholdDSlipNorm = norm_traction > ZeroTolerance ? inner_prod(traction, slip_derivative)/norm_traction : 0.0;
}

/***********************************************************************************/
/***********************************************************************************/

bool DahlFrictionalLaw::HasStickState() const
{
    return false;
}

/***********************************************************************************/
/***********************************************************************************/

void DahlFrictionalLaw::FinalizeNodeState(
    Node& rNode,
    const Values& rValues
    ) const
{
    const BristleData data = CalculateBristleData(rValues);
    const array_1d<double, 3> slip = rValues.WeightedSlip/rValues.Weight;
    array_1d<double, 3> deflection = rNode.Has(BRISTLE_DEFLECTION) ? rNode.GetValue(BRISTLE_DEFLECTION) : array_1d<double, 3>(ZeroVector(3));
    deflection -= inner_prod(deflection, rValues.Normal) * rValues.Normal;
    rNode.SetValue(BRISTLE_DEFLECTION, (deflection + slip)/(1.0 + data.Stiffness * norm_2(slip)/data.FrictionCoefficient));
}

/***********************************************************************************/
/***********************************************************************************/

bool DahlFrictionalLaw::IsFrictionless(
    const Node& rNode,
    const Properties* pProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    return GetParameter(FRICTION_COEFFICIENT, rNode, pProperties, rCurrentProcessInfo) < ZeroTolerance;
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<const Variable<double>*> DahlFrictionalLaw::GetParameterVariables() const
{
    return {&FRICTION_COEFFICIENT, &BRISTLE_STIFFNESS};
}

/***********************************************************************************/
/***********************************************************************************/

int DahlFrictionalLaw::Check(
    const Properties& rMaterialProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    CheckParameter(FRICTION_COEFFICIENT, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::POSITIVE);
    CheckParameter(BRISTLE_STIFFNESS, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::POSITIVE);

    return BaseType::Check(rMaterialProperties, rCurrentProcessInfo);
}

/***********************************************************************************/
/***********************************************************************************/

DahlFrictionalLaw::BristleData DahlFrictionalLaw::CalculateBristleData(const Values& rValues) const
{
    BristleData data;
    data.Stiffness = GetParameter(BRISTLE_STIFFNESS, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    data.FrictionCoefficient = GetParameter(FRICTION_COEFFICIENT, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    return data;
}

}  // namespace Kratos.
