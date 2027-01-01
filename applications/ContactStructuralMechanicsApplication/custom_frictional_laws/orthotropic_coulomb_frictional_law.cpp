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
#include <limits>

// External includes

// Project includes
#include "includes/variables.h"
#include "utilities/math_utils.h"
#include "contact_structural_mechanics_application_variables.h"
#include "custom_frictional_laws/orthotropic_coulomb_frictional_law.h"

namespace Kratos
{
FrictionalLaw::Pointer OrthotropicCoulombFrictionalLaw::Clone() const
{
    return Kratos::make_shared<OrthotropicCoulombFrictionalLaw>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

void OrthotropicCoulombFrictionalLaw::CalculateThreshold(Values& rValues) const
{
    const double mu_1 = GetParameter(FRICTION_COEFFICIENT, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double mu_2 = GetParameter(FRICTION_COEFFICIENT_2, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);

    // The point of the ellipse in the direction of the trial traction
    array_1d<double, 3> direction_1, direction_2;
    CalculateMaterialDirections(rValues, direction_1, direction_2);
    const double norm_trial = norm_2(rValues.TrialTraction);
    const array_1d<double, 3> direction = norm_trial > ZeroTolerance ? array_1d<double, 3>(rValues.TrialTraction/norm_trial) : direction_1;
    const double mu = 1.0/std::hypot(inner_prod(direction, direction_1)/mu_1, inner_prod(direction, direction_2)/mu_2);

    rValues.Threshold = - mu * rValues.NormalPressure;
    rValues.DThresholdDNormalPressure = - mu;
    rValues.DThresholdDSlipNorm = 0.0;
}

/***********************************************************************************/
/***********************************************************************************/

void OrthotropicCoulombFrictionalLaw::CalculateTraction(Values& rValues) const
{
    this->CalculateThreshold(rValues);

    // The components in the material directions
    const double mu_1 = GetParameter(FRICTION_COEFFICIENT, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double mu_2 = GetParameter(FRICTION_COEFFICIENT_2, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    array_1d<double, 3> direction_1, direction_2;
    const double norm_projection = CalculateMaterialDirections(rValues, direction_1, direction_2);
    const array_1d<double, 2> mu{mu_1, mu_2};
    const double pressure = - rValues.NormalPressure;
    const bool has_direction = IsTrialDirectionValid(rValues);
    const array_1d<double, 3>& r_trial = has_direction ? rValues.TrialTraction : rValues.DefaultDirection;
    const array_1d<double, 2> trial{inner_prod(r_trial, direction_1), inner_prod(r_trial, direction_2)};

    // The traction and its derivatives with respect to the pressure (positive in compression) and the trial traction
    array_1d<double, 2> traction, traction_pressure_derivative;
    BoundedMatrix<double, 2, 2> traction_trial_derivative;
    const double equivalent_trial = std::hypot(trial[0]/mu[0], trial[1]/mu[1]);
    if (has_direction && equivalent_trial > pressure && pressure > 0.0) {
        // The slip is normal to the ellipse of the slip potential, so t_i = trial_i * nu_i^2/(nu_i^2 + multiplier). Only the ratio between both coefficients is relevant
        double nu_1 = GetParameter(SLIP_POTENTIAL_COEFFICIENT_1, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
        double nu_2 = GetParameter(SLIP_POTENTIAL_COEFFICIENT_2, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
        if (nu_1 < ZeroTolerance || nu_2 < ZeroTolerance) {
            nu_1 = mu_1;
            nu_2 = mu_2;
        }
        const array_1d<double, 2> squared_nu{1.0, (nu_2 * nu_2)/(nu_1 * nu_1)};

        // The multiplier which fulfills the threshold. NOTE: The inverse of the equivalent traction is concave, so Newton converges always from zero
        double multiplier = 0.0;
        array_1d<double, 2> denominator;
        double derivative;
        for (IndexType iteration = 0; iteration < 50; ++iteration) {
            for (IndexType i = 0; i < 2; ++i) {
                denominator[i] = squared_nu[i] + multiplier;
                traction[i] = trial[i] * squared_nu[i]/denominator[i];
            }
            const double equivalent_traction = std::hypot(traction[0]/mu[0], traction[1]/mu[1]);
            derivative = (traction[0]/mu[0]) * (traction[0]/mu[0])/denominator[0] + (traction[1]/mu[1]) * (traction[1]/mu[1])/denominator[1];
            const double error = equivalent_traction/pressure - 1.0;
            if (error < 4.0 * ZeroTolerance) break;
            multiplier += equivalent_traction * equivalent_traction * error/derivative;
        }

        for (IndexType i = 0; i < 2; ++i) {
            traction_pressure_derivative[i] = pressure * traction[i]/(denominator[i] * derivative);
            for (IndexType j = 0; j < 2; ++j) {
                traction_trial_derivative(i, j) = (i == j ? squared_nu[i]/denominator[i] : 0.0) - traction[i]/denominator[i] * traction[j]/(mu[j] * mu[j]) * squared_nu[j]/(denominator[j] * derivative);
            }
        }
    } else {
        // The point of the ellipse in the given direction
        noalias(traction_pressure_derivative) = trial/equivalent_trial;
        noalias(traction) = pressure * traction_pressure_derivative;
        for (IndexType i = 0; i < 2; ++i) {
            for (IndexType j = 0; j < 2; ++j) {
                traction_trial_derivative(i, j) = pressure/equivalent_trial * ((i == j ? 1.0 : 0.0) - traction_pressure_derivative[i] * traction_pressure_derivative[j]/(mu[j] * mu[j]));
            }
        }
    }

    // The derivative of the material directions with respect to the normal
    array_1d<double, 3> material_direction;
    material_direction[0] = GetParameter(FRICTION_DIRECTION_X, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    material_direction[1] = GetParameter(FRICTION_DIRECTION_Y, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    material_direction[2] = GetParameter(FRICTION_DIRECTION_Z, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double normal_component = inner_prod(material_direction, rValues.Normal);
    BoundedMatrix<double, 3, 3> direction_1_derivative = - (outer_prod(rValues.Normal, material_direction) + normal_component * IdentityMatrix(3))/norm_projection;
    const array_1d<double, 3> parallel_component = prod(trans(direction_1_derivative), direction_1);
    noalias(direction_1_derivative) -= outer_prod(direction_1, parallel_component);
    BoundedMatrix<double, 3, 3> direction_2_derivative;
    for (IndexType j = 0; j < 3; ++j) {
        array_1d<double, 3> unit = ZeroVector(3);
        unit[j] = 1.0;
        const array_1d<double, 3> derivative_j = column(direction_1_derivative, j);
        noalias(column(direction_2_derivative, j)) = MathUtils<double>::CrossProduct(unit, direction_1) + MathUtils<double>::CrossProduct(rValues.Normal, derivative_j);
    }

    // Back to the global axes
    const array_1d<double, 3> column_1 = traction_trial_derivative(0, 0) * direction_1 + traction_trial_derivative(1, 0) * direction_2;
    const array_1d<double, 3> column_2 = traction_trial_derivative(0, 1) * direction_1 + traction_trial_derivative(1, 1) * direction_2;
    noalias(rValues.Traction) = traction[0] * direction_1 + traction[1] * direction_2;
    noalias(rValues.DTractionDNormalPressure) = - traction_pressure_derivative[0] * direction_1 - traction_pressure_derivative[1] * direction_2;
    noalias(rValues.DTractionDSlip) = ZeroMatrix(3, 3);
    if (has_direction) {
        noalias(rValues.DTractionDTrial) = outer_prod(column_1, direction_1) + outer_prod(column_2, direction_2);
    } else {
        noalias(rValues.DTractionDTrial) = ZeroMatrix(3, 3);
    }
    const array_1d<double, 3> trial_1_derivative = prod(trans(direction_1_derivative), r_trial);
    const array_1d<double, 3> trial_2_derivative = prod(trans(direction_2_derivative), r_trial);
    noalias(rValues.DTractionDNormal) = traction[0] * direction_1_derivative + traction[1] * direction_2_derivative + outer_prod(column_1, trial_1_derivative) + outer_prod(column_2, trial_2_derivative);
}

/***********************************************************************************/
/***********************************************************************************/

bool OrthotropicCoulombFrictionalLaw::IsFrictionless(
    const Node& rNode,
    const Properties* pProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    return GetParameter(FRICTION_COEFFICIENT, rNode, pProperties, rCurrentProcessInfo) < ZeroTolerance
        || GetParameter(FRICTION_COEFFICIENT_2, rNode, pProperties, rCurrentProcessInfo) < ZeroTolerance;
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<const Variable<double>*> OrthotropicCoulombFrictionalLaw::GetParameterVariables() const
{
    return {&FRICTION_COEFFICIENT, &FRICTION_COEFFICIENT_2, &SLIP_POTENTIAL_COEFFICIENT_1, &SLIP_POTENTIAL_COEFFICIENT_2, &FRICTION_DIRECTION_X, &FRICTION_DIRECTION_Y, &FRICTION_DIRECTION_Z};
}

/***********************************************************************************/
/***********************************************************************************/

int OrthotropicCoulombFrictionalLaw::Check(
    const Properties& rMaterialProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    CheckParameter(FRICTION_COEFFICIENT, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::POSITIVE);
    CheckParameter(FRICTION_COEFFICIENT_2, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::POSITIVE);
    CheckParameter(SLIP_POTENTIAL_COEFFICIENT_1, rMaterialProperties, rCurrentProcessInfo, false, ParameterRange::POSITIVE);
    CheckParameter(SLIP_POTENTIAL_COEFFICIENT_2, rMaterialProperties, rCurrentProcessInfo, false, ParameterRange::POSITIVE);

    KRATOS_ERROR_IF(rMaterialProperties.Has(SLIP_POTENTIAL_COEFFICIENT_1) != rMaterialProperties.Has(SLIP_POTENTIAL_COEFFICIENT_2)) << Info() << ": Both SLIP_POTENTIAL_COEFFICIENT_1 and SLIP_POTENTIAL_COEFFICIENT_2 must be defined in the properties " << rMaterialProperties.Id() << ", or none of them" << std::endl;
    KRATOS_ERROR_IF(!rMaterialProperties.Has(FRICTION_DIRECTION) || norm_2(rMaterialProperties.GetValue(FRICTION_DIRECTION)) < ZeroTolerance) << Info() << ": FRICTION_DIRECTION is not defined in the properties " << rMaterialProperties.Id() << std::endl;

    return BaseType::Check(rMaterialProperties, rCurrentProcessInfo);
}

/***********************************************************************************/
/***********************************************************************************/

double OrthotropicCoulombFrictionalLaw::CalculateMaterialDirections(
    const Values& rValues,
    array_1d<double, 3>& rFirstDirection,
    array_1d<double, 3>& rSecondDirection
    )
{
    rFirstDirection[0] = GetParameter(FRICTION_DIRECTION_X, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    rFirstDirection[1] = GetParameter(FRICTION_DIRECTION_Y, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    rFirstDirection[2] = GetParameter(FRICTION_DIRECTION_Z, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);
    const double norm_direction = norm_2(rFirstDirection);
    rFirstDirection -= inner_prod(rFirstDirection, rValues.Normal) * rValues.Normal;
    const double norm_projection = norm_2(rFirstDirection);
    KRATOS_ERROR_IF(norm_projection <= 1.0e-6 * norm_direction) << "FRICTION_DIRECTION is normal to the contact surface in the node " << rValues.mrNode.Id() << std::endl;
    rFirstDirection /= norm_projection;
    MathUtils<double>::CrossProduct(rSecondDirection, rValues.Normal, rFirstDirection);
    return norm_projection;
}

}  // namespace Kratos.
