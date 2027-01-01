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
#include <functional>
#include <tuple>
#include <cmath>

// External includes

// Project includes
#include "includes/variables.h"
#include "contact_structural_mechanics_application_variables.h"
#include "custom_frictional_laws/tabulated_coulomb_frictional_law.h"

namespace Kratos
{

namespace
{
/**
 * @brief This method looks for the interval of a value in an axis of the table
 * @param rAxis The axis
 * @param Value The value
 * @return The first point of the interval, the local coordinate in it (between 0 and 1), and its derivative. The coordinate is constant out of the axis
 */
std::tuple<std::size_t, double, double> FindInterval(
    const Vector& rAxis,
    const double Value
    )
{
    const std::size_t size = rAxis.size();
    if (size == 1 || Value <= rAxis[0]) return {0, 0.0, 0.0};
    if (Value >= rAxis[size - 1]) return {size - 2, 1.0, 0.0};
    const std::size_t index = std::upper_bound(rAxis.begin(), rAxis.end(), Value) - rAxis.begin() - 1;
    const double length = rAxis[index + 1] - rAxis[index];
    return {index, (Value - rAxis[index])/length, 1.0/length};
}
} // namespace

/***********************************************************************************/
/***********************************************************************************/

TabulatedCoulombFrictionalLaw::TabulatedCoulombFrictionalLaw(Parameters TableSettings)
{
    KRATOS_TRY;

    const Parameters default_parameters(R"(
    {
        "pressures"  : [0.0],
        "velocities" : [0.0],
        "values"     : [[]]
    })");
    TableSettings.ValidateAndAssignDefaults(default_parameters);

    mPressures = TableSettings["pressures"].GetVector();
    mVelocities = TableSettings["velocities"].GetVector();
    mValues = TableSettings["values"].GetMatrix();

    KRATOS_ERROR_IF(mPressures.size() == 0 || mVelocities.size() == 0 || mValues.size1() != mPressures.size() || mValues.size2() != mVelocities.size()) << "The values of the friction table must have one row for each pressure (" << mPressures.size() << ") and one column for each velocity (" << mVelocities.size() << "). Given: " << TableSettings["values"].PrettyPrintJsonString() << std::endl;
    for (const auto* p_axis : {&mPressures, &mVelocities}) {
        KRATOS_ERROR_IF((*p_axis)[0] < 0.0 || std::adjacent_find(p_axis->begin(), p_axis->end(), std::greater_equal<double>()) != p_axis->end()) << "The pressures and velocities of the friction table must be increasing and not negative. Given: " << *p_axis << std::endl;
    }
    for (std::size_t i = 0; i < mValues.size1(); ++i) {
        for (std::size_t j = 0; j < mValues.size2(); ++j) {
            KRATOS_ERROR_IF(mValues(i, j) < 0.0) << "The friction table has a negative value: " << mValues(i, j) << std::endl;
        }
    }

    KRATOS_CATCH("");
}

/***********************************************************************************/
/***********************************************************************************/

FrictionalLaw::Pointer TabulatedCoulombFrictionalLaw::Clone() const
{
    return Kratos::make_shared<TabulatedCoulombFrictionalLaw>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

void TabulatedCoulombFrictionalLaw::CalculateThreshold(Values& rValues) const
{
    const double factor = GetParameter(FRICTION_COEFFICIENT, rValues.mrNode, rValues.mpProperties, rValues.mrCurrentProcessInfo);

    // The velocity is only needed if the table depends on it
    const double velocity_factor = mVelocities.size() > 1 ? 1.0/(rValues.Weight * GetTimeStep(rValues.mrCurrentProcessInfo)) : 0.0;
    const auto [i, xi, dxi] = FindInterval(mPressures, - rValues.NormalPressure);
    const auto [j, eta, deta] = FindInterval(mVelocities, rValues.SlipNorm * velocity_factor);

    // Bilinear interpolation
    const std::size_t next_i = std::min(i + 1, mPressures.size() - 1);
    const std::size_t next_j = std::min(j + 1, mVelocities.size() - 1);
    const double value_i = (1.0 - eta) * mValues(i, j) + eta * mValues(i, next_j);
    const double value_next_i = (1.0 - eta) * mValues(next_i, j) + eta * mValues(next_i, next_j);
    const double mu = factor * ((1.0 - xi) * value_i + xi * value_next_i);
    const double mu_pressure = factor * dxi * (value_next_i - value_i);
    const double mu_velocity = factor * deta * ((1.0 - xi) * (mValues(i, next_j) - mValues(i, j)) + xi * (mValues(next_i, next_j) - mValues(next_i, j)));

    rValues.Threshold = - mu * rValues.NormalPressure;
    rValues.DThresholdDNormalPressure = - mu + mu_pressure * rValues.NormalPressure;
    rValues.DThresholdDSlipNorm = - mu_velocity * velocity_factor * rValues.NormalPressure;
}

/***********************************************************************************/
/***********************************************************************************/

bool TabulatedCoulombFrictionalLaw::IsFrictionless(
    const Node& rNode,
    const Properties* pProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    return GetParameter(FRICTION_COEFFICIENT, rNode, pProperties, rCurrentProcessInfo) < ZeroTolerance;
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<const Variable<double>*> TabulatedCoulombFrictionalLaw::GetParameterVariables() const
{
    return {&FRICTION_COEFFICIENT};
}

/***********************************************************************************/
/***********************************************************************************/

int TabulatedCoulombFrictionalLaw::Check(
    const Properties& rMaterialProperties,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    KRATOS_ERROR_IF(mValues.size1() == 0) << "TabulatedCoulombFrictionalLaw has no table. It can only be used if the friction is defined between materials (\"tribology\")" << std::endl;
    CheckParameter(FRICTION_COEFFICIENT, rMaterialProperties, rCurrentProcessInfo, true, ParameterRange::NOT_NEGATIVE);

    return BaseType::Check(rMaterialProperties, rCurrentProcessInfo);
}

}  // namespace Kratos.
