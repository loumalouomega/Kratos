// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//

#include "custom_conditions/Pw_vapour_flux_condition.h"
#include "custom_utilities/check_utilities.hpp"
#include "custom_utilities/condition_utilities.hpp"
#include "geo_mechanics_application_constants.h"
#include "geo_mechanics_application_variables.h"

namespace Kratos
{

namespace
{
constexpr double MolarMassOfWater = 0.01801528; // kg / mol
constexpr double GasConstant      = 8.31446262; // J / mol / K
constexpr double CelsiusToKelvin  = 273.15;
} // namespace

template <unsigned int TDim, unsigned int TNumNodes>
PwVapourFluxCondition<TDim, TNumNodes>::PwVapourFluxCondition() : PwCondition<TDim, TNumNodes>()
{
}

template <unsigned int TDim, unsigned int TNumNodes>
PwVapourFluxCondition<TDim, TNumNodes>::PwVapourFluxCondition(IndexType NewId, GeometryType::Pointer pGeometry)
    : PwCondition<TDim, TNumNodes>(NewId, pGeometry)
{
}

template <unsigned int TDim, unsigned int TNumNodes>
PwVapourFluxCondition<TDim, TNumNodes>::PwVapourFluxCondition(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties)
    : PwCondition<TDim, TNumNodes>(NewId, pGeometry, pProperties)
{
}

template <unsigned int TDim, unsigned int TNumNodes>
Condition::Pointer PwVapourFluxCondition<TDim, TNumNodes>::Create(IndexType NewId, NodesArrayType const& ThisNodes, PropertiesType::Pointer pProperties) const
{
    return make_intrusive<PwVapourFluxCondition>(NewId, this->GetGeometry().Create(ThisNodes), pProperties);
}

template <unsigned int TDim, unsigned int TNumNodes>
void PwVapourFluxCondition<TDim, TNumNodes>::CalculateAll(Matrix& rLeftHandSideMatrix, Vector& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo)
{
    const auto&  r_geometry           = this->GetGeometry();
    const auto&  r_integration_points = r_geometry.IntegrationPoints(this->GetIntegrationMethod());
    const auto&  r_N                  = r_geometry.ShapeFunctionsValues(this->GetIntegrationMethod());
    const double water_density        = this->GetProperties()[DENSITY_WATER];
    Matrix       jacobian;

    for (unsigned int point = 0; point < r_integration_points.size(); ++point) {
        double pressure = 0.0, temperature = 0.0, air_humidity = 0.0;
        for (unsigned int i = 0; i < TNumNodes; ++i) {
            pressure -= PORE_PRESSURE_SIGN_FACTOR * r_N(point, i) * r_geometry[i].FastGetSolutionStepValue(WATER_PRESSURE);
            temperature += r_N(point, i) * r_geometry[i].FastGetSolutionStepValue(TEMPERATURE);
            air_humidity += 0.01 * r_N(point, i) * r_geometry[i].FastGetSolutionStepValue(AIR_HUMIDITY);
        }
        const double gas_factor        = MolarMassOfWater / (GasConstant * (temperature + CelsiusToKelvin));
        const double vapour_density    = gas_factor * 610.78 * std::exp(17.27 * temperature / (temperature + 237.3));
        // With a positive pressure the wall is wet: the air is in contact with water
        const double humidity          = std::exp(gas_factor * std::min(pressure, 0.0) / water_density);
        const double humidity_slope    = pressure < 0.0 ? gas_factor / water_density * humidity : 0.0;
        r_geometry.Jacobian(jacobian, point, this->GetIntegrationMethod());
        const double coefficient = this->GetProperties()[VAPOUR_TRANSFER_COEFFICIENT] * vapour_density / water_density *
                                   ConditionUtilities::CalculateIntegrationCoefficient(jacobian, r_integration_points[point].Weight());
        for (unsigned int i = 0; i < TNumNodes; ++i) {
            rRightHandSideVector[i] -= coefficient * (humidity - air_humidity) * r_N(point, i);
            for (unsigned int j = 0; j < TNumNodes; ++j) rLeftHandSideMatrix(i, j) -= PORE_PRESSURE_SIGN_FACTOR * coefficient * humidity_slope * r_N(point, i) * r_N(point, j);
        }
    }
}

template <unsigned int TDim, unsigned int TNumNodes>
void PwVapourFluxCondition<TDim, TNumNodes>::CalculateRHS(Vector& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo)
{
    Matrix matrix = ZeroMatrix(TNumNodes, TNumNodes);
    this->CalculateAll(matrix, rRightHandSideVector, rCurrentProcessInfo);
}

template <unsigned int TDim, unsigned int TNumNodes>
void PwVapourFluxCondition<TDim, TNumNodes>::CalculateLeftHandSide(Matrix& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo)
{
    Vector vector;
    this->CalculateLocalSystem(rLeftHandSideMatrix, vector, rCurrentProcessInfo);
}

template <unsigned int TDim, unsigned int TNumNodes>
int PwVapourFluxCondition<TDim, TNumNodes>::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    CheckUtilities::CheckHasNodalSolutionStepData(this->GetGeometry(), {std::cref(WATER_PRESSURE), std::cref(TEMPERATURE), std::cref(AIR_HUMIDITY)});
    const auto& r_properties = this->GetProperties();
    KRATOS_ERROR_IF(!r_properties.Has(DENSITY_WATER) || r_properties[DENSITY_WATER] <= 0.0) << "DENSITY_WATER has to be positive in the condition " << this->Id() << std::endl;
    KRATOS_ERROR_IF(!r_properties.Has(VAPOUR_TRANSFER_COEFFICIENT) || r_properties[VAPOUR_TRANSFER_COEFFICIENT] < 0.0) << "VAPOUR_TRANSFER_COEFFICIENT is missing or negative in the condition " << this->Id() << std::endl;
    return Condition::Check(rCurrentProcessInfo);

    KRATOS_CATCH("")
}

template <unsigned int TDim, unsigned int TNumNodes>
std::string PwVapourFluxCondition<TDim, TNumNodes>::Info() const
{
    return "PwVapourFluxCondition";
}

template <unsigned int TDim, unsigned int TNumNodes>
void PwVapourFluxCondition<TDim, TNumNodes>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Condition)
}

template <unsigned int TDim, unsigned int TNumNodes>
void PwVapourFluxCondition<TDim, TNumNodes>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Condition)
}

template class PwVapourFluxCondition<2, 2>;
template class PwVapourFluxCondition<2, 3>;
template class PwVapourFluxCondition<3, 3>;
template class PwVapourFluxCondition<3, 4>;

} // namespace Kratos
