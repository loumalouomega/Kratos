// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//  Main authors:    Mohamed Nabi
//                   John van Esch
//                   Gennady Markelov
//

#include "custom_elements/transient_thermal_element.h"
#include "custom_constitutive/thermal_dispersion_law.h"
#include "custom_constitutive/thermal_filter_law.h"
#include "custom_retention/retention_law_factory.h"
#include "custom_utilities/check_utilities.hpp"
#include "custom_utilities/dof_utilities.hpp"
#include "custom_utilities/element_utilities.hpp"
#include "geo_mechanics_application_constants.h"
#include "includes/cfd_variables.h"
#include "custom_utilities/variables_utilities.hpp"
#include "geo_mechanics_application_variables.h"
#include "includes/serializer.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace Kratos
{

template <unsigned int TDim, unsigned int TNumNodes>
TransientThermalElement<TDim, TNumNodes>::TransientThermalElement(IndexType NewId) : Element(NewId)
{
}

template <unsigned int TDim, unsigned int TNumNodes>
TransientThermalElement<TDim, TNumNodes>::TransientThermalElement(IndexType             NewId,
                                                                  GeometryType::Pointer pGeometry,
                                                                  std::unique_ptr<IntegrationCoefficientModifier> pCoefficientModifier)
    : Element(NewId, pGeometry), mIntegrationCoefficientsCalculator{std::move(pCoefficientModifier)}
{
}

template <unsigned int TDim, unsigned int TNumNodes>
TransientThermalElement<TDim, TNumNodes>::TransientThermalElement(IndexType             NewId,
                                                                  GeometryType::Pointer pGeometry,
                                                                  PropertiesType::Pointer pProperties,
                                                                  std::unique_ptr<IntegrationCoefficientModifier> pCoefficientModifier)
    : Element(NewId, pGeometry, pProperties),
      mIntegrationCoefficientsCalculator{std::move(pCoefficientModifier)}
{
}

template <unsigned int TDim, unsigned int TNumNodes>
Element::Pointer TransientThermalElement<TDim, TNumNodes>::Create(IndexType             NewId,
                                                                  const NodesArrayType& rThisNodes,
                                                                  PropertiesType::Pointer pProperties) const
{
    return make_intrusive<TransientThermalElement>(NewId, GetGeometry().Create(rThisNodes), pProperties,
                                                   this->CloneIntegrationCoefficientModifier());
}

template <unsigned int TDim, unsigned int TNumNodes>
Element::Pointer TransientThermalElement<TDim, TNumNodes>::Create(IndexType             NewId,
                                                                  GeometryType::Pointer pGeom,
                                                                  PropertiesType::Pointer pProperties) const
{
    return make_intrusive<TransientThermalElement>(NewId, pGeom, pProperties,
                                                   this->CloneIntegrationCoefficientModifier());
}

template <unsigned int TDim, unsigned int TNumNodes>
void TransientThermalElement<TDim, TNumNodes>::GetDofList(DofsVectorType& rElementalDofList, const ProcessInfo&) const
{
    rElementalDofList = GetDofs();
}

template <unsigned int TDim, unsigned int TNumNodes>
void TransientThermalElement<TDim, TNumNodes>::EquationIdVector(EquationIdVectorType& rResult,
                                                                const ProcessInfo&) const
{
    rResult = Geo::DofUtilities::ExtractEquationIdsFrom(GetDofs());
}

template <unsigned int TDim, unsigned int TNumNodes>
void TransientThermalElement<TDim, TNumNodes>::CalculateLocalSystem(MatrixType& rLeftHandSideMatrix,
                                                                    VectorType& rRightHandSideVector,
                                                                    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    GeometryType::ShapeFunctionsGradientsType dN_dX_container;
    Vector                                    det_J_container;

    // ShapeFunctionsIntegrationsPointsGradients does not allow for the line element in 2D/3D
    // configuration and will produce errors. To circumvent this, the dN_dX_container is
    // separately computed with correct dimensions for the line element.
    if (GetGeometry().LocalSpaceDimension() == 1) {
        GetGeometry().DeterminantOfJacobian(det_J_container, this->GetIntegrationMethod());
        dN_dX_container = GetGeometry().ShapeFunctionsLocalGradients(this->GetIntegrationMethod());
        std::transform(dN_dX_container.begin(), dN_dX_container.end(), det_J_container.begin(),
                       dN_dX_container.begin(), std::divides<>());
    } else {
        GetGeometry().ShapeFunctionsIntegrationPointsGradients(dN_dX_container, det_J_container,
                                                               GetIntegrationMethod());
    }

    const auto integration_coefficients = mIntegrationCoefficientsCalculator.Run<Vector>(
        GetGeometry().IntegrationPoints(GetIntegrationMethod()), det_J_container, this);
    auto conductivity_matrix = CalculateConductivityMatrix(dN_dX_container, integration_coefficients);
    auto capacity_matrix     = CalculateCapacityMatrix(integration_coefficients);
    if (HasHeatAdvection()) AddAdvection(conductivity_matrix, capacity_matrix, dN_dX_container, integration_coefficients);
    AddContributionsToLhsMatrix(rLeftHandSideMatrix, conductivity_matrix, capacity_matrix,
                                rCurrentProcessInfo[DT_TEMPERATURE_COEFFICIENT]);
    AddContributionsToRhsVector(rRightHandSideVector, conductivity_matrix, capacity_matrix);

    KRATOS_CATCH("")
}

template <unsigned int TDim, unsigned int TNumNodes>
GeometryData::IntegrationMethod TransientThermalElement<TDim, TNumNodes>::GetIntegrationMethod() const
{
    switch (this->GetGeometry().GetGeometryOrderType()) {
        using enum GeometryData::KratosGeometryOrderType;
        using enum GeometryData::KratosGeometryType;
        using enum GeometryData::IntegrationMethod;
    case Kratos_Cubic_Order:
        return this->GetGeometry().GetGeometryType() == Kratos_Triangle2D10 ? GI_GAUSS_4 : GI_GAUSS_3;
    case Kratos_Quartic_Order:
        return GI_GAUSS_5;
    default:
        return GI_GAUSS_2;
    }
}

template <unsigned int TDim, unsigned int TNumNodes>
int TransientThermalElement<TDim, TNumNodes>::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const auto element_Id = this->Id();
    CheckUtilities::CheckDomainSize(GetGeometry().DomainSize(), element_Id);

    CheckUtilities::CheckHasNodalSolutionStepData(
        GetGeometry(), {std::cref(TEMPERATURE), std::cref(DT_TEMPERATURE)});
    CheckUtilities::CheckHasDofs(GetGeometry(), {std::cref(TEMPERATURE)});

    const auto&           r_properties = this->GetProperties();
    const CheckProperties check_properties(r_properties, "properties", element_Id,
                                           CheckProperties::Bounds::AllInclusive);
    check_properties.Check(DENSITY_WATER);
    constexpr auto max_value = 1.0;
    check_properties.Check(POROSITY, max_value);
    check_properties.Check(DENSITY_SOLID);
    check_properties.Check(SPECIFIC_HEAT_CAPACITY_WATER);
    check_properties.Check(SPECIFIC_HEAT_CAPACITY_SOLID);
    check_properties.SingleUseBounds(CheckProperties::Bounds::AllExclusive).Check(THERMAL_CONDUCTIVITY_WATER);
    check_properties.SingleUseBounds(CheckProperties::Bounds::AllExclusive).Check(THERMAL_CONDUCTIVITY_SOLID_XX);
    const auto local_space_dimension = this->GetGeometry().LocalSpaceDimension();
    if (local_space_dimension > 1) {
        check_properties.SingleUseBounds(CheckProperties::Bounds::AllExclusive).Check(THERMAL_CONDUCTIVITY_SOLID_YY);
        check_properties.Check(THERMAL_CONDUCTIVITY_SOLID_XY);
    }
    if (local_space_dimension > 2) {
        check_properties.SingleUseBounds(CheckProperties::Bounds::AllExclusive).Check(THERMAL_CONDUCTIVITY_SOLID_ZZ);
        check_properties.Check(THERMAL_CONDUCTIVITY_SOLID_YZ);
        check_properties.Check(THERMAL_CONDUCTIVITY_SOLID_XZ);
    }

    if constexpr (TDim == 2) CheckUtilities::CheckForNonZeroZCoordinateIn2D(GetGeometry());

    if (HasHeatAdvection()) {
        KRATOS_ERROR_IF(GetGeometry().LocalSpaceDimension() != TDim) << "The heat advection is not available in line elements. Element " << element_Id << std::endl;
        CheckUtilities::CheckHasNodalSolutionStepData(GetGeometry(), {std::cref(WATER_PRESSURE), std::cref(VOLUME_ACCELERATION)});
        check_properties.SingleUseBounds(CheckProperties::Bounds::AllExclusive).Check(DYNAMIC_VISCOSITY);
        check_properties.CheckPermeabilityProperties(TDim);
    }

    // Other laws need the water pressure
    if (!GetGeometry()[0].SolutionStepsDataHas(WATER_PRESSURE)) check_properties.CheckAvailabilityAndEquality(RETENTION_LAW, "SaturatedLaw");

    return RetentionLawFactory::Clone(r_properties)->Check(r_properties, rCurrentProcessInfo);
    KRATOS_CATCH("")
}

template <unsigned int TDim, unsigned int TNumNodes>
std::unique_ptr<IntegrationCoefficientModifier> TransientThermalElement<TDim, TNumNodes>::CloneIntegrationCoefficientModifier() const
{
    return mIntegrationCoefficientsCalculator.CloneModifier();
}

template <unsigned int TDim, unsigned int TNumNodes>
void TransientThermalElement<TDim, TNumNodes>::AddContributionsToLhsMatrix(
    MatrixType&                                        rLeftHandSideMatrix,
    const BoundedMatrix<double, TNumNodes, TNumNodes>& rConductivityMatrix,
    const BoundedMatrix<double, TNumNodes, TNumNodes>& rCapacityMatrix,
    double                                             DtTemperatureCoefficient)
{
    rLeftHandSideMatrix = rConductivityMatrix;
    rLeftHandSideMatrix += (DtTemperatureCoefficient * rCapacityMatrix);
}

template <unsigned int TDim, unsigned int TNumNodes>
void TransientThermalElement<TDim, TNumNodes>::AddContributionsToRhsVector(
    VectorType&                                        rRightHandSideVector,
    const BoundedMatrix<double, TNumNodes, TNumNodes>& rConductivityMatrix,
    const BoundedMatrix<double, TNumNodes, TNumNodes>& rCapacityMatrix) const
{
    const auto capacity_vector     = array_1d<double, TNumNodes>{-prod(
        rCapacityMatrix, VariablesUtilities::GetNodalValues<TNumNodes>(this->GetGeometry(), DT_TEMPERATURE))};
    rRightHandSideVector           = capacity_vector;
    const auto conductivity_vector = array_1d<double, TNumNodes>{-prod(
        rConductivityMatrix, VariablesUtilities::GetNodalValues<TNumNodes>(this->GetGeometry(), TEMPERATURE))};
    rRightHandSideVector += conductivity_vector;
}

template <unsigned int TDim, unsigned int TNumNodes>
BoundedMatrix<double, TNumNodes, TNumNodes> TransientThermalElement<TDim, TNumNodes>::CalculateConductivityMatrix(
    const GeometryType::ShapeFunctionsGradientsType& rShapeFunctionGradients, const Vector& rIntegrationCoefficients) const
{
    const auto law                 = CreateThermalLaw();
    const auto saturations         = CalculateSaturations();

    auto result = BoundedMatrix<double, TNumNodes, TNumNodes>{ZeroMatrix{TNumNodes, TNumNodes}};
    for (unsigned int integration_point_index = 0;
         integration_point_index < GetGeometry().IntegrationPointsNumber(GetIntegrationMethod());
         ++integration_point_index) {
        const Matrix constitutive_matrix =
            law->CalculateThermalDispersionMatrix(GetProperties(), saturations[integration_point_index]);
        // LocalSpaceDimension x TNumNodes, which is smaller than TDim x TNumNodes for the line elements
        const Matrix Temp =
            prod(constitutive_matrix, trans(rShapeFunctionGradients[integration_point_index]));
        result += prod(rShapeFunctionGradients[integration_point_index], Temp) *
                  rIntegrationCoefficients[integration_point_index];
    }

    return result;
}

template <unsigned int TDim, unsigned int TNumNodes>
BoundedMatrix<double, TNumNodes, TNumNodes> TransientThermalElement<TDim, TNumNodes>::CalculateCapacityMatrix(
    const Vector& rIntegrationCoefficients) const
{
    const auto& r_properties = GetProperties();
    const auto  saturations  = CalculateSaturations();
    const auto  c_water = r_properties[POROSITY] * r_properties[DENSITY_WATER] * r_properties[SPECIFIC_HEAT_CAPACITY_WATER];
    const auto c_solid = (1.0 - r_properties[POROSITY]) * r_properties[DENSITY_SOLID] *
                         r_properties[SPECIFIC_HEAT_CAPACITY_SOLID];

    auto result = BoundedMatrix<double, TNumNodes, TNumNodes>{ZeroMatrix{TNumNodes, TNumNodes}};
    const auto& r_N_container = GetGeometry().ShapeFunctionsValues(GetIntegrationMethod());
    for (unsigned int integration_point_index = 0;
         integration_point_index < GetGeometry().IntegrationPointsNumber(GetIntegrationMethod());
         ++integration_point_index) {
        const auto N = Vector{row(r_N_container, integration_point_index)};
        result += (saturations[integration_point_index] * c_water + c_solid) * outer_prod(N, N) * rIntegrationCoefficients[integration_point_index];
    }

    return result;
}

template <unsigned int TDim, unsigned int TNumNodes>
Vector TransientThermalElement<TDim, TNumNodes>::CalculateSaturations() const
{
    const auto&              r_geometry   = GetGeometry();
    const auto&              r_N          = r_geometry.ShapeFunctionsValues(GetIntegrationMethod());
    const bool               has_pressure = r_geometry[0].SolutionStepsDataHas(WATER_PRESSURE);
    RetentionLaw::Parameters parameters(GetProperties());
    const auto               retention_law = RetentionLawFactory::Clone(GetProperties());
    Vector                   result(r_N.size1());
    for (unsigned int point = 0; point < result.size(); ++point) {
        if (has_pressure) {
            double pressure = 0.0;
            for (unsigned int i = 0; i < TNumNodes; ++i) pressure += r_N(point, i) * r_geometry[i].FastGetSolutionStepValue(WATER_PRESSURE);
            parameters.SetFluidPressure(pressure);
        }
        result[point] = retention_law->CalculateSaturation(parameters);
    }
    return result;
}

template <unsigned int TDim, unsigned int TNumNodes>
bool TransientThermalElement<TDim, TNumNodes>::HasHeatAdvection() const
{
    return GetProperties().Has(CONSIDER_HEAT_ADVECTION) && GetProperties()[CONSIDER_HEAT_ADVECTION];
}

template <unsigned int TDim, unsigned int TNumNodes>
void TransientThermalElement<TDim, TNumNodes>::AddAdvection(BoundedMatrix<double, TNumNodes, TNumNodes>& rConductivityMatrix,
                                                            BoundedMatrix<double, TNumNodes, TNumNodes>& rCapacityMatrix,
                                                            const GeometryType::ShapeFunctionsGradientsType& rShapeFunctionGradients,
                                                            const Vector& rIntegrationCoefficients) const
{
    const auto& r_geometry    = GetGeometry();
    const auto& r_properties  = GetProperties();
    const auto& r_N_container = r_geometry.ShapeFunctionsValues(GetIntegrationMethod());
    const Matrix permeability = GeoElementUtilities::FillPermeabilityMatrix(r_properties, TDim);
    const auto   law          = CreateThermalLaw();
    const auto   retention_law = RetentionLawFactory::Clone(r_properties);
    const auto   saturations  = CalculateSaturations();
    const double heat_of_water = r_properties[DENSITY_WATER] * r_properties[SPECIFIC_HEAT_CAPACITY_WATER];
    const bool   has_viscosity_table = r_properties.HasTable(TEMPERATURE, DYNAMIC_VISCOSITY);
    RetentionLaw::Parameters parameters(r_properties);

    for (unsigned int point = 0; point < r_N_container.size1(); ++point) {
        const auto& r_gradients = rShapeFunctionGradients[point];
        double      pressure = 0.0, temperature = 0.0;
        Vector      driving_force = ZeroVector(TDim);
        for (unsigned int i = 0; i < TNumNodes; ++i) {
            const double nodal_pressure = r_geometry[i].FastGetSolutionStepValue(WATER_PRESSURE);
            const auto&  r_acceleration = r_geometry[i].FastGetSolutionStepValue(VOLUME_ACCELERATION);
            pressure += r_N_container(point, i) * nodal_pressure;
            temperature += r_N_container(point, i) * r_geometry[i].FastGetSolutionStepValue(TEMPERATURE);
            for (unsigned int d = 0; d < TDim; ++d) {
                driving_force[d] += r_gradients(i, d) * nodal_pressure + PORE_PRESSURE_SIGN_FACTOR * r_properties[DENSITY_WATER] * r_N_container(point, i) * r_acceleration[d];
            }
        }
        parameters.SetFluidPressure(pressure);
        const double viscosity = has_viscosity_table ? r_properties.GetTable(TEMPERATURE, DYNAMIC_VISCOSITY).GetValue(temperature) : r_properties[DYNAMIC_VISCOSITY];
        // Heat that the water carries by unit of area, time and temperature
        const Vector velocity = PORE_PRESSURE_SIGN_FACTOR * heat_of_water * retention_law->CalculateRelativePermeability(parameters) / viscosity * prod(permeability, driving_force);
        const double norm     = norm_2(velocity);
        if (norm <= std::numeric_limits<double>::min()) continue;

        const Vector projected_gradients = prod(r_gradients, velocity);
        const Matrix conductivity        = law->CalculateThermalDispersionMatrix(r_properties, saturations[point]);
        const double streamline_conductivity = inner_prod(velocity, prod(conductivity, velocity)) / (norm * norm);
        const double size   = 2.0 * norm / norm_1(projected_gradients);
        const double peclet = 0.5 * norm * size / streamline_conductivity;
        // coth(x) - 1 / x, that loses its digits with small numbers
        const double upwind = peclet < 1.0e-3 ? peclet / 3.0 : 1.0 / std::tanh(peclet) - 1.0 / peclet;
        const double tau    = 0.5 * size / norm * upwind;
        const double capacity = r_properties[POROSITY] * saturations[point] * heat_of_water + (1.0 - r_properties[POROSITY]) * r_properties[DENSITY_SOLID] * r_properties[SPECIFIC_HEAT_CAPACITY_SOLID];
        for (unsigned int i = 0; i < TNumNodes; ++i) {
            for (unsigned int j = 0; j < TNumNodes; ++j) {
                rConductivityMatrix(i, j) += rIntegrationCoefficients[point] * (r_N_container(point, i) + tau * projected_gradients[i]) * projected_gradients[j];
                rCapacityMatrix(i, j) += rIntegrationCoefficients[point] * tau * projected_gradients[i] * capacity * r_N_container(point, j);
            }
        }
    }
}

template <unsigned int TDim, unsigned int TNumNodes>
std::unique_ptr<GeoThermalLaw> TransientThermalElement<TDim, TNumNodes>::CreateThermalLaw() const
{
    const std::size_t              number_of_dimensions = GetGeometry().LocalSpaceDimension();
    std::unique_ptr<GeoThermalLaw> law;

    if (GetProperties().Has(THERMAL_LAW_NAME)) {
        const std::string& rThermalLawName = GetProperties()[THERMAL_LAW_NAME];
        if (rThermalLawName == "GeoThermalDispersionLaw") {
            law = std::make_unique<GeoThermalDispersionLaw>(number_of_dimensions);
        } else if (rThermalLawName == "GeoThermalFilterLaw") {
            law = std::make_unique<GeoThermalFilterLaw>();
        } else {
            KRATOS_ERROR << "Undefined THERMAL_LAW_NAME! " << rThermalLawName << std::endl;
        }
    } else {
        law = std::make_unique<GeoThermalDispersionLaw>(number_of_dimensions);
    }
    return law;
}

template <unsigned int TDim, unsigned int TNumNodes>
Element::DofsVectorType TransientThermalElement<TDim, TNumNodes>::GetDofs() const
{
    return Geo::DofUtilities::ExtractDofsFromNodes(GetGeometry(), TEMPERATURE);
}

template <unsigned int TDim, unsigned int TNumNodes>
void TransientThermalElement<TDim, TNumNodes>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Element)
    rSerializer.save("IntegrationCoefficientsCalculator", mIntegrationCoefficientsCalculator);
}

template <unsigned int TDim, unsigned int TNumNodes>
void TransientThermalElement<TDim, TNumNodes>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Element)
    rSerializer.load("IntegrationCoefficientsCalculator", mIntegrationCoefficientsCalculator);
}

template class TransientThermalElement<2, 2>;
template class TransientThermalElement<2, 3>;
template class TransientThermalElement<2, 4>;
template class TransientThermalElement<2, 5>;
template class TransientThermalElement<2, 6>;
template class TransientThermalElement<2, 8>;
template class TransientThermalElement<2, 9>;
template class TransientThermalElement<2, 10>;
template class TransientThermalElement<2, 15>;
template class TransientThermalElement<3, 2>;
template class TransientThermalElement<3, 3>;
template class TransientThermalElement<3, 4>;
template class TransientThermalElement<3, 8>;
template class TransientThermalElement<3, 10>;
template class TransientThermalElement<3, 20>;
template class TransientThermalElement<3, 27>;

} // Namespace Kratos
