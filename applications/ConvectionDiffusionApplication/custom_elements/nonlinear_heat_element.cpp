// KRATOS ___ ___  _  ___   __   ___ ___ ___ ___
//       / __/ _ \| \| \ \ / /__|   \_ _| __| __|
//      | (_| (_) | .` |\ V /___| |) | || _|| _|
//       \___\___/|_|\_| \_/    |___/___|_| |_|  APPLICATION
//
//  License: BSD License
//                   Kratos default license: kratos/license.txt
//

// System includes
#include <array>
#include <cmath>

// Project includes
#include "includes/checks.h"
#include "includes/convection_diffusion_settings.h"
#include "utilities/integration_utilities.h"

// Application includes
#include "convection_diffusion_application_variables.h"
#include "custom_elements/nonlinear_heat_element.h"
#include "custom_utilities/nonlinear_diffusion_law.h"

namespace Kratos
{

template<bool TIsAxisymmetric>
Element::Pointer NonlinearHeatElement<TIsAxisymmetric>::Create(
    IndexType NewId,
    NodesArrayType const& rNodes,
    PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<NonlinearHeatElement<TIsAxisymmetric>>(NewId, GetGeometry().Create(rNodes), pProperties);
}

template<bool TIsAxisymmetric>
Element::Pointer NonlinearHeatElement<TIsAxisymmetric>::Create(
    IndexType NewId,
    GeometryType::Pointer pGeometry,
    PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<NonlinearHeatElement<TIsAxisymmetric>>(NewId, pGeometry, pProperties);
}

template<bool TIsAxisymmetric>
void NonlinearHeatElement<TIsAxisymmetric>::EquationIdVector(
    EquationIdVectorType& rResult,
    const ProcessInfo& rCurrentProcessInfo) const
{
    const auto& r_unknown = rCurrentProcessInfo[CONVECTION_DIFFUSION_SETTINGS]->GetUnknownVariable();
    const auto& r_geometry = GetGeometry();
    rResult.resize(r_geometry.size());
    for (IndexType i = 0; i < r_geometry.size(); ++i) rResult[i] = r_geometry[i].GetDof(r_unknown).EquationId();
}

template<bool TIsAxisymmetric>
void NonlinearHeatElement<TIsAxisymmetric>::GetDofList(
    DofsVectorType& rElementalDofList,
    const ProcessInfo& rCurrentProcessInfo) const
{
    const auto& r_unknown = rCurrentProcessInfo[CONVECTION_DIFFUSION_SETTINGS]->GetUnknownVariable();
    const auto& r_geometry = GetGeometry();
    rElementalDofList.resize(r_geometry.size());
    for (IndexType i = 0; i < r_geometry.size(); ++i) rElementalDofList[i] = r_geometry[i].pGetDof(r_unknown);
}

template<bool TIsAxisymmetric>
GeometryData::IntegrationMethod NonlinearHeatElement<TIsAxisymmetric>::GetIntegrationMethod() const
{
    return IntegrationUtilities::GetIntegrationMethodForExactMassMatrixEvaluation(GetGeometry());
}

template<bool TIsAxisymmetric>
void NonlinearHeatElement<TIsAxisymmetric>::CalculateVolumes(
    Vector& rPointVolumes,
    Vector& rNodalVolumes) const
{
    const auto& r_geometry = GetGeometry();
    const auto method = GetIntegrationMethod();
    const auto& r_points = r_geometry.IntegrationPoints(method);
    const Matrix& r_functions = r_geometry.ShapeFunctionsValues(method);
    r_geometry.DeterminantOfJacobian(rPointVolumes, method);
    if (rNodalVolumes.size() != r_geometry.size()) rNodalVolumes.resize(r_geometry.size(), false);
    noalias(rNodalVolumes) = ZeroVector(r_geometry.size());
    double volume = 0.0;
    for (IndexType point = 0; point < r_points.size(); ++point) {
        rPointVolumes[point] *= r_points[point].Weight();
        if constexpr (TIsAxisymmetric) {
            double radius = 0.0;
            for (IndexType i = 0; i < r_geometry.size(); ++i) radius += r_functions(point, i) * r_geometry[i].Y();
            rPointVolumes[point] *= 2.0 * Globals::Pi * radius;
        }
        volume += rPointVolumes[point];
        for (IndexType i = 0; i < r_geometry.size(); ++i) rNodalVolumes[i] += rPointVolumes[point] * r_functions(point, i) * r_functions(point, i);
    }
    // Lumping with the diagonal of the consistent matrix. It is positive also in the quadratic elements
    rNodalVolumes *= volume / sum(rNodalVolumes);
}

template<bool TIsAxisymmetric>
double NonlinearHeatElement<TIsAxisymmetric>::GetTemperature(
    const Vector& rShapeFunctions,
    const IndexType Step) const
{
    const auto& r_geometry = GetGeometry();
    if (!r_geometry[0].SolutionStepsDataHas(TEMPERATURE)) return NonlinearDiffusionLaw::GetReferenceTemperature(GetProperties());
    double temperature = 0.0;
    for (IndexType i = 0; i < r_geometry.size(); ++i) temperature += rShapeFunctions[i] * r_geometry[i].FastGetSolutionStepValue(TEMPERATURE, Step);
    return temperature;
}

template<bool TIsAxisymmetric>
void NonlinearHeatElement<TIsAxisymmetric>::CalculateAll(
    MatrixType* pLeftHandSideMatrix,
    VectorType* pRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const auto& r_geometry = GetGeometry();
    const auto& r_properties = GetProperties();
    const auto& r_settings = *rCurrentProcessInfo[CONVECTION_DIFFUSION_SETTINGS];
    const auto& r_unknown = r_settings.GetUnknownVariable();
    const auto& r_law = NonlinearDiffusionLaw::Get(r_properties);
    const SizeType number_of_nodes = r_geometry.size(), dimension = r_geometry.WorkingSpaceDimension();
    const bool is_stationary = rCurrentProcessInfo.Has(STATIONARY) && rCurrentProcessInfo[STATIONARY] == 1;
    const double theta = is_stationary ? 1.0 : rCurrentProcessInfo[TIME_INTEGRATION_THETA];
    const double rate = is_stationary ? 0.0 : 1.0 / rCurrentProcessInfo[DELTA_TIME];
    const bool has_source = r_settings.IsDefinedVolumeSourceVariable() && r_geometry[0].SolutionStepsDataHas(r_settings.GetVolumeSourceVariable());
    const bool has_velocity = r_settings.IsDefinedConvectionVariable() && r_geometry[0].SolutionStepsDataHas(r_settings.GetConvectionVariable());

    if (pLeftHandSideMatrix != nullptr) {
        if (pLeftHandSideMatrix->size1() != number_of_nodes || pLeftHandSideMatrix->size2() != number_of_nodes) pLeftHandSideMatrix->resize(number_of_nodes, number_of_nodes, false);
        noalias(*pLeftHandSideMatrix) = ZeroMatrix(number_of_nodes, number_of_nodes);
    }
    if (pRightHandSideVector != nullptr) {
        if (pRightHandSideVector->size() != number_of_nodes) pRightHandSideVector->resize(number_of_nodes, false);
        noalias(*pRightHandSideVector) = ZeroVector(number_of_nodes);
    }

    Vector volumes, nodal_volumes, determinants;
    CalculateVolumes(volumes, nodal_volumes);
    GeometryType::ShapeFunctionsGradientsType gradients;
    r_geometry.ShapeFunctionsIntegrationPointsGradients(gradients, determinants, GetIntegrationMethod());
    const Matrix& r_functions = r_geometry.ShapeFunctionsValues(GetIntegrationMethod());

    // The end of the step and the start, if it is necessary
    const SizeType number_of_steps = is_stationary ? 1 : 2;
    std::array<Vector, 2> unknowns, storages;
    Vector storage_derivatives(number_of_nodes);
    for (IndexType step = 0; step < number_of_steps; ++step) {
        unknowns[step].resize(number_of_nodes, false);
        storages[step].resize(number_of_nodes, false);
        for (IndexType i = 0; i < number_of_nodes; ++i) {
            unknowns[step][i] = r_geometry[i].FastGetSolutionStepValue(r_unknown, step);
            const auto storage = r_law.CalculateStorage(unknowns[step][i], r_unknown, r_properties);
            storages[step][i] = storage.Value;
            if (step == 0) storage_derivatives[i] = storage.Derivative;
        }
    }

    if (!is_stationary) {
        for (IndexType i = 0; i < number_of_nodes; ++i) {
            if (pRightHandSideVector != nullptr) (*pRightHandSideVector)[i] -= nodal_volumes[i] * (storages[0][i] - storages[1][i]) * rate;
            if (pLeftHandSideMatrix != nullptr) (*pLeftHandSideMatrix)(i, i) += nodal_volumes[i] * storage_derivatives[i] * rate;
        }
    }

    Vector functions(number_of_nodes), gradient(dimension), convection(number_of_nodes), velocity(dimension);
    for (IndexType point = 0; point < volumes.size(); ++point) {
        noalias(functions) = row(r_functions, point);
        const Matrix& r_gradients = gradients[point];
        for (IndexType step = 0; step < number_of_steps; ++step) {
            const double factor = (step == 0 ? theta : 1.0 - theta) * volumes[point];
            if (factor == 0.0) continue;

            const double unknown = inner_prod(functions, unknowns[step]);
            noalias(gradient) = prod(trans(r_gradients), unknowns[step]);
            const auto diffusivity = r_law.CalculateDiffusivity(unknown, GetTemperature(functions, step), r_unknown, r_properties);
            double source = 0.0;
            if (has_source) {
                for (IndexType i = 0; i < number_of_nodes; ++i) source += functions[i] * r_geometry[i].FastGetSolutionStepValue(r_settings.GetVolumeSourceVariable(), step);
            }
            if (pRightHandSideVector != nullptr) noalias(*pRightHandSideVector) += factor * (source * functions - diffusivity.Value * prod(r_gradients, gradient));
            if (pLeftHandSideMatrix != nullptr && step == 0) {
                noalias(*pLeftHandSideMatrix) += factor * diffusivity.Value * prod(r_gradients, trans(r_gradients));
                if (diffusivity.Derivative != 0.0) noalias(*pLeftHandSideMatrix) += factor * diffusivity.Derivative * outer_prod(Vector(prod(r_gradients, gradient)), functions);
            }

            if (!has_velocity) continue;
            noalias(velocity) = ZeroVector(dimension);
            for (IndexType i = 0; i < number_of_nodes; ++i) {
                const auto& r_velocity = r_geometry[i].FastGetSolutionStepValue(r_settings.GetConvectionVariable(), step);
                for (IndexType k = 0; k < dimension; ++k) velocity[k] += functions[i] * r_velocity[k];
            }
            const double speed = norm_2(velocity);
            if (speed == 0.0) continue;
            noalias(convection) = prod(r_gradients, velocity);
            const double transport = inner_prod(convection, storages[step]);

            double residual = transport;
            Vector residual_derivatives(number_of_nodes);
            for (IndexType j = 0; j < number_of_nodes; ++j) residual_derivatives[j] = convection[j] * storage_derivatives[j];
            if (pRightHandSideVector != nullptr) noalias(*pRightHandSideVector) -= factor * transport * functions;
            if (pLeftHandSideMatrix != nullptr && step == 0) noalias(*pLeftHandSideMatrix) += factor * outer_prod(functions, residual_derivatives);
            if (step > 0) continue;

            // The test function of the stabilisation is the derivative along the streamline multiplied by a time, the one that gives exact nodal values in one dimension
            double length = 0.0;
            for (IndexType i = 0; i < number_of_nodes; ++i) length += std::abs(convection[i]);
            length = 2.0 * speed / length;
            const double capacity = r_law.CalculateStorage(unknown, r_unknown, r_properties).Derivative;
            const double peclet = 0.5 * capacity * speed * length / diffusivity.Value;
            const double upwind = peclet > 1.0e-3 ? 1.0 / std::tanh(peclet) - 1.0 / peclet : peclet / 3.0;
            const Vector test = 0.5 * length / speed * upwind * convection;
            residual -= source;
            if (!is_stationary) {
                for (IndexType j = 0; j < number_of_nodes; ++j) {
                    residual += functions[j] * (storages[0][j] - storages[1][j]) * rate;
                    residual_derivatives[j] += functions[j] * storage_derivatives[j] * rate;
                }
            }
            if (pRightHandSideVector != nullptr) noalias(*pRightHandSideVector) -= volumes[point] * residual * test;
            if (pLeftHandSideMatrix != nullptr) noalias(*pLeftHandSideMatrix) += volumes[point] * outer_prod(test, residual_derivatives);
        }
    }

    KRATOS_CATCH("")
}

template<bool TIsAxisymmetric>
void NonlinearHeatElement<TIsAxisymmetric>::CalculateLocalSystem(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(&rLeftHandSideMatrix, &rRightHandSideVector, rCurrentProcessInfo);
}

template<bool TIsAxisymmetric>
void NonlinearHeatElement<TIsAxisymmetric>::CalculateLeftHandSide(
    MatrixType& rLeftHandSideMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(&rLeftHandSideMatrix, nullptr, rCurrentProcessInfo);
}

template<bool TIsAxisymmetric>
void NonlinearHeatElement<TIsAxisymmetric>::CalculateRightHandSide(
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(nullptr, &rRightHandSideVector, rCurrentProcessInfo);
}

template<bool TIsAxisymmetric>
void NonlinearHeatElement<TIsAxisymmetric>::Calculate(
    const Variable<double>& rVariable,
    double& rOutput,
    const ProcessInfo& rCurrentProcessInfo)
{
    if (rVariable == ENTHALPY) {
        const auto& r_unknown = rCurrentProcessInfo[CONVECTION_DIFFUSION_SETTINGS]->GetUnknownVariable();
        const auto& r_law = NonlinearDiffusionLaw::Get(GetProperties());
        Vector volumes, nodal_volumes;
        CalculateVolumes(volumes, nodal_volumes);
        rOutput = 0.0;
        for (IndexType i = 0; i < nodal_volumes.size(); ++i) rOutput += nodal_volumes[i] * r_law.CalculateStorage(GetGeometry()[i].FastGetSolutionStepValue(r_unknown), r_unknown, GetProperties()).Value;
    } else {
        Element::Calculate(rVariable, rOutput, rCurrentProcessInfo);
    }
}

template<bool TIsAxisymmetric>
void NonlinearHeatElement<TIsAxisymmetric>::CalculateOnIntegrationPoints(
    const Variable<double>& rVariable,
    std::vector<double>& rOutput,
    const ProcessInfo& rCurrentProcessInfo)
{
    const auto& r_geometry = GetGeometry();
    const auto& r_unknown = rCurrentProcessInfo[CONVECTION_DIFFUSION_SETTINGS]->GetUnknownVariable();
    const auto& r_law = NonlinearDiffusionLaw::Get(GetProperties());
    const Matrix& r_functions = r_geometry.ShapeFunctionsValues(GetIntegrationMethod());
    rOutput.assign(r_functions.size1(), 0.0);
    for (IndexType point = 0; point < rOutput.size(); ++point) {
        const Vector functions = row(r_functions, point);
        double unknown = 0.0;
        for (IndexType i = 0; i < r_geometry.size(); ++i) unknown += functions[i] * r_geometry[i].FastGetSolutionStepValue(r_unknown);
        if (rVariable == ENTHALPY) rOutput[point] = r_law.CalculateStorage(unknown, r_unknown, GetProperties()).Value;
        else if (rVariable == CONDUCTIVITY) rOutput[point] = r_law.CalculateDiffusivity(unknown, GetTemperature(functions, 0), r_unknown, GetProperties()).Value;
        else if (rVariable == RELATIVE_HUMIDITY && NonlinearDiffusionLaw::HasSorptionCurve(r_unknown, GetProperties()))
            rOutput[point] = NonlinearDiffusionLaw::CalculateHumidity(unknown, GetTemperature(functions, 0), r_unknown, GetProperties()).Value;
    }
}

template<bool TIsAxisymmetric>
void NonlinearHeatElement<TIsAxisymmetric>::CalculateOnIntegrationPoints(
    const Variable<array_1d<double, 3>>& rVariable,
    std::vector<array_1d<double, 3>>& rOutput,
    const ProcessInfo& rCurrentProcessInfo)
{
    const auto& r_geometry = GetGeometry();
    const auto& r_unknown = rCurrentProcessInfo[CONVECTION_DIFFUSION_SETTINGS]->GetUnknownVariable();
    Vector determinants;
    GeometryType::ShapeFunctionsGradientsType gradients;
    r_geometry.ShapeFunctionsIntegrationPointsGradients(gradients, determinants, GetIntegrationMethod());
    rOutput.assign(gradients.size(), ZeroVector(3));
    if (rVariable != DIFFUSION_FLUX && rVariable != TEMPERATURE_GRADIENT) return;
    std::vector<double> diffusivities;
    CalculateOnIntegrationPoints(CONDUCTIVITY, diffusivities, rCurrentProcessInfo);
    for (IndexType point = 0; point < rOutput.size(); ++point) {
        for (IndexType i = 0; i < r_geometry.size(); ++i) {
            for (IndexType k = 0; k < gradients[point].size2(); ++k) rOutput[point][k] += gradients[point](i, k) * r_geometry[i].FastGetSolutionStepValue(r_unknown);
        }
        if (rVariable == DIFFUSION_FLUX) rOutput[point] *= -diffusivities[point];
    }
}

template<bool TIsAxisymmetric>
int NonlinearHeatElement<TIsAxisymmetric>::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    KRATOS_ERROR_IF_NOT(rCurrentProcessInfo.Has(CONVECTION_DIFFUSION_SETTINGS)) << "No CONVECTION_DIFFUSION_SETTINGS defined in ProcessInfo." << std::endl;
    const auto& r_settings = *rCurrentProcessInfo[CONVECTION_DIFFUSION_SETTINGS];
    KRATOS_ERROR_IF_NOT(r_settings.IsDefinedUnknownVariable()) << "No Unknown Variable defined in provided CONVECTION_DIFFUSION_SETTINGS." << std::endl;
    const auto& r_unknown = r_settings.GetUnknownVariable();
    for (const auto& r_node : GetGeometry()) {
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(r_unknown, r_node);
        KRATOS_CHECK_DOF_IN_NODE(r_unknown, r_node);
    }
    if constexpr (TIsAxisymmetric) {
        for (const auto& r_node : GetGeometry()) KRATOS_ERROR_IF(r_node.Y() < 0.0) << "The node " << r_node.Id() << " has a negative radius (Y)" << std::endl;
    }
    NonlinearDiffusionLaw::Get(GetProperties()).Check(r_unknown, GetProperties());

    return Element::Check(rCurrentProcessInfo);

    KRATOS_CATCH("")
}

template class NonlinearHeatElement<false>;
template class NonlinearHeatElement<true>;

} // namespace Kratos
