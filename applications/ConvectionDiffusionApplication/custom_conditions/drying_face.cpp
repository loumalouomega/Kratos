// KRATOS ___ ___  _  ___   __   ___ ___ ___ ___
//       / __/ _ \| \| \ \ / /__|   \_ _| __| __|
//      | (_| (_) | .` |\ V /___| |) | || _|| _|
//       \___\___/|_|\_| \_/    |___/___|_| |_|  APPLICATION
//
//  License: BSD License
//                   Kratos default license: kratos/license.txt
//

// Project includes
#include "includes/checks.h"
#include "includes/convection_diffusion_settings.h"
#include "utilities/integration_utilities.h"

// Application includes
#include "convection_diffusion_application_variables.h"
#include "custom_conditions/drying_face.h"
#include "custom_utilities/nonlinear_diffusion_law.h"

namespace Kratos
{

template<bool TIsAxisymmetric>
Condition::Pointer DryingFace<TIsAxisymmetric>::Create(
    IndexType NewId,
    NodesArrayType const& rNodes,
    PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<DryingFace<TIsAxisymmetric>>(NewId, GetGeometry().Create(rNodes), pProperties);
}

template<bool TIsAxisymmetric>
Condition::Pointer DryingFace<TIsAxisymmetric>::Create(
    IndexType NewId,
    GeometryType::Pointer pGeometry,
    PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<DryingFace<TIsAxisymmetric>>(NewId, pGeometry, pProperties);
}

template<bool TIsAxisymmetric>
void DryingFace<TIsAxisymmetric>::EquationIdVector(
    EquationIdVectorType& rResult,
    const ProcessInfo& rCurrentProcessInfo) const
{
    const auto& r_unknown = rCurrentProcessInfo[CONVECTION_DIFFUSION_SETTINGS]->GetUnknownVariable();
    const auto& r_geometry = GetGeometry();
    rResult.resize(r_geometry.size());
    for (IndexType i = 0; i < r_geometry.size(); ++i) rResult[i] = r_geometry[i].GetDof(r_unknown).EquationId();
}

template<bool TIsAxisymmetric>
void DryingFace<TIsAxisymmetric>::GetDofList(
    DofsVectorType& rConditionalDofList,
    const ProcessInfo& rCurrentProcessInfo) const
{
    const auto& r_unknown = rCurrentProcessInfo[CONVECTION_DIFFUSION_SETTINGS]->GetUnknownVariable();
    const auto& r_geometry = GetGeometry();
    rConditionalDofList.resize(r_geometry.size());
    for (IndexType i = 0; i < r_geometry.size(); ++i) rConditionalDofList[i] = r_geometry[i].pGetDof(r_unknown);
}

template<bool TIsAxisymmetric>
double DryingFace<TIsAxisymmetric>::GetAmbientValue(
    const Variable<double>& rVariable,
    const ProcessInfo& rCurrentProcessInfo) const
{
    const auto& r_properties = GetProperties();
    return r_properties.HasTable(TIME, rVariable) ? r_properties.GetTable(TIME, rVariable).GetValue(rCurrentProcessInfo[TIME]) : r_properties[rVariable];
}

template<bool TIsAxisymmetric>
void DryingFace<TIsAxisymmetric>::CalculateAll(
    MatrixType* pLeftHandSideMatrix,
    VectorType* pRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const auto& r_geometry = GetGeometry();
    const auto& r_properties = GetProperties();
    const auto& r_unknown = rCurrentProcessInfo[CONVECTION_DIFFUSION_SETTINGS]->GetUnknownVariable();
    const SizeType number_of_nodes = r_geometry.size();
    if (pLeftHandSideMatrix != nullptr) {
        if (pLeftHandSideMatrix->size1() != number_of_nodes || pLeftHandSideMatrix->size2() != number_of_nodes) pLeftHandSideMatrix->resize(number_of_nodes, number_of_nodes, false);
        noalias(*pLeftHandSideMatrix) = ZeroMatrix(number_of_nodes, number_of_nodes);
    }
    if (pRightHandSideVector != nullptr) {
        if (pRightHandSideVector->size() != number_of_nodes) pRightHandSideVector->resize(number_of_nodes, false);
        noalias(*pRightHandSideVector) = ZeroVector(number_of_nodes);
    }

    if (!r_properties.Has(DRYING_SURFACE_COEFFICIENT)) return;

    const auto method = IntegrationUtilities::GetIntegrationMethodForExactMassMatrixEvaluation(r_geometry);
    const auto& r_points = r_geometry.IntegrationPoints(method);
    const Matrix& r_functions = r_geometry.ShapeFunctionsValues(method);
    Vector determinants;
    r_geometry.DeterminantOfJacobian(determinants, method);

    const bool uses_humidity = r_properties.Has(AMBIENT_RELATIVE_HUMIDITY) || r_properties.HasTable(TIME, AMBIENT_RELATIVE_HUMIDITY);
    const double ambient = GetAmbientValue(uses_humidity ? AMBIENT_RELATIVE_HUMIDITY : AMBIENT_WATER_CONTENT, rCurrentProcessInfo), coefficient = r_properties[DRYING_SURFACE_COEFFICIENT];
    const bool has_temperature = r_geometry[0].SolutionStepsDataHas(TEMPERATURE);

    for (IndexType point = 0; point < r_points.size(); ++point) {
        double content = 0.0, temperature = has_temperature ? 0.0 : NonlinearDiffusionLaw::GetReferenceTemperature(r_properties), radius = 0.0;
        for (IndexType i = 0; i < number_of_nodes; ++i) {
            content += r_functions(point, i) * r_geometry[i].FastGetSolutionStepValue(r_unknown);
            if (has_temperature) temperature += r_functions(point, i) * r_geometry[i].FastGetSolutionStepValue(TEMPERATURE);
            radius += r_functions(point, i) * r_geometry[i].Y();
        }
        double weight = r_points[point].Weight() * determinants[point];
        if constexpr (TIsAxisymmetric) weight *= 2.0 * Globals::Pi * radius;

        double flux, derivative;
        if (uses_humidity) {
            const auto humidity = NonlinearDiffusionLaw::CalculateHumidity(content, temperature, r_unknown, r_properties);
            flux = coefficient * (humidity.Value - ambient);
            derivative = coefficient * humidity.Derivative;
        } else {
            const double initial = r_properties[INITIAL_WATER_CONTENT];
            KRATOS_ERROR_IF(initial == ambient) << "AMBIENT_WATER_CONTENT is equal to INITIAL_WATER_CONTENT in the condition " << Id() << std::endl;
            const double factor = 0.5 * coefficient / std::pow(initial - ambient, 2);
            flux = factor * (content - ambient) * (2.0 * initial - ambient - content);
            derivative = factor * 2.0 * (initial - content);
        }
        for (IndexType i = 0; i < number_of_nodes; ++i) {
            if (pRightHandSideVector != nullptr) (*pRightHandSideVector)[i] -= weight * r_functions(point, i) * flux;
            if (pLeftHandSideMatrix == nullptr) continue;
            for (IndexType j = 0; j < number_of_nodes; ++j) (*pLeftHandSideMatrix)(i, j) += weight * r_functions(point, i) * derivative * r_functions(point, j);
        }
    }

    KRATOS_CATCH("")
}

template<bool TIsAxisymmetric>
void DryingFace<TIsAxisymmetric>::CalculateLocalSystem(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(&rLeftHandSideMatrix, &rRightHandSideVector, rCurrentProcessInfo);
}

template<bool TIsAxisymmetric>
void DryingFace<TIsAxisymmetric>::CalculateLeftHandSide(
    MatrixType& rLeftHandSideMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(&rLeftHandSideMatrix, nullptr, rCurrentProcessInfo);
}

template<bool TIsAxisymmetric>
void DryingFace<TIsAxisymmetric>::CalculateRightHandSide(
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(nullptr, &rRightHandSideVector, rCurrentProcessInfo);
}

template<bool TIsAxisymmetric>
int DryingFace<TIsAxisymmetric>::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    KRATOS_ERROR_IF_NOT(rCurrentProcessInfo.Has(CONVECTION_DIFFUSION_SETTINGS)) << "No CONVECTION_DIFFUSION_SETTINGS defined in ProcessInfo." << std::endl;
    const auto& r_unknown = rCurrentProcessInfo[CONVECTION_DIFFUSION_SETTINGS]->GetUnknownVariable();
    for (const auto& r_node : GetGeometry()) {
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(r_unknown, r_node);
        KRATOS_CHECK_DOF_IN_NODE(r_unknown, r_node);
    }
    const auto& r_properties = GetProperties();
    if (!r_properties.Has(DRYING_SURFACE_COEFFICIENT)) return Condition::Check(rCurrentProcessInfo);
    KRATOS_ERROR_IF(r_properties[DRYING_SURFACE_COEFFICIENT] < 0.0) << "DRYING_SURFACE_COEFFICIENT is negative in the properties " << r_properties.Id() << std::endl;
    const auto has = [&](const Variable<double>& rVariable) { return r_properties.Has(rVariable) || r_properties.HasTable(TIME, rVariable); };
    KRATOS_ERROR_IF(has(AMBIENT_RELATIVE_HUMIDITY) == has(AMBIENT_WATER_CONTENT)) << "The properties " << r_properties.Id() << " need AMBIENT_RELATIVE_HUMIDITY or AMBIENT_WATER_CONTENT, and only one of them" << std::endl;
    if (has(AMBIENT_RELATIVE_HUMIDITY)) NonlinearDiffusionLaw::CheckSorptionCurve(r_unknown, r_properties);
    else KRATOS_ERROR_IF_NOT(r_properties.Has(INITIAL_WATER_CONTENT)) << "INITIAL_WATER_CONTENT is necessary in the properties " << r_properties.Id() << std::endl;
    return Condition::Check(rCurrentProcessInfo);

    KRATOS_CATCH("")
}

template class DryingFace<false>;
template class DryingFace<true>;

} // namespace Kratos
