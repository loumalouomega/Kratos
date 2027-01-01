//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//


// Project includes
#include "includes/checks.h"
#include "utilities/geometry_utilities.h"
#include "utilities/math_utils.h"

// Application includes
#include "custom_elements/fracture_elements/phase_field_damage_element.h"
#include "custom_utilities/phase_field_model.h"

namespace Kratos
{

void PhaseFieldDamageElement::Initialize(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    if (rCurrentProcessInfo[IS_RESTARTED]) return;
    mIntegrationMethod = GetGeometry().GetDefaultIntegrationMethod();
    if (GetProperties().Has(INTEGRATION_ORDER)) {
        const int order = GetProperties()[INTEGRATION_ORDER];
        if (order >= 1 && order <= 5) mIntegrationMethod = static_cast<IntegrationMethod>(static_cast<int>(IntegrationMethod::GI_GAUSS_1) + order - 1);
    }
    const std::size_t number_of_points = GetGeometry().IntegrationPointsNumber(mIntegrationMethod);
    if (mDrivingEnergy.size() != number_of_points) mDrivingEnergy = ZeroVector(number_of_points);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void PhaseFieldDamageElement::EquationIdVector(
    EquationIdVectorType& rResult,
    const ProcessInfo& rCurrentProcessInfo) const
{
    const auto& r_geometry = GetGeometry();
    rResult.resize(r_geometry.size());
    for (std::size_t i = 0; i < r_geometry.size(); ++i) rResult[i] = r_geometry[i].GetDof(CRACK_PHASE_FIELD).EquationId();
}

/***********************************************************************************/
/***********************************************************************************/

void PhaseFieldDamageElement::GetDofList(
    DofsVectorType& rElementalDofList,
    const ProcessInfo& rCurrentProcessInfo) const
{
    const auto& r_geometry = GetGeometry();
    rElementalDofList.resize(r_geometry.size());
    for (std::size_t i = 0; i < r_geometry.size(); ++i) rElementalDofList[i] = r_geometry[i].pGetDof(CRACK_PHASE_FIELD);
}

/***********************************************************************************/
/***********************************************************************************/

void PhaseFieldDamageElement::GetValuesVector(
    Vector& rValues,
    int Step) const
{
    const auto& r_geometry = GetGeometry();
    if (rValues.size() != r_geometry.size()) rValues.resize(r_geometry.size(), false);
    for (std::size_t i = 0; i < r_geometry.size(); ++i) rValues[i] = r_geometry[i].FastGetSolutionStepValue(CRACK_PHASE_FIELD, Step);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TFunction>
void PhaseFieldDamageElement::ForEachPoint(TFunction&& rFunction) const
{
    const auto& r_geometry = GetGeometry();
    const auto& r_points = r_geometry.IntegrationPoints(mIntegrationMethod);
    const Matrix& r_shape_functions = r_geometry.ShapeFunctionsValues(mIntegrationMethod);
    const auto& r_local_gradients = r_geometry.ShapeFunctionsLocalGradients(mIntegrationMethod);
    const double thickness = r_geometry.WorkingSpaceDimension() == 2 && GetProperties().Has(THICKNESS) ? GetProperties()[THICKNESS] : 1.0;

    Matrix jacobian, inverse, gradients;
    for (std::size_t g = 0; g < r_points.size(); ++g) {
        // In the initial configuration, as the small displacement elements
        GeometryUtils::JacobianOnInitialConfiguration(r_geometry, r_points[g], jacobian);
        double determinant;
        MathUtils<double>::InvertMatrix(jacobian, inverse, determinant);
        if (gradients.size1() != r_geometry.size() || gradients.size2() != inverse.size2()) gradients.resize(r_geometry.size(), inverse.size2(), false);
        noalias(gradients) = prod(r_local_gradients[g], inverse);
        const Vector shape_functions = row(r_shape_functions, g);
        rFunction(g, r_points[g].Weight() * determinant * thickness, shape_functions, gradients);
    }
}

/***********************************************************************************/
/***********************************************************************************/

void PhaseFieldDamageElement::CalculateAll(
    Matrix* pLeftHandSide,
    Vector* pRightHandSide,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const std::size_t size = GetGeometry().size();
    if (pLeftHandSide) {
        if (pLeftHandSide->size1() != size || pLeftHandSide->size2() != size) pLeftHandSide->resize(size, size, false);
        noalias(*pLeftHandSide) = ZeroMatrix(size, size);
    }
    if (pRightHandSide) {
        if (pRightHandSide->size() != size) pRightHandSide->resize(size, false);
        noalias(*pRightHandSide) = ZeroVector(size);
    }

    const Properties& r_properties = GetProperties();
    const PhaseFieldModel model(r_properties);
    const double length_scale = model.GetLengthScale(), surface_factor = model.GetSurfaceFactor();
    const double delta_time = rCurrentProcessInfo[DELTA_TIME];
    const double viscosity = r_properties.Has(PHASE_FIELD_VISCOSITY) && delta_time > 0.0 ? r_properties[PHASE_FIELD_VISCOSITY] / delta_time : 0.0;

    Vector values, old_values;
    GetValuesVector(values);
    if (viscosity > 0.0) GetValuesVector(old_values, 1);

    ForEachPoint([&](const std::size_t Point, const double Weight, const Vector& rN, const Matrix& rDN_DX) {
        const double phase_field = inner_prod(rN, values);
        const auto degradation = model.CalculateDegradation(phase_field), geometric = model.CalculateGeometricFunction(phase_field);
        const double diffusion = 2.0 * surface_factor * length_scale;
        if (pRightHandSide) {
            double source = degradation.FirstDerivative * mDrivingEnergy[Point] + surface_factor * geometric.FirstDerivative / length_scale;
            if (viscosity > 0.0) source += viscosity * (phase_field - inner_prod(rN, old_values));
            const Vector gradient = prod(trans(rDN_DX), values);
            noalias(*pRightHandSide) -= Weight * (source * rN + diffusion * prod(rDN_DX, gradient));
        }
        if (pLeftHandSide) {
            // With PF_CZM it can be negative for a given energy, because a(d) is concave. d = 1 is also a root of the equation then, without physical meaning, and with a small coefficient the iterations
            // jump to it. With a limit of the order of the concave part they go to the solution from below, although there are more of them
            const double reaction = std::max(degradation.SecondDerivative * mDrivingEnergy[Point] + surface_factor * geometric.SecondDerivative / length_scale + viscosity,
                model.IsLinear() ? 0.0 : surface_factor / length_scale);
            noalias(*pLeftHandSide) += Weight * (reaction * outer_prod(rN, rN) + diffusion * prod(rDN_DX, trans(rDN_DX)));
        }
    });

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void PhaseFieldDamageElement::SetValuesOnIntegrationPoints(
    const Variable<double>& rVariable,
    const std::vector<double>& rValues,
    const ProcessInfo& rCurrentProcessInfo)
{
    if (rVariable == CRACK_DRIVING_ENERGY) {
        KRATOS_ERROR_IF(rValues.size() != GetGeometry().IntegrationPointsNumber(mIntegrationMethod)) << Info() << " has " << GetGeometry().IntegrationPointsNumber(mIntegrationMethod)
            << " integration points, and not " << rValues.size() << "." << std::endl;
        if (mDrivingEnergy.size() != rValues.size()) mDrivingEnergy.resize(rValues.size(), false);
        std::copy(rValues.begin(), rValues.end(), mDrivingEnergy.begin());
    }
}

/***********************************************************************************/
/***********************************************************************************/

void PhaseFieldDamageElement::CalculateOnIntegrationPoints(
    const Variable<double>& rVariable,
    std::vector<double>& rOutput,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    rOutput.assign(GetGeometry().IntegrationPointsNumber(mIntegrationMethod), 0.0);
    if (rVariable == CRACK_DRIVING_ENERGY) {
        std::copy(mDrivingEnergy.begin(), mDrivingEnergy.end(), rOutput.begin());
        return;
    }
    const PhaseFieldModel model(GetProperties());
    Vector values;
    GetValuesVector(values);
    ForEachPoint([&](const std::size_t Point, const double Weight, const Vector& rN, const Matrix& rDN_DX) {
        const double phase_field = inner_prod(rN, values);
        if (rVariable == INTEGRATION_WEIGHT) rOutput[Point] = Weight;
        else if (rVariable == CRACK_PHASE_FIELD) rOutput[Point] = phase_field;
        else if (rVariable == CRACK_SURFACE_ENERGY) {
            const Vector gradient = prod(trans(rDN_DX), values);
            rOutput[Point] = model.GetSurfaceFactor() * (model.CalculateGeometricFunction(phase_field).Value / model.GetLengthScale() + model.GetLengthScale() * inner_prod(gradient, gradient));
        }
    });

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

int PhaseFieldDamageElement::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const auto& r_geometry = GetGeometry();
    KRATOS_ERROR_IF(r_geometry.WorkingSpaceDimension() != r_geometry.LocalSpaceDimension()) << Info() << " must be a surface in 2D or a volume in 3D." << std::endl;
    for (const auto& r_node : r_geometry) {
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(CRACK_PHASE_FIELD, r_node)
        KRATOS_CHECK_DOF_IN_NODE(CRACK_PHASE_FIELD, r_node)
    }
    // It checks the properties
    const PhaseFieldModel model(GetProperties());
    KRATOS_ERROR_IF(GetProperties().Has(PHASE_FIELD_VISCOSITY) && GetProperties()[PHASE_FIELD_VISCOSITY] < 0.0) << "PHASE_FIELD_VISCOSITY must not be negative." << std::endl;
    return Element::Check(rCurrentProcessInfo);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void PhaseFieldDamageElement::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Element)
    rSerializer.save("IntegrationMethod", static_cast<int>(mIntegrationMethod));
    rSerializer.save("DrivingEnergy", mDrivingEnergy);
}

void PhaseFieldDamageElement::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Element)
    int method;
    rSerializer.load("IntegrationMethod", method);
    mIntegrationMethod = static_cast<IntegrationMethod>(method);
    rSerializer.load("DrivingEnergy", mDrivingEnergy);
}

} // namespace Kratos
