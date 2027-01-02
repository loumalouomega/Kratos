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
#include "utilities/integration_utilities.h"
#include "utilities/math_utils.h"
#include "custom_conditions/rotating_body_load_condition.h"

namespace Kratos
{

Condition::Pointer RotatingBodyLoadCondition::Create(
    IndexType NewId,
    NodesArrayType const& rNodes,
    PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<RotatingBodyLoadCondition>(NewId, GetGeometry().Create(rNodes), pProperties);
}

/***********************************************************************************/
/***********************************************************************************/

Condition::Pointer RotatingBodyLoadCondition::Create(
    IndexType NewId,
    GeometryType::Pointer pGeometry,
    PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<RotatingBodyLoadCondition>(NewId, pGeometry, pProperties);
}

/***********************************************************************************/
/***********************************************************************************/

Condition::Pointer RotatingBodyLoadCondition::Clone(
    IndexType NewId,
    NodesArrayType const& rNodes) const
{
    auto p_condition = Create(NewId, rNodes, pGetProperties());
    p_condition->SetData(GetData());
    p_condition->Set(Flags(*this));
    return p_condition;
}

/***********************************************************************************/
/***********************************************************************************/

void RotatingBodyLoadCondition::CalculateAll(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo,
    const bool CalculateStiffnessMatrixFlag,
    const bool CalculateResidualVectorFlag)
{
    KRATOS_TRY

    const auto& r_geometry = GetGeometry();
    const auto& r_properties = GetProperties();
    const SizeType number_of_nodes = r_geometry.size();
    const SizeType dimension = r_geometry.WorkingSpaceDimension();
    const SizeType size = number_of_nodes * dimension;

    if (CalculateStiffnessMatrixFlag) {
        if (rLeftHandSideMatrix.size1() != size || rLeftHandSideMatrix.size2() != size) rLeftHandSideMatrix.resize(size, size, false);
        noalias(rLeftHandSideMatrix) = ZeroMatrix(size, size);
    }
    if (CalculateResidualVectorFlag) {
        if (rRightHandSideVector.size() != size) rRightHandSideVector.resize(size, false);
        noalias(rRightHandSideVector) = ZeroVector(size);
    }

    const array_1d<double, 3>& r_velocity = GetValue(ANGULAR_VELOCITY);
    const array_1d<double, 3>& r_acceleration = GetValue(ANGULAR_ACCELERATION);
    const array_1d<double, 3>& r_center = GetValue(ROTATION_CENTER);

    // Force per unit of mass = operator * (position - center)
    BoundedMatrix<double, 3, 3> force_operator;
    const double square = inner_prod(r_velocity, r_velocity);
    for (IndexType i = 0; i < 3; ++i) {
        for (IndexType j = 0; j < 3; ++j) force_operator(i, j) = (i == j ? square : 0.0) - r_velocity[i] * r_velocity[j];
    }
    force_operator(0, 1) += r_acceleration[2];
    force_operator(0, 2) -= r_acceleration[1];
    force_operator(1, 0) -= r_acceleration[2];
    force_operator(1, 2) += r_acceleration[0];
    force_operator(2, 0) += r_acceleration[1];
    force_operator(2, 1) -= r_acceleration[0];

    // The mass does not change, so the integral is in the initial configuration. The displacements are added here, because the mesh may not move
    std::vector<array_1d<double, 3>> positions(number_of_nodes);
    for (IndexType i = 0; i < number_of_nodes; ++i) noalias(positions[i]) = r_geometry[i].GetInitialPosition() + r_geometry[i].FastGetSolutionStepValue(DISPLACEMENT) - r_center;

    const double thickness = (dimension == 2 && r_properties.Has(THICKNESS)) ? r_properties[THICKNESS] : 1.0;
    const double density = r_properties[DENSITY] * thickness;
    const auto integration_method = IntegrationUtilities::GetIntegrationMethodForExactMassMatrixEvaluation(r_geometry);
    const auto& r_integration_points = r_geometry.IntegrationPoints(integration_method);
    const Matrix& r_N = r_geometry.ShapeFunctionsValues(integration_method);
    Matrix J0(dimension, dimension);
    for (IndexType point = 0; point < r_integration_points.size(); ++point) {
        GeometryUtils::JacobianOnInitialConfiguration(r_geometry, r_integration_points[point], J0);
        const double mass = density * r_integration_points[point].Weight() * MathUtils<double>::Det(J0);
        if (CalculateResidualVectorFlag) {
            array_1d<double, 3> position = ZeroVector(3);
            for (IndexType i = 0; i < number_of_nodes; ++i) noalias(position) += r_N(point, i) * positions[i];
            const array_1d<double, 3> force = mass * prod(force_operator, position);
            for (IndexType i = 0; i < number_of_nodes; ++i) {
                for (IndexType k = 0; k < dimension; ++k) rRightHandSideVector[i * dimension + k] += r_N(point, i) * force[k];
            }
        }
        if (CalculateStiffnessMatrixFlag) {
            for (IndexType i = 0; i < number_of_nodes; ++i) {
                for (IndexType j = 0; j < number_of_nodes; ++j) {
                    const double factor = mass * r_N(point, i) * r_N(point, j);
                    for (IndexType k = 0; k < dimension; ++k) {
                        for (IndexType l = 0; l < dimension; ++l) rLeftHandSideMatrix(i * dimension + k, j * dimension + l) -= factor * force_operator(k, l);
                    }
                }
            }
        }
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void RotatingBodyLoadCondition::CalculateDampingMatrix(
    MatrixType& rDampingMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    const auto& r_geometry = GetGeometry();
    const auto& r_properties = GetProperties();
    const SizeType number_of_nodes = r_geometry.size();
    const SizeType dimension = r_geometry.WorkingSpaceDimension();
    const SizeType size = number_of_nodes * dimension;
    if (rDampingMatrix.size1() != size || rDampingMatrix.size2() != size) rDampingMatrix.resize(size, size, false);
    noalias(rDampingMatrix) = ZeroMatrix(size, size);

    const array_1d<double, 3>& r_velocity = GetValue(ANGULAR_VELOCITY);
    BoundedMatrix<double, 3, 3> cross_operator = ZeroMatrix(3, 3);
    cross_operator(0, 1) = -r_velocity[2];
    cross_operator(0, 2) = r_velocity[1];
    cross_operator(1, 0) = r_velocity[2];
    cross_operator(1, 2) = -r_velocity[0];
    cross_operator(2, 0) = -r_velocity[1];
    cross_operator(2, 1) = r_velocity[0];

    const double thickness = (dimension == 2 && r_properties.Has(THICKNESS)) ? r_properties[THICKNESS] : 1.0;
    const auto integration_method = IntegrationUtilities::GetIntegrationMethodForExactMassMatrixEvaluation(r_geometry);
    const auto& r_integration_points = r_geometry.IntegrationPoints(integration_method);
    const Matrix& r_N = r_geometry.ShapeFunctionsValues(integration_method);
    Matrix J0(dimension, dimension);
    for (IndexType point = 0; point < r_integration_points.size(); ++point) {
        GeometryUtils::JacobianOnInitialConfiguration(r_geometry, r_integration_points[point], J0);
        const double mass = r_properties[DENSITY] * thickness * r_integration_points[point].Weight() * MathUtils<double>::Det(J0);
        for (IndexType i = 0; i < number_of_nodes; ++i) {
            for (IndexType j = 0; j < number_of_nodes; ++j) {
                const double factor = 2.0 * mass * r_N(point, i) * r_N(point, j);
                for (IndexType k = 0; k < dimension; ++k) {
                    for (IndexType l = 0; l < dimension; ++l) rDampingMatrix(i * dimension + k, j * dimension + l) += factor * cross_operator(k, l);
                }
            }
        }
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

int RotatingBodyLoadCondition::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const auto& r_geometry = GetGeometry();
    KRATOS_ERROR_IF(r_geometry.LocalSpaceDimension() != r_geometry.WorkingSpaceDimension()) << "The condition " << Id()
        << " needs the geometry of a solid. For beams and shells use the load without the change with the displacements." << std::endl;
    KRATOS_ERROR_IF_NOT(GetProperties().Has(DENSITY)) << "DENSITY is not in the properties " << GetProperties().Id() << " of the condition " << Id() << "." << std::endl;
    if (r_geometry.WorkingSpaceDimension() == 2) {
        for (const auto p_variable : {&ANGULAR_VELOCITY, &ANGULAR_ACCELERATION}) {
            const auto& r_value = GetValue(*p_variable);
            KRATOS_ERROR_IF(r_value[0] != 0.0 || r_value[1] != 0.0) << "A plane body can only rotate around Z." << std::endl;
        }
    }
    return BaseLoadCondition::Check(rCurrentProcessInfo);

    KRATOS_CATCH("")
}

} // namespace Kratos
