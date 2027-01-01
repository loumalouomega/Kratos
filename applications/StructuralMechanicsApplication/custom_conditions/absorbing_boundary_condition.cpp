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
#include "utilities/atomic_utilities.h"
#include "utilities/math_utils.h"

// Application includes
#include "custom_conditions/absorbing_boundary_condition.h"
#include "custom_utilities/elastic_wave_medium.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

template<class TFunction>
void AbsorbingBoundaryCondition::ForEachPoint(TFunction&& rFunction) const
{
    const GeometryType& r_geometry = GetGeometry();
    const IndexType dimension = r_geometry.WorkingSpaceDimension();
    // Exact for N^T N in the straight sides
    const auto method = r_geometry.PointsNumber() > r_geometry.EdgesNumber() && r_geometry.PointsNumber() > 2 ? GeometryData::IntegrationMethod::GI_GAUSS_3 : GeometryData::IntegrationMethod::GI_GAUSS_2;
    const auto& r_points = r_geometry.IntegrationPoints(method);
    const Matrix& r_N = r_geometry.ShapeFunctionsValues(method);
    const double thickness = dimension == 2 && GetProperties().Has(THICKNESS) ? GetProperties()[THICKNESS] : 1.0;
    for (IndexType point = 0; point < r_points.size(); ++point) {
        const Matrix& r_DN_De = r_geometry.ShapeFunctionLocalGradient(point, method);
        Array3 coordinates = ZeroVector(3), tangents[2] = {ZeroVector(3), ZeroVector(3)};
        for (IndexType i = 0; i < r_geometry.size(); ++i) {
            const Array3& r_position = r_geometry[i].GetInitialPosition().Coordinates();
            noalias(coordinates) += r_N(point, i) * r_position;
            for (IndexType k = 0; k < dimension - 1; ++k) noalias(tangents[k]) += r_DN_De(i, k) * r_position;
        }
        if (dimension == 2) {
            tangents[1] = ZeroVector(3);
            tangents[1][2] = 1.0;
        }
        Array3 normal = MathUtils<double>::CrossProduct(tangents[0], tangents[1]);
        const double area = norm_2(normal);
        normal *= mNormalSign / area;
        rFunction(coordinates, normal, area * r_points[point].Weight() * thickness, row(r_N, point));
    }
}

/***********************************************************************************/
/***********************************************************************************/

void AbsorbingBoundaryCondition::EquationIdVector(
    EquationIdVectorType& rResult,
    const ProcessInfo& rCurrentProcessInfo) const
{
    DofsVectorType dofs;
    GetDofList(dofs, rCurrentProcessInfo);
    rResult.resize(dofs.size());
    for (IndexType i = 0; i < dofs.size(); ++i) rResult[i] = dofs[i]->EquationId();
}

/***********************************************************************************/
/***********************************************************************************/

void AbsorbingBoundaryCondition::GetDofList(
    DofsVectorType& rConditionDofList,
    const ProcessInfo& rCurrentProcessInfo) const
{
    const GeometryType& r_geometry = GetGeometry();
    rConditionDofList.clear();
    for (const auto& r_node : r_geometry) {
        rConditionDofList.push_back(r_node.pGetDof(DISPLACEMENT_X));
        rConditionDofList.push_back(r_node.pGetDof(DISPLACEMENT_Y));
        if (r_geometry.WorkingSpaceDimension() == 3) rConditionDofList.push_back(r_node.pGetDof(DISPLACEMENT_Z));
    }
}

/***********************************************************************************/
/***********************************************************************************/

void AbsorbingBoundaryCondition::GetNodalVector(
    const Variable<Array3>& rVariable,
    Vector& rValues,
    const int Step) const
{
    const GeometryType& r_geometry = GetGeometry();
    const IndexType dimension = r_geometry.WorkingSpaceDimension();
    if (rValues.size() != r_geometry.size() * dimension) rValues.resize(r_geometry.size() * dimension, false);
    for (IndexType i = 0; i < r_geometry.size(); ++i) {
        const Array3& r_value = r_geometry[i].FastGetSolutionStepValue(rVariable, Step);
        for (IndexType d = 0; d < dimension; ++d) rValues[i * dimension + d] = r_value[d];
    }
}

void AbsorbingBoundaryCondition::GetValuesVector(Vector& rValues, int Step) const
{
    GetNodalVector(DISPLACEMENT, rValues, Step);
}

void AbsorbingBoundaryCondition::GetFirstDerivativesVector(Vector& rValues, int Step) const
{
    GetNodalVector(VELOCITY, rValues, Step);
}

void AbsorbingBoundaryCondition::GetSecondDerivativesVector(Vector& rValues, int Step) const
{
    GetNodalVector(ACCELERATION, rValues, Step);
}

/***********************************************************************************/
/***********************************************************************************/

double AbsorbingBoundaryCondition::GetSpringThickness() const
{
    if (Has(ABSORBING_BOUNDARY_THICKNESS)) return GetValue(ABSORBING_BOUNDARY_THICKNESS);
    return GetProperties().Has(ABSORBING_BOUNDARY_THICKNESS) ? GetProperties()[ABSORBING_BOUNDARY_THICKNESS] : 0.0;
}

/***********************************************************************************/
/***********************************************************************************/

void AbsorbingBoundaryCondition::CalculateBoundaryMatrix(
    Matrix& rMatrix,
    const double NormalValue,
    const double TangentValue) const
{
    const IndexType number_of_nodes = GetGeometry().size(), dimension = GetGeometry().WorkingSpaceDimension();
    const IndexType size = number_of_nodes * dimension;
    if (rMatrix.size1() != size || rMatrix.size2() != size) rMatrix.resize(size, size, false);
    noalias(rMatrix) = ZeroMatrix(size, size);
    if (NormalValue == 0.0 && TangentValue == 0.0) return;
    ForEachPoint([&](const Array3&, const Array3& rNormal, const double Weight, const Vector& rN) {
        for (IndexType a = 0; a < dimension; ++a) {
            for (IndexType b = 0; b < dimension; ++b) {
                const double value = Weight * ((NormalValue - TangentValue) * rNormal[a] * rNormal[b] + (a == b ? TangentValue : 0.0));
                for (IndexType i = 0; i < number_of_nodes; ++i) for (IndexType j = 0; j < number_of_nodes; ++j) rMatrix(i * dimension + a, j * dimension + b) += value * rN[i] * rN[j];
            }
        }
    });
}

/***********************************************************************************/
/***********************************************************************************/

void AbsorbingBoundaryCondition::CalculateLocalSystem(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateLeftHandSide(rLeftHandSideMatrix, rCurrentProcessInfo);
    CalculateRightHandSide(rRightHandSideVector, rCurrentProcessInfo);
}

/***********************************************************************************/
/***********************************************************************************/

void AbsorbingBoundaryCondition::CalculateLeftHandSide(
    MatrixType& rLeftHandSideMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    const double thickness = GetSpringThickness();
    if (thickness > 0.0) {
        const ElasticWaveMedium medium(GetProperties());
        CalculateBoundaryMatrix(rLeftHandSideMatrix, (medium.Lambda + 2.0 * medium.Mu) / thickness, medium.Mu / thickness);
    } else {
        CalculateBoundaryMatrix(rLeftHandSideMatrix, 0.0, 0.0);
    }
}

/***********************************************************************************/
/***********************************************************************************/

void AbsorbingBoundaryCondition::CalculateRightHandSide(
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    const IndexType size = GetGeometry().size() * GetGeometry().WorkingSpaceDimension();
    if (rRightHandSideVector.size() != size) rRightHandSideVector.resize(size, false);
    noalias(rRightHandSideVector) = ZeroVector(size);
    if (GetSpringThickness() > 0.0) {
        Matrix stiffness;
        Vector displacements;
        CalculateLeftHandSide(stiffness, rCurrentProcessInfo);
        GetValuesVector(displacements);
        if (mStaticDisplacements.size() == size) noalias(displacements) -= mStaticDisplacements;
        noalias(rRightHandSideVector) -= prod(stiffness, displacements);
    }
    if (mFreeFieldForces.size() == size) noalias(rRightHandSideVector) += mFreeFieldForces;
    if (mStaticForces.size() == size) noalias(rRightHandSideVector) += mStaticForces;
}

/***********************************************************************************/
/***********************************************************************************/

void AbsorbingBoundaryCondition::CalculateDampingMatrix(
    MatrixType& rDampingMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    const ElasticWaveMedium medium(GetProperties());
    CalculateBoundaryMatrix(rDampingMatrix, medium.Density * medium.PressureVelocity, medium.Density * medium.ShearVelocity);
}

/***********************************************************************************/
/***********************************************************************************/

void AbsorbingBoundaryCondition::AddExplicitContribution(
    const VectorType& rRHS,
    const Variable<VectorType>& rRHSVariable,
    const Variable<Array3>& rDestinationVariable,
    const ProcessInfo& rCurrentProcessInfo)
{
    if (rRHSVariable != RESIDUAL_VECTOR || rDestinationVariable != FORCE_RESIDUAL) return;
    Matrix damping;
    Vector velocities;
    CalculateDampingMatrix(damping, rCurrentProcessInfo);
    // With central differences VELOCITY is one step behind, and MIDDLE_VELOCITY half a step
    GetNodalVector(GetGeometry()[0].SolutionStepsDataHas(MIDDLE_VELOCITY) ? MIDDLE_VELOCITY : VELOCITY, velocities, 0);
    const Vector forces = rRHS - prod(damping, velocities);
    GeometryType& r_geometry = GetGeometry();
    const IndexType dimension = r_geometry.WorkingSpaceDimension();
    for (IndexType i = 0; i < r_geometry.size(); ++i) {
        Array3& r_residual = r_geometry[i].FastGetSolutionStepValue(FORCE_RESIDUAL);
        for (IndexType d = 0; d < dimension; ++d) AtomicAdd(r_residual[d], forces[i * dimension + d]);
    }
}

/***********************************************************************************/
/***********************************************************************************/

void AbsorbingBoundaryCondition::SetFreeField(
    const FreeFieldMotion& rMotion,
    const double Time)
{
    const IndexType number_of_nodes = GetGeometry().size(), dimension = GetGeometry().WorkingSpaceDimension();
    const ElasticWaveMedium medium(GetProperties());
    const double thickness = GetSpringThickness();
    if (mFreeFieldForces.size() != number_of_nodes * dimension) mFreeFieldForces.resize(number_of_nodes * dimension, false);
    noalias(mFreeFieldForces) = ZeroVector(number_of_nodes * dimension);
    ForEachPoint([&](const Array3& rPoint, const Array3& rNormal, const double Weight, const Vector& rN) {
        const auto values = rMotion.Calculate(rPoint, Time);
        double divergence = 0.0;
        for (IndexType d = 0; d < dimension; ++d) divergence += values.Gradient(d, d);
        Array3 traction = medium.Lambda * divergence * rNormal + medium.Mu * (prod(values.Gradient, rNormal) + prod(trans(values.Gradient), rNormal));
        const double normal_velocity = inner_prod(values.Velocity, rNormal);
        traction += medium.Density * (medium.ShearVelocity * values.Velocity + (medium.PressureVelocity - medium.ShearVelocity) * normal_velocity * rNormal);
        if (thickness > 0.0) traction += (medium.Mu * values.Displacement + (medium.Lambda + medium.Mu) * inner_prod(values.Displacement, rNormal) * rNormal) / thickness;
        for (IndexType i = 0; i < number_of_nodes; ++i) for (IndexType d = 0; d < dimension; ++d) mFreeFieldForces[i * dimension + d] += Weight * rN[i] * traction[d];
    });
}

/***********************************************************************************/
/***********************************************************************************/

void AbsorbingBoundaryCondition::SetStaticState(
    const Vector& rDisplacements,
    const Vector& rForces)
{
    const IndexType size = GetGeometry().size() * GetGeometry().WorkingSpaceDimension();
    KRATOS_ERROR_IF(rDisplacements.size() != size || rForces.size() != size) << "The static state needs " << size << " displacements and forces." << std::endl;
    mStaticDisplacements = rDisplacements;
    mStaticForces = rForces;
}

/***********************************************************************************/
/***********************************************************************************/

int AbsorbingBoundaryCondition::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const GeometryType& r_geometry = GetGeometry();
    KRATOS_ERROR_IF(r_geometry.LocalSpaceDimension() + 1 != r_geometry.WorkingSpaceDimension()) << "The geometry of " << Info() << " must be a line in 2D or a surface in 3D." << std::endl;
    ElasticWaveMedium medium(GetProperties());
    for (const auto& r_node : r_geometry) {
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(DISPLACEMENT, r_node)
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_X, r_node)
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_Y, r_node)
    }
    return Condition::Check(rCurrentProcessInfo);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void AbsorbingBoundaryCondition::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Condition)
    rSerializer.save("NormalSign", mNormalSign);
    rSerializer.save("FreeFieldForces", mFreeFieldForces);
    rSerializer.save("StaticDisplacements", mStaticDisplacements);
    rSerializer.save("StaticForces", mStaticForces);
}

void AbsorbingBoundaryCondition::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Condition)
    rSerializer.load("NormalSign", mNormalSign);
    rSerializer.load("FreeFieldForces", mFreeFieldForces);
    rSerializer.load("StaticDisplacements", mStaticDisplacements);
    rSerializer.load("StaticForces", mStaticForces);
}

} // namespace Kratos
