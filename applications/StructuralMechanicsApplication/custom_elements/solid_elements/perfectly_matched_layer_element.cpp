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
#include "custom_elements/solid_elements/perfectly_matched_layer_element.h"
#include "custom_utilities/elastic_wave_medium.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

template<class TFunction>
void PerfectlyMatchedLayerElement::ForEachPoint(TFunction&& rFunction) const
{
    const GeometryType& r_geometry = GetGeometry();
    const auto method = GetIntegrationMethod();
    const auto& r_points = r_geometry.IntegrationPoints(method);
    const Matrix& r_N = r_geometry.ShapeFunctionsValues(method);
    const IndexType dimension = r_geometry.WorkingSpaceDimension();
    const double thickness = dimension == 2 && GetProperties().Has(THICKNESS) ? GetProperties()[THICKNESS] : 1.0;
    Matrix jacobian(dimension, dimension), inverse(dimension, dimension), DN_DX(r_geometry.size(), dimension);
    double determinant;
    for (IndexType point = 0; point < r_points.size(); ++point) {
        const Matrix& r_DN_De = r_geometry.ShapeFunctionLocalGradient(point, method);
        noalias(jacobian) = ZeroMatrix(dimension, dimension);
        for (IndexType i = 0; i < r_geometry.size(); ++i) {
            const Array3& r_position = r_geometry[i].GetInitialPosition().Coordinates();
            for (IndexType a = 0; a < dimension; ++a) for (IndexType b = 0; b < dimension; ++b) jacobian(a, b) += r_position[a] * r_DN_De(i, b);
        }
        MathUtils<double>::InvertMatrix(jacobian, inverse, determinant);
        noalias(DN_DX) = prod(r_DN_De, inverse);
        rFunction(point, determinant * r_points[point].Weight() * thickness, row(r_N, point), DN_DX);
    }
}

/***********************************************************************************/
/***********************************************************************************/

void PerfectlyMatchedLayerElement::Initialize(const ProcessInfo& rCurrentProcessInfo)
{
    if (rCurrentProcessInfo[IS_RESTARTED]) return;
    mStates.assign(GetGeometry().IntegrationPointsNumber(GetIntegrationMethod()), PointState());
}

/***********************************************************************************/
/***********************************************************************************/

void PerfectlyMatchedLayerElement::FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo)
{
    std::vector<PointState> states(mStates.size());
    ForEachPoint([&](const IndexType Point, const double, const Vector& rN, const Matrix& rDN_DX) {
        states[Point] = CalculateState(Point, CalculateStretching(rN), rN, rDN_DX, rCurrentProcessInfo[DELTA_TIME]);
    });
    mStates = std::move(states);
}

/***********************************************************************************/
/***********************************************************************************/

PerfectlyMatchedLayerElement::PointStretching PerfectlyMatchedLayerElement::CalculateStretching(const Vector& rN) const
{
    const GeometryType& r_geometry = GetGeometry();
    PointStretching result;
    for (IndexType d = 0; d < 3; ++d) {
        result.A[d] = 1.0;
        result.B[d] = 0.0;
    }
    for (IndexType i = 0; i < r_geometry.size(); ++i) {
        const Array3 &r_stretching = r_geometry[i].GetValue(PML_STRETCHING), &r_attenuation = r_geometry[i].GetValue(PML_ATTENUATION);
        for (IndexType d = 0; d < r_geometry.WorkingSpaceDimension(); ++d) {
            result.A[d] += rN[i] * r_stretching[d];
            result.B[d] += rN[i] * r_attenuation[d];
        }
    }
    const Array3 &a = result.A, &b = result.B;
    result.Mass = a[0] * a[1] * a[2];
    result.Damping = b[0] * a[1] * a[2] + a[0] * b[1] * a[2] + a[0] * a[1] * b[2];
    result.Stiffness = a[0] * b[1] * b[2] + b[0] * a[1] * b[2] + b[0] * b[1] * a[2];
    result.Integral = b[0] * b[1] * b[2];
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

PerfectlyMatchedLayerElement::PointState PerfectlyMatchedLayerElement::CalculateState(
    const IndexType Point,
    const PointStretching& rStretching,
    const Vector& rN,
    const Matrix& rDN_DX,
    const double DeltaTime) const
{
    const GeometryType& r_geometry = GetGeometry();
    const IndexType dimension = r_geometry.WorkingSpaceDimension();
    const PointState& r_old = mStates[Point];
    const double half = 0.5 * DeltaTime;
    PointState state;
    for (IndexType k = 0; k < r_geometry.size(); ++k) {
        const Array3& r_displacement = r_geometry[k].FastGetSolutionStepValue(DISPLACEMENT);
        for (IndexType i = 0; i < dimension; ++i) {
            state.Displacement[i] += rN[k] * r_displacement[i];
            for (IndexType j = 0; j < dimension; ++j) state.DisplacementGradient(i, j) += r_displacement[i] * rDN_DX(k, j);
        }
    }
    for (IndexType j = 0; j < 3; ++j) {
        const double a = rStretching.A[j], b = half * rStretching.B[j];
        for (IndexType i = 0; i < 3; ++i) state.StretchedGradient(i, j) = ((a - b) * r_old.StretchedGradient(i, j) + state.DisplacementGradient(i, j) - r_old.DisplacementGradient(i, j)) / (a + b);
    }
    const ElasticWaveMedium medium(GetProperties());
    const double volumetric = medium.Lambda * (state.StretchedGradient(0, 0) + state.StretchedGradient(1, 1) + state.StretchedGradient(2, 2));
    noalias(state.Stress) = medium.Mu * (state.StretchedGradient + trans(state.StretchedGradient));
    for (IndexType i = 0; i < dimension; ++i) state.Stress(i, i) += volumetric;
    noalias(state.StressIntegral) = r_old.StressIntegral + half * (r_old.Stress + state.Stress);
    noalias(state.StressSecondIntegral) = r_old.StressSecondIntegral + half * (r_old.StressIntegral + state.StressIntegral);
    noalias(state.DisplacementIntegral) = r_old.DisplacementIntegral + half * (r_old.Displacement + state.Displacement);
    return state;
}

/***********************************************************************************/
/***********************************************************************************/

void PerfectlyMatchedLayerElement::CalculateAll(
    Matrix* pLeftHandSide,
    Vector* pRightHandSide,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const GeometryType& r_geometry = GetGeometry();
    const IndexType number_of_nodes = r_geometry.size(), dimension = r_geometry.WorkingSpaceDimension(), size = number_of_nodes * dimension;
    if (pLeftHandSide) {
        if (pLeftHandSide->size1() != size || pLeftHandSide->size2() != size) pLeftHandSide->resize(size, size, false);
        noalias(*pLeftHandSide) = ZeroMatrix(size, size);
    }
    if (pRightHandSide) {
        if (pRightHandSide->size() != size) pRightHandSide->resize(size, false);
        noalias(*pRightHandSide) = ZeroVector(size);
    }
    const double delta_time = rCurrentProcessInfo[DELTA_TIME], half = 0.5 * delta_time;
    const ElasticWaveMedium medium(GetProperties());

    ForEachPoint([&](const IndexType Point, const double Weight, const Vector& rN, const Matrix& rDN_DX) {
        const auto stretching = CalculateStretching(rN);
        const Array3 &a = stretching.A, &b = stretching.B;
        if (pRightHandSide) {
            const PointState state = CalculateState(Point, stretching, rN, rDN_DX, delta_time);
            // The product of the stretchings of the other directions
            Tensor force;
            for (IndexType j = 0; j < 3; ++j) {
                const IndexType k = (j + 1) % 3, l = (j + 2) % 3;
                for (IndexType i = 0; i < 3; ++i)
                    force(i, j) = a[k] * a[l] * state.Stress(i, j) + (a[k] * b[l] + b[k] * a[l]) * state.StressIntegral(i, j) + b[k] * b[l] * state.StressSecondIntegral(i, j);
            }
            const Array3 inertia = medium.Density * (stretching.Stiffness * state.Displacement + stretching.Integral * state.DisplacementIntegral);
            for (IndexType n = 0; n < number_of_nodes; ++n) {
                for (IndexType i = 0; i < dimension; ++i) {
                    double value = rN[n] * inertia[i];
                    for (IndexType j = 0; j < dimension; ++j) value += rDN_DX(n, j) * force(i, j);
                    (*pRightHandSide)[n * dimension + i] -= Weight * value;
                }
            }
        }
        if (pLeftHandSide) {
            // The derivatives of the gradient are DN_DX / (a + b dt / 2), and the ones of the forces have the product of (a + b dt / 2) in the other directions. So both have the same gradient
            Matrix gradient(number_of_nodes, dimension);
            double product = 1.0;
            for (IndexType j = 0; j < 3; ++j) product *= a[j] + half * b[j];
            for (IndexType n = 0; n < number_of_nodes; ++n) for (IndexType j = 0; j < dimension; ++j) gradient(n, j) = rDN_DX(n, j) / (a[j] + half * b[j]);
            const double inertia = Weight * medium.Density * (stretching.Stiffness + half * stretching.Integral);
            const double factor = Weight * product;
            for (IndexType n = 0; n < number_of_nodes; ++n) {
                for (IndexType m = 0; m < number_of_nodes; ++m) {
                    double laplacian = 0.0;
                    for (IndexType j = 0; j < dimension; ++j) laplacian += gradient(n, j) * gradient(m, j);
                    for (IndexType i = 0; i < dimension; ++i) {
                        for (IndexType j = 0; j < dimension; ++j)
                            (*pLeftHandSide)(n * dimension + i, m * dimension + j) += factor * (medium.Lambda * gradient(n, i) * gradient(m, j) + medium.Mu * gradient(n, j) * gradient(m, i));
                        (*pLeftHandSide)(n * dimension + i, m * dimension + i) += factor * medium.Mu * laplacian + inertia * rN[n] * rN[m];
                    }
                }
            }
        }
    });

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<class TFunction>
void PerfectlyMatchedLayerElement::CalculateInertiaMatrix(
    Matrix& rMatrix,
    TFunction&& Coefficient) const
{
    const IndexType number_of_nodes = GetGeometry().size(), dimension = GetGeometry().WorkingSpaceDimension(), size = number_of_nodes * dimension;
    if (rMatrix.size1() != size || rMatrix.size2() != size) rMatrix.resize(size, size, false);
    noalias(rMatrix) = ZeroMatrix(size, size);
    const double density = GetProperties()[DENSITY];
    ForEachPoint([&](const IndexType, const double Weight, const Vector& rN, const Matrix&) {
        const double coefficient = Weight * density * Coefficient(CalculateStretching(rN));
        for (IndexType n = 0; n < number_of_nodes; ++n) for (IndexType m = 0; m < number_of_nodes; ++m) for (IndexType i = 0; i < dimension; ++i)
            rMatrix(n * dimension + i, m * dimension + i) += coefficient * rN[n] * rN[m];
    });
}

void PerfectlyMatchedLayerElement::CalculateMassMatrix(
    MatrixType& rMassMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateInertiaMatrix(rMassMatrix, [](const PointStretching& rStretching) { return rStretching.Mass; });
}

void PerfectlyMatchedLayerElement::CalculateDampingMatrix(
    MatrixType& rDampingMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateInertiaMatrix(rDampingMatrix, [](const PointStretching& rStretching) { return rStretching.Damping; });
}

/***********************************************************************************/
/***********************************************************************************/

void PerfectlyMatchedLayerElement::AddExplicitContribution(
    const VectorType& rRHSVector,
    const Variable<VectorType>& rRHSVariable,
    const Variable<double>& rDestinationVariable,
    const ProcessInfo& rCurrentProcessInfo)
{
    if (rDestinationVariable != NODAL_MASS) return;
    Matrix mass;
    CalculateMassMatrix(mass, rCurrentProcessInfo);
    GeometryType& r_geometry = GetGeometry();
    const IndexType dimension = r_geometry.WorkingSpaceDimension();
    // Proportional to the diagonal, because the sum of the rows can be negative in the quadratic geometries
    double total = 0.0, diagonal = 0.0;
    for (IndexType n = 0; n < r_geometry.size(); ++n) {
        diagonal += mass(n * dimension, n * dimension);
        for (IndexType m = 0; m < r_geometry.size(); ++m) total += mass(n * dimension, m * dimension);
    }
    for (IndexType n = 0; n < r_geometry.size(); ++n) AtomicAdd(r_geometry[n].GetValue(NODAL_MASS), mass(n * dimension, n * dimension) * total / diagonal);
}

void PerfectlyMatchedLayerElement::AddExplicitContribution(
    const VectorType& rRHSVector,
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
    const Vector forces = rRHSVector - prod(damping, velocities);
    GeometryType& r_geometry = GetGeometry();
    const IndexType dimension = r_geometry.WorkingSpaceDimension();
    for (IndexType n = 0; n < r_geometry.size(); ++n) {
        Array3& r_residual = r_geometry[n].FastGetSolutionStepValue(FORCE_RESIDUAL);
        for (IndexType i = 0; i < dimension; ++i) AtomicAdd(r_residual[i], forces[n * dimension + i]);
    }
}

/***********************************************************************************/
/***********************************************************************************/

void PerfectlyMatchedLayerElement::EquationIdVector(
    EquationIdVectorType& rResult,
    const ProcessInfo& rCurrentProcessInfo) const
{
    DofsVectorType dofs;
    GetDofList(dofs, rCurrentProcessInfo);
    rResult.resize(dofs.size());
    for (IndexType i = 0; i < dofs.size(); ++i) rResult[i] = dofs[i]->EquationId();
}

void PerfectlyMatchedLayerElement::GetDofList(
    DofsVectorType& rElementalDofList,
    const ProcessInfo& rCurrentProcessInfo) const
{
    const GeometryType& r_geometry = GetGeometry();
    rElementalDofList.clear();
    for (const auto& r_node : r_geometry) {
        rElementalDofList.push_back(r_node.pGetDof(DISPLACEMENT_X));
        rElementalDofList.push_back(r_node.pGetDof(DISPLACEMENT_Y));
        if (r_geometry.WorkingSpaceDimension() == 3) rElementalDofList.push_back(r_node.pGetDof(DISPLACEMENT_Z));
    }
}

/***********************************************************************************/
/***********************************************************************************/

void PerfectlyMatchedLayerElement::GetNodalVector(
    const Variable<Array3>& rVariable,
    Vector& rValues,
    const int Step) const
{
    const GeometryType& r_geometry = GetGeometry();
    const IndexType dimension = r_geometry.WorkingSpaceDimension();
    if (rValues.size() != r_geometry.size() * dimension) rValues.resize(r_geometry.size() * dimension, false);
    for (IndexType n = 0; n < r_geometry.size(); ++n) {
        const Array3& r_value = r_geometry[n].FastGetSolutionStepValue(rVariable, Step);
        for (IndexType i = 0; i < dimension; ++i) rValues[n * dimension + i] = r_value[i];
    }
}

void PerfectlyMatchedLayerElement::GetValuesVector(Vector& rValues, int Step) const
{
    GetNodalVector(DISPLACEMENT, rValues, Step);
}

void PerfectlyMatchedLayerElement::GetFirstDerivativesVector(Vector& rValues, int Step) const
{
    GetNodalVector(VELOCITY, rValues, Step);
}

void PerfectlyMatchedLayerElement::GetSecondDerivativesVector(Vector& rValues, int Step) const
{
    GetNodalVector(ACCELERATION, rValues, Step);
}

/***********************************************************************************/
/***********************************************************************************/

int PerfectlyMatchedLayerElement::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const GeometryType& r_geometry = GetGeometry();
    KRATOS_ERROR_IF(r_geometry.LocalSpaceDimension() != r_geometry.WorkingSpaceDimension()) << "The geometry of " << Info() << " must be a solid in 3D or a plane one in 2D." << std::endl;
    ElasticWaveMedium medium(GetProperties());
    for (const auto& r_node : r_geometry) {
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(DISPLACEMENT, r_node)
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(VELOCITY, r_node)
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_X, r_node)
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_Y, r_node)
        KRATOS_ERROR_IF_NOT(r_node.Has(PML_ATTENUATION) && r_node.Has(PML_STRETCHING)) << "The node " << r_node.Id() << " of a perfectly matched layer does not have PML_ATTENUATION and PML_STRETCHING. They come from perfectly_matched_layer_process." << std::endl;
    }
    return Element::Check(rCurrentProcessInfo);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void PerfectlyMatchedLayerElement::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Element)
    rSerializer.save("NumberOfPoints", mStates.size());
    for (const auto& r_state : mStates) {
        rSerializer.save("DisplacementGradient", r_state.DisplacementGradient);
        rSerializer.save("StretchedGradient", r_state.StretchedGradient);
        rSerializer.save("Stress", r_state.Stress);
        rSerializer.save("StressIntegral", r_state.StressIntegral);
        rSerializer.save("StressSecondIntegral", r_state.StressSecondIntegral);
        rSerializer.save("Displacement", r_state.Displacement);
        rSerializer.save("DisplacementIntegral", r_state.DisplacementIntegral);
    }
}

void PerfectlyMatchedLayerElement::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Element)
    std::size_t number_of_points;
    rSerializer.load("NumberOfPoints", number_of_points);
    mStates.resize(number_of_points);
    for (auto& r_state : mStates) {
        rSerializer.load("DisplacementGradient", r_state.DisplacementGradient);
        rSerializer.load("StretchedGradient", r_state.StretchedGradient);
        rSerializer.load("Stress", r_state.Stress);
        rSerializer.load("StressIntegral", r_state.StressIntegral);
        rSerializer.load("StressSecondIntegral", r_state.StressSecondIntegral);
        rSerializer.load("Displacement", r_state.Displacement);
        rSerializer.load("DisplacementIntegral", r_state.DisplacementIntegral);
    }
}

} // namespace Kratos
