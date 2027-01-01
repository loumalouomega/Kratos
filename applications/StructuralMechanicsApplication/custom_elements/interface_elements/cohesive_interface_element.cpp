//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//


// System includes
#include <algorithm>

// Project includes
#include "geometries/line_2d_2.h"
#include "geometries/line_2d_3.h"
#include "geometries/quadrilateral_3d_4.h"
#include "geometries/quadrilateral_3d_8.h"
#include "geometries/triangle_3d_3.h"
#include "geometries/triangle_3d_6.h"
#include "includes/checks.h"
#include "includes/variables.h"
#include "utilities/atomic_utilities.h"

// Application includes
#include "custom_elements/interface_elements/cohesive_interface_element.h"
#include "custom_utilities/second_order_dual_number.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

/// The opening depends on the displacements with the vector q: the distance between both sides, and the tangent vectors of the middle surface
struct CohesiveInterfaceElement::Kinematics
{
    static constexpr std::size_t MaximumSize = 9;
    std::size_t Dimension, Size;
    std::array<double, 3> Opening{};                                        /// Sliding and normal opening
    std::array<std::array<double, 3>, 3> Axes{};                            /// The rows are the axes, in the same order
    std::array<std::array<double, MaximumSize>, 3> Gradient{};              /// Derivative of the opening
    std::array<std::array<std::array<double, MaximumSize>, MaximumSize>, 3> Hessian{};
    double Weight = 0.0;                                                    /// With the initial area
    Vector ShapeFunctions;                                                  /// Of all the nodes
    Vector StrainVector, StressVector;
    Matrix ConstitutiveMatrix, DeformationGradient, ShapeFunctionsDerivatives;
};

namespace
{

double InverseSquareRoot(const double Value) { return 1.0 / std::sqrt(Value); }

/// Axes of a surface from its tangent vectors: the tangent ones and the normal
template<class T>
std::array<std::array<T, 3>, 3> CalculateInterfaceAxes(const std::array<std::array<T, 3>, 2>& rTangents, const std::size_t Dimension)
{
    const auto normalize = [](const std::array<T, 3>& rVector) -> std::array<T, 3> {
        const T factor = InverseSquareRoot(rVector[0] * rVector[0] + rVector[1] * rVector[1] + rVector[2] * rVector[2]);
        return {factor * rVector[0], factor * rVector[1], factor * rVector[2]};
    };
    const auto cross = [](const std::array<T, 3>& rA, const std::array<T, 3>& rB) -> std::array<T, 3> {
        return {rA[1] * rB[2] - rA[2] * rB[1], rA[2] * rB[0] - rA[0] * rB[2], rA[0] * rB[1] - rA[1] * rB[0]};
    };
    const std::array<T, 3> first = normalize(rTangents[0]);
    if (Dimension == 2) return {first, {T(-1.0) * first[1], first[0], T(0.0)}, {}};
    const std::array<T, 3> normal = normalize(cross(rTangents[0], rTangents[1]));
    return {first, cross(normal, first), normal};
}

/// Shape functions of a side in given points
template<class TGeometry, class TPointsType>
auto CalculateSideShapeFunctions(const std::size_t NumberOfNodes, const TPointsType& rPoints, std::vector<std::tuple<Vector, Matrix, double>>& rResult)
{
    const TGeometry side{typename TGeometry::PointsArrayType(NumberOfNodes)};
    const Geometry<Node>& geometry = side; // Some of them hide the functions of the base class
    for (const auto& r_point : rPoints) {
        array_1d<double, 3> coordinates = ZeroVector(3);
        coordinates[0] = r_point[0];
        coordinates[1] = r_point[1];
        Vector values;
        Matrix gradients;
        geometry.ShapeFunctionsValues(values, coordinates);
        geometry.ShapeFunctionsLocalGradients(gradients, coordinates);
        rResult.emplace_back(values, gradients, r_point[2]);
    }
}

/// With the local coordinates and the weight of each point
std::vector<std::tuple<Vector, Matrix, double>> CalculateSidePoints(const std::size_t Dimension, const std::size_t NumberOfSideNodes)
{
    using PointsType = std::vector<std::array<double, 3>>;
    std::vector<std::tuple<Vector, Matrix, double>> result;
    if (Dimension == 2) {
        if (NumberOfSideNodes == 2) CalculateSideShapeFunctions<Line2D2<Node>>(2, PointsType{{-1.0, 0.0, 1.0}, {1.0, 0.0, 1.0}}, result);
        else CalculateSideShapeFunctions<Line2D3<Node>>(3, PointsType{{-1.0, 0.0, 1.0 / 3.0}, {1.0, 0.0, 1.0 / 3.0}, {0.0, 0.0, 4.0 / 3.0}}, result);
    } else if (NumberOfSideNodes == 3) {
        CalculateSideShapeFunctions<Triangle3D3<Node>>(3, PointsType{{0.0, 0.0, 1.0 / 6.0}, {1.0, 0.0, 1.0 / 6.0}, {0.0, 1.0, 1.0 / 6.0}}, result);
    } else if (NumberOfSideNodes == 6) {
        constexpr double corner = 1.0 / 40.0, side = 1.0 / 15.0;
        CalculateSideShapeFunctions<Triangle3D6<Node>>(6, PointsType{{0.0, 0.0, corner}, {1.0, 0.0, corner}, {0.0, 1.0, corner}, {0.5, 0.0, side}, {0.5, 0.5, side}, {0.0, 0.5, side}, {1.0 / 3.0, 1.0 / 3.0, 9.0 / 40.0}}, result);
    } else {
        PointsType points{{-1.0, -1.0, 1.0}, {1.0, -1.0, 1.0}, {1.0, 1.0, 1.0}, {-1.0, 1.0, 1.0}};
        if (NumberOfSideNodes == 4) {
            CalculateSideShapeFunctions<Quadrilateral3D4<Node>>(4, points, result);
        } else {
            for (auto& r_point : points) r_point[2] = 1.0 / 9.0;
            for (const auto& r_point : PointsType{{0.0, -1.0, 4.0 / 9.0}, {1.0, 0.0, 4.0 / 9.0}, {0.0, 1.0, 4.0 / 9.0}, {-1.0, 0.0, 4.0 / 9.0}, {0.0, 0.0, 16.0 / 9.0}}) points.push_back(r_point);
            CalculateSideShapeFunctions<Quadrilateral3D8<Node>>(8, points, result);
        }
    }
    return result;
}

} // namespace

/***********************************************************************************/
/***********************************************************************************/

CohesiveInterfaceElement::CohesiveInterfaceElement(
    IndexType NewId,
    GeometryType::Pointer pGeometry,
    PropertiesType::Pointer pProperties,
    const bool HasLargeRotations,
    const bool IsAxisymmetric)
    : BaseType(NewId, pGeometry, pProperties),
      mHasLargeRotations(HasLargeRotations),
      mIsAxisymmetric(IsAxisymmetric)
{
}

CohesiveInterfaceElement::CohesiveInterfaceElement(
    IndexType NewId,
    GeometryType::Pointer pGeometry,
    const bool HasLargeRotations,
    const bool IsAxisymmetric)
    : BaseType(NewId, pGeometry),
      mHasLargeRotations(HasLargeRotations),
      mIsAxisymmetric(IsAxisymmetric)
{
}

Element::Pointer CohesiveInterfaceElement::Create(
    IndexType NewId,
    NodesArrayType const& rThisNodes,
    PropertiesType::Pointer pProperties) const
{
    return Create(NewId, GetGeometry().Create(rThisNodes), pProperties);
}

Element::Pointer CohesiveInterfaceElement::Create(
    IndexType NewId,
    GeometryType::Pointer pGeometry,
    PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<CohesiveInterfaceElement>(NewId, pGeometry, pProperties, mHasLargeRotations, mIsAxisymmetric);
}

Element::Pointer CohesiveInterfaceElement::Clone(
    IndexType NewId,
    NodesArrayType const& rThisNodes) const
{
    auto p_element = Kratos::make_intrusive<CohesiveInterfaceElement>(NewId, GetGeometry().Create(rThisNodes), pGetProperties(), mHasLargeRotations, mIsAxisymmetric);
    p_element->SetData(this->GetData());
    p_element->Set(Flags(*this));
    for (const auto& rp_law : mConstitutiveLaws) p_element->mConstitutiveLaws.push_back(rp_law->Clone());
    return p_element;
}

/***********************************************************************************/
/***********************************************************************************/

const std::vector<CohesiveInterfaceElement::IntegrationPointData>& CohesiveInterfaceElement::GetPoints() const
{
    const auto create = [](const std::size_t Dimension, const std::size_t NumberOfSideNodes) {
        std::vector<IntegrationPointData> points;
        for (const auto& [r_values, r_gradients, weight] : CalculateSidePoints(Dimension, NumberOfSideNodes)) points.push_back({r_values, r_gradients, weight});
        return points;
    };
    static const std::array<std::vector<IntegrationPointData>, 6> points{create(2, 2), create(2, 3), create(3, 3), create(3, 4), create(3, 6), create(3, 8)};
    const std::size_t size = GetNumberOfSideNodes();
    if (GetDimension() == 2) return points[size - 2];
    return points[size < 5 ? size - 1 : size / 2 + 1];
}

/***********************************************************************************/
/***********************************************************************************/

void CohesiveInterfaceElement::CalculateKinematics(
    Kinematics& rKinematics,
    const IntegrationPointData& rPoint,
    const bool ComputeSecondDerivatives) const
{
    const auto& r_geometry = GetGeometry();
    const std::size_t dimension = GetDimension(), number_of_nodes = GetNumberOfSideNodes();
    rKinematics.Dimension = dimension;
    rKinematics.Size = dimension * dimension;

    // The distance between the sides, and the tangent vectors
    std::array<double, 3> initial_distance{}, displacement{};
    std::array<std::array<double, 3>, 2> initial_tangents{}, tangents{};
    double radius = 0.0;
    for (std::size_t i = 0; i < number_of_nodes; ++i) {
        const auto& r_lower = r_geometry[i];
        const auto& r_upper = r_geometry[GetUpperNode(i)];
        const auto& r_lower_displacement = r_lower.FastGetSolutionStepValue(DISPLACEMENT);
        const auto& r_upper_displacement = r_upper.FastGetSolutionStepValue(DISPLACEMENT);
        for (std::size_t k = 0; k < dimension; ++k) {
            const double lower = r_lower.GetInitialPosition()[k], upper = r_upper.GetInitialPosition()[k];
            initial_distance[k] += rPoint.ShapeFunctions[i] * (upper - lower);
            displacement[k] += rPoint.ShapeFunctions[i] * (r_upper_displacement[k] - r_lower_displacement[k]);
            for (std::size_t j = 0; j + 1 < dimension; ++j) {
                initial_tangents[j][k] += 0.5 * rPoint.LocalGradients(i, j) * (upper + lower);
                tangents[j][k] += 0.5 * rPoint.LocalGradients(i, j) * (r_upper_displacement[k] + r_lower_displacement[k]);
            }
        }
        radius += 0.5 * rPoint.ShapeFunctions[i] * (r_lower.X0() + r_upper.X0());
    }

    // The initial area
    double area;
    if (dimension == 2) {
        area = std::hypot(initial_tangents[0][0], initial_tangents[0][1]);
    } else {
        const auto& r_a = initial_tangents[0];
        const auto& r_b = initial_tangents[1];
        area = std::sqrt(std::pow(r_a[1] * r_b[2] - r_a[2] * r_b[1], 2) + std::pow(r_a[2] * r_b[0] - r_a[0] * r_b[2], 2) + std::pow(r_a[0] * r_b[1] - r_a[1] * r_b[0], 2));
    }
    rKinematics.Weight = rPoint.Weight * area;
    if (mIsAxisymmetric) rKinematics.Weight *= 2.0 * Globals::Pi * radius;
    else if (dimension == 2 && GetProperties().Has(THICKNESS)) rKinematics.Weight *= GetProperties()[THICKNESS];

    if (rKinematics.ShapeFunctions.size() != r_geometry.size()) rKinematics.ShapeFunctions.resize(r_geometry.size(), false);
    for (std::size_t i = 0; i < number_of_nodes; ++i) {
        rKinematics.ShapeFunctions[i] = 0.5 * rPoint.ShapeFunctions[i];
        rKinematics.ShapeFunctions[GetUpperNode(i)] = 0.5 * rPoint.ShapeFunctions[i];
    }

    const auto initial_axes = CalculateInterfaceAxes(initial_tangents, dimension);
    if (!mHasLargeRotations) {
        rKinematics.Axes = initial_axes;
        for (std::size_t i = 0; i < dimension; ++i) {
            rKinematics.Opening[i] = 0.0;
            for (std::size_t k = 0; k < dimension; ++k) {
                rKinematics.Opening[i] += initial_axes[i][k] * displacement[k];
                rKinematics.Gradient[i][k] = initial_axes[i][k];
            }
        }
        return;
    }

    using NumberType = SecondOrderDualNumber<Kinematics::MaximumSize>;
    std::array<NumberType, 3> distance;
    std::array<std::array<NumberType, 3>, 2> current_tangents;
    for (std::size_t k = 0; k < dimension; ++k) {
        distance[k] = NumberType::Variable(initial_distance[k] + displacement[k], k);
        for (std::size_t j = 0; j + 1 < dimension; ++j) current_tangents[j][k] = NumberType::Variable(initial_tangents[j][k] + tangents[j][k], (j + 1) * dimension + k);
    }
    const auto axes = CalculateInterfaceAxes(current_tangents, dimension);
    for (std::size_t i = 0; i < dimension; ++i) {
        NumberType opening;
        for (std::size_t k = 0; k < dimension; ++k) {
            opening = opening + axes[i][k] * distance[k];
            opening.Value -= initial_axes[i][k] * initial_distance[k];
            rKinematics.Axes[i][k] = axes[i][k].Value;
        }
        rKinematics.Opening[i] = opening.Value;
        rKinematics.Gradient[i] = opening.Gradient;
        if (ComputeSecondDerivatives) rKinematics.Hessian[i] = opening.Hessian;
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<class TFunction>
void CohesiveInterfaceElement::CallLaw(
    const std::size_t PointNumber,
    const ProcessInfo& rCurrentProcessInfo,
    Kinematics& rKinematics,
    const bool ComputeTangent,
    TFunction&& rFunction) const
{
    const std::size_t size = rKinematics.Dimension;
    if (rKinematics.StrainVector.size() != size) {
        rKinematics.StrainVector.resize(size, false);
        rKinematics.StressVector.resize(size, false);
        rKinematics.ConstitutiveMatrix.resize(size, size, false);
        rKinematics.DeformationGradient = IdentityMatrix(size);
        rKinematics.ShapeFunctionsDerivatives = ZeroMatrix(GetGeometry().size(), size); // Some laws check that it exists
    }
    std::copy(rKinematics.Opening.begin(), rKinematics.Opening.begin() + size, rKinematics.StrainVector.begin());
    rKinematics.StressVector.clear();

    ConstitutiveLaw::Parameters parameters(GetGeometry(), GetProperties(), rCurrentProcessInfo);
    Flags& r_options = parameters.GetOptions();
    r_options.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
    r_options.Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    r_options.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, ComputeTangent);
    parameters.SetStrainVector(rKinematics.StrainVector);
    parameters.SetStressVector(rKinematics.StressVector);
    parameters.SetConstitutiveMatrix(rKinematics.ConstitutiveMatrix);
    parameters.SetShapeFunctionsValues(rKinematics.ShapeFunctions);
    parameters.SetShapeFunctionsDerivatives(rKinematics.ShapeFunctionsDerivatives);
    parameters.SetDeformationGradientF(rKinematics.DeformationGradient);
    parameters.SetDeterminantF(1.0);
    rFunction(*mConstitutiveLaws[PointNumber], parameters);
}

/***********************************************************************************/
/***********************************************************************************/

void CohesiveInterfaceElement::Initialize(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    if (!rCurrentProcessInfo[IS_RESTARTED]) {
        const auto& r_points = GetPoints();
        mConstitutiveLaws.resize(r_points.size());
        KRATOS_ERROR_IF(GetProperties()[CONSTITUTIVE_LAW] == nullptr) << "A constitutive law needs to be specified for the element with ID " << this->Id() << std::endl;
        for (auto& rp_law : mConstitutiveLaws) rp_law = GetProperties()[CONSTITUTIVE_LAW]->Clone();
        ResetConstitutiveLaw();
    }

    KRATOS_CATCH("")
}

void CohesiveInterfaceElement::ResetConstitutiveLaw()
{
    const auto& r_points = GetPoints();
    Kinematics kinematics;
    for (std::size_t i = 0; i < mConstitutiveLaws.size(); ++i) {
        CalculateKinematics(kinematics, r_points[i], false);
        mConstitutiveLaws[i]->InitializeMaterial(GetProperties(), GetGeometry(), kinematics.ShapeFunctions);
    }
}

void CohesiveInterfaceElement::InitializeSolutionStep(const ProcessInfo& rCurrentProcessInfo)
{
    const auto& r_points = GetPoints();
    Kinematics kinematics;
    for (std::size_t i = 0; i < r_points.size(); ++i) {
        if (!mConstitutiveLaws[i]->RequiresInitializeMaterialResponse()) continue;
        CalculateKinematics(kinematics, r_points[i], false);
        CallLaw(i, rCurrentProcessInfo, kinematics, false, [](ConstitutiveLaw& rLaw, ConstitutiveLaw::Parameters& rValues) { rLaw.InitializeMaterialResponseCauchy(rValues); });
    }
}

void CohesiveInterfaceElement::FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo)
{
    const auto& r_points = GetPoints();
    Kinematics kinematics;
    for (std::size_t i = 0; i < r_points.size(); ++i) {
        if (!mConstitutiveLaws[i]->RequiresFinalizeMaterialResponse()) continue;
        CalculateKinematics(kinematics, r_points[i], false);
        CallLaw(i, rCurrentProcessInfo, kinematics, false, [](ConstitutiveLaw& rLaw, ConstitutiveLaw::Parameters& rValues) { rLaw.FinalizeMaterialResponseCauchy(rValues); });
    }
}

/***********************************************************************************/
/***********************************************************************************/

void CohesiveInterfaceElement::EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rCurrentProcessInfo) const
{
    const std::size_t dimension = GetDimension();
    const auto& r_geometry = GetGeometry();
    rResult.resize(r_geometry.size() * dimension);
    const std::array<const Variable<double>*, 3> variables{&DISPLACEMENT_X, &DISPLACEMENT_Y, &DISPLACEMENT_Z};
    for (std::size_t i = 0; i < r_geometry.size(); ++i) {
        const auto position = r_geometry[i].GetDofPosition(DISPLACEMENT_X);
        for (std::size_t k = 0; k < dimension; ++k) rResult[i * dimension + k] = r_geometry[i].GetDof(*variables[k], position + k).EquationId();
    }
}

void CohesiveInterfaceElement::GetDofList(DofsVectorType& rElementalDofList, const ProcessInfo& rCurrentProcessInfo) const
{
    const std::size_t dimension = GetDimension();
    const auto& r_geometry = GetGeometry();
    rElementalDofList.resize(r_geometry.size() * dimension);
    const std::array<const Variable<double>*, 3> variables{&DISPLACEMENT_X, &DISPLACEMENT_Y, &DISPLACEMENT_Z};
    for (std::size_t i = 0; i < r_geometry.size(); ++i) {
        for (std::size_t k = 0; k < dimension; ++k) rElementalDofList[i * dimension + k] = r_geometry[i].pGetDof(*variables[k]);
    }
}

void CohesiveInterfaceElement::GetNodalVector(Vector& rValues, const Variable<array_1d<double, 3>>& rVariable, const int Step) const
{
    const std::size_t dimension = GetDimension();
    const auto& r_geometry = GetGeometry();
    if (rValues.size() != r_geometry.size() * dimension) rValues.resize(r_geometry.size() * dimension, false);
    for (std::size_t i = 0; i < r_geometry.size(); ++i) {
        const auto& r_value = r_geometry[i].FastGetSolutionStepValue(rVariable, Step);
        for (std::size_t k = 0; k < dimension; ++k) rValues[i * dimension + k] = r_value[k];
    }
}

void CohesiveInterfaceElement::GetValuesVector(Vector& rValues, int Step) const { GetNodalVector(rValues, DISPLACEMENT, Step); }

void CohesiveInterfaceElement::GetFirstDerivativesVector(Vector& rValues, int Step) const { GetNodalVector(rValues, VELOCITY, Step); }

void CohesiveInterfaceElement::GetSecondDerivativesVector(Vector& rValues, int Step) const { GetNodalVector(rValues, ACCELERATION, Step); }

/***********************************************************************************/
/***********************************************************************************/

void CohesiveInterfaceElement::CalculateLocalSystem(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(&rLeftHandSideMatrix, &rRightHandSideVector, rCurrentProcessInfo);
}

void CohesiveInterfaceElement::CalculateLeftHandSide(
    MatrixType& rLeftHandSideMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(&rLeftHandSideMatrix, nullptr, rCurrentProcessInfo);
}

void CohesiveInterfaceElement::CalculateRightHandSide(
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(nullptr, &rRightHandSideVector, rCurrentProcessInfo);
}

void CohesiveInterfaceElement::CalculateAll(
    MatrixType* pLeftHandSideMatrix,
    VectorType* pRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const std::size_t dimension = GetDimension(), number_of_side_nodes = GetNumberOfSideNodes(), number_of_nodes = 2 * number_of_side_nodes, size = number_of_nodes * dimension;
    if (pLeftHandSideMatrix) {
        if (pLeftHandSideMatrix->size1() != size || pLeftHandSideMatrix->size2() != size) pLeftHandSideMatrix->resize(size, size, false);
        noalias(*pLeftHandSideMatrix) = ZeroMatrix(size, size);
    }
    if (pRightHandSideVector) {
        if (pRightHandSideVector->size() != size) pRightHandSideVector->resize(size, false);
        noalias(*pRightHandSideVector) = ZeroVector(size);
    }

    Kinematics kinematics;
    const auto& r_points = GetPoints();
    // The derivatives of the distance, and of the tangent vectors if the axes change
    const std::size_t number_of_coefficients = mHasLargeRotations ? dimension : 1;
    std::vector<std::array<double, 3>> coefficients(number_of_nodes);
    for (std::size_t point = 0; point < r_points.size(); ++point) {
        const auto& r_point = r_points[point];
        CalculateKinematics(kinematics, r_point, pLeftHandSideMatrix != nullptr);
        CallLaw(point, rCurrentProcessInfo, kinematics, pLeftHandSideMatrix != nullptr, [](ConstitutiveLaw& rLaw, ConstitutiveLaw::Parameters& rValues) { rLaw.CalculateMaterialResponseCauchy(rValues); });

        for (std::size_t i = 0; i < number_of_side_nodes; ++i) {
            auto& r_lower = coefficients[i];
            auto& r_upper = coefficients[GetUpperNode(i)];
            r_lower[0] = -r_point.ShapeFunctions[i];
            r_upper[0] = r_point.ShapeFunctions[i];
            for (std::size_t j = 0; j + 1 < dimension; ++j) r_lower[j + 1] = r_upper[j + 1] = 0.5 * r_point.LocalGradients(i, j);
        }

        const std::size_t vector_size = number_of_coefficients * dimension;
        if (pRightHandSideVector) {
            std::array<double, Kinematics::MaximumSize> force{};
            for (std::size_t a = 0; a < vector_size; ++a) {
                for (std::size_t i = 0; i < dimension; ++i) force[a] += kinematics.Weight * kinematics.StressVector[i] * kinematics.Gradient[i][a];
            }
            for (std::size_t i = 0; i < number_of_nodes; ++i) {
                for (std::size_t r = 0; r < number_of_coefficients; ++r) {
                    for (std::size_t k = 0; k < dimension; ++k) (*pRightHandSideVector)[i * dimension + k] -= coefficients[i][r] * force[r * dimension + k];
                }
            }
        }
        if (pLeftHandSideMatrix) {
            std::array<std::array<double, Kinematics::MaximumSize>, Kinematics::MaximumSize> matrix{};
            for (std::size_t a = 0; a < vector_size; ++a) {
                for (std::size_t b = 0; b < vector_size; ++b) {
                    for (std::size_t i = 0; i < dimension; ++i) {
                        if (mHasLargeRotations) matrix[a][b] += kinematics.StressVector[i] * kinematics.Hessian[i][a][b];
                        for (std::size_t j = 0; j < dimension; ++j) matrix[a][b] += kinematics.Gradient[i][a] * kinematics.ConstitutiveMatrix(i, j) * kinematics.Gradient[j][b];
                    }
                    matrix[a][b] *= kinematics.Weight;
                }
            }
            for (std::size_t i = 0; i < number_of_nodes; ++i) {
                for (std::size_t r = 0; r < number_of_coefficients; ++r) {
                    for (std::size_t j = 0; j < number_of_nodes; ++j) {
                        for (std::size_t s = 0; s < number_of_coefficients; ++s) {
                            const double factor = coefficients[i][r] * coefficients[j][s];
                            if (factor == 0.0) continue;
                            for (std::size_t k = 0; k < dimension; ++k) {
                                for (std::size_t l = 0; l < dimension; ++l) (*pLeftHandSideMatrix)(i * dimension + k, j * dimension + l) += factor * matrix[r * dimension + k][s * dimension + l];
                            }
                        }
                    }
                }
            }
        }
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void CohesiveInterfaceElement::AddExplicitContribution(
    const VectorType& rRHSVector,
    const Variable<VectorType>& rRHSVariable,
    const Variable<array_1d<double, 3>>& rDestinationVariable,
    const ProcessInfo& rCurrentProcessInfo)
{
    if (rRHSVariable != RESIDUAL_VECTOR || rDestinationVariable != FORCE_RESIDUAL) return;
    const std::size_t dimension = GetDimension();
    auto& r_geometry = GetGeometry();
    for (std::size_t i = 0; i < r_geometry.size(); ++i) {
        auto& r_residual = r_geometry[i].FastGetSolutionStepValue(FORCE_RESIDUAL);
        for (std::size_t k = 0; k < dimension; ++k) AtomicAdd(r_residual[k], rRHSVector[i * dimension + k]);
    }
}

/***********************************************************************************/
/***********************************************************************************/

void CohesiveInterfaceElement::CalculateOnIntegrationPoints(const Variable<bool>& rVariable, std::vector<bool>& rOutput, const ProcessInfo& rCurrentProcessInfo)
{
    rOutput.assign(mConstitutiveLaws.size(), false);
    for (std::size_t i = 0; i < rOutput.size(); ++i) {
        bool value = false;
        if (mConstitutiveLaws[i]->Has(rVariable)) rOutput[i] = mConstitutiveLaws[i]->GetValue(rVariable, value);
    }
}

void CohesiveInterfaceElement::CalculateOnIntegrationPoints(const Variable<double>& rVariable, std::vector<double>& rOutput, const ProcessInfo& rCurrentProcessInfo)
{
    const auto& r_points = GetPoints();
    rOutput.assign(r_points.size(), 0.0);
    Kinematics kinematics;
    for (std::size_t i = 0; i < r_points.size(); ++i) {
        CalculateKinematics(kinematics, r_points[i], false);
        if (rVariable == INTEGRATION_WEIGHT) {
            rOutput[i] = kinematics.Weight;
        } else if (mConstitutiveLaws[i]->Has(rVariable)) {
            mConstitutiveLaws[i]->GetValue(rVariable, rOutput[i]);
        } else {
            CallLaw(i, rCurrentProcessInfo, kinematics, false, [&](ConstitutiveLaw& rLaw, ConstitutiveLaw::Parameters& rValues) { rLaw.CalculateValue(rValues, rVariable, rOutput[i]); });
        }
    }
}

void CohesiveInterfaceElement::CalculateOnIntegrationPoints(const Variable<array_1d<double, 3>>& rVariable, std::vector<array_1d<double, 3>>& rOutput, const ProcessInfo& rCurrentProcessInfo)
{
    const auto& r_points = GetPoints();
    rOutput.assign(r_points.size(), ZeroVector(3));
    const std::size_t axis = rVariable == LOCAL_AXIS_1 ? 0 : (rVariable == LOCAL_AXIS_2 ? 1 : (rVariable == LOCAL_AXIS_3 ? 2 : 3));
    Kinematics kinematics;
    for (std::size_t i = 0; i < r_points.size(); ++i) {
        if (rVariable == INTEGRATION_COORDINATES) {
            for (std::size_t j = 0; j < GetNumberOfSideNodes(); ++j) noalias(rOutput[i]) += 0.5 * r_points[i].ShapeFunctions[j] * (GetGeometry()[j].Coordinates() + GetGeometry()[GetUpperNode(j)].Coordinates());
        } else if (axis < 3) {
            CalculateKinematics(kinematics, r_points[i], false);
            if (axis == 2 && kinematics.Dimension == 2) rOutput[i][2] = 1.0;
            else std::copy(kinematics.Axes[axis].begin(), kinematics.Axes[axis].end(), rOutput[i].begin());
        } else if (mConstitutiveLaws[i]->Has(rVariable)) {
            mConstitutiveLaws[i]->GetValue(rVariable, rOutput[i]);
        }
    }
}

void CohesiveInterfaceElement::CalculateOnIntegrationPoints(const Variable<Vector>& rVariable, std::vector<Vector>& rOutput, const ProcessInfo& rCurrentProcessInfo)
{
    const auto& r_points = GetPoints();
    rOutput.resize(r_points.size());
    Kinematics kinematics;
    for (std::size_t i = 0; i < r_points.size(); ++i) {
        if (rVariable == STRAIN || rVariable == CAUCHY_STRESS_VECTOR) {
            CalculateKinematics(kinematics, r_points[i], false);
            CallLaw(i, rCurrentProcessInfo, kinematics, false, [](ConstitutiveLaw& rLaw, ConstitutiveLaw::Parameters& rValues) { rLaw.CalculateMaterialResponseCauchy(rValues); });
            rOutput[i] = rVariable == STRAIN ? kinematics.StrainVector : kinematics.StressVector;
        } else if (mConstitutiveLaws[i]->Has(rVariable)) {
            mConstitutiveLaws[i]->GetValue(rVariable, rOutput[i]);
        }
    }
}

void CohesiveInterfaceElement::CalculateOnIntegrationPoints(const Variable<ConstitutiveLaw::Pointer>& rVariable, std::vector<ConstitutiveLaw::Pointer>& rOutput, const ProcessInfo& rCurrentProcessInfo)
{
    if (rVariable == CONSTITUTIVE_LAW) rOutput = mConstitutiveLaws;
}

void CohesiveInterfaceElement::SetValuesOnIntegrationPoints(const Variable<double>& rVariable, const std::vector<double>& rValues, const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_ERROR_IF(rValues.size() != mConstitutiveLaws.size()) << "The element has " << mConstitutiveLaws.size() << " integration points, and there are " << rValues.size() << " values." << std::endl;
    for (std::size_t i = 0; i < rValues.size(); ++i) mConstitutiveLaws[i]->SetValue(rVariable, rValues[i], rCurrentProcessInfo);
}

void CohesiveInterfaceElement::SetValuesOnIntegrationPoints(const Variable<Vector>& rVariable, const std::vector<Vector>& rValues, const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_ERROR_IF(rValues.size() != mConstitutiveLaws.size()) << "The element has " << mConstitutiveLaws.size() << " integration points, and there are " << rValues.size() << " values." << std::endl;
    for (std::size_t i = 0; i < rValues.size(); ++i) mConstitutiveLaws[i]->SetValue(rVariable, rValues[i], rCurrentProcessInfo);
}

/***********************************************************************************/
/***********************************************************************************/

int CohesiveInterfaceElement::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const std::size_t dimension = GetDimension();
    for (const auto& r_node : GetGeometry()) {
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(DISPLACEMENT, r_node)
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_X, r_node)
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_Y, r_node)
        if (dimension == 3) KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_Z, r_node)
    }
    const auto& r_properties = GetProperties();
    KRATOS_ERROR_IF_NOT(r_properties.Has(CONSTITUTIVE_LAW)) << "Constitutive law not provided for property " << r_properties.Id() << std::endl;
    const auto& rp_law = r_properties[CONSTITUTIVE_LAW];
    KRATOS_ERROR_IF(rp_law->GetStrainSize() != dimension) << "The element " << this->Id() << " needs an interface law with " << dimension << " components, and the one of the properties " << r_properties.Id() << " has " << rp_law->GetStrainSize() << "." << std::endl;
    if (dimension == 2 && r_properties.Has(THICKNESS)) KRATOS_ERROR_IF(r_properties[THICKNESS] <= 0.0) << "THICKNESS must be positive in the properties " << r_properties.Id() << "." << std::endl;
    return rp_law->Check(r_properties, GetGeometry(), rCurrentProcessInfo);

    KRATOS_CATCH("")
}

const Parameters CohesiveInterfaceElement::GetSpecifications() const
{
    Parameters specifications(R"({
        "time_integration"           : ["static","implicit","explicit"],
        "framework"                  : "lagrangian",
        "symmetric_lhs"              : false,
        "positive_definite_lhs"      : false,
        "output"                     : {
            "gauss_point"            : ["INTEGRATION_WEIGHT","STRAIN_ENERGY","STRAIN","CAUCHY_STRESS_VECTOR","LOCAL_AXIS_1","LOCAL_AXIS_2","LOCAL_AXIS_3","INTEGRATION_COORDINATES"],
            "nodal_historical"       : ["DISPLACEMENT"],
            "nodal_non_historical"   : [],
            "entity"                 : []
        },
        "required_variables"         : ["DISPLACEMENT"],
        "required_dofs"              : ["DISPLACEMENT_X","DISPLACEMENT_Y"],
        "flags_used"                 : [],
        "compatible_geometries"      : [],
        "element_integrates_in_time" : false,
        "compatible_constitutive_laws": {
            "type"        : [],
            "dimension"   : [],
            "strain_size" : []
        },
        "required_polynomial_degree_of_geometry" : -1,
        "documentation"   : "Interface between two sides that can open and slide. The law gives the tractions from the opening in the axes of the interface."
    })");
    if (GetDimension() == 3) specifications["required_dofs"].Append("DISPLACEMENT_Z");
    return specifications;
}

/***********************************************************************************/
/***********************************************************************************/

void CohesiveInterfaceElement::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType)
    rSerializer.save("ConstitutiveLaws", mConstitutiveLaws);
    rSerializer.save("HasLargeRotations", mHasLargeRotations);
    rSerializer.save("IsAxisymmetric", mIsAxisymmetric);
}

void CohesiveInterfaceElement::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType)
    rSerializer.load("ConstitutiveLaws", mConstitutiveLaws);
    rSerializer.load("HasLargeRotations", mHasLargeRotations);
    rSerializer.load("IsAxisymmetric", mIsAxisymmetric);
}

} // namespace Kratos
