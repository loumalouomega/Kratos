//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <type_traits>
#include <vector>

// External includes

// Project includes
#include "geometries/line_2d_3.h"
#include "geometries/quadrilateral_3d_8.h"
#include "geometries/quadrilateral_3d_9.h"
#include "geometries/triangle_3d_6.h"
#include "integration/triangle_gauss_legendre_integration_points.h"
#include "testing/testing.h"
#include "utilities/mortar_dual_basis_utility.h"

namespace Kratos::Testing
{
namespace
{

using PointsType = Geometry<Point>::PointsArrayType;

/// The integration points in parent coordinates. The weight does not include the Jacobian of the geometry
struct ParentIntegrationPoint
{
    double Xi;
    double Eta;
    double Weight;
};

using ParentTriangle = std::array<std::array<double, 2>, 3>;

/// Integration on a triangle of the parent space. The rule is exact up to degree 6
void AddParentTriangle(
    const ParentTriangle& rTriangle,
    std::vector<ParentIntegrationPoint>& rPoints
    )
{
    const double x1 = rTriangle[1][0] - rTriangle[0][0];
    const double y1 = rTriangle[1][1] - rTriangle[0][1];
    const double x2 = rTriangle[2][0] - rTriangle[0][0];
    const double y2 = rTriangle[2][1] - rTriangle[0][1];
    const double jacobian = std::abs(x1 * y2 - x2 * y1);
    for (const auto& r_point : TriangleGaussLegendreIntegrationPoints5::IntegrationPoints()) {
        rPoints.push_back({
            rTriangle[0][0] + r_point.X() * x1 + r_point.Y() * x2,
            rTriangle[0][1] + r_point.X() * y1 + r_point.Y() * y2,
            r_point.Weight() * jacobian});
    }
}

/// Integration on the complete element
std::vector<ParentIntegrationPoint> FullIntegration(const Geometry<Point>& rGeometry)
{
    std::vector<ParentIntegrationPoint> points;
    for (const auto& r_point : rGeometry.IntegrationPoints(GeometryData::IntegrationMethod::GI_GAUSS_5)) {
        points.push_back({r_point.X(), r_point.Y(), r_point.Weight()});
    }
    return points;
}

/// Integrals of the shape functions, and of their products
template<std::size_t TNumNodes>
struct ElementIntegrals
{
    static constexpr std::size_t NumNodes = TNumNodes;

    array_1d<double, TNumNodes> Vector = ZeroVector(TNumNodes);
    BoundedMatrix<double, TNumNodes, TNumNodes> Matrix = ZeroMatrix(TNumNodes, TNumNodes);
    double Area = 0.0;

    ElementIntegrals(
        const Geometry<Point>& rGeometry,
        const std::vector<ParentIntegrationPoint>& rPoints
        )
    {
        for (const auto& r_point : rPoints) {
            array_1d<double, 3> coordinates = ZeroVector(3);
            coordinates[0] = r_point.Xi;
            coordinates[1] = r_point.Eta;
            Kratos::Vector N;
            rGeometry.ShapeFunctionsValues(N, coordinates);
            const double weight = r_point.Weight * rGeometry.DeterminantOfJacobian(coordinates);
            Area += weight;
            for (std::size_t i = 0; i < TNumNodes; ++i) {
                Vector[i] += weight * N[i];
                for (std::size_t j = 0; j < TNumNodes; ++j) {
                    Matrix(i, j) += weight * N[i] * N[j];
                }
            }
        }
    }
};

/// Creates a geometry on its parent coordinates. The nodes can be moved, giving a distorted and curved geometry
template<class TGeometry>
TGeometry CreateParentGeometry(const double Distortion = 0.0)
{
    std::vector<std::array<double, 2>> nodes;
    if constexpr (std::is_same_v<TGeometry, Triangle3D6<Point>>) {
        nodes = {{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}, {0.5, 0.0}, {0.5, 0.5}, {0.0, 0.5}};
    } else if constexpr (std::is_same_v<TGeometry, Line2D3<Point>>) {
        nodes = {{-1.0, 0.0}, {1.0, 0.0}, {0.0, 0.0}};
    } else {
        nodes = {{-1.0, -1.0}, {1.0, -1.0}, {1.0, 1.0}, {-1.0, 1.0}, {0.0, -1.0}, {1.0, 0.0}, {0.0, 1.0}, {-1.0, 0.0}};
        if constexpr (std::is_same_v<TGeometry, Quadrilateral3D9<Point>>) {
            nodes.push_back({0.0, 0.0});
        }
    }
    PointsType points;
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        const double x = nodes[i][0], y = nodes[i][1];
        const double sign = i % 2 == 0 ? 1.0 : -1.0;
        points.push_back(Kratos::make_shared<Point>(
            x + Distortion * (0.4 * x * y + 0.1 * sign),
            y + Distortion * (0.3 * x * x - 0.1 * sign),
            std::is_same_v<TGeometry, Line2D3<Point>> ? 0.0 : Distortion * (x * x - 0.5 * y * y + 0.2 * x)));
    }
    return TGeometry(points);
}

/// The edges as in Popp (2012), eq. (3.70): edge node i is located between the corner nodes i and i + 1
template<std::size_t TNumNodes>
constexpr std::size_t NumCorners = TNumNodes == 3 ? 2 : (TNumNodes == 6 ? 3 : 4);

/// The position of the nodes of the quad9 in the product of two line3
constexpr std::array<std::array<std::size_t, 2>, 9> TensorProductNodes = {{{0, 0}, {1, 0}, {1, 1}, {0, 1}, {2, 0}, {1, 2}, {2, 1}, {0, 2}, {2, 2}}};

/// The transformation of the quad9 is the product of the ones of two line3
BoundedMatrix<double, 9, 9> TensorProduct(const BoundedMatrix<double, 3, 3>& rLine)
{
    BoundedMatrix<double, 9, 9> product;
    for (std::size_t i = 0; i < 9; ++i) {
        for (std::size_t j = 0; j < 9; ++j) {
            product(i, j) = rLine(TensorProductNodes[i][0], TensorProductNodes[j][0]) * rLine(TensorProductNodes[i][1], TensorProductNodes[j][1]);
        }
    }
    return product;
}

/// Transformation matrix of Popp (2012), eq. (3.70)
template<std::size_t TNumNodes>
BoundedMatrix<double, TNumNodes, TNumNodes> Transformation(const double Alpha)
{
    if constexpr (TNumNodes == 9) return TensorProduct(Transformation<3>(Alpha));
    BoundedMatrix<double, TNumNodes, TNumNodes> transformation = IdentityMatrix(TNumNodes);
    if (Alpha > 0.0) {
        constexpr std::size_t corners = NumCorners<TNumNodes>;
        for (std::size_t i = corners; i < TNumNodes; ++i) {
            transformation(i, i) = 1.0 - 2.0 * Alpha;
            transformation(i, i - corners) = Alpha;
            transformation(i, (i - corners + 1) % corners) = Alpha;
        }
    }
    return transformation;
}

/// Inverse of the transformation matrix, Popp (2012), eq. (3.71)
template<std::size_t TNumNodes>
BoundedMatrix<double, TNumNodes, TNumNodes> InverseTransformation(const double Alpha)
{
    if constexpr (TNumNodes == 9) return TensorProduct(InverseTransformation<3>(Alpha));
    BoundedMatrix<double, TNumNodes, TNumNodes> inverse = IdentityMatrix(TNumNodes);
    if (Alpha > 0.0) {
        constexpr std::size_t corners = NumCorners<TNumNodes>;
        for (std::size_t i = corners; i < TNumNodes; ++i) {
            inverse(i, i) = 1.0 / (1.0 - 2.0 * Alpha);
            inverse(i, i - corners) = -Alpha / (1.0 - 2.0 * Alpha);
            inverse(i, (i - corners + 1) % corners) = -Alpha / (1.0 - 2.0 * Alpha);
        }
    }
    return inverse;
}

template<class TMatrix1, class TMatrix2>
double MaxDualDifference(const TMatrix1& rA, const TMatrix2& rB)
{
    double value = 0.0;
    for (std::size_t i = 0; i < rA.size1(); ++i) {
        for (std::size_t j = 0; j < rA.size2(); ++j) {
            value = std::max(value, std::abs(rA(i, j) - rB(i, j)));
        }
    }
    return value;
}

/// Checks the biorthogonality, eq. (3.72), the matrix D, eq. (3.76), and the partition of unity
template<std::size_t TNumNodes>
void CheckDualBasis(
    const Geometry<Point>& rGeometry,
    const std::vector<ParentIntegrationPoint>& rPoints,
    const double Alpha
    )
{
    using Utility = MortarDualBasisUtility<TNumNodes>;
    constexpr double tolerance = 1.0e-12;

    const ElementIntegrals<TNumNodes> integrals(rGeometry, rPoints);
    typename Utility::MatrixType De, Ae, inverse_Me;
    Utility::CalculateDe(integrals.Vector, Alpha, De);
    KRATOS_EXPECT_TRUE(Utility::CalculateAe(De, integrals.Matrix, Ae, inverse_Me));

    // The dual shape functions are integrated again with the original and with the transformed shape functions
    const auto transformation = Transformation<TNumNodes>(Alpha);
    Matrix D = ZeroMatrix(TNumNodes, TNumNodes);
    Matrix D_transformed = ZeroMatrix(TNumNodes, TNumNodes);
    Matrix reference = ZeroMatrix(TNumNodes, TNumNodes);
    double error_partition_of_unity = 0.0;
    for (const auto& r_point : rPoints) {
        array_1d<double, 3> coordinates = ZeroVector(3);
        coordinates[0] = r_point.Xi;
        coordinates[1] = r_point.Eta;
        Vector N;
        rGeometry.ShapeFunctionsValues(N, coordinates);
        const Vector N_transformed = prod(trans(transformation), N);
        const Vector phi = prod(Ae, N);
        const double weight = r_point.Weight * rGeometry.DeterminantOfJacobian(coordinates);
        noalias(D) += weight * outer_prod(phi, N);
        noalias(D_transformed) += weight * outer_prod(phi, N_transformed);
        for (std::size_t i = 0; i < TNumNodes; ++i) {
            reference(i, i) += weight * N_transformed[i];
        }
        error_partition_of_unity = std::max(error_partition_of_unity, std::abs(sum(phi) - 1.0));
    }
    KRATOS_EXPECT_LT(error_partition_of_unity, tolerance);
    KRATOS_EXPECT_LT(MaxDualDifference(D_transformed, reference), tolerance * integrals.Area);
    KRATOS_EXPECT_LT(MaxDualDifference(D, De), tolerance * integrals.Area);

    // De against eq. (3.76)
    const Matrix De_reference = prod(reference, InverseTransformation<TNumNodes>(Alpha));
    KRATOS_EXPECT_LT(MaxDualDifference(De, De_reference), tolerance * integrals.Area);
}

/// Checks the dual shape functions of mesh tying, with multipliers only on the corners. If the element is undistorted they reproduce a linear field
template<std::size_t TNumNodes>
void CheckCornerDualBasis(
    const Geometry<Point>& rGeometry,
    const std::vector<ParentIntegrationPoint>& rPoints,
    const bool CheckLinearField
    )
{
    using Utility = MortarDualBasisUtility<TNumNodes>;
    constexpr std::size_t corners = NumCorners<TNumNodes>;
    constexpr double tolerance = 1.0e-12;
    KRATOS_EXPECT_EQ(Utility::NumMeshTyingMultipliers, corners);

    const ElementIntegrals<TNumNodes> integrals(rGeometry, rPoints);
    typename Utility::MatrixType Ae;
    KRATOS_EXPECT_TRUE(Utility::CalculateMeshTyingAe(integrals.Matrix, Ae));

    // The shape functions of the edge nodes are not scaled, so only the rows of the corners are compared
    const auto transformation = Transformation<TNumNodes>(Utility::MeshTyingAlpha);
    Matrix D_transformed = ZeroMatrix(corners, corners);
    Matrix reference = ZeroMatrix(corners, corners);
    double error_partition_of_unity = 0.0, error_linear_field = 0.0;
    for (const auto& r_point : rPoints) {
        array_1d<double, 3> coordinates = ZeroVector(3);
        coordinates[0] = r_point.Xi;
        coordinates[1] = r_point.Eta;
        Vector N;
        rGeometry.ShapeFunctionsValues(N, coordinates);
        const Vector N_transformed = prod(trans(transformation), N);
        const Vector phi = prod(Ae, N);
        const double weight = r_point.Weight * rGeometry.DeterminantOfJacobian(coordinates);
        array_1d<double, 2> field = ZeroVector(2);
        for (std::size_t i = 0; i < corners; ++i) {
            for (std::size_t j = 0; j < corners; ++j) D_transformed(i, j) += weight * phi[i] * N_transformed[j];
            reference(i, i) += weight * N_transformed[i];
            for (std::size_t d = 0; d < 2; ++d) field[d] += phi[i] * rGeometry[i][d];
        }
        for (std::size_t i = corners; i < TNumNodes; ++i) KRATOS_EXPECT_EQ(phi[i], 0.0);
        error_partition_of_unity = std::max(error_partition_of_unity, std::abs(sum(phi) - 1.0));
        error_linear_field = std::max({error_linear_field, std::abs(field[0] - r_point.Xi), std::abs(field[1] - r_point.Eta)});
    }
    KRATOS_EXPECT_LT(error_partition_of_unity, tolerance);
    KRATOS_EXPECT_LT(MaxDualDifference(D_transformed, reference), tolerance * integrals.Area);
    if (CheckLinearField) KRATOS_EXPECT_LT(error_linear_field, tolerance);
}

/// The smallest integral of the transformed shape functions, relative to the area, on cells covering the element
template<std::size_t TNumNodes, class TGeometry>
double MinimumPartialIntegral(const double Alpha)
{
    const auto geometry = CreateParentGeometry<TGeometry>();
    constexpr std::size_t divisions = 12;
    constexpr bool is_triangle = std::is_same_v<TGeometry, Triangle3D6<Point>>;
    const double origin = is_triangle ? 0.0 : -1.0;
    const double size = (is_triangle ? 1.0 : 2.0) / divisions;

    double minimum = std::numeric_limits<double>::max();
    for (std::size_t i = 0; i < divisions; ++i) {
        for (std::size_t j = 0; j < (is_triangle ? divisions - i : divisions); ++j) {
            const double x = origin + i * size, y = origin + j * size;
            std::vector<ParentIntegrationPoint> points;
            AddParentTriangle({{{x, y}, {x + size, y}, {x, y + size}}}, points);
            const ElementIntegrals<TNumNodes> integrals(geometry, points);
            BoundedMatrix<double, TNumNodes, TNumNodes> De;
            MortarDualBasisUtility<TNumNodes>::CalculateDe(integrals.Vector, Alpha, De);
            for (std::size_t i_node = 0; i_node < TNumNodes; ++i_node) {
                double row_sum = 0.0; // The integral of the transformed shape function
                for (std::size_t j_node = 0; j_node < TNumNodes; ++j_node) row_sum += De(i_node, j_node);
                minimum = std::min(minimum, row_sum / integrals.Area);
            }
        }
    }
    return minimum;
}

} // namespace

/// Integrals of the shape functions on undistorted elements
KRATOS_TEST_CASE_IN_SUITE(MortarDualBasisShapeFunctionIntegrals, KratosCoreFastSuite)
{
    constexpr double tolerance = 1.0e-14;

    const auto line = CreateParentGeometry<Line2D3<Point>>();
    const ElementIntegrals<3> line_integrals(line, FullIntegration(line));
    for (std::size_t i = 0; i < 3; ++i) {
        KRATOS_EXPECT_NEAR(line_integrals.Vector[i], i < 2 ? 1.0 / 3.0 : 4.0 / 3.0, tolerance);
    }

    const auto triangle = CreateParentGeometry<Triangle3D6<Point>>();
    const ElementIntegrals<6> triangle_integrals(triangle, FullIntegration(triangle));
    for (std::size_t i = 0; i < 6; ++i) {
        KRATOS_EXPECT_NEAR(triangle_integrals.Vector[i], i < 3 ? 0.0 : 1.0 / 6.0, tolerance);
    }

    const auto quadrilateral_8 = CreateParentGeometry<Quadrilateral3D8<Point>>();
    const ElementIntegrals<8> quadrilateral_8_integrals(quadrilateral_8, FullIntegration(quadrilateral_8));
    for (std::size_t i = 0; i < 8; ++i) {
        KRATOS_EXPECT_NEAR(quadrilateral_8_integrals.Vector[i], i < 4 ? -1.0 / 3.0 : 4.0 / 3.0, tolerance);
    }

    const auto quadrilateral_9 = CreateParentGeometry<Quadrilateral3D9<Point>>();
    const ElementIntegrals<9> quadrilateral_9_integrals(quadrilateral_9, FullIntegration(quadrilateral_9));
    for (std::size_t i = 0; i < 9; ++i) {
        KRATOS_EXPECT_NEAR(quadrilateral_9_integrals.Vector[i], i < 4 ? 1.0 / 9.0 : (i < 8 ? 4.0 / 9.0 : 16.0 / 9.0), tolerance);
    }
}

/// The diagonal of D and the sums of its rows on undistorted elements. The sums are the integrals of the transformed shape functions
KRATOS_TEST_CASE_IN_SUITE(MortarDualBasisTransformedIntegrals, KratosCoreFastSuite)
{
    constexpr double tolerance = 1.0e-13;

    const auto check = [tolerance](const auto& rIntegrals, const double Alpha, const std::size_t Corners, const double Corner, const double Edge) {
        constexpr std::size_t num_nodes = std::decay_t<decltype(rIntegrals)>::NumNodes;
        BoundedMatrix<double, num_nodes, num_nodes> De;
        MortarDualBasisUtility<num_nodes>::CalculateDe(rIntegrals.Vector, Alpha, De);
        for (std::size_t i = 0; i < num_nodes; ++i) {
            double row_sum = 0.0;
            for (std::size_t j = 0; j < num_nodes; ++j) row_sum += De(i, j);
            KRATOS_EXPECT_NEAR(row_sum, i < Corners ? Corner : Edge, tolerance);
            KRATOS_EXPECT_GT(De(i, i), 0.0);
        }
    };

    const auto line = CreateParentGeometry<Line2D3<Point>>();
    const ElementIntegrals<3> line_integrals(line, FullIntegration(line));
    check(line_integrals, MortarDualBasisUtility<3>::MeshTyingAlpha, 2, 1.0 / 3.0, 4.0 / 3.0);
    check(line_integrals, MortarDualBasisUtility<3>::ContactAlpha, 2, 2.0 / 3.0, 2.0 / 3.0);

    const auto triangle = CreateParentGeometry<Triangle3D6<Point>>();
    const ElementIntegrals<6> triangle_integrals(triangle, FullIntegration(triangle));
    check(triangle_integrals, MortarDualBasisUtility<6>::MeshTyingAlpha, 3, 1.0 / 36.0, 5.0 / 36.0);
    check(triangle_integrals, MortarDualBasisUtility<6>::ContactAlpha, 3, 1.0 / 8.0, 1.0 / 24.0);

    const auto quadrilateral = CreateParentGeometry<Quadrilateral3D8<Point>>();
    const ElementIntegrals<8> quadrilateral_integrals(quadrilateral, FullIntegration(quadrilateral));
    check(quadrilateral_integrals, MortarDualBasisUtility<8>::MeshTyingAlpha, 4, 1.0 / 5.0, 4.0 / 5.0);
    check(quadrilateral_integrals, MortarDualBasisUtility<8>::ContactAlpha, 4, 2.0 / 3.0, 1.0 / 3.0);

    const auto quadrilateral_9 = CreateParentGeometry<Quadrilateral3D9<Point>>();
    const ElementIntegrals<9> quadrilateral_9_integrals(quadrilateral_9, FullIntegration(quadrilateral_9));
    check(quadrilateral_9_integrals, MortarDualBasisUtility<9>::ContactAlpha, 4, 4.0 / 9.0, 4.0 / 9.0);
}

KRATOS_TEST_CASE_IN_SUITE(MortarDualBasisBiorthogonality, KratosCoreFastSuite)
{
    for (const double distortion : {0.0, 0.2}) {
        const auto line = CreateParentGeometry<Line2D3<Point>>(distortion);
        CheckDualBasis<3>(line, FullIntegration(line), MortarDualBasisUtility<3>::MeshTyingAlpha);
        CheckDualBasis<3>(line, FullIntegration(line), MortarDualBasisUtility<3>::ContactAlpha);

        const auto triangle = CreateParentGeometry<Triangle3D6<Point>>(distortion);
        CheckDualBasis<6>(triangle, FullIntegration(triangle), MortarDualBasisUtility<6>::MeshTyingAlpha);
        CheckDualBasis<6>(triangle, FullIntegration(triangle), MortarDualBasisUtility<6>::ContactAlpha);

        const auto quadrilateral_8 = CreateParentGeometry<Quadrilateral3D8<Point>>(distortion);
        CheckDualBasis<8>(quadrilateral_8, FullIntegration(quadrilateral_8), MortarDualBasisUtility<8>::MeshTyingAlpha);
        CheckDualBasis<8>(quadrilateral_8, FullIntegration(quadrilateral_8), MortarDualBasisUtility<8>::ContactAlpha);

        const auto quadrilateral_9 = CreateParentGeometry<Quadrilateral3D9<Point>>(distortion);
        CheckDualBasis<9>(quadrilateral_9, FullIntegration(quadrilateral_9), MortarDualBasisUtility<9>::MeshTyingAlpha);
        CheckDualBasis<9>(quadrilateral_9, FullIntegration(quadrilateral_9), MortarDualBasisUtility<9>::ContactAlpha);
    }
}

/// Only the corners have multipliers in the tri6 and the quad8 for mesh tying, as in Lamichhane et al. (2005), section 3.2
KRATOS_TEST_CASE_IN_SUITE(MortarDualBasisMeshTyingCorners, KratosCoreFastSuite)
{
    for (const double distortion : {0.0, 0.2}) {
        const auto triangle = CreateParentGeometry<Triangle3D6<Point>>(distortion);
        CheckCornerDualBasis<6>(triangle, FullIntegration(triangle), distortion == 0.0);
        const auto quadrilateral = CreateParentGeometry<Quadrilateral3D8<Point>>(distortion);
        CheckCornerDualBasis<8>(quadrilateral, FullIntegration(quadrilateral), distortion == 0.0);

        // Partial integration
        std::vector<ParentIntegrationPoint> points;
        AddParentTriangle({{{0.1, 0.0}, {0.9, 0.05}, {0.3, 0.6}}}, points);
        CheckCornerDualBasis<6>(triangle, points, false);
        CheckCornerDualBasis<8>(quadrilateral, points, false);
    }

    // The dual shape functions of the paper in the undistorted elements. The first one of the quad8 is
    // (NL_1 + Alpha (NL_3 - NL_2 - NL_4)) / (1 - Alpha) with Alpha = 1/6, and the ones of the tri6 are the linear shape functions
    const auto triangle = CreateParentGeometry<Triangle3D6<Point>>();
    MortarDualBasisUtility<6>::MatrixType triangle_Ae;
    KRATOS_EXPECT_TRUE(MortarDualBasisUtility<6>::CalculateMeshTyingAe(ElementIntegrals<6>(triangle, FullIntegration(triangle)).Matrix, triangle_Ae));
    const auto quadrilateral = CreateParentGeometry<Quadrilateral3D8<Point>>();
    MortarDualBasisUtility<8>::MatrixType quadrilateral_Ae;
    KRATOS_EXPECT_TRUE(MortarDualBasisUtility<8>::CalculateMeshTyingAe(ElementIntegrals<8>(quadrilateral, FullIntegration(quadrilateral)).Matrix, quadrilateral_Ae));
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) KRATOS_EXPECT_NEAR(triangle_Ae(i, j), i == j ? 1.0 : 0.0, 1.0e-12);
    }
    for (std::size_t i = 0; i < 4; ++i) {
        for (std::size_t j = 0; j < 4; ++j) KRATOS_EXPECT_NEAR(quadrilateral_Ae(i, j), i == j ? 6.0 / 5.0 : ((i + 2) % 4 == j ? 1.0 / 5.0 : - 1.0 / 5.0), 1.0e-12);
    }

    // The other geometries have a multiplier on each node
    const auto line = CreateParentGeometry<Line2D3<Point>>(0.2);
    const ElementIntegrals<3> line_integrals(line, FullIntegration(line));
    MortarDualBasisUtility<3>::MatrixType De, Ae, inverse_Me, mesh_tying_Ae;
    MortarDualBasisUtility<3>::CalculateDe(line_integrals.Vector, 0.0, De);
    KRATOS_EXPECT_TRUE(MortarDualBasisUtility<3>::CalculateAe(De, line_integrals.Matrix, Ae, inverse_Me));
    KRATOS_EXPECT_TRUE(MortarDualBasisUtility<3>::CalculateMeshTyingAe(line_integrals.Matrix, mesh_tying_Ae));
    KRATOS_EXPECT_LT(MaxDualDifference(Ae, mesh_tying_Ae), 1.0e-12);
}

/// The element is partially integrated, as in the contact conditions
KRATOS_TEST_CASE_IN_SUITE(MortarDualBasisPartialIntegration, KratosCoreFastSuite)
{
    const auto triangle = CreateParentGeometry<Triangle3D6<Point>>(0.2);
    std::vector<ParentIntegrationPoint> points;
    AddParentTriangle({{{0.1, 0.0}, {0.9, 0.05}, {0.3, 0.6}}}, points);
    CheckDualBasis<6>(triangle, points, MortarDualBasisUtility<6>::ContactAlpha);

    const auto quadrilateral = CreateParentGeometry<Quadrilateral3D8<Point>>(0.2);
    points.clear();
    AddParentTriangle({{{-1.0, -1.0}, {0.6, -1.0}, {0.8, 0.7}}}, points);
    AddParentTriangle({{{-1.0, -1.0}, {0.8, 0.7}, {-1.0, 0.3}}}, points);
    CheckDualBasis<8>(quadrilateral, points, MortarDualBasisUtility<8>::ContactAlpha);

    const auto quadrilateral_9 = CreateParentGeometry<Quadrilateral3D9<Point>>(0.2);
    CheckDualBasis<9>(quadrilateral_9, points, MortarDualBasisUtility<9>::ContactAlpha);
}

/// With ContactAlpha the integrals cannot be negative, whatever part of the element is integrated
KRATOS_TEST_CASE_IN_SUITE(MortarDualBasisContactAlphaPositivity, KratosCoreFastSuite)
{
    constexpr double tolerance = 1.0e-14;
    const double minimum_triangle = MinimumPartialIntegral<6, Triangle3D6<Point>>(MortarDualBasisUtility<6>::ContactAlpha);
    const double minimum_quadrilateral = MinimumPartialIntegral<8, Quadrilateral3D8<Point>>(MortarDualBasisUtility<8>::ContactAlpha);
    KRATOS_EXPECT_GT(minimum_triangle, -tolerance);
    KRATOS_EXPECT_GT(minimum_quadrilateral, -tolerance);
    const double minimum_quadrilateral_9 = MinimumPartialIntegral<9, Quadrilateral3D9<Point>>(MortarDualBasisUtility<9>::ContactAlpha);
    KRATOS_EXPECT_GT(minimum_quadrilateral_9, -tolerance);

    // The value for mesh tying is not enough there
    const double minimum_mesh_tying = MinimumPartialIntegral<8, Quadrilateral3D8<Point>>(MortarDualBasisUtility<8>::MeshTyingAlpha);
    KRATOS_EXPECT_LT(minimum_mesh_tying, -1.0e-3);
    const double minimum_mesh_tying_9 = MinimumPartialIntegral<9, Quadrilateral3D9<Point>>(MortarDualBasisUtility<9>::MeshTyingAlpha);
    KRATOS_EXPECT_LT(minimum_mesh_tying_9, -1.0e-3);
}

/// With Alpha = 1/12 (tri6) and Alpha = 1/5 (quad8), Popp (2012), p. 75, the nodal value of the Lagrange multiplier that reproduces
/// a linear field on an undistorted element is, on the corners, the value of the field on the node. It is not on the edge nodes
KRATOS_TEST_CASE_IN_SUITE(MortarDualBasisLinearFieldOnCorners, KratosCoreFastSuite)
{
    // The largest distance on the corners between the node and the point where the nodal value is the field
    const auto calculate_error = [](const auto& rGeometry, const auto& rIntegrals, const double Alpha) {
        constexpr std::size_t num_nodes = std::decay_t<decltype(rIntegrals)>::NumNodes;
        BoundedMatrix<double, num_nodes, num_nodes> De;
        MortarDualBasisUtility<num_nodes>::CalculateDe(rIntegrals.Vector, Alpha, De);
        const auto transformation = Transformation<num_nodes>(Alpha);
        double error = 0.0;
        for (std::size_t direction = 0; direction < 2; ++direction) {
            Vector coordinates(num_nodes);
            for (std::size_t i = 0; i < num_nodes; ++i) coordinates[i] = rGeometry[i][direction];
            const Vector first_moment = prod(rIntegrals.Matrix, coordinates);
            const Vector transformed_moment = prod(trans(transformation), first_moment);
            for (std::size_t i = 0; i < NumCorners<num_nodes>; ++i) {
                error = std::max(error, std::abs(transformed_moment[i] / De(i, i) - coordinates[i]));
            }
        }
        return error;
    };

    const auto triangle = CreateParentGeometry<Triangle3D6<Point>>();
    const ElementIntegrals<6> triangle_integrals(triangle, FullIntegration(triangle));
    KRATOS_EXPECT_LT(calculate_error(triangle, triangle_integrals, 1.0 / 12.0), 1.0e-12);
    KRATOS_EXPECT_GT(calculate_error(triangle, triangle_integrals, MortarDualBasisUtility<6>::ContactAlpha), 1.0e-2);

    const auto quadrilateral = CreateParentGeometry<Quadrilateral3D8<Point>>();
    const ElementIntegrals<8> quadrilateral_integrals(quadrilateral, FullIntegration(quadrilateral));
    KRATOS_EXPECT_LT(calculate_error(quadrilateral, quadrilateral_integrals, 1.0 / 5.0), 1.0e-12);
    KRATOS_EXPECT_GT(calculate_error(quadrilateral, quadrilateral_integrals, MortarDualBasisUtility<8>::ContactAlpha), 1.0e-2);
}

/// Derivative of Ae against central finite differences. The shape of the element changes linearly with the parameter
KRATOS_TEST_CASE_IN_SUITE(MortarDualBasisDerivatives, KratosCoreFastSuite)
{
    using Utility = MortarDualBasisUtility<8>;
    constexpr double alpha = Utility::ContactAlpha;
    const auto geometry_0 = CreateParentGeometry<Quadrilateral3D8<Point>>(0.1);
    const auto geometry_1 = CreateParentGeometry<Quadrilateral3D8<Point>>(0.3);
    const auto points = FullIntegration(geometry_0);
    const ElementIntegrals<8> integrals_0(geometry_0, points);
    const ElementIntegrals<8> integrals_1(geometry_1, points);

    const Utility::VectorType delta_vector = integrals_1.Vector - integrals_0.Vector;
    const Utility::MatrixType delta_Me = integrals_1.Matrix - integrals_0.Matrix;

    Utility::MatrixType De, Ae, inverse_Me, delta_De, delta_Ae;
    Utility::CalculateDe(integrals_0.Vector, alpha, De);
    Utility::CalculateDe(delta_vector, alpha, delta_De);
    KRATOS_EXPECT_TRUE(Utility::CalculateAe(De, integrals_0.Matrix, Ae, inverse_Me));
    Utility::CalculateDeltaAe(delta_De, delta_Me, Ae, inverse_Me, delta_Ae);

    const double step = 1.0e-5;
    std::array<Utility::MatrixType, 2> perturbed_Ae;
    for (std::size_t side = 0; side < 2; ++side) {
        const double factor = side == 0 ? step : -step;
        const Utility::VectorType perturbed_vector = integrals_0.Vector + factor * delta_vector;
        const Utility::MatrixType perturbed_Me = integrals_0.Matrix + factor * delta_Me;
        Utility::CalculateDe(perturbed_vector, alpha, De);
        KRATOS_EXPECT_TRUE(Utility::CalculateAe(De, perturbed_Me, perturbed_Ae[side], inverse_Me));
    }
    const Matrix difference = (perturbed_Ae[0] - perturbed_Ae[1]) / (2.0 * step);
    const double reference = MaxDualDifference(difference, ZeroMatrix(8, 8));
    KRATOS_EXPECT_GT(reference, 1.0e-2);
    KRATOS_EXPECT_LT(MaxDualDifference(difference, delta_Ae), 1.0e-7 * reference);
}

/// A sliver is reported, instead of returning wrong dual shape functions
KRATOS_TEST_CASE_IN_SUITE(MortarDualBasisSliver, KratosCoreFastSuite)
{
    using Utility = MortarDualBasisUtility<8>;
    const auto geometry = CreateParentGeometry<Quadrilateral3D8<Point>>();
    Utility::MatrixType De, Ae, inverse_Me;

    std::vector<ParentIntegrationPoint> points;
    AddParentTriangle({{{-1.0, -1.0}, {-0.998, -1.0}, {-1.0, -0.998}}}, points);
    const ElementIntegrals<8> sliver(geometry, points);
    Utility::CalculateDe(sliver.Vector, Utility::ContactAlpha, De);
    KRATOS_EXPECT_FALSE(Utility::CalculateAe(De, sliver.Matrix, Ae, inverse_Me));

    // A small part of the element is not a sliver, although the shape functions are very different there
    using Utility9 = MortarDualBasisUtility<9>;
    const auto geometry_9 = CreateParentGeometry<Quadrilateral3D9<Point>>();
    Utility9::MatrixType De_9, Ae_9, inverse_Me_9;
    points.clear();
    AddParentTriangle({{{-1.0, -1.0}, {-0.8, -1.0}, {-0.8, -0.8}}}, points);
    AddParentTriangle({{{-1.0, -1.0}, {-0.8, -0.8}, {-1.0, -0.8}}}, points);
    const ElementIntegrals<9> corner(geometry_9, points);
    Utility9::CalculateDe(corner.Vector, Utility9::ContactAlpha, De_9);
    KRATOS_EXPECT_TRUE(Utility9::CalculateAe(De_9, corner.Matrix, Ae_9, inverse_Me_9));
    const Utility9::MatrixType residual = prod(Ae_9, corner.Matrix) - De_9;
    KRATOS_EXPECT_LT(norm_frobenius(residual), 1.0e-8 * norm_frobenius(De_9));

    // The coefficients of a sliver are the ones of the transformation, and D keeps its structure
    Utility9::MatrixType sliver_Ae;
    Utility9::CalculateSliverAe(Utility9::ContactAlpha, sliver_Ae);
    KRATOS_EXPECT_LT(MaxDualDifference(sliver_Ae, trans(Transformation<9>(Utility9::ContactAlpha))), 1.0e-15);

    // No integration at all
    const Utility::MatrixType zero = ZeroMatrix(8, 8);
    KRATOS_EXPECT_FALSE(Utility::CalculateAe(zero, zero, Ae, inverse_Me));
}

} // namespace Kratos::Testing
