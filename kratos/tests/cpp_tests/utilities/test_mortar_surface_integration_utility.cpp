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
#include <utility>
#include <vector>

// External includes

// Project includes
#include "containers/model.h"
#include "geometries/quadrilateral_3d_4.h"
#include "geometries/quadrilateral_3d_8.h"
#include "geometries/quadrilateral_3d_9.h"
#include "geometries/triangle_3d_3.h"
#include "geometries/triangle_3d_6.h"
#include "testing/testing.h"
#include "utilities/exact_mortar_segmentation_utility.h"
#include "utilities/mortar_surface_integration_utility.h"

namespace Kratos::Testing
{
namespace
{

using Point2D = std::array<double, 2>;

template<std::size_t TNumNodes>
constexpr std::size_t NumSurfaceCorners = (TNumNodes == 3 || TNumNodes == 6) ? 3 : 4;

/// Creates a surface with straight edges on the plane z = 0. The first four (or three) points are the corners
template<std::size_t TNumNodes>
BoundedMatrix<double, TNumNodes, 3> CreateSurface(const std::array<Point2D, NumSurfaceCorners<TNumNodes>>& rCorners)
{
    constexpr std::size_t corners = NumSurfaceCorners<TNumNodes>;
    BoundedMatrix<double, TNumNodes, 3> coordinates = ZeroMatrix(TNumNodes, 3);
    for (std::size_t i = 0; i < corners; ++i) {
        for (std::size_t j = 0; j < 2; ++j) {
            coordinates(i, j) = rCorners[i][j];
            if constexpr (TNumNodes > corners) coordinates(corners + i, j) = 0.5 * (rCorners[i][j] + rCorners[(i + 1) % corners][j]);
            if constexpr (TNumNodes == 9) coordinates(8, j) += 0.25 * rCorners[i][j];
        }
    }
    return coordinates;
}

/// Applies a function (x, y, z) -> (x, y, z) to the nodes
template<class TMatrix, class TFunction>
TMatrix Transform(const TMatrix& rCoordinates, TFunction&& rFunction)
{
    TMatrix result;
    for (std::size_t i = 0; i < rCoordinates.size1(); ++i) {
        const std::array<double, 3> position = rFunction(rCoordinates(i, 0), rCoordinates(i, 1), rCoordinates(i, 2));
        for (std::size_t j = 0; j < 3; ++j) result(i, j) = position[j];
    }
    return result;
}

/// The corners used in the tests, distorted, with the slave partially covered
template<std::size_t TCorners>
std::pair<std::array<Point2D, TCorners>, std::array<Point2D, TCorners>> CreatePairCorners()
{
    if constexpr (TCorners == 3) {
        return {{{{0.0, 0.0}, {1.1, 0.1}, {0.2, 0.9}}}, {{{0.35, 1.2}, {1.3, 0.2}, {0.15, -0.1}}}};
    } else {
        return {{{{0.0, 0.0}, {1.0, -0.1}, {1.3, 1.2}, {0.1, 0.8}}}, {{{0.4, 1.3}, {1.6, 1.1}, {1.4, 0.15}, {0.3, 0.25}}}};
    }
}

/// Curved and non parallel version of a surface
template<class TMatrix>
TMatrix CurveSurface(const TMatrix& rCoordinates, const double Offset, const double Factor)
{
    return Transform(rCoordinates, [&](const double X, const double Y, const double) -> std::array<double, 3> {
        return {X + 0.02 * Factor * Y * Y, Y - 0.03 * Factor * X * X, Offset + 0.05 * X + Factor * (0.15 * X * X - 0.1 * Y * Y + 0.07 * X * Y)};
    });
}

double PolygonArea(const std::vector<Point2D>& rPolygon)
{
    double area = 0.0;
    for (std::size_t i = 0; i < rPolygon.size(); ++i) {
        const auto& r_a = rPolygon[i];
        const auto& r_b = rPolygon[(i + 1) % rPolygon.size()];
        area += 0.5 * (r_a[0] * r_b[1] - r_a[1] * r_b[0]);
    }
    return area;
}

/// Reference area of the overlap: the intersection points and the vertices inside, ordered by angle
double ReferenceOverlapArea(std::vector<Point2D> A, std::vector<Point2D> B)
{
    if (PolygonArea(A) < 0.0) std::reverse(A.begin(), A.end());
    if (PolygonArea(B) < 0.0) std::reverse(B.begin(), B.end());
    const auto cross = [](const Point2D& rO, const Point2D& rP, const Point2D& rQ) {
        return (rP[0] - rO[0]) * (rQ[1] - rO[1]) - (rP[1] - rO[1]) * (rQ[0] - rO[0]);
    };
    std::vector<Point2D> points;
    const auto add_inside = [&](const auto& rPoints, const auto& rPolygon) {
        for (const auto& r_point : rPoints) {
            bool inside = true;
            for (std::size_t i = 0; i < rPolygon.size(); ++i) {
                inside = inside && cross(rPolygon[i], rPolygon[(i + 1) % rPolygon.size()], r_point) >= 0.0;
            }
            if (inside) points.push_back(r_point);
        }
    };
    add_inside(A, B);
    add_inside(B, A);
    for (std::size_t i = 0; i < A.size(); ++i) {
        for (std::size_t j = 0; j < B.size(); ++j) {
            const auto& a0 = A[i]; const auto& a1 = A[(i + 1) % A.size()];
            const auto& b0 = B[j]; const auto& b1 = B[(j + 1) % B.size()];
            const double d0 = cross(b0, b1, a0), d1 = cross(b0, b1, a1);
            if (d0 * d1 < 0.0 && cross(a0, a1, b0) * cross(a0, a1, b1) < 0.0) {
                const double t = d0 / (d0 - d1);
                points.push_back({a0[0] + t * (a1[0] - a0[0]), a0[1] + t * (a1[1] - a0[1])});
            }
        }
    }
    if (points.size() < 3) return 0.0;
    Point2D center = {0.0, 0.0};
    for (const auto& r_point : points) for (std::size_t j = 0; j < 2; ++j) center[j] += r_point[j] / points.size();
    std::sort(points.begin(), points.end(), [&](const auto& rP, const auto& rQ) {
        return std::atan2(rP[1] - center[1], rP[0] - center[0]) < std::atan2(rQ[1] - center[1], rQ[0] - center[0]);
    });
    return PolygonArea(points);
}

template<class TMatrix1, class TMatrix2>
double MaxSurfaceDifference(const TMatrix1& rA, const TMatrix2& rB)
{
    double value = 0.0;
    for (std::size_t i = 0; i < rA.size1(); ++i) {
        for (std::size_t j = 0; j < rA.size2(); ++j) {
            value = std::max(value, std::abs(rA(i, j) - rB(i, j)));
        }
    }
    return value;
}

template<class TMatrix>
double MaxSurfaceValue(const TMatrix& rA)
{
    return MaxSurfaceDifference(rA, ZeroMatrix(rA.size1(), rA.size2()));
}

template<class TMatrix>
double SumOfEntries(const TMatrix& rA)
{
    double value = 0.0;
    for (std::size_t i = 0; i < rA.size1(); ++i) {
        for (std::size_t j = 0; j < rA.size2(); ++j) value += rA(i, j);
    }
    return value;
}

/// Calls the function with the types of all the pairs with a quadratic slave
template<class TFunction>
void ForEachQuadraticPair(TFunction&& rFunction)
{
    rFunction(std::integral_constant<std::size_t, 6>(), std::integral_constant<std::size_t, 6>());
    rFunction(std::integral_constant<std::size_t, 6>(), std::integral_constant<std::size_t, 3>());
    rFunction(std::integral_constant<std::size_t, 8>(), std::integral_constant<std::size_t, 8>());
    rFunction(std::integral_constant<std::size_t, 8>(), std::integral_constant<std::size_t, 4>());
    rFunction(std::integral_constant<std::size_t, 9>(), std::integral_constant<std::size_t, 9>());
    rFunction(std::integral_constant<std::size_t, 9>(), std::integral_constant<std::size_t, 4>());
}

/// Checks the derivatives of the area, Ae, D and M against central finite differences
template<std::size_t TNumNodes, std::size_t TNumNodesMaster>
void CheckSurfaceDerivatives(
    const BoundedMatrix<double, TNumNodes, 3>& rSlave,
    const BoundedMatrix<double, TNumNodesMaster, 3>& rMaster,
    const double Alpha,
    const bool IsSliver = false
    )
{
    using Utility = MortarSurfaceIntegrationUtility<TNumNodes, TNumNodesMaster>;
    typename Utility::Settings settings;
    settings.Alpha = Alpha;
    if (IsSliver) settings.ConditionNumberLimit = 0.0;
    typename Utility::DualData dual;
    typename Utility::OperatorData operators;
    KRATOS_EXPECT_TRUE(Utility::CalculatePairOperators(rSlave, rMaster, settings, dual, operators));

    settings.ComputeDerivatives = false;
    constexpr double step = 1.0e-6;
    std::array<double, 3> error = {0.0, 0.0, 0.0}, reference = {0.0, 0.0, 0.0};
    for (std::size_t i_dof = 0; i_dof < Utility::NumDofs; ++i_dof) {
        std::array<typename Utility::DualData, 2> perturbed_dual;
        std::array<typename Utility::OperatorData, 2> perturbed_operators;
        for (std::size_t side = 0; side < 2; ++side) {
            auto slave = rSlave;
            auto master = rMaster;
            const double delta = side == 0 ? step : -step;
            if (i_dof < Utility::NumSlaveDofs) {
                slave(i_dof / 3, i_dof % 3) += delta;
            } else {
                master((i_dof - Utility::NumSlaveDofs) / 3, i_dof % 3) += delta;
            }
            KRATOS_EXPECT_TRUE(Utility::CalculatePairOperators(slave, master, settings, perturbed_dual[side], perturbed_operators[side]));
        }
        const Matrix delta_a = (perturbed_dual[0].Ae - perturbed_dual[1].Ae) / (2.0 * step);
        const Matrix delta_d = (perturbed_operators[0].D - perturbed_operators[1].D) / (2.0 * step);
        const Matrix delta_m = (perturbed_operators[0].M - perturbed_operators[1].M) / (2.0 * step);
        error[0] = std::max(error[0], MaxSurfaceDifference(delta_a, dual.DeltaAe[i_dof]));
        error[1] = std::max(error[1], MaxSurfaceDifference(delta_d, operators.DeltaD[i_dof]));
        error[2] = std::max(error[2], MaxSurfaceDifference(delta_m, operators.DeltaM[i_dof]));
        const Matrix delta_gap_d = (perturbed_operators[0].GapD - perturbed_operators[1].GapD) / (2.0 * step);
        error[1] = std::max(error[1], MaxSurfaceDifference(delta_gap_d, operators.DeltaGapD[i_dof]));
        reference[0] = std::max(reference[0], MaxSurfaceValue(delta_a));
        reference[1] = std::max(reference[1], MaxSurfaceValue(delta_d));
        reference[2] = std::max(reference[2], MaxSurfaceValue(delta_m));
    }
    if (IsSliver) { // Ae is constant
        KRATOS_EXPECT_EQ(error[0], 0.0);
        KRATOS_EXPECT_EQ(reference[0], 0.0);
    }
    for (std::size_t i = IsSliver ? 1 : 0; i < 3; ++i) {
        KRATOS_EXPECT_GT(reference[i], 1.0e-3);
        KRATOS_EXPECT_LT(error[i], 1.0e-6 * reference[i]);
    }
}

} // namespace

/// The sum of the weights is the area of the overlap, on flat distorted elements with straight edges
KRATOS_TEST_CASE_IN_SUITE(MortarSurfaceIntegrationPlanarOverlap, KratosCoreFastSuite)
{
    ForEachQuadraticPair([](auto Slave, auto Master) {
        constexpr std::size_t num_nodes = decltype(Slave)::value, num_nodes_master = decltype(Master)::value;
        using Utility = MortarSurfaceIntegrationUtility<num_nodes, num_nodes_master>;
        const auto corners = CreatePairCorners<NumSurfaceCorners<num_nodes>>();
        typename Utility::Settings settings;
        settings.ComputeDerivatives = false;
        const auto slave = CreateSurface<num_nodes>(corners.first);

        // The master is moved. In the last position there is no overlap
        for (const double shift : {0.0, 0.2, -0.3, 0.75, 5.0}) {
            auto master_corners = corners.second;
            for (auto& r_corner : master_corners) r_corner[0] += shift;
            const double reference = ReferenceOverlapArea({corners.first.begin(), corners.first.end()}, {master_corners.begin(), master_corners.end()});
            const auto master = Transform(CreateSurface<num_nodes_master>(master_corners), [](double X, double Y, double) -> std::array<double, 3> { return {X, Y, 0.1}; });

            std::vector<typename Utility::PointData> points;
            const bool overlap = Utility::CalculateIntegrationPoints(slave, master, settings, points);
            KRATOS_EXPECT_EQ(overlap, reference > 0.0);
            double area = 0.0;
            for (const auto& r_point : points) area += r_point.Weight;
            KRATOS_EXPECT_LE(std::abs(area - reference), 1.0e-10 * reference);
        }
    });
}

/// The surfaces share an edge, except for the round-off errors. The derivatives must not amplify them
KRATOS_TEST_CASE_IN_SUITE(MortarSurfaceIntegrationCoincidentEdges, KratosCoreFastSuite)
{
    using Utility = MortarSurfaceIntegrationUtility<9, 9>;
    const Utility::Settings settings;
    const std::array<Point2D, 4> corners = {{{0.0, 0.0}, {1.0, -0.1}, {1.3, 1.2}, {0.1, 0.8}}};
    const auto slave = CreateSurface<9>(corners);
    for (const double perturbation : {0.0, 1.0e-15, 1.0e-13, 3.0e-12, 1.0e-10}) {
        // One of the edges of the master is rotated around its center
        std::array<Point2D, 4> master_corners = {{{0.0, perturbation}, {1.0, -0.1 - perturbation}, {1.4, 1.3}, {0.05, 0.9}}};
        const auto master = Transform(CreateSurface<9>(master_corners), [](double X, double Y, double) -> std::array<double, 3> { return {X, Y, 0.1}; });
        Utility::DualData dual;
        Utility::OperatorData operators;
        KRATOS_EXPECT_TRUE(Utility::CalculatePairOperators(slave, master, settings, dual, operators));
        KRATOS_EXPECT_NEAR(SumOfEntries(dual.De), PolygonArea({corners.begin(), corners.end()}), 1.0e-9);
        for (IndexType i_dof = 0; i_dof < Utility::NumDofs; ++i_dof) {
            KRATOS_EXPECT_LT(MaxSurfaceValue(operators.DeltaD[i_dof]), 10.0);
            KRATOS_EXPECT_LT(MaxSurfaceValue(operators.DeltaM[i_dof]), 10.0);
        }
    }
}

/// Small surfaces far from the origin, where the round-off errors of the local coordinates are larger
KRATOS_TEST_CASE_IN_SUITE(MortarSurfaceIntegrationFarFromOrigin, KratosCoreFastSuite)
{
    ForEachQuadraticPair([](auto Slave, auto Master) {
        constexpr std::size_t num_nodes = decltype(Slave)::value, num_nodes_master = decltype(Master)::value;
        using Utility = MortarSurfaceIntegrationUtility<num_nodes, num_nodes_master>;
        const auto corners = CreatePairCorners<NumSurfaceCorners<num_nodes>>();
        const auto calculate_area = [&](const double Size, const double Offset) {
            const auto move = [&](double X, double Y, double Z) -> std::array<double, 3> { return {Size * X + Offset, Size * Y - Offset, Size * Z + Offset}; };
            typename Utility::Settings settings;
            settings.ComputeDerivatives = false;
            std::vector<typename Utility::PointData> points;
            KRATOS_EXPECT_TRUE(Utility::CalculateIntegrationPoints(Transform(CurveSurface(CreateSurface<num_nodes>(corners.first), 0.0, 1.0), move),
                Transform(CurveSurface(CreateSurface<num_nodes_master>(corners.second), 0.05, 0.8), move), settings, points));
            double area = 0.0;
            for (const auto& r_point : points) area += r_point.Weight;
            return area / (Size * Size);
        };
        const double reference = calculate_area(1.0, 0.0);
        KRATOS_EXPECT_NEAR(calculate_area(1.0e-3, 100.0), reference, 1.0e-8 * reference);
    });
}

/// Curved slave completely covered: the area converges with the order of the rule, and does not depend on the master
KRATOS_TEST_CASE_IN_SUITE(MortarSurfaceIntegrationCurvedArea, KratosCoreFastSuite)
{
    const auto check = [](auto Slave, const auto& rGeometryType) {
        constexpr std::size_t num_nodes = decltype(Slave)::value;
        using GeometryType = std::decay_t<decltype(rGeometryType)>;
        using Utility = MortarSurfaceIntegrationUtility<num_nodes, num_nodes>;
        const auto corners = CreatePairCorners<NumSurfaceCorners<num_nodes>>();
        const auto slave = CurveSurface(CreateSurface<num_nodes>(corners.first), 0.0, 1.0);

        // Reference with a rule on 16 x 16 divisions of the parent space
        Geometry<Point>::PointsArrayType nodes;
        for (std::size_t i = 0; i < num_nodes; ++i) nodes.push_back(Kratos::make_shared<Point>(slave(i, 0), slave(i, 1), slave(i, 2)));
        const GeometryType geometry(nodes);
        constexpr std::size_t divisions = 16;
        double reference = 0.0;
        for (std::size_t i = 0; i < divisions; ++i) {
            for (std::size_t j = 0; j < divisions; ++j) {
                for (const auto& r_point : geometry.IntegrationPoints(GeometryData::IntegrationMethod::GI_GAUSS_4)) {
                    array_1d<double, 3> xi = ZeroVector(3);
                    if constexpr (num_nodes == 6) {
                        if (i + j >= divisions) continue;
                        for (const bool inverted : {false, true}) {
                            if (inverted && i + j + 1 >= divisions) continue;
                            xi[0] = (i + (inverted ? 1.0 - r_point.X() : r_point.X())) / divisions;
                            xi[1] = (j + (inverted ? 1.0 - r_point.Y() : r_point.Y())) / divisions;
                            reference += r_point.Weight() * geometry.DeterminantOfJacobian(xi) / (divisions * divisions);
                        }
                    } else {
                        xi[0] = -1.0 + (2.0 * i + 1.0 + r_point.X()) / divisions;
                        xi[1] = -1.0 + (2.0 * j + 1.0 + r_point.Y()) / divisions;
                        reference += r_point.Weight() * geometry.DeterminantOfJacobian(xi) / (divisions * divisions);
                    }
                }
            }
        }

        // The master covers the slave
        std::array<Point2D, NumSurfaceCorners<num_nodes>> master_corners;
        if constexpr (num_nodes == 6) {
            master_corners = {{{-2.0, -2.0}, {-2.0, 6.0}, {6.0, -2.0}}};
        } else {
            master_corners = {{{-2.0, -2.0}, {-2.0, 3.0}, {3.0, 3.0}, {3.0, -2.0}}};
        }
        const auto master = Transform(CreateSurface<num_nodes>(master_corners), [](double X, double Y, double) -> std::array<double, 3> { return {X, Y, 0.5}; });

        std::array<double, 5> error;
        typename Utility::Settings settings;
        settings.ComputeDerivatives = false;
        for (std::size_t order = 1; order <= 5; ++order) {
            settings.IntegrationOrder = order;
            std::vector<typename Utility::PointData> points;
            KRATOS_EXPECT_TRUE(Utility::CalculateIntegrationPoints(slave, master, settings, points));
            double area = 0.0;
            for (const auto& r_point : points) area += r_point.Weight;
            error[order - 1] = std::abs(area - reference) / reference;
        }
        KRATOS_EXPECT_LT(error[2], 0.2 * error[0]);
        KRATOS_EXPECT_LT(error[4], 0.2 * error[2]);
        KRATOS_EXPECT_LT(error[4], 1.0e-6);
    };
    check(std::integral_constant<std::size_t, 6>(), Triangle3D6<Point>(Geometry<Point>::PointsArrayType(6)));
    check(std::integral_constant<std::size_t, 8>(), Quadrilateral3D8<Point>(Geometry<Point>::PointsArrayType(8)));
    check(std::integral_constant<std::size_t, 9>(), Quadrilateral3D9<Point>(Geometry<Point>::PointsArrayType(9)));
}

/// Biorthogonality, partition of unity and balance of the operators, on curved and partially covered elements
KRATOS_TEST_CASE_IN_SUITE(MortarSurfaceIntegrationOperatorProperties, KratosCoreFastSuite)
{
    ForEachQuadraticPair([](auto Slave, auto Master) {
        constexpr std::size_t num_nodes = decltype(Slave)::value, num_nodes_master = decltype(Master)::value;
        using Utility = MortarSurfaceIntegrationUtility<num_nodes, num_nodes_master>;
        const auto corners = CreatePairCorners<NumSurfaceCorners<num_nodes>>();
        typename Utility::Settings settings;
        settings.ComputeDerivatives = false;
        settings.Alpha = MortarDualBasisUtility<num_nodes>::ContactAlpha;
        for (const double curvature : {0.0, 1.0}) {
            const auto slave = CurveSurface(CreateSurface<num_nodes>(corners.first), 0.0, curvature);
            const auto master = CurveSurface(CreateSurface<num_nodes_master>(corners.second), 0.05, 0.8 * curvature);
            typename Utility::DualData dual;
            typename Utility::OperatorData operators;
            KRATOS_EXPECT_TRUE(Utility::CalculatePairOperators(slave, master, settings, dual, operators));

            const double area = SumOfEntries(dual.De);
            KRATOS_EXPECT_LT(MaxSurfaceDifference(operators.D, dual.De), 1.0e-12 * area);
            for (std::size_t j = 0; j < num_nodes; ++j) {
                double sum = 0.0;
                for (std::size_t i = 0; i < num_nodes; ++i) sum += dual.Ae(i, j);
                KRATOS_EXPECT_NEAR(sum, 1.0, 1.0e-11);
            }
            for (std::size_t i = 0; i < num_nodes; ++i) {
                double balance = 0.0;
                for (std::size_t j = 0; j < num_nodes; ++j) balance += operators.D(i, j);
                for (std::size_t j = 0; j < num_nodes_master; ++j) balance -= operators.M(i, j);
                KRATOS_EXPECT_LT(std::abs(balance), 1.0e-12 * area);
            }
        }
    });
}

/// Integrals of the shape functions and their products against the geometries of the core, on a completely covered element
KRATOS_TEST_CASE_IN_SUITE(MortarSurfaceIntegrationShapeFunctions, KratosCoreFastSuite)
{
    const auto check = [](auto Slave, const auto& rGeometryType) {
        constexpr std::size_t num_nodes = decltype(Slave)::value;
        using GeometryType = std::decay_t<decltype(rGeometryType)>;
        using Utility = MortarSurfaceIntegrationUtility<num_nodes, num_nodes>;
        const auto slave = [&]() {
            if constexpr (num_nodes == 6) return CreateSurface<6>({{{0.0, 0.0}, {1.0, 0.1}, {0.2, 0.9}}});
            else return CreateSurface<num_nodes>({{{0.0, 0.0}, {1.0, 0.1}, {1.2, 1.0}, {0.2, 0.9}}});
        }();
        Geometry<Point>::PointsArrayType nodes;
        for (std::size_t i = 0; i < num_nodes; ++i) nodes.push_back(Kratos::make_shared<Point>(slave(i, 0), slave(i, 1), slave(i, 2)));
        const GeometryType surface(nodes);
        const Geometry<Point>& geometry = surface;

        // The master is the same surface with an offset, then the local coordinates are the same
        const auto master = Transform(slave, [](double X, double Y, double) -> std::array<double, 3> { return {X, Y, 0.1}; });
        typename Utility::Settings settings;
        settings.ComputeDerivatives = false;
        std::vector<typename Utility::PointData> points;
        KRATOS_EXPECT_TRUE(Utility::CalculateIntegrationPoints(slave, master, settings, points));
        typename Utility::DualData dual;
        typename Utility::SlaveMatrixType same_points_Me = ZeroMatrix(num_nodes, num_nodes);
        for (const auto& r_point : points) {
            KRATOS_EXPECT_LT(norm_2(r_point.XiSlave - r_point.XiMaster), 1.0e-12);
            Utility::AddDualContribution(r_point, false, dual);
            array_1d<double, 3> xi = ZeroVector(3);
            xi[0] = r_point.XiSlave[0];
            xi[1] = r_point.XiSlave[1];
            Vector N;
            geometry.ShapeFunctionsValues(N, xi);
            noalias(same_points_Me) += r_point.Weight * outer_prod(N, N);
        }
        KRATOS_EXPECT_LT(MaxSurfaceDifference(dual.Me, same_points_Me), 1.0e-13);

        typename Utility::SlaveMatrixType reference_De = ZeroMatrix(num_nodes, num_nodes), reference_Me = ZeroMatrix(num_nodes, num_nodes);
        for (const auto& r_point : geometry.IntegrationPoints(GeometryData::IntegrationMethod::GI_GAUSS_5)) {
            Vector N;
            geometry.ShapeFunctionsValues(N, r_point.Coordinates());
            const double weight = r_point.Weight() * geometry.DeterminantOfJacobian(r_point.Coordinates());
            for (std::size_t i = 0; i < num_nodes; ++i) {
                reference_De(i, i) += weight * N[i];
                for (std::size_t j = 0; j < num_nodes; ++j) reference_Me(i, j) += weight * N[i] * N[j];
            }
        }
        KRATOS_EXPECT_LT(MaxSurfaceDifference(dual.De, reference_De), 1.0e-13);
        // The products of the shape functions of the quad9 are of degree 8, and the rule is exact up to degree 6
        if constexpr (num_nodes != 9) {
            KRATOS_EXPECT_LT(MaxSurfaceDifference(dual.Me, reference_Me), 1.0e-13);
        }
    };
    check(std::integral_constant<std::size_t, 6>(), Triangle3D6<Point>(Geometry<Point>::PointsArrayType(6)));
    check(std::integral_constant<std::size_t, 8>(), Quadrilateral3D8<Point>(Geometry<Point>::PointsArrayType(8)));
    check(std::integral_constant<std::size_t, 9>(), Quadrilateral3D9<Point>(Geometry<Point>::PointsArrayType(9)));
}

/// Quadratic fields are the same on both sides of a flat interface: D u_s = M u_m. The shape functions of both sides contain them
KRATOS_TEST_CASE_IN_SUITE(MortarSurfaceIntegrationQuadraticFieldTransfer, KratosCoreFastSuite)
{
    ForEachQuadraticPair([](auto Slave, auto Master) {
        constexpr std::size_t num_nodes = decltype(Slave)::value, num_nodes_master = decltype(Master)::value;
        using Utility = MortarSurfaceIntegrationUtility<num_nodes, num_nodes_master>;
        BoundedMatrix<double, num_nodes, 3> slave;
        BoundedMatrix<double, num_nodes_master, 3> master;
        if constexpr (num_nodes == 6) {
            slave = CreateSurface<num_nodes>({{{0.0, 0.0}, {1.0, 0.1}, {0.2, 0.9}}});
            master = CreateSurface<num_nodes_master>({{{0.3, 1.1}, {1.2, 0.2}, {0.1, -0.2}}});
        } else {
            slave = CreateSurface<num_nodes>({{{0.0, 0.0}, {1.0, 0.1}, {1.2, 1.0}, {0.2, 0.9}}});
            master = CreateSurface<num_nodes_master>({{{0.3, 1.1}, {1.4, 1.3}, {1.5, 0.4}, {0.4, 0.2}}});
        }
        // Linear fields only, if the master is linear
        const double factor = num_nodes_master > 4 ? 1.0 : 0.0;
        const auto field = [factor](const double X, const double Y) {
            return 0.3 + 1.2 * X - 0.7 * Y + factor * (0.9 * X * X - 1.1 * X * Y + 0.4 * Y * Y);
        };

        typename Utility::Settings settings;
        settings.ComputeDerivatives = false;
        settings.Alpha = MortarDualBasisUtility<num_nodes>::ContactAlpha;
        typename Utility::DualData dual;
        typename Utility::OperatorData operators;
        KRATOS_EXPECT_TRUE(Utility::CalculatePairOperators(slave, master, settings, dual, operators));
        for (std::size_t i = 0; i < num_nodes; ++i) {
            double difference = 0.0;
            for (std::size_t j = 0; j < num_nodes; ++j) difference += operators.D(i, j) * field(slave(j, 0), slave(j, 1));
            for (std::size_t j = 0; j < num_nodes_master; ++j) difference -= operators.M(i, j) * field(master(j, 0), master(j, 1));
            KRATOS_EXPECT_NEAR(difference, 0.0, 1.0e-12);
        }
    });
}

/// The operators do not change with a rigid motion
KRATOS_TEST_CASE_IN_SUITE(MortarSurfaceIntegrationRigidMotion, KratosCoreFastSuite)
{
    const auto rotate = [](const double X, const double Y, const double Z) -> std::array<double, 3> {
        const double c1 = std::cos(0.7), s1 = std::sin(0.7), c2 = std::cos(-1.9), s2 = std::sin(-1.9);
        const double x = c1 * X - s1 * Y, y = s1 * X + c1 * Y;
        return {x + 3.0, c2 * y - s2 * Z - 1.0, s2 * y + c2 * Z + 0.5};
    };
    ForEachQuadraticPair([&rotate](auto Slave, auto Master) {
        constexpr std::size_t num_nodes = decltype(Slave)::value, num_nodes_master = decltype(Master)::value;
        using Utility = MortarSurfaceIntegrationUtility<num_nodes, num_nodes_master>;
        const auto corners = CreatePairCorners<NumSurfaceCorners<num_nodes>>();
        const auto slave = CurveSurface(CreateSurface<num_nodes>(corners.first), 0.0, 1.0);
        const auto master = CurveSurface(CreateSurface<num_nodes_master>(corners.second), 0.05, 0.8);
        typename Utility::Settings settings;
        settings.ComputeDerivatives = false;
        std::array<typename Utility::DualData, 2> dual;
        std::array<typename Utility::OperatorData, 2> operators;
        KRATOS_EXPECT_TRUE(Utility::CalculatePairOperators(slave, master, settings, dual[0], operators[0]));
        KRATOS_EXPECT_TRUE(Utility::CalculatePairOperators(Transform(slave, rotate), Transform(master, rotate), settings, dual[1], operators[1]));
        KRATOS_EXPECT_LT(MaxSurfaceDifference(operators[0].D, operators[1].D), 1.0e-12);
        KRATOS_EXPECT_LT(MaxSurfaceDifference(operators[0].M, operators[1].M), 1.0e-12);
    });
}

/// An open gap must have positive weighted gaps, also if it varies and only a narrow part of the slave has a pair
KRATOS_TEST_CASE_IN_SUITE(MortarSurfaceIntegrationWeightedGapSign, KratosCoreFastSuite)
{
    ForEachQuadraticPair([](auto Slave, auto Master) {
        constexpr std::size_t num_nodes = decltype(Slave)::value, num_nodes_master = decltype(Master)::value;
        using Utility = MortarSurfaceIntegrationUtility<num_nodes, num_nodes_master>;
        const auto get_corners = [](const std::vector<Point2D>& rTriangle, const std::vector<Point2D>& rQuadrilateral, auto NumCorners) {
            std::array<Point2D, decltype(NumCorners)::value> corners;
            std::copy_n(NumCorners == 3 ? rTriangle.begin() : rQuadrilateral.begin(), corners.size(), corners.begin());
            return corners;
        };
        const auto slave = CreateSurface<num_nodes>(get_corners({{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}}, {{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}},
            std::integral_constant<std::size_t, NumSurfaceCorners<num_nodes>>()));

        for (const double begin : {0.96, 0.99, 0.9999}) { // The slave has a pair for X > begin
            const auto master = Transform(CreateSurface<num_nodes_master>(get_corners({{begin, -1.0}, {3.0, 0.2}, {begin, 2.0}}, {{begin, -1.0}, {3.0, -1.0}, {3.0, 2.0}, {begin, 2.0}},
                std::integral_constant<std::size_t, NumSurfaceCorners<num_nodes_master>>())), [&begin](double X, double Y, double) -> std::array<double, 3> { return {X, Y, 0.01 + X - begin}; });
            typename Utility::Settings settings;
            settings.ComputeDerivatives = false;
            settings.Alpha = MortarDualBasisUtility<num_nodes>::ContactAlpha;
            typename Utility::DualData dual;
            typename Utility::OperatorData operators, dual_operators;
            settings.ConditionNumberLimit = 1.0e20;
            KRATOS_EXPECT_TRUE(Utility::CalculatePairOperators(slave, master, settings, dual, dual_operators));
            settings.ConditionNumberLimit = MortarDualBasisUtility<num_nodes>::ContactConditionNumberLimit;
            KRATOS_EXPECT_TRUE(Utility::CalculatePairOperators(slave, master, settings, dual, operators));

            double min_dual_gap = 0.0;
            const double area = SumOfEntries(operators.D);
            for (std::size_t i = 0; i < num_nodes; ++i) {
                const double weight = sum(row(operators.D, i));
                KRATOS_EXPECT_NEAR(sum(row(operators.GapD, i)), weight, 1.0e-12 * area);
                KRATOS_EXPECT_NEAR(sum(row(operators.M, i)), weight, 1.0e-12 * area);
                const double gap = inner_prod(row(operators.M, i), column(master, 2)); // The slave has Z = 0
                KRATOS_EXPECT_GT(gap, 0.0);
                KRATOS_EXPECT_GT(gap, (0.01 - 1.0e-6) * weight);
                KRATOS_EXPECT_LT(gap, (0.01 + 1.0 - begin + 1.0e-6) * weight);
                min_dual_gap = std::min(min_dual_gap, inner_prod(row(dual_operators.M, i), column(master, 2)) / weight);
            }
            KRATOS_EXPECT_LT(min_dual_gap, -0.1); // The dual shape functions do not have this property
        }
    });
}

/// The operators of the parts too small for the dual shape functions, tested on normal overlaps
KRATOS_TEST_CASE_IN_SUITE(MortarSurfaceIntegrationSliver, KratosCoreFastSuite)
{
    ForEachQuadraticPair([](auto Slave, auto Master) {
        constexpr std::size_t num_nodes = decltype(Slave)::value, num_nodes_master = decltype(Master)::value;
        using Utility = MortarSurfaceIntegrationUtility<num_nodes, num_nodes_master>;
        const auto corners = CreatePairCorners<NumSurfaceCorners<num_nodes>>();
        const auto slave = CurveSurface(CreateSurface<num_nodes>(corners.first), 0.0, 1.0);
        const auto master = CurveSurface(CreateSurface<num_nodes_master>(corners.second), 0.05, 0.8);
        typename Utility::Settings settings;
        settings.ComputeDerivatives = false;
        settings.Alpha = MortarDualBasisUtility<num_nodes>::ContactAlpha;
        typename Utility::DualData dual, dual_sliver;
        typename Utility::OperatorData operators, operators_sliver;
        KRATOS_EXPECT_TRUE(Utility::CalculatePairOperators(slave, master, settings, dual, operators));
        settings.ConditionNumberLimit = 0.0;
        KRATOS_EXPECT_TRUE(Utility::CalculatePairOperators(slave, master, settings, dual_sliver, operators_sliver));

        // Without lumping only in the gap
        KRATOS_EXPECT_EQ(MaxSurfaceDifference(operators.GapD, operators.D), 0.0);
        KRATOS_EXPECT_GT(MaxSurfaceDifference(operators_sliver.GapD, operators_sliver.D), 1.0e-3 * SumOfEntries(dual.De));

        // Same D and same sum of the rows of M. The forces of a constant multiplier are also the same
        const double tolerance = 1.0e-12 * SumOfEntries(dual.De);
        KRATOS_EXPECT_LT(MaxSurfaceDifference(operators.D, operators_sliver.D), tolerance);
        const Matrix difference = operators.M - operators_sliver.M;
        KRATOS_EXPECT_GT(MaxSurfaceValue(difference), 1.0e-3 * SumOfEntries(dual.De));
        for (std::size_t i = 0; i < num_nodes; ++i) KRATOS_EXPECT_LT(std::abs(sum(row(difference, i))), tolerance);
        for (std::size_t i = 0; i < num_nodes_master; ++i) KRATOS_EXPECT_LT(std::abs(sum(column(difference, i))), tolerance);

        CheckSurfaceDerivatives<num_nodes, num_nodes_master>(slave, master, settings.Alpha, true);
    });
}

KRATOS_TEST_CASE_IN_SUITE(MortarSurfaceIntegrationDerivatives, KratosCoreFastSuite)
{
    const auto check = [](auto Slave, auto Master) {
        constexpr std::size_t num_nodes = decltype(Slave)::value, num_nodes_master = decltype(Master)::value;
        const auto slave_corners = CreatePairCorners<NumSurfaceCorners<num_nodes>>().first;
        const auto master_corners = CreatePairCorners<NumSurfaceCorners<num_nodes_master>>().second;
        for (const double curvature : {0.0, 1.0}) {
            const auto slave = CurveSurface(CreateSurface<num_nodes>(slave_corners), 0.0, curvature);
            const auto master = CurveSurface(CreateSurface<num_nodes_master>(master_corners), 0.05, 0.8 * curvature);
            CheckSurfaceDerivatives<num_nodes, num_nodes_master>(slave, master, num_nodes <= 4 ? 0.0 : MortarDualBasisUtility<num_nodes>::ContactAlpha);
        }
    };
    ForEachQuadraticPair(check);
    check(std::integral_constant<std::size_t, 3>(), std::integral_constant<std::size_t, 4>());
    check(std::integral_constant<std::size_t, 4>(), std::integral_constant<std::size_t, 3>());
}

/// On flat linear surfaces the integration cells are the ones of ExactMortarIntegrationUtility
KRATOS_TEST_CASE_IN_SUITE(MortarSurfaceIntegrationLinearConsistency, KratosCoreFastSuite)
{
    const auto check = [](auto Slave, const auto& rGeometryType) {
        constexpr std::size_t num_nodes = decltype(Slave)::value;
        using GeometryType = std::decay_t<decltype(rGeometryType)>;
        using Utility = MortarSurfaceIntegrationUtility<num_nodes, num_nodes>;
        auto corners = CreatePairCorners<num_nodes>();
        if constexpr (num_nodes == 4) corners.first[2] = {1.1, 0.7}; // A parallelogram, then both rules are exact
        const auto slave = CreateSurface<num_nodes>(corners.first);
        const auto master = Transform(CreateSurface<num_nodes>(corners.second), [](double X, double Y, double) -> std::array<double, 3> { return {X, Y, 0.1}; });

        Geometry<Node>::PointsArrayType slave_nodes, master_nodes;
        for (std::size_t i = 0; i < num_nodes; ++i) {
            slave_nodes.push_back(Kratos::make_intrusive<Node>(i + 1, slave(i, 0), slave(i, 1), slave(i, 2)));
            master_nodes.push_back(Kratos::make_intrusive<Node>(num_nodes + i + 1, master(i, 0), master(i, 1), master(i, 2)));
        }
        const GeometryType slave_geometry(slave_nodes), master_geometry(master_nodes);
        array_1d<double, 3> normal = ZeroVector(3);
        normal[2] = 1.0;
        using ExactUtility = ExactMortarIntegrationUtility<3, num_nodes>;
        ExactUtility exact_utility;
        typename ExactUtility::ConditionArrayListType cells;
        KRATOS_EXPECT_TRUE(exact_utility.GetExactIntegration(slave_geometry, normal, master_geometry, -normal, cells));

        typename Utility::SlaveMatrixType reference_De = ZeroMatrix(num_nodes, num_nodes), reference_Me = ZeroMatrix(num_nodes, num_nodes);
        for (const auto& r_cell : cells) {
            Geometry<Point>::PointsArrayType vertices;
            for (std::size_t i = 0; i < 3; ++i) {
                array_1d<double, 3> global;
                slave_geometry.GlobalCoordinates(global, r_cell[i]);
                vertices.push_back(Kratos::make_shared<Point>(global));
            }
            const Triangle3D3<Point> cell(vertices);
            for (const auto& r_point : cell.IntegrationPoints(GeometryData::IntegrationMethod::GI_GAUSS_4)) {
                array_1d<double, 3> global, local;
                cell.GlobalCoordinates(global, r_point);
                slave_geometry.PointLocalCoordinates(local, global);
                Vector N;
                slave_geometry.ShapeFunctionsValues(N, local);
                const double weight = r_point.Weight() * 2.0 * cell.Area();
                for (std::size_t i = 0; i < num_nodes; ++i) {
                    reference_De(i, i) += weight * N[i];
                    for (std::size_t j = 0; j < num_nodes; ++j) reference_Me(i, j) += weight * N[i] * N[j];
                }
            }
        }

        typename Utility::Settings settings;
        settings.ComputeDerivatives = false;
        std::vector<typename Utility::PointData> points;
        KRATOS_EXPECT_TRUE(Utility::CalculateIntegrationPoints(slave, master, settings, points));
        typename Utility::DualData dual;
        for (const auto& r_point : points) Utility::AddDualContribution(r_point, false, dual);
        KRATOS_EXPECT_LT(MaxSurfaceDifference(dual.De, reference_De), 1.0e-13);
        KRATOS_EXPECT_LT(MaxSurfaceDifference(dual.Me, reference_Me), 1.0e-13);
        CheckSurfaceDerivatives<num_nodes, num_nodes>(slave, master, 0.0);
    };
    check(std::integral_constant<std::size_t, 3>(), Triangle3D3<Node>(Geometry<Node>::PointsArrayType(3)));
    check(std::integral_constant<std::size_t, 4>(), Quadrilateral3D4<Node>(Geometry<Node>::PointsArrayType(4)));
}

} // namespace Kratos::Testing
