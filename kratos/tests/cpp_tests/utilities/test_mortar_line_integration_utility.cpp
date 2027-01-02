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
#include "geometries/line_2d_2.h"
#include "geometries/line_2d_3.h"
#include "includes/mortar_classes.h"
#include "integration/line_gauss_legendre_integration_points.h"
#include "testing/testing.h"
#include "utilities/exact_mortar_segmentation_utility.h"
#include "utilities/mortar_dual_basis_utility.h"
#include "utilities/mortar_line_integration_utility.h"

namespace Kratos::Testing
{
namespace
{

using Utility33 = MortarLineIntegrationUtility<3, 3>;
using Utility32 = MortarLineIntegrationUtility<3, 2>;
using Utility22 = MortarLineIntegrationUtility<2, 2>;

/// Nodes with end points (X0, Y0), (X1, Y1). The middle node, if any, is moved from the center by (Dx, Dy)
template<std::size_t TNumNodes>
BoundedMatrix<double, TNumNodes, 2> CreateLine(
    const double X0, const double Y0,
    const double X1, const double Y1,
    const double Dx = 0.0, const double Dy = 0.0
    )
{
    BoundedMatrix<double, TNumNodes, 2> coordinates;
    coordinates(0, 0) = X0; coordinates(0, 1) = Y0;
    coordinates(1, 0) = X1; coordinates(1, 1) = Y1;
    if constexpr (TNumNodes == 3) {
        coordinates(2, 0) = 0.5 * (X0 + X1) + Dx;
        coordinates(2, 1) = 0.5 * (Y0 + Y1) + Dy;
    }
    return coordinates;
}

template<class TUtility>
bool ComputePair(
    const typename TUtility::SlaveNodalType& rSlave,
    const typename TUtility::MasterNodalType& rMaster,
    typename TUtility::DualData& rDual,
    typename TUtility::OperatorData& rOperators,
    const double Alpha = 0.0
    )
{
    typename TUtility::NormalData normals;
    TUtility::CalculateElementNormals(rSlave, normals);
    return TUtility::CalculatePairOperators(rSlave, normals, rMaster, rDual, rOperators, TUtility::DefaultConditionNumberLimit, Alpha);
}

template<class TMatrix1, class TMatrix2>
double MaxDifference(const TMatrix1& rA, const TMatrix2& rB)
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
double MaxValue(const TMatrix& rA)
{
    return MaxDifference(rA, ZeroMatrix(rA.size1(), rA.size2()));
}

/// Checks the derivatives of Ae, D and M against central finite differences
template<class TUtility>
void CheckDerivatives(
    const typename TUtility::SlaveNodalType& rSlave,
    const typename TUtility::MasterNodalType& rMaster,
    const double Size,
    const double Alpha = 0.0
    )
{
    typename TUtility::DualData dual;
    typename TUtility::OperatorData operators;
    KRATOS_EXPECT_TRUE(ComputePair<TUtility>(rSlave, rMaster, dual, operators, Alpha));

    const double step = 1.0e-7 * Size;
    const std::size_t num_slave_dofs = TUtility::NumSlaveDofs;

    double error_a = 0.0, error_d = 0.0, error_m = 0.0;
    double reference_a = 0.0, reference_d = 0.0, reference_m = 0.0;
    for (std::size_t i_dof = 0; i_dof < TUtility::NumDofs; ++i_dof) {
        std::array<typename TUtility::DualData, 2> perturbed_dual;
        std::array<typename TUtility::OperatorData, 2> perturbed_operators;
        for (std::size_t side = 0; side < 2; ++side) {
            auto slave = rSlave;
            auto master = rMaster;
            const double delta = side == 0 ? step : -step;
            if (i_dof < num_slave_dofs) {
                slave(i_dof / 2, i_dof % 2) += delta;
            } else {
                master((i_dof - num_slave_dofs) / 2, i_dof % 2) += delta;
            }
            KRATOS_EXPECT_TRUE(ComputePair<TUtility>(slave, master, perturbed_dual[side], perturbed_operators[side], Alpha));
        }
        const Matrix delta_a = (perturbed_dual[0].Ae - perturbed_dual[1].Ae) / (2.0 * step);
        const Matrix delta_d = (perturbed_operators[0].D - perturbed_operators[1].D) / (2.0 * step);
        const Matrix delta_m = (perturbed_operators[0].M - perturbed_operators[1].M) / (2.0 * step);

        error_a = std::max(error_a, MaxDifference(delta_a, dual.DeltaAe[i_dof]));
        error_d = std::max(error_d, MaxDifference(delta_d, operators.DeltaD[i_dof]));
        error_m = std::max(error_m, MaxDifference(delta_m, operators.DeltaM[i_dof]));
        const Matrix delta_gap_d = (perturbed_operators[0].GapD - perturbed_operators[1].GapD) / (2.0 * step);
        error_d = std::max(error_d, MaxDifference(delta_gap_d, operators.DeltaGapD[i_dof]));
        reference_a = std::max(reference_a, MaxValue(delta_a));
        reference_d = std::max(reference_d, MaxValue(delta_d));
        reference_m = std::max(reference_m, MaxValue(delta_m));
    }

    // The scale of Ae is O(1) and it can be constant, D and M scale with the size
    KRATOS_EXPECT_LT(error_a, 1.0e-6 * std::max(reference_a, 1.0 / Size));
    KRATOS_EXPECT_LT(error_d, 1.0e-6 * reference_d);
    KRATOS_EXPECT_LT(error_m, 1.0e-6 * reference_m);
}

/// Checks the biorthogonality, the partition of unity and the balance of the operators
template<class TUtility>
void CheckOperatorProperties(
    const typename TUtility::SlaveNodalType& rSlave,
    const typename TUtility::MasterNodalType& rMaster,
    const double Alpha = 0.0
    )
{
    typename TUtility::DualData dual;
    typename TUtility::OperatorData operators;
    KRATOS_EXPECT_TRUE(ComputePair<TUtility>(rSlave, rMaster, dual, operators, Alpha));

    double length = 0.0;
    for (std::size_t i = 0; i < dual.De.size1(); ++i) {
        for (std::size_t j = 0; j < dual.De.size2(); ++j) length += dual.De(i, j);
    }

    // Biorthogonality: D is equal to De, which is diagonal without basis transformation
    KRATOS_EXPECT_LT(MaxDifference(operators.D, dual.De), 1.0e-12 * length);

    // Partition of unity: the columns of Ae add up to one
    for (std::size_t j = 0; j < dual.Ae.size2(); ++j) {
        double sum = 0.0;
        for (std::size_t i = 0; i < dual.Ae.size1(); ++i) {
            sum += dual.Ae(i, j);
        }
        KRATOS_EXPECT_NEAR(sum, 1.0, 1.0e-12);
    }

    // Linear momentum: the rows of D and M add up to the same value
    for (std::size_t i = 0; i < operators.D.size1(); ++i) {
        double balance = 0.0;
        for (std::size_t j = 0; j < operators.D.size2(); ++j) balance += operators.D(i, j);
        for (std::size_t j = 0; j < operators.M.size2(); ++j) balance -= operators.M(i, j);
        KRATOS_EXPECT_LT(std::abs(balance), 1.0e-12 * length);
    }
}

} // namespace

/// Straight line3 in full contact: integrals of the shape functions and dual shape functions of Popp (2012), eq. (3.69)
KRATOS_TEST_CASE_IN_SUITE(MortarLineIntegrationReferenceLine3, KratosCoreFastSuite)
{
    const auto slave = CreateLine<3>(-1.0, 0.0, 1.0, 0.0);
    const auto master = CreateLine<3>(2.0, 0.0, -2.0, 0.0);

    Utility33::DualData dual;
    Utility33::OperatorData operators;
    KRATOS_EXPECT_TRUE(ComputePair<Utility33>(slave, master, dual, operators));

    KRATOS_EXPECT_NEAR(dual.De(0, 0), 1.0 / 3.0, 1.0e-14);
    KRATOS_EXPECT_NEAR(dual.De(1, 1), 1.0 / 3.0, 1.0e-14);
    KRATOS_EXPECT_NEAR(dual.De(2, 2), 4.0 / 3.0, 1.0e-14);

    BoundedMatrix<double, 3, 3> reference;
    reference(0, 0) =  1.5; reference(0, 1) =  0.5; reference(0, 2) = -0.25;
    reference(1, 0) =  0.5; reference(1, 1) =  1.5; reference(1, 2) = -0.25;
    reference(2, 0) = -1.0; reference(2, 1) = -1.0; reference(2, 2) =  1.5;
    KRATOS_EXPECT_MATRIX_NEAR(dual.Ae, reference, 1.0e-12);
}

/// Basis transformation of the line3 for contact, on curved and partially covered elements
KRATOS_TEST_CASE_IN_SUITE(MortarLineIntegrationContactBasisTransformation, KratosCoreFastSuite)
{
    constexpr double alpha = MortarDualBasisUtility<3>::ContactAlpha;
    const auto slave = CreateLine<3>(0.0, 0.0, 1.0, 0.1, 0.03, 0.08);
    for (const double start : {-0.2, 0.55}) {
        const auto master_3 = CreateLine<3>(1.4, 0.15, start, 0.05, 0.02, 0.05);
        CheckOperatorProperties<Utility33>(slave, master_3, alpha);
        CheckDerivatives<Utility33>(slave, master_3, 1.0, alpha);

        const auto master_2 = CreateLine<2>(1.4, 0.15, start, 0.05);
        CheckOperatorProperties<Utility32>(slave, master_2, alpha);
        CheckDerivatives<Utility32>(slave, master_2, 1.0, alpha);
    }

    // The integrals of the transformed shape functions are the sums of the rows of De. Only half of the element is covered
    const auto minimum_integral = [](const double Alpha) {
        Utility33::DualData dual;
        Utility33::OperatorData operators;
        KRATOS_EXPECT_TRUE(ComputePair<Utility33>(CreateLine<3>(-1.0, 0.0, 1.0, 0.0), CreateLine<3>(2.0, 0.0, 0.0, 0.0), dual, operators, Alpha));
        double minimum = 1.0;
        for (std::size_t i = 0; i < 3; ++i) minimum = std::min(minimum, dual.De(i, 0) + dual.De(i, 1) + dual.De(i, 2));
        return minimum;
    };
    KRATOS_EXPECT_NEAR(minimum_integral(0.0), -1.0 / 12.0, 1.0e-14);
    KRATOS_EXPECT_NEAR(minimum_integral(alpha), 1.0 / 12.0, 1.0e-14);
}

KRATOS_TEST_CASE_IN_SUITE(MortarLineIntegrationNormals, KratosCoreFastSuite)
{
    const auto slave = CreateLine<3>(0.1, 0.2, 1.3, 0.5, 0.05, 0.12);
    Utility33::NormalData normals;
    Utility33::CalculateElementNormals(slave, normals);

    // Same orientation as the geometry
    Geometry<Point>::PointsArrayType points;
    for (std::size_t i = 0; i < 3; ++i) {
        points.push_back(Kratos::make_shared<Point>(slave(i, 0), slave(i, 1), 0.0));
    }
    const Line2D3<Point> geometry(points);
    const std::array<double, 3> xi_nodes = {-1.0, 1.0, 0.0};
    for (std::size_t i = 0; i < 3; ++i) {
        array_1d<double, 3> local_coordinates = ZeroVector(3);
        local_coordinates[0] = xi_nodes[i];
        const array_1d<double, 3> normal = geometry.UnitNormal(local_coordinates);
        KRATOS_EXPECT_NEAR(normals.Normals(i, 0), normal[0], 1.0e-14);
        KRATOS_EXPECT_NEAR(normals.Normals(i, 1), normal[1], 1.0e-14);
    }

    const double step = 1.0e-7;
    for (std::size_t i_dof = 0; i_dof < Utility33::NumDofs; ++i_dof) {
        Matrix difference = ZeroMatrix(3, 2);
        if (i_dof < Utility33::NumSlaveDofs) {
            auto plus = slave, minus = slave;
            plus(i_dof / 2, i_dof % 2) += step;
            minus(i_dof / 2, i_dof % 2) -= step;
            Utility33::NormalData normals_plus, normals_minus;
            Utility33::CalculateElementNormals(plus, normals_plus);
            Utility33::CalculateElementNormals(minus, normals_minus);
            noalias(difference) = (normals_plus.Normals - normals_minus.Normals) / (2.0 * step);
        }
        KRATOS_EXPECT_LT(MaxDifference(difference, normals.DeltaNormals[i_dof]), 1.0e-7);
    }
}

KRATOS_TEST_CASE_IN_SUITE(MortarLineIntegrationSegments, KratosCoreFastSuite)
{
    const auto slave = CreateLine<3>(0.0, 0.0, 2.0, 0.0);
    Utility33::NormalData normals;
    Utility33::CalculateElementNormals(slave, normals);
    Utility33::SegmentData segment;

    // Master covering the slave
    KRATOS_EXPECT_TRUE(Utility33::CalculateSegment(slave, normals, CreateLine<3>(3.0, 0.1, -1.0, 0.1), segment));
    KRATOS_EXPECT_NEAR(segment.Xi[0], -1.0, 1.0e-12);
    KRATOS_EXPECT_NEAR(segment.Xi[1], 1.0, 1.0e-12);

    // Overlap on one side
    KRATOS_EXPECT_TRUE(Utility33::CalculateSegment(slave, normals, CreateLine<3>(3.0, 0.1, 0.5, 0.1), segment));
    KRATOS_EXPECT_NEAR(segment.Xi[0], -0.5, 1.0e-12);
    KRATOS_EXPECT_NEAR(segment.Xi[1], 1.0, 1.0e-12);

    // Master inside of the slave
    KRATOS_EXPECT_TRUE(Utility33::CalculateSegment(slave, normals, CreateLine<3>(1.5, 0.1, 0.5, 0.1), segment));
    KRATOS_EXPECT_NEAR(segment.Xi[0], -0.5, 1.0e-12);
    KRATOS_EXPECT_NEAR(segment.Xi[1], 0.5, 1.0e-12);

    // No overlap, and overlap in just one point
    KRATOS_EXPECT_FALSE(Utility33::CalculateSegment(slave, normals, CreateLine<3>(4.0, 0.1, 2.5, 0.1), segment));
    KRATOS_EXPECT_FALSE(Utility33::CalculateSegment(slave, normals, CreateLine<3>(4.0, 0.1, 2.0, 0.1), segment));
}

/// The integrated length of a parabolic slave converges to the exact arc length with the quadrature order
KRATOS_TEST_CASE_IN_SUITE(MortarLineIntegrationCurvedLength, KratosCoreFastSuite)
{
    // y = h (1 - x^2) with x in [-1, 1]
    const double height = 0.2;
    const auto slave = CreateLine<3>(-1.0, 0.0, 1.0, 0.0, 0.0, height);
    const double slope = 2.0 * height;
    const double exact = std::sqrt(1.0 + slope * slope) + std::asinh(slope) / slope;

    Utility33::NormalData normals;
    Utility33::CalculateElementNormals(slave, normals);

    // Two masters on the same parabola, meeting at x = 0.3
    const auto parabola = [height](const double X) { return height * (1.0 - X * X); };
    const auto master_on_parabola = [&parabola](const double X0, const double X1) {
        const double center = 0.5 * (X0 + X1);
        return CreateLine<3>(X0, parabola(X0), X1, parabola(X1), 0.0, parabola(center) - 0.5 * (parabola(X0) + parabola(X1)));
    };
    const std::array<Utility33::MasterNodalType, 2> masters = {master_on_parabola(1.5, 0.3), master_on_parabola(0.3, -1.5)};

    const auto length_error = [&](const auto& rIntegrationPoints) {
        double length = 0.0;
        for (const auto& r_master : masters) {
            Utility33::SegmentData segment;
            KRATOS_EXPECT_TRUE(Utility33::CalculateSegment(slave, normals, r_master, segment));
            for (const auto& r_integration_point : rIntegrationPoints) {
                Utility33::PointData point;
                KRATOS_EXPECT_TRUE(Utility33::CalculatePoint(slave, normals, r_master, segment, r_integration_point.X(), r_integration_point.Weight(), point));
                length += point.Weight;
            }
        }
        return std::abs(length - exact) / exact;
    };

    const double error_2 = length_error(LineGaussLegendreIntegrationPoints2::IntegrationPoints());
    const double error_3 = length_error(LineGaussLegendreIntegrationPoints3::IntegrationPoints());
    const double error_5 = length_error(LineGaussLegendreIntegrationPoints5::IntegrationPoints());
    KRATOS_EXPECT_LT(error_3, 0.2 * error_2);
    KRATOS_EXPECT_LT(error_5, 0.02 * error_3);
    KRATOS_EXPECT_LT(error_5, 1.0e-8);
}

KRATOS_TEST_CASE_IN_SUITE(MortarLineIntegrationOperatorProperties, KratosCoreFastSuite)
{
    const auto straight = CreateLine<3>(0.0, 0.0, 2.0, 0.0);
    const auto curved = CreateLine<3>(0.0, 0.0, 2.0, 0.1, 0.06, 0.15);

    for (const auto& r_slave : {straight, curved}) {
        CheckOperatorProperties<Utility33>(r_slave, CreateLine<3>(2.7, 0.2, -0.6, 0.1, 0.1, 0.12));
        CheckOperatorProperties<Utility33>(r_slave, CreateLine<3>(2.7, 0.2, 0.9, 0.2, 0.0, 0.05));
        CheckOperatorProperties<Utility33>(r_slave, CreateLine<3>(1.6, 0.2, 0.3, 0.2, 0.0, 0.05));
        CheckOperatorProperties<Utility32>(r_slave, CreateLine<2>(2.7, 0.2, 0.9, 0.25));
    }
}

/// Small lines far from the origin, where the round-off errors of the local coordinates are larger
KRATOS_TEST_CASE_IN_SUITE(MortarLineIntegrationFarFromOrigin, KratosCoreFastSuite)
{
    const auto calculate_length = [](const double Size, const double Offset) {
        auto slave = CreateLine<3>(0.0, 0.0, 2.0, 0.1, 0.06, 0.15);
        auto master = CreateLine<3>(2.7, 0.3, 0.9, 0.2, 0.05, 0.05);
        for (auto* p_line : {&slave, &master}) {
            for (IndexType i = 0; i < 3; ++i) {
                (*p_line)(i, 0) = Size * (*p_line)(i, 0) + Offset;
                (*p_line)(i, 1) = Size * (*p_line)(i, 1) - Offset;
            }
        }
        Utility33::DualData dual;
        Utility33::OperatorData operators;
        KRATOS_EXPECT_TRUE(ComputePair<Utility33>(slave, master, dual, operators));
        double length = 0.0;
        for (IndexType i = 0; i < 3; ++i) {
            for (IndexType j = 0; j < 3; ++j) length += dual.De(i, j);
        }
        return length / Size;
    };
    const double reference = calculate_length(1.0, 0.0);
    KRATOS_EXPECT_NEAR(calculate_length(1.0e-3, 100.0), reference, 1.0e-8 * reference);
}

/// The dual shape functions are not used in a sliver, but it contributes
KRATOS_TEST_CASE_IN_SUITE(MortarLineIntegrationSliver, KratosCoreFastSuite)
{
    const auto slave = CreateLine<3>(0.0, 0.0, 2.0, 0.0);
    Utility33::DualData dual;
    Utility33::OperatorData operators;
    KRATOS_EXPECT_TRUE(ComputePair<Utility33>(slave, CreateLine<3>(4.0, 0.0, 1.8, 0.0), dual, operators));
    for (const double alpha : {0.0, MortarDualBasisUtility<3>::ContactAlpha}) {
        const auto master = CreateLine<3>(4.0, 0.0, 1.9998, 0.0);
        KRATOS_EXPECT_TRUE(ComputePair<Utility33>(slave, master, dual, operators, alpha));
        double total = 0.0;
        for (std::size_t i = 0; i < 3; ++i) {
            KRATOS_EXPECT_NEAR(sum(row(operators.D, i)), sum(row(operators.M, i)), 1.0e-15);
            total += sum(row(operators.D, i));
        }
        KRATOS_EXPECT_NEAR(total, 2.0e-4, 1.0e-13);
        CheckDerivatives<Utility33>(slave, master, 2.0e-3, alpha);
    }
    KRATOS_EXPECT_FALSE(ComputePair<Utility33>(slave, CreateLine<3>(4.0, 0.0, 2.1, 0.0), dual, operators));
}

KRATOS_TEST_CASE_IN_SUITE(MortarLineIntegrationDerivativesFull, KratosCoreFastSuite)
{
    const auto slave = CreateLine<3>(0.0, 0.0, 2.0, 0.1, 0.06, 0.15);
    CheckDerivatives<Utility33>(slave, CreateLine<3>(2.9, 0.2, -0.8, 0.1, 0.1, 0.12), 2.0);
    CheckDerivatives<Utility32>(slave, CreateLine<2>(2.9, 0.2, -0.8, 0.3), 2.0);
}

KRATOS_TEST_CASE_IN_SUITE(MortarLineIntegrationDerivativesPartial, KratosCoreFastSuite)
{
    const auto straight = CreateLine<3>(0.0, 0.0, 2.0, 0.0);
    const auto curved = CreateLine<3>(0.0, 0.0, 2.0, 0.1, 0.06, 0.15);
    for (const auto& r_slave : {straight, curved}) {
        CheckDerivatives<Utility33>(r_slave, CreateLine<3>(2.7, 0.3, 0.9, 0.2, 0.05, 0.05), 2.0); // One side
        CheckDerivatives<Utility33>(r_slave, CreateLine<3>(1.1, 0.3, -0.9, 0.2, 0.05, 0.05), 2.0); // The other side
        CheckDerivatives<Utility33>(r_slave, CreateLine<3>(1.6, 0.3, 0.3, 0.2, 0.03, 0.05), 2.0); // Master inside of the slave
        CheckDerivatives<Utility32>(r_slave, CreateLine<2>(2.7, 0.3, 0.9, 0.2), 2.0);
    }
}

/// On a straight non-matching interface the mortar projection reproduces the quadratic fields. Ae is defined on the slave element
KRATOS_TEST_CASE_IN_SUITE(MortarLineIntegrationQuadraticFieldTransfer, KratosCoreFastSuite)
{
    const std::array<double, 3> slave_ends = {0.0, 0.8, 2.0};
    const std::array<double, 4> master_ends = {-0.1, 0.5, 1.3, 2.2};
    const auto field = [](const double X) { return 1.0 - 0.7 * X + 0.4 * X * X; };

    std::array<double, 5> diagonal = {}, right_hand_side = {}; // Slave nodes: 0, 0.8, 2, and the middle nodes
    const std::array<std::array<std::size_t, 3>, 2> connectivities = {{{0, 1, 3}, {1, 2, 4}}};
    const std::array<double, 5> nodes = {0.0, 0.8, 2.0, 0.4, 1.4};

    for (std::size_t i_slave = 0; i_slave < 2; ++i_slave) {
        const auto slave = CreateLine<3>(slave_ends[i_slave], 0.0, slave_ends[i_slave + 1], 0.0);
        Utility33::NormalData normals;
        Utility33::CalculateElementNormals(slave, normals);

        std::vector<std::pair<Utility33::MasterNodalType, Utility33::PointData>> points;
        Utility33::DualData dual;
        for (std::size_t i_master = 0; i_master < 3; ++i_master) {
            const auto master = CreateLine<3>(master_ends[i_master + 1], 0.0, master_ends[i_master], 0.0);
            Utility33::SegmentData segment;
            if (Utility33::CalculateSegment(slave, normals, master, segment)) {
                for (const auto& r_integration_point : LineGaussLegendreIntegrationPoints5::IntegrationPoints()) {
                    Utility33::PointData point;
                    KRATOS_EXPECT_TRUE(Utility33::CalculatePoint(slave, normals, master, segment, r_integration_point.X(), r_integration_point.Weight(), point));
                    Utility33::AddDualContribution(point, dual);
                    points.push_back({master, point});
                }
            }
        }
        KRATOS_EXPECT_TRUE(Utility33::CalculateAe(dual));

        Utility33::OperatorData slave_operators;
        for (const auto& [r_master, r_point] : points) {
            Utility33::OperatorData operators;
            Utility33::AddOperatorContribution(r_point, dual, operators);
            Utility33::AddOperatorContribution(r_point, dual, slave_operators);
            for (std::size_t i = 0; i < 3; ++i) {
                for (std::size_t j = 0; j < 3; ++j) {
                    right_hand_side[connectivities[i_slave][i]] += operators.M(i, j) * field(r_master(j, 0));
                }
            }
        }
        KRATOS_EXPECT_LT(MaxDifference(slave_operators.D, dual.De), 1.0e-12);
        for (std::size_t i = 0; i < 3; ++i) {
            diagonal[connectivities[i_slave][i]] += slave_operators.D(i, i);
        }
    }

    for (std::size_t i = 0; i < 5; ++i) {
        KRATOS_EXPECT_NEAR(right_hand_side[i] / diagonal[i], field(nodes[i]), 1.0e-12);
    }
}

/// The slave line has a corner at its second node, with the normal averaged between both sides. The normals of its nodes are very different
KRATOS_TEST_CASE_IN_SUITE(ExactMortarIntegrationUtilityLineCorner, KratosCoreFastSuite)
{
    const auto master = CreateLine<2>(1.0, 0.0, 0.0, 0.0);
    for (const double gap : {0.0, 0.05, -0.04}) {
        for (const double degrees : {10.0, 30.0, 40.0, 45.0, 60.0, 80.0}) {
            const double angle = degrees * Globals::Pi / 180.0;
            const auto slave = CreateLine<2>(0.5 - std::cos(angle), gap + std::sin(angle), 0.5, gap);

            Model current_model;
            auto& r_model_part = current_model.CreateModelPart("Main");
            r_model_part.AddNodalSolutionStepVariable(NORMAL);
            auto p_slave = Kratos::make_shared<Line2D2<Node>>(
                r_model_part.CreateNewNode(1, slave(0, 0), slave(0, 1), 0.0), r_model_part.CreateNewNode(2, slave(1, 0), slave(1, 1), 0.0));
            auto p_master = Kratos::make_shared<Line2D2<Node>>(
                r_model_part.CreateNewNode(3, master(0, 0), master(0, 1), 0.0), r_model_part.CreateNewNode(4, master(1, 0), master(1, 1), 0.0));
            array_1d<double, 3> normal_slave = ZeroVector(3), normal_corner = ZeroVector(3), normal_master = ZeroVector(3);
            normal_slave[0] = -std::sin(angle);
            normal_slave[1] = -std::cos(angle);
            normal_corner[1] = -1.0;
            normal_master[1] = 1.0;
            (*p_slave)[0].FastGetSolutionStepValue(NORMAL) = normal_slave;
            (*p_slave)[1].FastGetSolutionStepValue(NORMAL) = normal_corner;

            ExactMortarIntegrationUtility<2, 2> exact_utility;
            ExactMortarIntegrationUtility<2, 2>::ConditionArrayListType segments;
            KRATOS_EXPECT_TRUE(exact_utility.GetExactIntegration(*p_slave, normal_slave, *p_master, normal_master, segments));
            KRATOS_EXPECT_EQ(segments.size(), 1);

            // The first point is on the line which goes through the master node in the direction of the normal of the slave
            const double xi = segments[0][0].X();
            const double normal_x = 0.5 * (1.0 - xi) * normal_slave[0];
            const double normal_y = 0.5 * (1.0 - xi) * normal_slave[1] + 0.5 * (1.0 + xi) * normal_corner[1];
            const double x = 0.5 * (1.0 - xi) * slave(0, 0) + 0.5 * (1.0 + xi) * slave(1, 0);
            const double y = 0.5 * (1.0 - xi) * slave(0, 1) + 0.5 * (1.0 + xi) * slave(1, 1);
            KRATOS_EXPECT_NEAR(x * normal_y - y * normal_x, 0.0, 1.0e-12);
            KRATOS_EXPECT_NEAR(segments[0][1].X(), 1.0, 1.0e-12);
            if (gap == 0.0) {
                KRATOS_EXPECT_NEAR(xi, 0.0, 1.0e-12);
            }
        }
    }
}

/// On linear lines the result is the one of ExactMortarIntegrationUtility and MortarOperator
KRATOS_TEST_CASE_IN_SUITE(MortarLineIntegrationLinearConsistency, KratosCoreFastSuite)
{
    const auto slave = CreateLine<2>(0.0, 0.0, 2.0, 0.0);
    const auto master = CreateLine<2>(2.7, 0.1, 0.9, 0.1);

    Utility22::DualData dual;
    Utility22::OperatorData operators;
    KRATOS_EXPECT_TRUE(ComputePair<Utility22>(slave, master, dual, operators));

    Model current_model;
    auto& r_model_part = current_model.CreateModelPart("Main");
    r_model_part.AddNodalSolutionStepVariable(NORMAL);
    auto p_slave = Kratos::make_shared<Line2D2<Node>>(
        r_model_part.CreateNewNode(1, slave(0, 0), slave(0, 1), 0.0), r_model_part.CreateNewNode(2, slave(1, 0), slave(1, 1), 0.0));
    auto p_master = Kratos::make_shared<Line2D2<Node>>(
        r_model_part.CreateNewNode(3, master(0, 0), master(0, 1), 0.0), r_model_part.CreateNewNode(4, master(1, 0), master(1, 1), 0.0));
    array_1d<double, 3> normal_slave = ZeroVector(3), normal_master = ZeroVector(3);
    normal_slave[1] = -1.0;
    normal_master[1] = 1.0;
    for (auto& r_node : *p_slave) r_node.FastGetSolutionStepValue(NORMAL) = normal_slave;
    for (auto& r_node : *p_master) r_node.FastGetSolutionStepValue(NORMAL) = normal_master;

    ExactMortarIntegrationUtility<2, 2> exact_utility;
    ExactMortarIntegrationUtility<2, 2>::ConditionArrayListType segments;
    KRATOS_EXPECT_TRUE(exact_utility.GetExactIntegration(*p_slave, normal_slave, *p_master, normal_master, segments));
    const double xi_0 = segments[0][0].X();
    const double xi_1 = segments[0][1].X();

    DualLagrangeMultiplierOperators<2, 2> reference_dual;
    MortarOperator<2, 2> reference_operators;
    reference_dual.Initialize();
    reference_operators.Initialize();
    BoundedMatrix<double, 2, 2> reference_ae;
    MortarKinematicVariables<2, 2> variables;
    for (std::size_t stage = 0; stage < 2; ++stage) {
        for (const auto& r_integration_point : LineGaussLegendreIntegrationPoints2::IntegrationPoints()) {
            const double xi = 0.5 * (1.0 - r_integration_point.X()) * xi_0 + 0.5 * (1.0 + r_integration_point.X()) * xi_1;
            const double xi_master = (2.7 + 0.9 - 2.0 * (1.0 + xi)) / 1.8;
            variables.Initialize();
            variables.NSlave[0] = 0.5 * (1.0 - xi);
            variables.NSlave[1] = 0.5 * (1.0 + xi);
            variables.NMaster[0] = 0.5 * (1.0 - xi_master);
            variables.NMaster[1] = 0.5 * (1.0 + xi_master);
            variables.DetjSlave = 0.5 * (xi_1 - xi_0);
            if (stage == 0) {
                reference_dual.CalculateAeComponents(variables, r_integration_point.Weight());
            } else {
                noalias(variables.PhiLagrangeMultipliers) = prod(reference_ae, variables.NSlave);
                reference_operators.CalculateMortarOperators(variables, r_integration_point.Weight());
            }
        }
        if (stage == 0) {
            KRATOS_EXPECT_TRUE(reference_dual.CalculateAe(reference_ae));
        }
    }

    KRATOS_EXPECT_MATRIX_NEAR(dual.Ae, reference_ae, 1.0e-12);
    KRATOS_EXPECT_MATRIX_NEAR(operators.D, reference_operators.DOperator, 1.0e-12);
    KRATOS_EXPECT_MATRIX_NEAR(operators.M, reference_operators.MOperator, 1.0e-12);

    CheckDerivatives<Utility22>(slave, master, 2.0);
}

} // namespace Kratos::Testing
