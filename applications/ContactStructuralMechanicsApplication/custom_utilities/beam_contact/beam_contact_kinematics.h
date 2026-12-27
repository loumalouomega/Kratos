// KRATOS    ______            __             __  _____ __                  __                   __
//          / ____/___  ____  / /_____ ______/ /_/ ___// /________  _______/ /___  ___________ _/ /
//         / /   / __ \/ __ \/ __/ __ `/ ___/ __/\__ \/ __/ ___/ / / / ___/ __/ / / / ___/ __ `/ /
//        / /___/ /_/ / / / / /_/ /_/ / /__/ /_ ___/ / /_/ /  / /_/ / /__/ /_/ /_/ / /  / /_/ / /
//        \____/\____/_/ /_/\__/\__,_/\___/\__//____/\__/_/   \__,_/\___/\__/\__,_/_/   \__,_/_/  MECHANICS
//
//  License:         BSD License
//                   license: ContactStructuralMechanicsApplication/license.txt
//
//  Main authors:    Antigravity
//

#pragma once

// System includes
#include <array>
#include <cmath>
#include <limits>

// External includes

// Project includes
#include "includes/define.h"
#include "includes/ublas_interface.h"
#include "utilities/math_utils.h"

namespace Kratos::BeamContactKinematics
{

using Vec3 = array_1d<double, 3>;

/// Result of evaluating the C1 regularized penalty law.
struct PenaltyLawResult {
    double pressure = 0.0;   ///< p(g) >= 0
    double stiffness = 0.0;  ///< k(g) = -dp/dg >= 0
    double potential = 0.0;  ///< Pi(g) = \int_g^\infty p(gamma) dgamma >= 0
    bool is_active = false;  ///< true when p(g) > 0
};

/// Result of bilateral segment-to-segment closest-point projection (AB vs CD).
struct SegmentToSegmentResult {
    double xi = 0.0;                 ///< Parameter on segment AB (unclamped)
    double eta = 0.0;                ///< Parameter on segment CD (unclamped)
    double distance = 0.0;           ///< ||r1(xi) - r2(eta)||
    double sin_alpha_sq = 0.0;       ///< ||a x b||^2 / (||a||^2 ||b||^2)
    Vec3 r1 = ZeroVector(3);         ///< Point on AB: (1-xi)*xA + xi*xB
    Vec3 r2 = ZeroVector(3);         ///< Point on CD: (1-eta)*xC + eta*xD
    Vec3 d = ZeroVector(3);          ///< r1 - r2
    Vec3 normal = ZeroVector(3);     ///< d / ||d|| (zero if ||d|| == 0)
    bool is_parallel = false;        ///< ||a x b||^2 <= parallel_tol * ||a||^2 * ||b||^2
    bool is_degenerate = false;      ///< True if either segment has zero length
    bool is_inside_segments = false; ///< True if valid and xi, eta in [0, 1]
};

/// Result of unilateral point-to-segment projection (point r onto segment CD).
struct PointToSegmentResult {
    double eta = 0.0;               ///< Unclamped parameter on CD
    double distance = 0.0;          ///< ||r - r2(eta)||
    Vec3 r2 = ZeroVector(3);        ///< (1-eta)*xC + eta*xD
    Vec3 d = ZeroVector(3);         ///< r - r2
    Vec3 normal = ZeroVector(3);    ///< d / ||d|| (zero if ||d|| == 0)
    bool is_degenerate = false;     ///< True if segment CD has zero length
    bool is_inside_segment = false; ///< True if valid and eta in [0, 1]
};

/// Result of All-Angle Beam Contact (ABC) cosine blend weight evaluation.
struct ABCWeightResult {
    double cos_alpha = 0.0;    ///< z = |a.b| / (||a|| ||b||) in [0, 1]
    double alpha_rad = 0.0;    ///< Contact angle in [0, pi/2]
    double weight_line = 0.0;  ///< k_t(z) in [0, 1]
    double weight_point = 0.0; ///< 1 - k_t(z) in [0, 1]
    double dkt_dz = 0.0;       ///< dk_t / dz
};

/// Entity type of the closest point on a 3D facet.
enum class FacetProjectionType {
    Face,
    Edge,
    Vertex
};

/// Result of closest-point projection of a 3D point onto a Triangle3D3 or Quadrilateral3D4 facet.
struct PointToFacetResult {
    FacetProjectionType projection_type = FacetProjectionType::Face;
    int local_entity_index = 0;         ///< 0 for face; edge index 0..m-1; vertex index 0..m-1
    double xi = 0.0;                    ///< Local coordinate 1 (tri: [0,1], quad: [-1,1])
    double eta = 0.0;                   ///< Local coordinate 2 (tri: [0,1], quad: [-1,1])
    double distance = 0.0;              ///< ||r - x_s||
    double signed_distance = 0.0;       ///< s * ||r - x_s||
    double sign = 1.0;                  ///< +1 if (r - x_s).n_facet >= 0, -1 otherwise
    Vec3 x_s = ZeroVector(3);           ///< Closest point on facet
    Vec3 d = ZeroVector(3);             ///< r - x_s
    Vec3 normal = ZeroVector(3);        ///< Unit normal oriented so normal.facet_normal > 0
    Vec3 facet_normal = ZeroVector(3);  ///< Outward unit normal of the facet at (xi, eta)
    bool is_degenerate = false;         ///< True if facet has zero area/normal
};

/**
 * @brief Evaluates the C1 regularized penalty law (Section 5.2).
 *
 * For RegularizationGap > 0:
 *   g <= 0:         p = eps*(g_bar/2 - g),         k = eps,             Pi = eps/2*(g^2 - g_bar*g) + eps*g_bar^2/6
 *   0 < g < g_bar:  p = eps*(g_bar - g)^2/(2*g_bar), k = eps*(g_bar-g)/g_bar, Pi = eps*(g_bar-g)^3/(6*g_bar)
 *   g >= g_bar:     p = 0,                         k = 0,               Pi = 0
 *
 * For RegularizationGap == 0, reduces to the plain linear penalty law.
 */
inline PenaltyLawResult EvaluatePenaltyLaw(
    const double Gap,
    const double Penalty,
    const double RegularizationGap)
{
    KRATOS_DEBUG_ERROR_IF(Penalty < 0.0) << "Penalty must be non-negative, got " << Penalty << std::endl;
    KRATOS_DEBUG_ERROR_IF(RegularizationGap < 0.0)
        << "RegularizationGap must be non-negative, got " << RegularizationGap << std::endl;

    PenaltyLawResult res;
    if (Penalty <= 0.0) {
        return res;
    }

    if (RegularizationGap <= 0.0) {
        if (Gap < 0.0) {
            res.pressure = -Penalty * Gap;
            res.stiffness = Penalty;
            res.potential = 0.5 * Penalty * Gap * Gap;
            res.is_active = true;
        }
        return res;
    }

    if (Gap <= 0.0) {
        res.pressure = Penalty * (0.5 * RegularizationGap - Gap);
        res.stiffness = Penalty;
        res.potential = 0.5 * Penalty * (Gap * Gap - RegularizationGap * Gap)
                        + (Penalty * RegularizationGap * RegularizationGap) / 6.0;
        res.is_active = true;
    } else if (Gap < RegularizationGap) {
        const double u = RegularizationGap - Gap;
        const double inv_g_bar = 1.0 / RegularizationGap;
        res.pressure = 0.5 * Penalty * u * u * inv_g_bar;
        res.stiffness = Penalty * u * inv_g_bar;
        res.potential = (Penalty * u * u * u * inv_g_bar) / 6.0;
        res.is_active = true;
    }
    return res;
}

/**
 * @brief Evaluates the bilateral closest-point projection between segments AB and CD (Section 5.3).
 *
 * Solves a.d = 0 and b.d = 0 without silent clamping. Flags near-parallel segments when
 * ||a x b||^2 <= ParallelTol * ||a||^2 * ||b||^2.
 */
KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION)
SegmentToSegmentResult ComputeSegmentToSegmentClosestPoint(
    const Vec3& rXA,
    const Vec3& rXB,
    const Vec3& rXC,
    const Vec3& rXD,
    const double ParallelTol = 1.0e-12,
    const double ParamTol = 0.0);

/**
 * @brief Evaluates the unilateral orthogonal projection of point r onto segment CD (Section 5.4/5.5).
 *
 * Computes eta = b.(r - xC)/(b.b) without silent clamping.
 */
KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION)
PointToSegmentResult ComputePointToSegmentClosestPoint(
    const Vec3& rPoint,
    const Vec3& rXC,
    const Vec3& rXD,
    const double ParamTol = 0.0);

/**
 * @brief Computes the exact global minimum distance between closed segments AB and CD
 * (evaluating interior bilateral projection, endpoint-to-segment projections, and endpoint-endpoint pairs).
 */
KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION)
double ComputeSegmentToSegmentMinimumDistance(
    const Vec3& rXA,
    const Vec3& rXB,
    const Vec3& rXC,
    const Vec3& rXD,
    const double ParallelTol = 1.0e-12);

/**
 * @brief Evaluates the ABC force-level blend weight k_t(z) and its derivative dk_t/dz (Section 5.6).
 */
KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION)
ABCWeightResult ComputeABCWeight(
    const Vec3& rTangentA,
    const Vec3& rTangentB,
    const double Alpha1Rad,
    const double Alpha2Rad);

/**
 * @brief Evaluates the closest point on a Triangle3D3 facet (face, edges, vertices) and signed distance (Section 5.7).
 *
 * Triangle local parameterization: x_s(xi, eta) = (1 - xi - eta)*X0 + xi*X1 + eta*X2,
 * with xi >= 0, eta >= 0, xi + eta <= 1.
 */
KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION)
PointToFacetResult ComputePointToTriangleClosestPoint(
    const Vec3& rPoint,
    const Vec3& rX0,
    const Vec3& rX1,
    const Vec3& rX2);

/**
 * @brief Evaluates the closest point on a Quadrilateral3D4 facet (face, edges, vertices) and signed distance (Section 5.7).
 *
 * Quad local parameterization: x_s(xi, eta) = sum_k N_k(xi, eta) X_k on [-1, 1]^2,
 * with standard CCW node order (X0=(-1,-1), X1=(1,-1), X2=(1,1), X3=(-1,1)).
 */
KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION)
PointToFacetResult ComputePointToQuadClosestPoint(
    const Vec3& rPoint,
    const Vec3& rX0,
    const Vec3& rX1,
    const Vec3& rX2,
    const Vec3& rX3,
    const int MaxIterations = 30,
    const double Tolerance = 1.0e-13);

/// Evaluates Triangle3D3 shape functions N = [1-xi-eta, xi, eta].
inline std::array<double, 3> TriangleShapeFunctions(const double Xi, const double Eta)
{
    return {1.0 - Xi - Eta, Xi, Eta};
}

/// Evaluates Quadrilateral3D4 shape functions on [-1, 1]^2.
inline std::array<double, 4> QuadShapeFunctions(const double Xi, const double Eta)
{
    return {
        0.25 * (1.0 - Xi) * (1.0 - Eta),
        0.25 * (1.0 + Xi) * (1.0 - Eta),
        0.25 * (1.0 + Xi) * (1.0 + Eta),
        0.25 * (1.0 - Xi) * (1.0 + Eta)
    };
}

/// Evaluates Quadrilateral3D4 surface point, tangents x_{s,xi}, x_{s,eta}, and cross-derivative x_{s,xi eta}.
inline void EvaluateQuadKinematics(
    const Vec3& rX0,
    const Vec3& rX1,
    const Vec3& rX2,
    const Vec3& rX3,
    const double Xi,
    const double Eta,
    Vec3& rPoint,
    Vec3& rDXi,
    Vec3& rDEta,
    Vec3& rDXiEta)
{
    const auto N = QuadShapeFunctions(Xi, Eta);
    const double om_xi = 1.0 - Xi;
    const double op_xi = 1.0 + Xi;
    const double om_eta = 1.0 - Eta;
    const double op_eta = 1.0 + Eta;

    for (unsigned int d = 0; d < 3; ++d) {
        rPoint[d] = N[0] * rX0[d] + N[1] * rX1[d] + N[2] * rX2[d] + N[3] * rX3[d];
        rDXi[d] = 0.25 * (-om_eta * rX0[d] + om_eta * rX1[d] + op_eta * rX2[d] - op_eta * rX3[d]);
        rDEta[d] = 0.25 * (-om_xi * rX0[d] - op_xi * rX1[d] + op_xi * rX2[d] + om_xi * rX3[d]);
        rDXiEta[d] = 0.25 * (rX0[d] - rX1[d] + rX2[d] - rX3[d]);
    }
}

} // namespace Kratos::BeamContactKinematics
