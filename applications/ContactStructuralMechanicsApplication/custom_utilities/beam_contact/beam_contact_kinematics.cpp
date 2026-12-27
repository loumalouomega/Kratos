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

// System includes
#include <algorithm>
#include <cmath>

// External includes

// Project includes
#include "custom_utilities/beam_contact/beam_contact_kinematics.h"

namespace Kratos::BeamContactKinematics
{

namespace
{

constexpr double kZeroLenSqTol = 1.0e-30;
constexpr double kZeroDistTol = 1.0e-15;

inline double Dot3(const Vec3& rU, const Vec3& rV)
{
    return rU[0] * rV[0] + rU[1] * rV[1] + rU[2] * rV[2];
}

inline Vec3 Cross3(const Vec3& rU, const Vec3& rV)
{
    Vec3 c;
    c[0] = rU[1] * rV[2] - rU[2] * rV[1];
    c[1] = rU[2] * rV[0] - rU[0] * rV[2];
    c[2] = rU[0] * rV[1] - rU[1] * rV[0];
    return c;
}

inline double SquaredDist3(const Vec3& rU, const Vec3& rV)
{
    const double dx = rU[0] - rV[0];
    const double dy = rU[1] - rV[1];
    const double dz = rU[2] - rV[2];
    return dx * dx + dy * dy + dz * dz;
}

inline void FinalizeFacetSignAndNormal(
    const Vec3& rPoint,
    const Vec3& rFacetUnitNormal,
    PointToFacetResult& rResult)
{
    rResult.facet_normal = rFacetUnitNormal;
    noalias(rResult.d) = rPoint - rResult.x_s;
    const double dist_sq = Dot3(rResult.d, rResult.d);
    rResult.distance = std::sqrt(dist_sq);

    const double dot_n = Dot3(rResult.d, rFacetUnitNormal);
    rResult.sign = (dot_n >= 0.0) ? 1.0 : -1.0;
    rResult.signed_distance = rResult.sign * rResult.distance;

    if (rResult.distance > kZeroDistTol) {
        const double scale = rResult.sign / rResult.distance;
        noalias(rResult.normal) = scale * rResult.d;
    } else {
        rResult.normal = rFacetUnitNormal;
    }
}

} // anonymous namespace

SegmentToSegmentResult ComputeSegmentToSegmentClosestPoint(
    const Vec3& rXA,
    const Vec3& rXB,
    const Vec3& rXC,
    const Vec3& rXD,
    const double ParallelTol,
    const double ParamTol)
{
    SegmentToSegmentResult res;
    const Vec3 a = rXB - rXA;
    const Vec3 b = rXD - rXC;
    const double aa = Dot3(a, a);
    const double bb = Dot3(b, b);

    if (aa <= kZeroLenSqTol || bb <= kZeroLenSqTol) {
        res.is_degenerate = true;
        return res;
    }

    const Vec3 axb = Cross3(a, b);
    const double det_pos = Dot3(axb, axb);
    const double aabb = aa * bb;
    res.sin_alpha_sq = det_pos / aabb;

    if (det_pos <= ParallelTol * aabb) {
        res.is_parallel = true;
        return res;
    }

    const double ab = Dot3(a, b);
    const Vec3 w0 = rXA - rXC;
    const double ra = Dot3(a, w0);
    const double rb = Dot3(b, w0);

    const double inv_det = 1.0 / det_pos;
    res.xi = (ab * rb - bb * ra) * inv_det;
    res.eta = (aa * rb - ab * ra) * inv_det;

    noalias(res.r1) = (1.0 - res.xi) * rXA + res.xi * rXB;
    noalias(res.r2) = (1.0 - res.eta) * rXC + res.eta * rXD;
    noalias(res.d) = res.r1 - res.r2;
    res.distance = std::sqrt(Dot3(res.d, res.d));

    if (res.distance > kZeroDistTol) {
        noalias(res.normal) = res.d / res.distance;
    }

    res.is_inside_segments =
        (res.xi >= -ParamTol && res.xi <= 1.0 + ParamTol &&
         res.eta >= -ParamTol && res.eta <= 1.0 + ParamTol);

    return res;
}

PointToSegmentResult ComputePointToSegmentClosestPoint(
    const Vec3& rPoint,
    const Vec3& rXC,
    const Vec3& rXD,
    const double ParamTol)
{
    PointToSegmentResult res;
    const Vec3 b = rXD - rXC;
    const double bb = Dot3(b, b);

    if (bb <= kZeroLenSqTol) {
        res.is_degenerate = true;
        return res;
    }

    const Vec3 diff = rPoint - rXC;
    res.eta = Dot3(b, diff) / bb;
    noalias(res.r2) = (1.0 - res.eta) * rXC + res.eta * rXD;
    noalias(res.d) = rPoint - res.r2;
    res.distance = std::sqrt(Dot3(res.d, res.d));

    if (res.distance > kZeroDistTol) {
        noalias(res.normal) = res.d / res.distance;
    }

    res.is_inside_segment = (res.eta >= -ParamTol && res.eta <= 1.0 + ParamTol);
    return res;
}

double ComputeSegmentToSegmentMinimumDistance(
    const Vec3& rXA,
    const Vec3& rXB,
    const Vec3& rXC,
    const Vec3& rXD,
    const double ParallelTol)
{
    double min_dist_sq = std::numeric_limits<double>::max();

    // 1. Bilateral interior candidate
    const auto bilateral = ComputeSegmentToSegmentClosestPoint(rXA, rXB, rXC, rXD, ParallelTol, 0.0);
    if (bilateral.is_inside_segments) {
        min_dist_sq = std::min(min_dist_sq, bilateral.distance * bilateral.distance);
    }

    // 2. Endpoint-to-segment interior candidates
    auto check_pt_seg = [&](const Vec3& rP, const Vec3& rS0, const Vec3& rS1) {
        const auto p2s = ComputePointToSegmentClosestPoint(rP, rS0, rS1, 0.0);
        if (!p2s.is_degenerate && p2s.is_inside_segment) {
            min_dist_sq = std::min(min_dist_sq, p2s.distance * p2s.distance);
        }
    };
    check_pt_seg(rXA, rXC, rXD);
    check_pt_seg(rXB, rXC, rXD);
    check_pt_seg(rXC, rXA, rXB);
    check_pt_seg(rXD, rXA, rXB);

    // 3. Endpoint-to-endpoint candidates
    min_dist_sq = std::min(min_dist_sq, SquaredDist3(rXA, rXC));
    min_dist_sq = std::min(min_dist_sq, SquaredDist3(rXA, rXD));
    min_dist_sq = std::min(min_dist_sq, SquaredDist3(rXB, rXC));
    min_dist_sq = std::min(min_dist_sq, SquaredDist3(rXB, rXD));

    return std::sqrt(min_dist_sq);
}

ABCWeightResult ComputeABCWeight(
    const Vec3& rTangentA,
    const Vec3& rTangentB,
    const double Alpha1Rad,
    const double Alpha2Rad)
{
    KRATOS_DEBUG_ERROR_IF(Alpha1Rad <= 0.0 || Alpha2Rad <= Alpha1Rad || Alpha2Rad >= 0.5 * Globals::Pi)
        << "ABC angles must satisfy 0 < alpha_1 < alpha_2 < pi/2." << std::endl;

    ABCWeightResult res;
    const double aa = Dot3(rTangentA, rTangentA);
    const double bb = Dot3(rTangentB, rTangentB);
    if (aa <= kZeroLenSqTol || bb <= kZeroLenSqTol) {
        res.weight_point = 1.0;
        return res;
    }

    const double raw_cos = std::abs(Dot3(rTangentA, rTangentB)) / std::sqrt(aa * bb);
    const double z = std::clamp(raw_cos, 0.0, 1.0);
    res.cos_alpha = z;
    res.alpha_rad = std::acos(z);

    const double z1 = std::cos(Alpha1Rad);
    const double z2 = std::cos(Alpha2Rad); // z1 > z2

    if (z >= z1) {
        res.weight_line = 1.0;
        res.weight_point = 0.0;
        res.dkt_dz = 0.0;
    } else if (z <= z2) {
        res.weight_line = 0.0;
        res.weight_point = 1.0;
        res.dkt_dz = 0.0;
    } else {
        const double denom = z1 - z2;
        const double arg = Globals::Pi * (z - z2) / denom;
        res.weight_line = 0.5 * (1.0 - std::cos(arg));
        res.weight_point = 1.0 - res.weight_line;
        res.dkt_dz = 0.5 * (Globals::Pi / denom) * std::sin(arg);
    }

    return res;
}

PointToFacetResult ComputePointToTriangleClosestPoint(
    const Vec3& rPoint,
    const Vec3& rX0,
    const Vec3& rX1,
    const Vec3& rX2)
{
    PointToFacetResult best;
    const Vec3 e1 = rX1 - rX0;
    const Vec3 e2 = rX2 - rX0;
    const Vec3 cross_n = Cross3(e1, e2);
    const double n_norm_sq = Dot3(cross_n, cross_n);

    if (n_norm_sq <= kZeroLenSqTol) {
        best.is_degenerate = true;
        return best;
    }
    const Vec3 unit_normal = cross_n / std::sqrt(n_norm_sq);

    double best_dist_sq = std::numeric_limits<double>::max();
    auto consider_candidate = [&](
        const FacetProjectionType Type,
        const int EntityIdx,
        const double Xi,
        const double Eta,
        const Vec3& rXS) {
        const double d_sq = SquaredDist3(rPoint, rXS);
        if (d_sq < best_dist_sq) {
            best_dist_sq = d_sq;
            best.projection_type = Type;
            best.local_entity_index = EntityIdx;
            best.xi = Xi;
            best.eta = Eta;
            best.x_s = rXS;
        }
    };

    // 1. Face interior candidate (closed-form 2x2 normal equations)
    const double g11 = Dot3(e1, e1);
    const double g12 = Dot3(e1, e2);
    const double g22 = Dot3(e2, e2);
    const Vec3 r_minus_x0 = rPoint - rX0;
    const double rhs1 = Dot3(e1, r_minus_x0);
    const double rhs2 = Dot3(e2, r_minus_x0);
    const double inv_det = 1.0 / n_norm_sq; // g11*g22 - g12^2 == ||e1 x e2||^2
    const double xi_face = (g22 * rhs1 - g12 * rhs2) * inv_det;
    const double eta_face = (-g12 * rhs1 + g11 * rhs2) * inv_det;

    if (xi_face >= 0.0 && eta_face >= 0.0 && (xi_face + eta_face) <= 1.0) {
        const Vec3 xs = (1.0 - xi_face - eta_face) * rX0 + xi_face * rX1 + eta_face * rX2;
        consider_candidate(FacetProjectionType::Face, 0, xi_face, eta_face, xs);
    }

    // 2. Edge interior candidates
    const std::array<Vec3, 3> verts = {rX0, rX1, rX2};
    constexpr int edge_nodes[3][2] = {{0, 1}, {1, 2}, {2, 0}};
    for (int e = 0; e < 3; ++e) {
        const auto p2s = ComputePointToSegmentClosestPoint(rPoint, verts[edge_nodes[e][0]], verts[edge_nodes[e][1]], 0.0);
        if (!p2s.is_degenerate && p2s.eta > 0.0 && p2s.eta < 1.0) {
            double xi_e = 0.0;
            double eta_e = 0.0;
            if (e == 0) {
                xi_e = p2s.eta;
                eta_e = 0.0;
            } else if (e == 1) {
                xi_e = 1.0 - p2s.eta;
                eta_e = p2s.eta;
            } else {
                xi_e = 0.0;
                eta_e = 1.0 - p2s.eta;
            }
            consider_candidate(FacetProjectionType::Edge, e, xi_e, eta_e, p2s.r2);
        }
    }

    // 3. Vertex candidates
    constexpr double vert_coords[3][2] = {{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}};
    for (int v = 0; v < 3; ++v) {
        consider_candidate(FacetProjectionType::Vertex, v, vert_coords[v][0], vert_coords[v][1], verts[v]);
    }

    FinalizeFacetSignAndNormal(rPoint, unit_normal, best);
    return best;
}

PointToFacetResult ComputePointToQuadClosestPoint(
    const Vec3& rPoint,
    const Vec3& rX0,
    const Vec3& rX1,
    const Vec3& rX2,
    const Vec3& rX3,
    const int MaxIterations,
    const double Tolerance)
{
    PointToFacetResult best;

    // Verify non-degeneracy at quad center
    Vec3 center_pt = ZeroVector(3);
    Vec3 center_dxi = ZeroVector(3);
    Vec3 center_deta = ZeroVector(3);
    Vec3 center_dxieta = ZeroVector(3);
    EvaluateQuadKinematics(rX0, rX1, rX2, rX3, 0.0, 0.0, center_pt, center_dxi, center_deta, center_dxieta);
    const Vec3 center_cross = Cross3(center_dxi, center_deta);
    const double center_norm_sq = Dot3(center_cross, center_cross);
    if (center_norm_sq <= kZeroLenSqTol) {
        best.is_degenerate = true;
        return best;
    }

    double best_dist_sq = std::numeric_limits<double>::max();
    auto consider_candidate = [&](
        const FacetProjectionType Type,
        const int EntityIdx,
        const double Xi,
        const double Eta,
        const Vec3& rXS) {
        const double d_sq = SquaredDist3(rPoint, rXS);
        if (d_sq < best_dist_sq) {
            best_dist_sq = d_sq;
            best.projection_type = Type;
            best.local_entity_index = EntityIdx;
            best.xi = Xi;
            best.eta = Eta;
            best.x_s = rXS;
        }
    };

    // 1. Face interior candidate via Newton-Raphson on x_{s,alpha}.(r - x_s) = 0
    // Try starting from (0, 0); if warped, also verify convergence and interior bounds [-1, 1]^2.
    {
        double xi = 0.0;
        double eta = 0.0;
        bool converged = false;

        for (int iter = 0; iter < MaxIterations; ++iter) {
            Vec3 xs = ZeroVector(3);
            Vec3 dxi = ZeroVector(3);
            Vec3 deta = ZeroVector(3);
            Vec3 dxieta = ZeroVector(3);
            EvaluateQuadKinematics(rX0, rX1, rX2, rX3, xi, eta, xs, dxi, deta, dxieta);

            const Vec3 diff = rPoint - xs;
            const double f0 = Dot3(dxi, diff);
            const double f1 = Dot3(deta, diff);

            // Exact Hessian A_{ab} = x_{s,a}.x_{s,b} - x_{s,ab}.(r - x_s)
            const double a00 = Dot3(dxi, dxi);
            const double a11 = Dot3(deta, deta);
            const double g01 = Dot3(dxi, deta);
            const double a01 = g01 - Dot3(dxieta, diff);

            double det = a00 * a11 - a01 * a01;
            double d_xi = 0.0;
            double d_eta = 0.0;

            if (det > 1.0e-18 * (a00 * a11 + 1.0e-30) && a00 > 0.0) {
                // Positive-definite exact Newton step
                d_xi = (a11 * f0 - a01 * f1) / det;
                d_eta = (-a01 * f0 + a00 * f1) / det;
            } else {
                // Fallback to positive-definite Gauss-Newton step
                const double det_gn = a00 * a11 - g01 * g01;
                if (det_gn <= kZeroLenSqTol) {
                    break;
                }
                d_xi = (a11 * f0 - g01 * f1) / det_gn;
                d_eta = (-g01 * f0 + a00 * f1) / det_gn;
            }

            // Clamp overly large single steps to keep iterates bounded
            const double step_norm = std::hypot(d_xi, d_eta);
            if (step_norm > 1.0) {
                d_xi /= step_norm;
                d_eta /= step_norm;
            }

            xi += d_xi;
            eta += d_eta;

            if (step_norm < Tolerance) {
                converged = true;
                break;
            }
        }

        if (converged && xi >= -1.0 && xi <= 1.0 && eta >= -1.0 && eta <= 1.0) {
            Vec3 xs = ZeroVector(3);
            Vec3 dxi = ZeroVector(3);
            Vec3 deta = ZeroVector(3);
            Vec3 dxieta = ZeroVector(3);
            EvaluateQuadKinematics(rX0, rX1, rX2, rX3, xi, eta, xs, dxi, deta, dxieta);
            consider_candidate(FacetProjectionType::Face, 0, xi, eta, xs);
        }
    }

    // 2. Edge interior candidates
    const std::array<Vec3, 4> verts = {rX0, rX1, rX2, rX3};
    constexpr int edge_nodes[4][2] = {{0, 1}, {1, 2}, {2, 3}, {3, 0}};
    for (int e = 0; e < 4; ++e) {
        const auto p2s = ComputePointToSegmentClosestPoint(rPoint, verts[edge_nodes[e][0]], verts[edge_nodes[e][1]], 0.0);
        if (!p2s.is_degenerate && p2s.eta > 0.0 && p2s.eta < 1.0) {
            double xi_e = 0.0;
            double eta_e = 0.0;
            if (e == 0) {
                xi_e = 2.0 * p2s.eta - 1.0;
                eta_e = -1.0;
            } else if (e == 1) {
                xi_e = 1.0;
                eta_e = 2.0 * p2s.eta - 1.0;
            } else if (e == 2) {
                xi_e = 1.0 - 2.0 * p2s.eta;
                eta_e = 1.0;
            } else {
                xi_e = -1.0;
                eta_e = 1.0 - 2.0 * p2s.eta;
            }
            consider_candidate(FacetProjectionType::Edge, e, xi_e, eta_e, p2s.r2);
        }
    }

    // 3. Vertex candidates
    constexpr double vert_coords[4][2] = {{-1.0, -1.0}, {1.0, -1.0}, {1.0, 1.0}, {-1.0, 1.0}};
    for (int v = 0; v < 4; ++v) {
        consider_candidate(FacetProjectionType::Vertex, v, vert_coords[v][0], vert_coords[v][1], verts[v]);
    }

    // Evaluate outward facet unit normal at the winning (xi, eta)
    Vec3 xs_win = ZeroVector(3);
    Vec3 dxi_win = ZeroVector(3);
    Vec3 deta_win = ZeroVector(3);
    Vec3 dxieta_win = ZeroVector(3);
    EvaluateQuadKinematics(rX0, rX1, rX2, rX3, best.xi, best.eta, xs_win, dxi_win, deta_win, dxieta_win);
    const Vec3 win_cross = Cross3(dxi_win, deta_win);
    const double win_norm_sq = Dot3(win_cross, win_cross);
    const Vec3 unit_normal = (win_norm_sq > kZeroLenSqTol)
        ? Vec3(win_cross / std::sqrt(win_norm_sq))
        : Vec3(center_cross / std::sqrt(center_norm_sq));

    FinalizeFacetSignAndNormal(rPoint, unit_normal, best);
    return best;
}

} // namespace Kratos::BeamContactKinematics
