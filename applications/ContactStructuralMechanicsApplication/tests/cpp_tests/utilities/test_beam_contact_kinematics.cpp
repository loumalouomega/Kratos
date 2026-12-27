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
#include <iomanip>
#include <iostream>
#include <random>

// External includes

// Project includes
#include "testing/testing.h"
#include "tests/cpp_tests/contact_structural_mechanics_fast_suite.h"
#include "custom_utilities/beam_contact/beam_contact_kinematics.h"

namespace Kratos::Testing
{

namespace
{

using Vec3 = BeamContactKinematics::Vec3;

double Norm2(const Vec3& rV)
{
    return std::sqrt(rV[0] * rV[0] + rV[1] * rV[1] + rV[2] * rV[2]);
}

double Dot3(const Vec3& rU, const Vec3& rV)
{
    return rU[0] * rV[0] + rU[1] * rV[1] + rU[2] * rV[2];
}

// Brute-force coarse grid + local refinement for segment-segment distance
double BruteForceSegmentToSegmentDistance(
    const Vec3& rXA,
    const Vec3& rXB,
    const Vec3& rXC,
    const Vec3& rXD)
{
    constexpr int kCoarseN = 200;
    double best_xi = 0.0;
    double best_eta = 0.0;
    double best_d2 = std::numeric_limits<double>::max();

    for (int i = 0; i <= kCoarseN; ++i) {
        const double xi = static_cast<double>(i) / kCoarseN;
        const Vec3 r1 = (1.0 - xi) * rXA + xi * rXB;
        for (int j = 0; j <= kCoarseN; ++j) {
            const double eta = static_cast<double>(j) / kCoarseN;
            const Vec3 r2 = (1.0 - eta) * rXC + eta * rXD;
            const Vec3 d = r1 - r2;
            const double d2 = Dot3(d, d);
            if (d2 < best_d2) {
                best_d2 = d2;
                best_xi = xi;
                best_eta = eta;
            }
        }
    }

    // Coordinate-descent zoom to machine precision for reference comparison
    double half_win = 1.0 / kCoarseN;
    for (int level = 0; level < 16; ++level) {
        const double xi_lo = std::max(0.0, best_xi - half_win);
        const double xi_hi = std::min(1.0, best_xi + half_win);
        const double eta_lo = std::max(0.0, best_eta - half_win);
        const double eta_hi = std::min(1.0, best_eta + half_win);
        constexpr int kZoomN = 20;
        for (int i = 0; i <= kZoomN; ++i) {
            const double xi = xi_lo + (xi_hi - xi_lo) * (static_cast<double>(i) / kZoomN);
            const Vec3 r1 = (1.0 - xi) * rXA + xi * rXB;
            for (int j = 0; j <= kZoomN; ++j) {
                const double eta = eta_lo + (eta_hi - eta_lo) * (static_cast<double>(j) / kZoomN);
                const Vec3 r2 = (1.0 - eta) * rXC + eta * rXD;
                const Vec3 d = r1 - r2;
                const double d2 = Dot3(d, d);
                if (d2 < best_d2) {
                    best_d2 = d2;
                    best_xi = xi;
                    best_eta = eta;
                }
            }
        }
        half_win *= 0.2;
    }
    return std::sqrt(best_d2);
}

// Brute-force coarse grid + local refinement for point-to-triangle distance
double BruteForcePointToTriangleDistance(
    const Vec3& rPoint,
    const Vec3& rX0,
    const Vec3& rX1,
    const Vec3& rX2)
{
    constexpr int kCoarseN = 200;
    double best_xi = 0.0;
    double best_eta = 0.0;
    double best_d2 = std::numeric_limits<double>::max();

    for (int i = 0; i <= kCoarseN; ++i) {
        const double xi = static_cast<double>(i) / kCoarseN;
        for (int j = 0; j <= kCoarseN - i; ++j) {
            const double eta = static_cast<double>(j) / kCoarseN;
            const Vec3 xs = (1.0 - xi - eta) * rX0 + xi * rX1 + eta * rX2;
            const Vec3 d = rPoint - xs;
            const double d2 = Dot3(d, d);
            if (d2 < best_d2) {
                best_d2 = d2;
                best_xi = xi;
                best_eta = eta;
            }
        }
    }

    double half_win = 1.0 / kCoarseN;
    for (int level = 0; level < 16; ++level) {
        const double xi_lo = std::max(0.0, best_xi - half_win);
        const double xi_hi = std::min(1.0, best_xi + half_win);
        const double eta_lo = std::max(0.0, best_eta - half_win);
        const double eta_hi = std::min(1.0, best_eta + half_win);
        constexpr int kZoomN = 20;
        for (int i = 0; i <= kZoomN; ++i) {
            const double xi = xi_lo + (xi_hi - xi_lo) * (static_cast<double>(i) / kZoomN);
            for (int j = 0; j <= kZoomN; ++j) {
                const double eta = eta_lo + (eta_hi - eta_lo) * (static_cast<double>(j) / kZoomN);
                if (xi + eta > 1.0 + 1.0e-15) {
                    continue;
                }
                const double eta_clamped = std::min(eta, 1.0 - xi);
                const Vec3 xs = (1.0 - xi - eta_clamped) * rX0 + xi * rX1 + eta_clamped * rX2;
                const Vec3 d = rPoint - xs;
                const double d2 = Dot3(d, d);
                if (d2 < best_d2) {
                    best_d2 = d2;
                    best_xi = xi;
                    best_eta = eta_clamped;
                }
            }
        }
        half_win *= 0.2;
    }
    return std::sqrt(best_d2);
}

// Brute-force coarse grid + local refinement for point-to-quad distance
double BruteForcePointToQuadDistance(
    const Vec3& rPoint,
    const Vec3& rX0,
    const Vec3& rX1,
    const Vec3& rX2,
    const Vec3& rX3)
{
    constexpr int kCoarseN = 200;
    double best_xi = 0.0;
    double best_eta = 0.0;
    double best_d2 = std::numeric_limits<double>::max();

    auto eval_d2 = [&](const double Xi, const double Eta) {
        const auto N = BeamContactKinematics::QuadShapeFunctions(Xi, Eta);
        const Vec3 xs = N[0] * rX0 + N[1] * rX1 + N[2] * rX2 + N[3] * rX3;
        const Vec3 d = rPoint - xs;
        return Dot3(d, d);
    };

    for (int i = 0; i <= kCoarseN; ++i) {
        const double xi = -1.0 + 2.0 * (static_cast<double>(i) / kCoarseN);
        for (int j = 0; j <= kCoarseN; ++j) {
            const double eta = -1.0 + 2.0 * (static_cast<double>(j) / kCoarseN);
            const double d2 = eval_d2(xi, eta);
            if (d2 < best_d2) {
                best_d2 = d2;
                best_xi = xi;
                best_eta = eta;
            }
        }
    }

    double half_win = 2.0 / kCoarseN;
    for (int level = 0; level < 16; ++level) {
        const double xi_lo = std::max(-1.0, best_xi - half_win);
        const double xi_hi = std::min(1.0, best_xi + half_win);
        const double eta_lo = std::max(-1.0, best_eta - half_win);
        const double eta_hi = std::min(1.0, best_eta + half_win);
        constexpr int kZoomN = 20;
        for (int i = 0; i <= kZoomN; ++i) {
            const double xi = xi_lo + (xi_hi - xi_lo) * (static_cast<double>(i) / kZoomN);
            for (int j = 0; j <= kZoomN; ++j) {
                const double eta = eta_lo + (eta_hi - eta_lo) * (static_cast<double>(j) / kZoomN);
                const double d2 = eval_d2(xi, eta);
                if (d2 < best_d2) {
                    best_d2 = d2;
                    best_xi = xi;
                    best_eta = eta;
                }
            }
        }
        half_win *= 0.2;
    }
    return std::sqrt(best_d2);
}

} // anonymous namespace

KRATOS_TEST_CASE_IN_SUITE(BeamContactKinematics_PenaltyLaw, KratosContactStructuralMechanicsFastSuite)
{
    const double eps = 1.0e6;
    const double g_bar = 1.0e-3;
    const double h = 1.0e-8;

    // Check C1 continuity at g = 0 and g = g_bar, and FD derivatives across all branches
    const double test_gaps[] = {-2.0e-3, -1.0e-5, 0.0, 2.5e-4, 5.0e-4, 9.9e-4, g_bar, 2.0e-3};
    double max_p_fd_err = 0.0;
    double max_k_fd_err = 0.0;

    for (const double g : test_gaps) {
        const auto res = BeamContactKinematics::EvaluatePenaltyLaw(g, eps, g_bar);
        const auto rp = BeamContactKinematics::EvaluatePenaltyLaw(g + h, eps, g_bar);
        const auto rm = BeamContactKinematics::EvaluatePenaltyLaw(g - h, eps, g_bar);

        // -dPi/dg == p(g)
        const double p_fd = -(rp.potential - rm.potential) / (2.0 * h);
        max_p_fd_err = std::max(max_p_fd_err, std::abs(res.pressure - p_fd) / (eps * g_bar));

        // -dp/dg == k(g) (central FD away from k's C0 corners at 0 and g_bar)
        if (std::abs(g) > 2.0 * h && std::abs(g - g_bar) > 2.0 * h) {
            const double k_fd = -(rp.pressure - rm.pressure) / (2.0 * h);
            max_k_fd_err = std::max(max_k_fd_err, std::abs(res.stiffness - k_fd) / eps);
        }
    }

    // Continuity at g = 0 (exact value and C1 slope continuity)
    const double delta = 1.0e-12;
    const auto r_zero = BeamContactKinematics::EvaluatePenaltyLaw(0.0, eps, g_bar);
    const auto r_neg = BeamContactKinematics::EvaluatePenaltyLaw(-delta, eps, g_bar);
    const auto r_pos = BeamContactKinematics::EvaluatePenaltyLaw(delta, eps, g_bar);
    KRATOS_EXPECT_NEAR(r_zero.potential, eps * g_bar * g_bar / 6.0, 1.0e-15);
    KRATOS_EXPECT_NEAR(r_neg.pressure - r_pos.pressure, 2.0 * delta * r_zero.stiffness, 1.0e-10);
    KRATOS_EXPECT_NEAR(r_neg.stiffness, r_pos.stiffness, 1.0e-2);
    KRATOS_EXPECT_NEAR(r_neg.potential - r_pos.potential, 2.0 * delta * r_zero.pressure, 1.0e-15);

    // Plain linear penalty when g_bar == 0
    const auto lin_act = BeamContactKinematics::EvaluatePenaltyLaw(-1.0e-3, eps, 0.0);
    KRATOS_EXPECT_TRUE(lin_act.is_active);
    KRATOS_EXPECT_NEAR(lin_act.pressure, 1.0e3, 1.0e-10);
    KRATOS_EXPECT_NEAR(lin_act.stiffness, eps, 1.0e-10);
    KRATOS_EXPECT_NEAR(lin_act.potential, 0.5, 1.0e-10);
    const auto lin_inact = BeamContactKinematics::EvaluatePenaltyLaw(1.0e-6, eps, 0.0);
    KRATOS_EXPECT_FALSE(lin_inact.is_active);
    KRATOS_EXPECT_NEAR(lin_inact.pressure, 0.0, 1.0e-15);

    std::cout << "[M1 PenaltyLaw] max_p_fd_err=" << max_p_fd_err << " (tol 1e-6), "
              << "max_k_fd_err=" << max_k_fd_err << " (tol 1e-6)" << std::endl;
    KRATOS_EXPECT_LT(max_p_fd_err, 1.0e-6);
    KRATOS_EXPECT_LT(max_k_fd_err, 1.0e-6);
}

KRATOS_TEST_CASE_IN_SUITE(BeamContactKinematics_RandomSegmentsVsBruteForce, KratosContactStructuralMechanicsFastSuite)
{
    std::mt19937 rng(42);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    auto rand_vec = [&]() {
        Vec3 v;
        v[0] = dist(rng);
        v[1] = dist(rng);
        v[2] = dist(rng);
        return v;
    };

    double max_rel_err = 0.0;
    double max_ortho_err = 0.0;
    int interior_count = 0;

    for (int trial = 0; trial < 40; ++trial) {
        const Vec3 xA = rand_vec();
        const Vec3 xB = rand_vec();
        const Vec3 xC = rand_vec();
        const Vec3 xD = rand_vec();
        const double L = std::max(Norm2(xB - xA), Norm2(xD - xC));
        if (L < 1.0e-3) {
            continue;
        }

        const double d_exact = BeamContactKinematics::ComputeSegmentToSegmentMinimumDistance(xA, xB, xC, xD);
        const double d_brute = BruteForceSegmentToSegmentDistance(xA, xB, xC, xD);
        max_rel_err = std::max(max_rel_err, std::abs(d_exact - d_brute) / L);

        const auto bilateral = BeamContactKinematics::ComputeSegmentToSegmentClosestPoint(xA, xB, xC, xD);
        if (bilateral.is_inside_segments) {
            ++interior_count;
            const Vec3 a = xB - xA;
            const Vec3 b = xD - xC;
            max_ortho_err = std::max(max_ortho_err, std::abs(Dot3(a, bilateral.d)) / (L * L));
            max_ortho_err = std::max(max_ortho_err, std::abs(Dot3(b, bilateral.d)) / (L * L));
        }
    }

    std::cout << "[M1 RandomSegments] max_|d-d_bf|/L=" << max_rel_err << " (tol 1e-10), "
              << "max_ortho=" << max_ortho_err << " (tol 1e-12), interior_cases=" << interior_count << std::endl;
    KRATOS_EXPECT_LT(max_rel_err, 1.0e-10);
    KRATOS_EXPECT_LT(max_ortho_err, 1.0e-12);
    KRATOS_EXPECT_GT(interior_count, 0);
}

KRATOS_TEST_CASE_IN_SUITE(BeamContactKinematics_ParallelAndDegenerateDetection, KratosContactStructuralMechanicsFastSuite)
{
    // Exact parallel segments
    const Vec3 xA{0.0, 0.0, 0.0};
    const Vec3 xB{1.0, 0.0, 0.0};
    const Vec3 xC{0.2, 0.05, 0.0};
    const Vec3 xD{1.2, 0.05, 0.0};
    const auto par = BeamContactKinematics::ComputeSegmentToSegmentClosestPoint(xA, xB, xC, xD);
    KRATOS_EXPECT_TRUE(par.is_parallel);
    KRATOS_EXPECT_FALSE(par.is_degenerate);
    KRATOS_EXPECT_FALSE(par.is_inside_segments);
    KRATOS_EXPECT_NEAR(BeamContactKinematics::ComputeSegmentToSegmentMinimumDistance(xA, xB, xC, xD), 0.05, 1.0e-12);

    // Near-parallel (angle = 1e-7 rad < sqrt(1e-12))
    const Vec3 xD_near{1.2, 0.05, 1.0e-7};
    const auto near_par = BeamContactKinematics::ComputeSegmentToSegmentClosestPoint(xA, xB, xC, xD_near);
    KRATOS_EXPECT_TRUE(near_par.is_parallel);

    // Zero-length segment
    const auto deg = BeamContactKinematics::ComputeSegmentToSegmentClosestPoint(xA, xA, xC, xD);
    KRATOS_EXPECT_TRUE(deg.is_degenerate);
    KRATOS_EXPECT_FALSE(deg.is_inside_segments);

    // Non-clamping check: crossing lines whose intersection lies outside [0, 1]
    const Vec3 xC_out{2.0, -0.5, 0.1};
    const Vec3 xD_out{2.0,  0.5, 0.1};
    const auto out = BeamContactKinematics::ComputeSegmentToSegmentClosestPoint(xA, xB, xC_out, xD_out);
    KRATOS_EXPECT_FALSE(out.is_parallel);
    KRATOS_EXPECT_FALSE(out.is_inside_segments);
    KRATOS_EXPECT_NEAR(out.xi, 2.0, 1.0e-12);
    KRATOS_EXPECT_NEAR(out.eta, 0.5, 1.0e-12);

    // ABC weight check + FD derivative
    const double a1 = 10.0 * Globals::Pi / 180.0;
    const double a2 = 20.0 * Globals::Pi / 180.0;
    const auto w_low = BeamContactKinematics::ComputeABCWeight(Vec3{1.0, 0.0, 0.0}, Vec3{std::cos(0.05), std::sin(0.05), 0.0}, a1, a2);
    KRATOS_EXPECT_NEAR(w_low.weight_line, 1.0, 1.0e-14);
    KRATOS_EXPECT_NEAR(w_low.weight_point, 0.0, 1.0e-14);

    const auto w_high = BeamContactKinematics::ComputeABCWeight(Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}, a1, a2);
    KRATOS_EXPECT_NEAR(w_high.weight_line, 0.0, 1.0e-14);
    KRATOS_EXPECT_NEAR(w_high.weight_point, 1.0, 1.0e-14);

    const double mid = 15.0 * Globals::Pi / 180.0;
    const double da = 1.0e-7;
    const auto w_mid = BeamContactKinematics::ComputeABCWeight(Vec3{1.0, 0.0, 0.0}, Vec3{std::cos(mid), std::sin(mid), 0.0}, a1, a2);
    const auto w_p = BeamContactKinematics::ComputeABCWeight(Vec3{1.0, 0.0, 0.0}, Vec3{std::cos(mid + da), std::sin(mid + da), 0.0}, a1, a2);
    const auto w_m = BeamContactKinematics::ComputeABCWeight(Vec3{1.0, 0.0, 0.0}, Vec3{std::cos(mid - da), std::sin(mid - da), 0.0}, a1, a2);
    const double dkt_dz_fd = (w_p.weight_line - w_m.weight_line) / (w_p.cos_alpha - w_m.cos_alpha);
    KRATOS_EXPECT_NEAR(w_mid.dkt_dz, dkt_dz_fd, 1.0e-6);

    std::cout << "[M1 ParallelDegenerateABC] dkt_dz_err=" << std::abs(w_mid.dkt_dz - dkt_dz_fd) << " (tol 1e-6)" << std::endl;
}

KRATOS_TEST_CASE_IN_SUITE(BeamContactKinematics_TriangleClosestPointVsBruteForce, KratosContactStructuralMechanicsFastSuite)
{
    const Vec3 x0{0.1, -0.2, 0.3};
    const Vec3 x1{1.3,  0.1, 0.5};
    const Vec3 x2{0.4,  1.2, 0.2};
    const double L = Norm2(x1 - x0);

    std::mt19937 rng(123);
    std::uniform_real_distribution<double> dist(-1.5, 2.0);

    double max_rel_err = 0.0;
    int face_cnt = 0;
    int edge_cnt = 0;
    int vert_cnt = 0;

    for (int i = 0; i < 60; ++i) {
        const Vec3 p{dist(rng), dist(rng), dist(rng)};
        const auto res = BeamContactKinematics::ComputePointToTriangleClosestPoint(p, x0, x1, x2);
        KRATOS_EXPECT_FALSE(res.is_degenerate);
        const double d_bf = BruteForcePointToTriangleDistance(p, x0, x1, x2);
        max_rel_err = std::max(max_rel_err, std::abs(res.distance - d_bf) / L);

        // Verify normal orientation: normal . facet_normal > 0
        KRATOS_EXPECT_GT(Dot3(res.normal, res.facet_normal), 0.0);

        if (res.projection_type == BeamContactKinematics::FacetProjectionType::Face) ++face_cnt;
        else if (res.projection_type == BeamContactKinematics::FacetProjectionType::Edge) ++edge_cnt;
        else ++vert_cnt;
    }

    std::cout << "[M1 TriangleClosestPoint] max_|d-d_bf|/L=" << max_rel_err << " (tol 1e-10), "
              << "face=" << face_cnt << ", edge=" << edge_cnt << ", vertex=" << vert_cnt << std::endl;
    KRATOS_EXPECT_LT(max_rel_err, 1.0e-10);
    KRATOS_EXPECT_GT(face_cnt, 0);
    KRATOS_EXPECT_GT(edge_cnt, 0);
    KRATOS_EXPECT_GT(vert_cnt, 0);
}

KRATOS_TEST_CASE_IN_SUITE(BeamContactKinematics_QuadClosestPointVsBruteForce, KratosContactStructuralMechanicsFastSuite)
{
    // Slightly warped (non-planar) 3D quad to test Newton-Raphson with x_{s,xi eta} != 0
    const Vec3 x0{0.0, 0.0, 0.0};
    const Vec3 x1{1.2, 0.1, 0.05};
    const Vec3 x2{1.1, 1.3, 0.25};
    const Vec3 x3{-0.1, 1.1, 0.0};
    const double L = Norm2(x1 - x0);

    std::mt19937 rng(456);
    std::uniform_real_distribution<double> dist(-1.5, 2.2);

    double max_rel_err = 0.0;
    int face_cnt = 0;
    int edge_cnt = 0;
    int vert_cnt = 0;

    for (int i = 0; i < 60; ++i) {
        const Vec3 p{dist(rng), dist(rng), dist(rng)};
        const auto res = BeamContactKinematics::ComputePointToQuadClosestPoint(p, x0, x1, x2, x3);
        KRATOS_EXPECT_FALSE(res.is_degenerate);
        const double d_bf = BruteForcePointToQuadDistance(p, x0, x1, x2, x3);
        max_rel_err = std::max(max_rel_err, std::abs(res.distance - d_bf) / L);

        KRATOS_EXPECT_GT(Dot3(res.normal, res.facet_normal), 0.0);

        if (res.projection_type == BeamContactKinematics::FacetProjectionType::Face) ++face_cnt;
        else if (res.projection_type == BeamContactKinematics::FacetProjectionType::Edge) ++edge_cnt;
        else ++vert_cnt;
    }

    std::cout << "[M1 QuadClosestPoint] max_|d-d_bf|/L=" << max_rel_err << " (tol 1e-10), "
              << "face=" << face_cnt << ", edge=" << edge_cnt << ", vertex=" << vert_cnt << std::endl;
    KRATOS_EXPECT_LT(max_rel_err, 1.0e-10);
    KRATOS_EXPECT_GT(face_cnt, 0);
    KRATOS_EXPECT_GT(edge_cnt, 0);
    KRATOS_EXPECT_GT(vert_cnt, 0);
}

} // namespace Kratos::Testing
