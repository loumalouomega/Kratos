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
#include <iostream>
#include <random>

// External includes

// Project includes
#include "testing/testing.h"
#include "containers/model.h"
#include "includes/variables.h"
#include "utilities/quaternion.h"
#include "contact_structural_mechanics_application_variables.h"
#include "custom_conditions/beam_contact/beam_to_beam_contact_condition.h"
#include "tests/cpp_tests/contact_structural_mechanics_fast_suite.h"

namespace Kratos::Testing
{

namespace
{

using Vec3 = BeamContactKinematics::Vec3;

double Norm2(const Vec3& rV)
{
    return std::sqrt(rV[0] * rV[0] + rV[1] * rV[1] + rV[2] * rV[2]);
}

Vec3 Cross3(const Vec3& rU, const Vec3& rV)
{
    Vec3 c;
    c[0] = rU[1] * rV[2] - rU[2] * rV[1];
    c[1] = rU[2] * rV[0] - rU[0] * rV[2];
    c[2] = rU[0] * rV[1] - rU[1] * rV[0];
    return c;
}

BeamToBeamContactCondition::Pointer CreateCondition(
    ModelPart& rModelPart,
    const std::array<Vec3, 4>& rCoords,
    Properties::Pointer pProps)
{
    std::vector<Node::Pointer> nodes;
    nodes.reserve(4);
    const std::size_t base_id = rModelPart.NumberOfNodes() + 1;
    for (std::size_t i = 0; i < 4; ++i) {
        auto p_node = rModelPart.CreateNewNode(base_id + i, rCoords[i][0], rCoords[i][1], rCoords[i][2]);
        p_node->AddDof(DISPLACEMENT_X);
        p_node->AddDof(DISPLACEMENT_Y);
        p_node->AddDof(DISPLACEMENT_Z);
        p_node->FastGetSolutionStepValue(DISPLACEMENT) = ZeroVector(3);
        nodes.push_back(p_node);
    }

    Geometry<Node>::PointsArrayType geom_nodes;
    for (auto& p_n : nodes) {
        geom_nodes.push_back(p_n);
    }
    auto p_geom = Kratos::make_shared<Geometry<Node>>(geom_nodes);
    return Kratos::make_intrusive<BeamToBeamContactCondition>(1, p_geom, pProps);
}

// Generates a random active crossing configuration with interior (xi, eta) in (0.15, 0.85)
// and active gap g < g_bar (both linear and regularized branches).
std::array<Vec3, 4> GenerateRandomActiveCrossing(
    std::mt19937& rRng,
    const double R1,
    const double R2,
    const double GBar,
    const double L)
{
    std::uniform_real_distribution<double> u_param(0.15, 0.85);
    std::uniform_real_distribution<double> u_dir(-1.0, 1.0);
    std::uniform_real_distribution<double> u_gap(-0.35 * std::min(R1, R2), 0.85 * GBar);
    std::uniform_real_distribution<double> u_origin(-1.0, 1.0);

    auto rand_unit = [&]() {
        while (true) {
            Vec3 v{u_dir(rRng), u_dir(rRng), u_dir(rRng)};
            const double n = Norm2(v);
            if (n > 0.2) {
                return Vec3(v / n);
            }
        }
    };

    Vec3 t1 = rand_unit();
    Vec3 t2 = rand_unit();
    while (Norm2(Cross3(t1, t2)) < 0.25) {
        t2 = rand_unit();
    }

    Vec3 n = Cross3(t1, t2);
    n /= Norm2(n);

    const double xi = u_param(rRng);
    const double eta = u_param(rRng);
    const double g = u_gap(rRng);
    const double dist = R1 + R2 + g; // > 0 since g > -0.35*R_min

    const Vec3 r2_c{u_origin(rRng), u_origin(rRng), u_origin(rRng)};
    const Vec3 r1_c = r2_c + dist * n;

    const Vec3 xA = r1_c - xi * L * t1;
    const Vec3 xB = r1_c + (1.0 - xi) * L * t1;
    const Vec3 xC = r2_c - eta * L * t2;
    const Vec3 xD = r2_c + (1.0 - eta) * L * t2;
    return {xA, xB, xC, xD};
}

} // anonymous namespace

KRATOS_TEST_CASE_IN_SUITE(BeamToBeamPointContact_FDTangentAndMomentum, KratosContactStructuralMechanicsFastSuite)
{
    std::mt19937 rng(2026);
    const double L = 0.5;
    const double R1 = 0.02;
    const double R2 = 0.015;
    const double g_bar = 0.1 * std::min(R1, R2);
    const double eps_point = 1.0e7;
    const double h = 1.0e-7 * L;

    double max_fd_rel_err = 0.0;
    double max_lin_mom_err = 0.0;
    double max_ang_mom_err = 0.0;
    int linear_branch_cnt = 0;
    int reg_branch_cnt = 0;

    for (int trial = 0; trial < 50; ++trial) {
        Model model;
        auto& r_mp = model.CreateModelPart("TestPart");
        r_mp.AddNodalSolutionStepVariable(DISPLACEMENT);

        auto p_props = r_mp.CreateNewProperties(1);
        p_props->SetValue(BEAM_CONTACT_PENALTY_POINT, eps_point);
        p_props->SetValue(BEAM_CONTACT_REGULARIZATION_GAP, g_bar);

        const auto coords = GenerateRandomActiveCrossing(rng, R1, R2, g_bar, L);
        auto p_cond = CreateCondition(r_mp, coords, p_props);
        p_cond->SetFormulation(BeamToBeamContactCondition::Formulation::PointOnly);
        p_cond->SetRadii(R1, R2);

        const auto proj = BeamContactKinematics::ComputeSegmentToSegmentClosestPoint(
            coords[0], coords[1], coords[2], coords[3]);
        const double gap = proj.distance - R1 - R2;
        if (gap <= 0.0) ++linear_branch_cnt;
        else if (gap < g_bar) ++reg_branch_cnt;

        Matrix lhs;
        Vector rhs;
        p_cond->CalculateLocalSystem(lhs, rhs, r_mp.GetProcessInfo());

        const double p_mag = BeamContactKinematics::EvaluatePenaltyLaw(gap, eps_point, g_bar).pressure;
        KRATOS_EXPECT_GT(p_mag, 0.0);

        // 1. Linear & angular momentum balance
        Vec3 sum_f = ZeroVector(3);
        Vec3 sum_xf = ZeroVector(3);
        for (std::size_t i = 0; i < 4; ++i) {
            Vec3 fi{rhs[3 * i + 0], rhs[3 * i + 1], rhs[3 * i + 2]};
            sum_f += fi;
            sum_xf += Cross3(coords[i], fi);
        }
        max_lin_mom_err = std::max(max_lin_mom_err, Norm2(sum_f) / p_mag);
        max_ang_mom_err = std::max(max_ang_mom_err, Norm2(sum_xf) / (p_mag * L));

        // 2. Central-FD tangent: K_FD(:, col) = -(RHS(+h) - RHS(-h)) / (2h)
        Matrix k_fd = ZeroMatrix(12, 12);
        auto& r_geom = p_cond->GetGeometry();
        Vector rhs_p, rhs_m;
        for (std::size_t col = 0; col < 12; ++col) {
            const std::size_t node_idx = col / 3;
            const std::size_t comp = col % 3;
            auto& r_u = r_geom[node_idx].FastGetSolutionStepValue(DISPLACEMENT);
            const double orig = r_u[comp];

            r_u[comp] = orig + h;
            p_cond->CalculateRightHandSide(rhs_p, r_mp.GetProcessInfo());

            r_u[comp] = orig - h;
            p_cond->CalculateRightHandSide(rhs_m, r_mp.GetProcessInfo());

            r_u[comp] = orig;

            for (std::size_t row = 0; row < 12; ++row) {
                k_fd(row, col) = -(rhs_p[row] - rhs_m[row]) / (2.0 * h);
            }
        }

        double max_k = 0.0;
        double max_diff = 0.0;
        for (std::size_t r = 0; r < 12; ++r) {
            for (std::size_t c = 0; c < 12; ++c) {
                max_k = std::max(max_k, std::abs(lhs(r, c)));
                max_diff = std::max(max_diff, std::abs(lhs(r, c) - k_fd(r, c)));
            }
        }
        KRATOS_EXPECT_GT(max_k, 0.0);
        max_fd_rel_err = std::max(max_fd_rel_err, max_diff / max_k);
    }

    std::cout << "[M2 PointContact 50 configs] max|K-K_FD|/max|K|=" << max_fd_rel_err
              << " (tol 1e-6), max|sum_f|/|p|=" << max_lin_mom_err
              << " (tol 1e-12), max|sum_xXf|/(|p|L)=" << max_ang_mom_err
              << " (tol 1e-10), linear=" << linear_branch_cnt
              << ", reg=" << reg_branch_cnt << std::endl;

    KRATOS_EXPECT_LT(max_fd_rel_err, 1.0e-6);
    KRATOS_EXPECT_LT(max_lin_mom_err, 1.0e-12);
    KRATOS_EXPECT_LT(max_ang_mom_err, 1.0e-10);
    KRATOS_EXPECT_GT(linear_branch_cnt, 0);
    KRATOS_EXPECT_GT(reg_branch_cnt, 0);
}

KRATOS_TEST_CASE_IN_SUITE(BeamToBeamPointContact_RigidBodyInvariance, KratosContactStructuralMechanicsFastSuite)
{
    const double R = 0.01;
    const double g_bar = 0.1 * R;
    const double eps_point = 5.0e6;

    const std::array<Vec3, 4> base_coords = {
        Vec3{0.0, 0.0, 0.0},
        Vec3{1.0, 0.2, 0.0},
        Vec3{0.3, -0.4, 0.017},
        Vec3{0.6,  0.7, 0.017}
    };

    // Arbitrary rigid rotation + translation
    const auto q = Quaternion<double>::FromAxisAngle(0.3, -0.7, 0.65, 1.2345);
    Matrix R_mat(3, 3);
    q.ToRotationMatrix(R_mat);
    const Vec3 shift{2.5, -1.3, 4.1};

    std::array<Vec3, 4> rot_coords;
    for (std::size_t i = 0; i < 4; ++i) {
        Vec3 rotated = prod(R_mat, base_coords[i]);
        rot_coords[i] = rotated + shift;
    }

    Model model;
    auto& r_mp = model.CreateModelPart("RotTest");
    r_mp.AddNodalSolutionStepVariable(DISPLACEMENT);
    auto p_props = r_mp.CreateNewProperties(1);
    p_props->SetValue(BEAM_CONTACT_RADIUS, R);
    p_props->SetValue(BEAM_CONTACT_PENALTY_POINT, eps_point);
    p_props->SetValue(BEAM_CONTACT_REGULARIZATION_GAP, g_bar);

    auto p_cond1 = CreateCondition(r_mp, base_coords, p_props);
    auto p_cond2 = CreateCondition(r_mp, rot_coords, p_props);

    const auto proj1 = BeamContactKinematics::ComputeSegmentToSegmentClosestPoint(
        base_coords[0], base_coords[1], base_coords[2], base_coords[3]);
    const auto proj2 = BeamContactKinematics::ComputeSegmentToSegmentClosestPoint(
        rot_coords[0], rot_coords[1], rot_coords[2], rot_coords[3]);

    const double g1 = proj1.distance - 2.0 * R;
    const double g2 = proj2.distance - 2.0 * R;
    const double p1 = BeamContactKinematics::EvaluatePenaltyLaw(g1, eps_point, g_bar).pressure;
    const double p2 = BeamContactKinematics::EvaluatePenaltyLaw(g2, eps_point, g_bar).pressure;

    const double dg = std::abs(g1 - g2);
    const double dp = std::abs(p1 - p2) / p1;

    Vector rhs1, rhs2;
    p_cond1->CalculateRightHandSide(rhs1, r_mp.GetProcessInfo());
    p_cond2->CalculateRightHandSide(rhs2, r_mp.GetProcessInfo());

    double max_force_rot_err = 0.0;
    for (std::size_t i = 0; i < 4; ++i) {
        Vec3 f1{rhs1[3 * i + 0], rhs1[3 * i + 1], rhs1[3 * i + 2]};
        Vec3 f2{rhs2[3 * i + 0], rhs2[3 * i + 1], rhs2[3 * i + 2]};
        Vec3 Rf1 = prod(R_mat, f1);
        max_force_rot_err = std::max(max_force_rot_err, Norm2(f2 - Rf1) / p1);
    }

    std::cout << "[M2 RigidInvariance] |dg|=" << dg << " (tol 1e-12), |dp|/p=" << dp
              << " (tol 1e-12), max|f_rot-R*f|/p=" << max_force_rot_err << " (tol 1e-12)" << std::endl;

    KRATOS_EXPECT_LT(dg, 1.0e-12);
    KRATOS_EXPECT_LT(dp, 1.0e-12);
    KRATOS_EXPECT_LT(max_force_rot_err, 1.0e-12);
}

KRATOS_TEST_CASE_IN_SUITE(BeamToBeamPointContact_DofsInactiveAndCheck, KratosContactStructuralMechanicsFastSuite)
{
    Model model;
    auto& r_mp = model.CreateModelPart("CheckTest");
    r_mp.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_mp.AddNodalSolutionStepVariable(ROTATION);

    auto p_props = r_mp.CreateNewProperties(1);

    // Separated segments (inactive)
    const std::array<Vec3, 4> sep_coords = {
        Vec3{0.0, 0.0, 0.0},
        Vec3{1.0, 0.0, 0.0},
        Vec3{0.5, -0.5, 0.5},
        Vec3{0.5,  0.5, 0.5}
    };
    auto p_cond = CreateCondition(r_mp, sep_coords, p_props);

    // Verify DOFs: 12 DISPLACEMENT DOFs only (no ROTATION)
    Condition::DofsVectorType dofs;
    p_cond->GetDofList(dofs, r_mp.GetProcessInfo());
    KRATOS_EXPECT_EQ(dofs.size(), 12u);
    for (std::size_t i = 0; i < 4; ++i) {
        KRATOS_EXPECT_EQ(dofs[3 * i + 0]->GetVariable(), DISPLACEMENT_X);
        KRATOS_EXPECT_EQ(dofs[3 * i + 1]->GetVariable(), DISPLACEMENT_Y);
        KRATOS_EXPECT_EQ(dofs[3 * i + 2]->GetVariable(), DISPLACEMENT_Z);
    }

    // Check() must fail when radius is missing
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        p_cond->Check(r_mp.GetProcessInfo()),
        "positive beam contact radii are required");

    // Set radius, but penalty is still 0.0 -> Check() must fail
    p_props->SetValue(BEAM_CONTACT_RADIUS, 0.01);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        p_cond->Check(r_mp.GetProcessInfo()),
        "BEAM_CONTACT_PENALTY_POINT must be strictly positive");

    // Set positive penalty -> Check() passes
    p_props->SetValue(BEAM_CONTACT_PENALTY_POINT, 1.0e6);
    KRATOS_EXPECT_EQ(p_cond->Check(r_mp.GetProcessInfo()), 0);

    // Inactive configuration gives zero LHS and RHS
    Matrix lhs;
    Vector rhs;
    p_cond->CalculateLocalSystem(lhs, rhs, r_mp.GetProcessInfo());
    KRATOS_EXPECT_NEAR(norm_2(rhs), 0.0, 1.0e-15);
    KRATOS_EXPECT_NEAR(norm_frobenius(lhs), 0.0, 1.0e-15);

    // Registered in KratosComponents
    KRATOS_EXPECT_TRUE(KratosComponents<Condition>::Has("BeamToBeamContactCondition"));

    // LineOnly and ABC must fail Check() if BEAM_CONTACT_PENALTY_LINE is missing/zero
    p_cond->SetFormulation(BeamToBeamContactCondition::Formulation::LineOnly);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        p_cond->Check(r_mp.GetProcessInfo()),
        "BEAM_CONTACT_PENALTY_LINE must be strictly positive");

    p_props->SetValue(BEAM_CONTACT_PENALTY_LINE, 1.0e7);
    KRATOS_EXPECT_EQ(p_cond->Check(r_mp.GetProcessInfo()), 0);

    p_cond->SetFormulation(BeamToBeamContactCondition::Formulation::ABC);
    KRATOS_EXPECT_EQ(p_cond->Check(r_mp.GetProcessInfo()), 0);
}

KRATOS_TEST_CASE_IN_SUITE(BeamToBeamLineAndEndpoint_FDTangentMomentumInvariance, KratosContactStructuralMechanicsFastSuite)
{
    const double L = 0.4;
    const double R1 = 0.02;
    const double R2 = 0.015;
    const double g_bar = 0.1 * std::min(R1, R2);
    const double eps_line = 1.0e7;
    const double eps_point = 5.0e6;
    const double h = 1.0e-7 * L;

    auto verify_condition = [&](
        ModelPart& rMP,
        BeamToBeamContactCondition::Pointer pCond,
        const std::array<Vec3, 4>& rCoords,
        double& rMaxFdErr,
        double& rMaxLinErr,
        double& rMaxAngErr) {
        Matrix lhs;
        Vector rhs;
        pCond->CalculateLocalSystem(lhs, rhs, rMP.GetProcessInfo());

        const Vec3 f_slave{rhs[0] + rhs[3], rhs[1] + rhs[4], rhs[2] + rhs[5]};
        const double f_mag = Norm2(f_slave);
        KRATOS_EXPECT_GT(f_mag, 0.0);

        Vec3 sum_f = ZeroVector(3);
        Vec3 sum_xf = ZeroVector(3);
        for (std::size_t i = 0; i < 4; ++i) {
            Vec3 fi{rhs[3 * i + 0], rhs[3 * i + 1], rhs[3 * i + 2]};
            sum_f += fi;
            sum_xf += Cross3(rCoords[i], fi);
        }
        rMaxLinErr = std::max(rMaxLinErr, Norm2(sum_f) / f_mag);
        rMaxAngErr = std::max(rMaxAngErr, Norm2(sum_xf) / (f_mag * L));

        Matrix k_fd = ZeroMatrix(12, 12);
        auto& r_geom = pCond->GetGeometry();
        Vector rhs_p, rhs_m;
        for (std::size_t col = 0; col < 12; ++col) {
            const std::size_t node_idx = col / 3;
            const std::size_t comp = col % 3;
            auto& r_u = r_geom[node_idx].FastGetSolutionStepValue(DISPLACEMENT);
            const double orig = r_u[comp];

            r_u[comp] = orig + h;
            pCond->CalculateRightHandSide(rhs_p, rMP.GetProcessInfo());
            r_u[comp] = orig - h;
            pCond->CalculateRightHandSide(rhs_m, rMP.GetProcessInfo());
            r_u[comp] = orig;

            for (std::size_t row = 0; row < 12; ++row) {
                k_fd(row, col) = -(rhs_p[row] - rhs_m[row]) / (2.0 * h);
            }
        }

        double max_k = 0.0;
        double max_diff = 0.0;
        for (std::size_t r = 0; r < 12; ++r) {
            for (std::size_t c = 0; c < 12; ++c) {
                max_k = std::max(max_k, std::abs(lhs(r, c)));
                max_diff = std::max(max_diff, std::abs(lhs(r, c) - k_fd(r, c)));
            }
        }
        KRATOS_EXPECT_GT(max_k, 0.0);
        rMaxFdErr = std::max(rMaxFdErr, max_diff / max_k);
    };

    // 1. LineOnly across small angles (0, 5, 15 deg) with 1 and 2 subsegments
    double max_line_fd = 0.0, max_line_lin = 0.0, max_line_ang = 0.0;
    const double line_angles_deg[] = {0.0, 5.0, 15.0};
    for (const double ang_deg : line_angles_deg) {
        const double ang = ang_deg * Globals::Pi / 180.0;
        const double sep = R1 + R2 - 0.002;
        const std::array<Vec3, 4> coords = {
            Vec3{-0.5 * L, 0.0, sep},
            Vec3{ 0.5 * L, 0.0, sep},
            Vec3{-0.6 * L * std::cos(ang), -0.6 * L * std::sin(ang), 0.0},
            Vec3{ 0.6 * L * std::cos(ang),  0.6 * L * std::sin(ang), 0.0}
        };

        for (const int n_seg : {1, 2}) {
            Model model;
            auto& r_mp = model.CreateModelPart("LineTest");
            r_mp.AddNodalSolutionStepVariable(DISPLACEMENT);
            auto p_props = r_mp.CreateNewProperties(1);
            p_props->SetValue(BEAM_CONTACT_PENALTY_LINE, eps_line);
            p_props->SetValue(BEAM_CONTACT_REGULARIZATION_GAP, g_bar);

            auto p_cond = CreateCondition(r_mp, coords, p_props);
            p_cond->SetFormulation(BeamToBeamContactCondition::Formulation::LineOnly);
            p_cond->SetRadii(R1, R2);
            p_cond->SetIntegrationParameters(5, n_seg);

            verify_condition(r_mp, p_cond, coords, max_line_fd, max_line_lin, max_line_ang);
        }
    }

    // 2. Endpoint contact (both endpoint 0 and endpoint 1) across 20 random active configs
    std::mt19937 rng(3030);
    std::uniform_real_distribution<double> u_eta(0.15, 0.85);
    std::uniform_real_distribution<double> u_gap(-0.004, 0.8 * g_bar);
    std::uniform_real_distribution<double> u_dir(-1.0, 1.0);

    double max_ep_fd = 0.0, max_ep_lin = 0.0, max_ep_ang = 0.0;
    for (int trial = 0; trial < 20; ++trial) {
        const int ep_idx = trial % 2;
        Vec3 b_dir{u_dir(rng), u_dir(rng), u_dir(rng)};
        if (Norm2(b_dir) < 0.2) b_dir = Vec3{1.0, 0.0, 0.0};
        b_dir /= Norm2(b_dir);

        Vec3 perp{u_dir(rng), u_dir(rng), u_dir(rng)};
        perp -= (perp[0]*b_dir[0] + perp[1]*b_dir[1] + perp[2]*b_dir[2]) * b_dir;
        if (Norm2(perp) < 0.2) perp = Vec3{0.0, 0.0, 1.0};
        perp /= Norm2(perp);

        const double eta = u_eta(rng);
        const double dist = R1 + R2 + u_gap(rng);
        const Vec3 xC{0.1, -0.2, 0.3};
        const Vec3 xD = xC + L * b_dir;
        const Vec3 r_ep = (1.0 - eta) * xC + eta * xD + dist * perp;

        Vec3 a_dir{u_dir(rng), u_dir(rng), u_dir(rng)};
        if (Norm2(a_dir) < 0.2) a_dir = Vec3{0.0, 1.0, 0.0};
        a_dir /= Norm2(a_dir);

        const Vec3 xA = (ep_idx == 0) ? r_ep : Vec3(r_ep - L * a_dir);
        const Vec3 xB = (ep_idx == 0) ? Vec3(r_ep + L * a_dir) : r_ep;
        const std::array<Vec3, 4> coords = {xA, xB, xC, xD};

        Model model;
        auto& r_mp = model.CreateModelPart("EpTest");
        r_mp.AddNodalSolutionStepVariable(DISPLACEMENT);
        auto p_props = r_mp.CreateNewProperties(1);
        p_props->SetValue(BEAM_CONTACT_PENALTY_POINT, eps_point);
        p_props->SetValue(BEAM_CONTACT_REGULARIZATION_GAP, g_bar);

        auto p_cond = CreateCondition(r_mp, coords, p_props);
        p_cond->SetFormulation(BeamToBeamContactCondition::Formulation::Endpoint);
        p_cond->SetEndpointNodeIndex(ep_idx);
        p_cond->SetRadii(R1, R2);

        verify_condition(r_mp, p_cond, coords, max_ep_fd, max_ep_lin, max_ep_ang);
    }

    std::cout << "[M3 LineOnly] max|K-K_FD|/max|K|=" << max_line_fd
              << " (tol 1e-6), max|sum_f|/|F|=" << max_line_lin
              << " (tol 1e-12), max|sum_xXf|/(|F|L)=" << max_line_ang << " (tol 1e-10)" << std::endl;
    std::cout << "[M3 Endpoint 20 configs] max|K-K_FD|/max|K|=" << max_ep_fd
              << " (tol 1e-6), max|sum_f|/|F|=" << max_ep_lin
              << " (tol 1e-12), max|sum_xXf|/(|F|L)=" << max_ep_ang << " (tol 1e-10)" << std::endl;

    KRATOS_EXPECT_LT(max_line_fd, 1.0e-6);
    KRATOS_EXPECT_LT(max_line_lin, 1.0e-12);
    KRATOS_EXPECT_LT(max_line_ang, 1.0e-10);
    KRATOS_EXPECT_LT(max_ep_fd, 1.0e-6);
    KRATOS_EXPECT_LT(max_ep_lin, 1.0e-12);
    KRATOS_EXPECT_LT(max_ep_ang, 1.0e-10);
}

KRATOS_TEST_CASE_IN_SUITE(BeamToBeamABC_FDTangentMomentumInvarianceAcrossAngles, KratosContactStructuralMechanicsFastSuite)
{
    const double L = 0.2;
    const double R = 0.02;
    const double g_bar = 0.1 * R;
    const double eps_line = 1.0e7;
    const double eps_point = eps_line * L;
    const double alpha1_deg = 10.0;
    const double alpha2_deg = 20.0;
    const double h = 1.0e-7 * L;

    const double test_angles_deg[] = {0.0, 5.0, alpha1_deg, 15.0, alpha2_deg, 60.0, 90.0};

    const auto q = Quaternion<double>::FromAxisAngle(0.4, -0.5, 0.75, 0.9876);
    Matrix R_mat(3, 3);
    q.ToRotationMatrix(R_mat);
    const Vec3 shift{-1.2, 3.4, 0.8};

    double max_fd_err = 0.0;
    double max_lin_err = 0.0;
    double max_ang_err = 0.0;
    double max_rot_err = 0.0;

    for (const double ang_deg : test_angles_deg) {
        const double ang = ang_deg * Globals::Pi / 180.0;
        const double sep = 2.0 * R - 0.003;

        // Slightly offset crossing center so xi, eta != 0.5
        const std::array<Vec3, 4> coords = {
            Vec3{-0.45 * L, 0.0, sep},
            Vec3{ 0.55 * L, 0.0, sep},
            Vec3{-0.55 * L * std::cos(ang), -0.55 * L * std::sin(ang), 0.0},
            Vec3{ 0.65 * L * std::cos(ang),  0.65 * L * std::sin(ang), 0.0}
        };

        Model model;
        auto& r_mp = model.CreateModelPart("ABCTest");
        r_mp.AddNodalSolutionStepVariable(DISPLACEMENT);
        auto p_props = r_mp.CreateNewProperties(1);
        p_props->SetValue(BEAM_CONTACT_RADIUS, R);
        p_props->SetValue(BEAM_CONTACT_PENALTY_LINE, eps_line);
        p_props->SetValue(BEAM_CONTACT_PENALTY_POINT, eps_point);
        p_props->SetValue(BEAM_CONTACT_REGULARIZATION_GAP, g_bar);

        auto p_cond = CreateCondition(r_mp, coords, p_props);
        p_cond->SetFormulation(BeamToBeamContactCondition::Formulation::ABC);
        p_cond->SetABCAnglesDeg(alpha1_deg, alpha2_deg);
        p_cond->SetIntegrationParameters(5, 1);

        Matrix lhs;
        Vector rhs;
        p_cond->CalculateLocalSystem(lhs, rhs, r_mp.GetProcessInfo());

        const Vec3 f_slave{rhs[0] + rhs[3], rhs[1] + rhs[4], rhs[2] + rhs[5]};
        const double f_mag = Norm2(f_slave);
        KRATOS_EXPECT_GT(f_mag, 0.0);

        Vec3 sum_f = ZeroVector(3);
        Vec3 sum_xf = ZeroVector(3);
        for (std::size_t i = 0; i < 4; ++i) {
            Vec3 fi{rhs[3 * i + 0], rhs[3 * i + 1], rhs[3 * i + 2]};
            sum_f += fi;
            sum_xf += Cross3(coords[i], fi);
        }
        max_lin_err = std::max(max_lin_err, Norm2(sum_f) / f_mag);
        max_ang_err = std::max(max_ang_err, Norm2(sum_xf) / (f_mag * L));

        // Central-FD tangent
        Matrix k_fd = ZeroMatrix(12, 12);
        auto& r_geom = p_cond->GetGeometry();
        Vector rhs_p, rhs_m;
        for (std::size_t col = 0; col < 12; ++col) {
            const std::size_t node_idx = col / 3;
            const std::size_t comp = col % 3;
            auto& r_u = r_geom[node_idx].FastGetSolutionStepValue(DISPLACEMENT);
            const double orig = r_u[comp];

            r_u[comp] = orig + h;
            p_cond->CalculateRightHandSide(rhs_p, r_mp.GetProcessInfo());
            r_u[comp] = orig - h;
            p_cond->CalculateRightHandSide(rhs_m, r_mp.GetProcessInfo());
            r_u[comp] = orig;

            for (std::size_t row = 0; row < 12; ++row) {
                k_fd(row, col) = -(rhs_p[row] - rhs_m[row]) / (2.0 * h);
            }
        }

        double max_k = 0.0;
        double max_diff = 0.0;
        for (std::size_t r = 0; r < 12; ++r) {
            for (std::size_t c = 0; c < 12; ++c) {
                max_k = std::max(max_k, std::abs(lhs(r, c)));
                max_diff = std::max(max_diff, std::abs(lhs(r, c) - k_fd(r, c)));
            }
        }
        max_fd_err = std::max(max_fd_err, max_diff / max_k);

        // Rigid-body rotation invariance
        std::array<Vec3, 4> rot_coords;
        for (std::size_t i = 0; i < 4; ++i) {
            Vec3 rotated = prod(R_mat, coords[i]);
            rot_coords[i] = rotated + shift;
        }
        auto p_cond_rot = CreateCondition(r_mp, rot_coords, p_props);
        p_cond_rot->SetFormulation(BeamToBeamContactCondition::Formulation::ABC);
        p_cond_rot->SetABCAnglesDeg(alpha1_deg, alpha2_deg);
        p_cond_rot->SetIntegrationParameters(5, 1);

        Vector rhs_rot;
        p_cond_rot->CalculateRightHandSide(rhs_rot, r_mp.GetProcessInfo());
        for (std::size_t i = 0; i < 4; ++i) {
            Vec3 f1{rhs[3 * i + 0], rhs[3 * i + 1], rhs[3 * i + 2]};
            Vec3 f2{rhs_rot[3 * i + 0], rhs_rot[3 * i + 1], rhs_rot[3 * i + 2]};
            Vec3 Rf1 = prod(R_mat, f1);
            max_rot_err = std::max(max_rot_err, Norm2(f2 - Rf1) / f_mag);
        }
    }

    std::cout << "[M3 ABC 7 angles {0,5,10,15,20,60,90} deg] max|K-K_FD|/max|K|=" << max_fd_err
              << " (tol 1e-6), max|sum_f|/|F|=" << max_lin_err
              << " (tol 1e-12), max|sum_xXf|/(|F|L)=" << max_ang_err
              << " (tol 1e-10), max|f_rot-R*f|/|F|=" << max_rot_err << " (tol 1e-12)" << std::endl;

    KRATOS_EXPECT_LT(max_fd_err, 1.0e-6);
    KRATOS_EXPECT_LT(max_lin_err, 1.0e-12);
    KRATOS_EXPECT_LT(max_ang_err, 1.0e-10);
    KRATOS_EXPECT_LT(max_rot_err, 1.0e-12);
}

KRATOS_TEST_CASE_IN_SUITE(BeamToBeamABC_AngleSweepContinuity, KratosContactStructuralMechanicsFastSuite)
{
    // Short segment with matched line/point penalty scale so all GPs stay active across [alpha_1, alpha_2]
    const double L = 0.05;
    const double R = 0.02;
    const double g_bar = 0.1 * R;
    const double eps_line = 1.0e7;
    const double eps_point = eps_line * L;
    const double alpha1_deg = 10.0;
    const double alpha2_deg = 20.0;
    const double sep = 2.0 * R - 0.005;

    double prev_force = -1.0;
    double max_rel_jump = 0.0;

    for (int ang_deg = 8; ang_deg <= 22; ++ang_deg) {
        const double ang = static_cast<double>(ang_deg) * Globals::Pi / 180.0;
        const std::array<Vec3, 4> coords = {
            Vec3{-0.5 * L, 0.0, sep},
            Vec3{ 0.5 * L, 0.0, sep},
            Vec3{-0.7 * L * std::cos(ang), -0.7 * L * std::sin(ang), 0.0},
            Vec3{ 0.7 * L * std::cos(ang),  0.7 * L * std::sin(ang), 0.0}
        };

        Model model;
        auto& r_mp = model.CreateModelPart("SweepTest");
        r_mp.AddNodalSolutionStepVariable(DISPLACEMENT);
        auto p_props = r_mp.CreateNewProperties(1);
        p_props->SetValue(BEAM_CONTACT_RADIUS, R);
        p_props->SetValue(BEAM_CONTACT_PENALTY_LINE, eps_line);
        p_props->SetValue(BEAM_CONTACT_PENALTY_POINT, eps_point);
        p_props->SetValue(BEAM_CONTACT_REGULARIZATION_GAP, g_bar);

        auto p_cond = CreateCondition(r_mp, coords, p_props);
        p_cond->SetFormulation(BeamToBeamContactCondition::Formulation::ABC);
        p_cond->SetABCAnglesDeg(alpha1_deg, alpha2_deg);
        p_cond->SetIntegrationParameters(5, 1);

        Vector rhs;
        p_cond->CalculateRightHandSide(rhs, r_mp.GetProcessInfo());
        const Vec3 f_slave{rhs[0] + rhs[3], rhs[1] + rhs[4], rhs[2] + rhs[5]};
        const double f_mag = Norm2(f_slave);
        KRATOS_EXPECT_GT(f_mag, 0.0);

        if (prev_force > 0.0 && ang_deg >= 10 && ang_deg <= 20) {
            const double rel_jump = std::abs(f_mag - prev_force) / prev_force;
            max_rel_jump = std::max(max_rel_jump, rel_jump);
        }
        prev_force = f_mag;
    }

    std::cout << "[M3 ABC AngleSweep 10..20 deg, 1 deg steps] max_rel_jump=" << (100.0 * max_rel_jump)
              << "% (tol 2.0%)" << std::endl;
    KRATOS_EXPECT_LT(max_rel_jump, 0.02);
}

} // namespace Kratos::Testing
