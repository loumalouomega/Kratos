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
}

} // namespace Kratos::Testing
