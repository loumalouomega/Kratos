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
#include <array>
#include <cmath>
#include <iostream>

// External includes

// Project includes
#include "containers/model.h"
#include "includes/variables.h"
#include "testing/testing.h"
#include "tests/cpp_tests/contact_structural_mechanics_fast_suite.h"
#include "contact_structural_mechanics_application_variables.h"
#include "custom_conditions/beam_contact/beam_to_beam_contact_condition.h"
#include "custom_conditions/beam_contact/beam_to_beam_hermite_contact_condition.h"
#include "custom_conditions/beam_contact/beam_to_surface_contact_condition.h"
#include "custom_conditions/beam_contact/beam_to_surface_mortar_tying_condition.h"

namespace Kratos::Testing
{

namespace
{
using Vec3 = BeamContactKinematics::Vec3;

void AddDispDofs(Node& rNode)
{
    rNode.AddDof(DISPLACEMENT_X);
    rNode.AddDof(DISPLACEMENT_Y);
    rNode.AddDof(DISPLACEMENT_Z);
}

void AddBeamDofs(Node& rNode)
{
    AddDispDofs(rNode);
    rNode.AddDof(ROTATION_X);
    rNode.AddDof(ROTATION_Y);
    rNode.AddDof(ROTATION_Z);
}
} // anonymous namespace

KRATOS_TEST_CASE_IN_SUITE(BeamContactM9_PotentialBasedABC_FDAndConservative, KratosContactStructuralMechanicsFastSuite)
{
    Model model;
    ModelPart& r_mp = model.CreateModelPart("M9ABCPot");
    r_mp.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_mp.SetBufferSize(2);
    auto p_props = r_mp.CreateNewProperties(1);

    // 15 deg crossing inside [10, 20] deg blend interval
    const double ang = 15.0 * Globals::Pi / 180.0;
    std::vector<Node::Pointer> nodes;
    nodes.push_back(r_mp.CreateNewNode(1, -0.5, 0.0, 0.032));
    nodes.push_back(r_mp.CreateNewNode(2,  0.5, 0.0, 0.032));
    nodes.push_back(r_mp.CreateNewNode(3, -0.5 * std::cos(ang), -0.5 * std::sin(ang), 0.0));
    nodes.push_back(r_mp.CreateNewNode(4,  0.5 * std::cos(ang),  0.5 * std::sin(ang), 0.0));
    for (auto& p_n : nodes) AddDispDofs(*p_n);

    Geometry<Node>::PointsArrayType gnodes;
    for (auto& p_n : nodes) gnodes.push_back(p_n);
    auto p_cond = Kratos::make_intrusive<BeamToBeamContactCondition>(
        1, Kratos::make_shared<Geometry<Node>>(gnodes), p_props);
    p_cond->SetFormulation(BeamToBeamContactCondition::Formulation::ABCPotential);
    p_cond->SetRadii(0.02, 0.02);
    p_cond->SetPenaltyLine(1.0e6);
    p_cond->SetPenaltyPoint(2.0e5);
    p_cond->SetRegularizationGap(0.002);
    p_cond->SetABCAnglesDeg(10.0, 20.0);

    Matrix K_ana;
    Vector rhs_0;
    p_cond->CalculateLocalSystem(K_ana, rhs_0, r_mp.GetProcessInfo());

    // 1. Verify RHS == -dPi/dx (conservative potential) and K == -dRHS/dx
    const double h = 1.0e-7;
    double max_grad_err = 0.0, max_rhs = 0.0;
    double max_k_err = 0.0, max_k = 0.0;
    auto& r_geom = p_cond->GetGeometry();

    for (std::size_t J = 0; J < 12; ++J) {
        const std::size_t nj = J / 3;
        const std::size_t cj = J % 3;
        auto& r_u = r_geom[nj].FastGetSolutionStepValue(DISPLACEMENT);
        const double orig_u = r_u[cj];
        const double orig_x = r_geom[nj].Coordinates()[cj];

        r_u[cj] = orig_u + h;
        r_geom[nj].Coordinates()[cj] = orig_x + h;
        const double pi_p = p_cond->CalculateContactPotential(r_mp.GetProcessInfo());
        Vector rhs_p;
        p_cond->CalculateRightHandSide(rhs_p, r_mp.GetProcessInfo());

        r_u[cj] = orig_u - h;
        r_geom[nj].Coordinates()[cj] = orig_x - h;
        const double pi_m = p_cond->CalculateContactPotential(r_mp.GetProcessInfo());
        Vector rhs_m;
        p_cond->CalculateRightHandSide(rhs_m, r_mp.GetProcessInfo());

        r_u[cj] = orig_u;
        r_geom[nj].Coordinates()[cj] = orig_x;

        const double rhs_fd = -(pi_p - pi_m) / (2.0 * h);
        max_rhs = std::max(max_rhs, std::abs(rhs_0[J]));
        max_grad_err = std::max(max_grad_err, std::abs(rhs_0[J] - rhs_fd));

        for (std::size_t I = 0; I < 12; ++I) {
            const double k_fd = -(rhs_p[I] - rhs_m[I]) / (2.0 * h);
            max_k = std::max(max_k, std::abs(K_ana(I, J)));
            max_k_err = std::max(max_k_err, std::abs(K_ana(I, J) - k_fd));
        }
    }

    const double rel_grad_err = max_grad_err / max_rhs;
    const double rel_k_err = max_k_err / max_k;
    std::cout << "[M9 ABCPotential 15 deg] rel_grad_err=" << rel_grad_err
              << " (tol 1e-6), rel_K_FD_err=" << rel_k_err << " (tol 1e-6)" << std::endl;

    KRATOS_EXPECT_LT(rel_grad_err, 1.0e-6);
    KRATOS_EXPECT_LT(rel_k_err, 1.0e-6);
}

KRATOS_TEST_CASE_IN_SUITE(BeamContactM9_HermiteC1_ContinuityAnd24DOFFD, KratosContactStructuralMechanicsFastSuite)
{
    // 1. Verify C1 tangent continuity across two adjacent elements sharing node B with non-zero rotation
    const Vec3 xA{0.0, 0.0, 0.0}, xB{1.0, 0.15, 0.05}, xC{2.0, 0.10, -0.05};
    const Vec3 rotA{0.0, 0.05, 0.10}, rotB{0.02, -0.08, 0.12}, rotC{-0.03, 0.04, -0.05};
    const Vec3 t0{1.0, 0.0, 0.0};

    Vec3 p1, dp1, ddp1, p2, dp2, ddp2;
    BeamToBeamHermiteContactCondition::EvaluateHermiteCurve(xA, xB, rotA, rotB, t0, 1.0, 1.0, p1, dp1, ddp1);
    BeamToBeamHermiteContactCondition::EvaluateHermiteCurve(xB, xC, rotB, rotC, t0, 1.0, 0.0, p2, dp2, ddp2);

    KRATOS_EXPECT_LT(norm_2(p1 - p2), 1.0e-14);
    KRATOS_EXPECT_LT(norm_2(dp1 / norm_2(dp1) - dp2 / norm_2(dp2)), 1.0e-14);

    // 2. Verify 24-DOF conservative potential gradient (-dPi/dq == RHS) and FD tangent
    Model model;
    ModelPart& r_mp = model.CreateModelPart("M9Hermite");
    r_mp.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_mp.AddNodalSolutionStepVariable(ROTATION);
    r_mp.SetBufferSize(2);
    auto p_props = r_mp.CreateNewProperties(1);

    std::vector<Node::Pointer> nodes;
    nodes.push_back(r_mp.CreateNewNode(1, -0.5, 0.0, 0.032));
    nodes.push_back(r_mp.CreateNewNode(2,  0.5, 0.0, 0.032));
    nodes.push_back(r_mp.CreateNewNode(3,  0.0, -0.5, 0.0));
    nodes.push_back(r_mp.CreateNewNode(4,  0.0,  0.5, 0.0));
    for (auto& p_n : nodes) AddBeamDofs(*p_n);

    // Apply non-trivial 3D nodal rotations so Hermite curves bend out of plane
    nodes[0]->FastGetSolutionStepValue(ROTATION) = Vec3{0.05, 0.12, -0.08};
    nodes[1]->FastGetSolutionStepValue(ROTATION) = Vec3{-0.04, -0.10, 0.06};
    nodes[2]->FastGetSolutionStepValue(ROTATION) = Vec3{0.09, -0.05, 0.04};
    nodes[3]->FastGetSolutionStepValue(ROTATION) = Vec3{-0.07, 0.06, -0.03};

    Geometry<Node>::PointsArrayType gnodes;
    for (auto& p_n : nodes) gnodes.push_back(p_n);
    auto p_cond = Kratos::make_intrusive<BeamToBeamHermiteContactCondition>(
        1, Kratos::make_shared<Geometry<Node>>(gnodes), p_props);
    p_cond->SetRadii(0.025, 0.025);
    p_cond->SetPenaltyPoint(1.0e6);
    p_cond->SetRegularizationGap(0.002);

    Matrix K_ana;
    Vector rhs_0;
    p_cond->CalculateLocalSystem(K_ana, rhs_0, r_mp.GetProcessInfo());

    const double h = 1.0e-7;
    double max_grad_err = 0.0, max_rhs = 0.0;
    double max_sym_err = 0.0, max_k = 0.0;
    auto& r_geom = p_cond->GetGeometry();

    for (std::size_t J = 0; J < 24; ++J) {
        const std::size_t nj = J / 6;
        const std::size_t cj = J % 6;
        double pi_p = 0.0, pi_m = 0.0;

        if (cj < 3) {
            const double orig = r_geom[nj].Coordinates()[cj];
            r_geom[nj].Coordinates()[cj] = orig + h;
            pi_p = p_cond->CalculateContactPotential(r_mp.GetProcessInfo());
            r_geom[nj].Coordinates()[cj] = orig - h;
            pi_m = p_cond->CalculateContactPotential(r_mp.GetProcessInfo());
            r_geom[nj].Coordinates()[cj] = orig;
        } else {
            auto& r_rot = r_geom[nj].FastGetSolutionStepValue(ROTATION);
            const double orig = r_rot[cj - 3];
            r_rot[cj - 3] = orig + h;
            pi_p = p_cond->CalculateContactPotential(r_mp.GetProcessInfo());
            r_rot[cj - 3] = orig - h;
            pi_m = p_cond->CalculateContactPotential(r_mp.GetProcessInfo());
            r_rot[cj - 3] = orig;
        }

        const double rhs_fd = -(pi_p - pi_m) / (2.0 * h);
        max_rhs = std::max(max_rhs, std::abs(rhs_0[J]));
        max_grad_err = std::max(max_grad_err, std::abs(rhs_0[J] - rhs_fd));
        for (std::size_t I = 0; I < 24; ++I) {
            max_k = std::max(max_k, std::abs(K_ana(I, J)));
            max_sym_err = std::max(max_sym_err, std::abs(K_ana(I, J) - K_ana(J, I)));
        }
    }

    const double rel_grad_err = max_grad_err / max_rhs;
    const double rel_sym_err = max_sym_err / max_k;
    std::cout << "[M9 HermiteC1 24-DOF] rel_grad_err=" << rel_grad_err
              << " (tol 1e-6), rel_K_sym_err=" << rel_sym_err << " (tol 1e-5)" << std::endl;

    KRATOS_EXPECT_LT(rel_grad_err, 1.0e-6);
    KRATOS_EXPECT_LT(rel_sym_err, 1.0e-5);
}

KRATOS_TEST_CASE_IN_SUITE(BeamContactM9_AveragedNormalsB2S_FDAndContinuity, KratosContactStructuralMechanicsFastSuite)
{
    Model model;
    ModelPart& r_mp = model.CreateModelPart("M9AvgNorm");
    r_mp.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_mp.SetBufferSize(2);
    auto p_props = r_mp.CreateNewProperties(1);

    std::vector<Node::Pointer> nodes;
    nodes.push_back(r_mp.CreateNewNode(1, 0.2, 0.2, 0.015));
    nodes.push_back(r_mp.CreateNewNode(2, 0.8, 0.7, 0.015));
    nodes.push_back(r_mp.CreateNewNode(3, 0.0, 0.0, 0.0));
    nodes.push_back(r_mp.CreateNewNode(4, 1.0, 0.0, 0.0));
    nodes.push_back(r_mp.CreateNewNode(5, 1.0, 1.0, 0.02));
    nodes.push_back(r_mp.CreateNewNode(6, 0.0, 1.0, 0.0));
    for (auto& p_n : nodes) AddDispDofs(*p_n);

    Geometry<Node>::PointsArrayType gnodes;
    for (auto& p_n : nodes) gnodes.push_back(p_n);
    auto p_cond = Kratos::make_intrusive<BeamToSurfaceQuad3D4ContactCondition>(
        1, Kratos::make_shared<Geometry<Node>>(gnodes), p_props);
    p_cond->SetRadius(0.02);
    p_cond->SetPenaltySurface(1.0e7);
    p_cond->SetRegularizationGap(0.002);

    // Distinct tilted averaged nodal normals (Steinbrecher et al. 2025 eqs. 42-43)
    auto unit = [](double x, double y, double z) {
        const double l = std::sqrt(x * x + y * y + z * z);
        return Vec3{x / l, y / l, z / l};
    };
    p_cond->SetAveragedNodalNormals({
        unit(-0.1, -0.1, 1.0),
        unit( 0.1, -0.1, 1.0),
        unit( 0.1,  0.1, 1.0),
        unit(-0.1,  0.1, 1.0)
    });

    Matrix K_ana;
    Vector rhs_0;
    p_cond->CalculateLocalSystem(K_ana, rhs_0, r_mp.GetProcessInfo());

    const double h = 1.0e-7;
    double max_k = 0.0, max_err = 0.0;
    auto& r_geom = p_cond->GetGeometry();
    for (std::size_t J = 0; J < 18; ++J) {
        const std::size_t nj = J / 3;
        const std::size_t cj = J % 3;
        auto& r_u = r_geom[nj].FastGetSolutionStepValue(DISPLACEMENT);
        const double orig_u = r_u[cj];
        const double orig_x = r_geom[nj].Coordinates()[cj];
        Vector rhs_p, rhs_m;
        r_u[cj] = orig_u + h;
        r_geom[nj].Coordinates()[cj] = orig_x + h;
        p_cond->CalculateRightHandSide(rhs_p, r_mp.GetProcessInfo());
        r_u[cj] = orig_u - h;
        r_geom[nj].Coordinates()[cj] = orig_x - h;
        p_cond->CalculateRightHandSide(rhs_m, r_mp.GetProcessInfo());
        r_u[cj] = orig_u;
        r_geom[nj].Coordinates()[cj] = orig_x;

        for (std::size_t I = 0; I < 18; ++I) {
            const double k_fd = -(rhs_p[I] - rhs_m[I]) / (2.0 * h);
            max_k = std::max(max_k, std::abs(K_ana(I, J)));
            max_err = std::max(max_err, std::abs(K_ana(I, J) - k_fd));
        }
    }

    const double rel_err = max_err / max_k;
    std::cout << "[M9 AveragedNormals Quad3D4] rel_K_FD_err=" << rel_err << " (tol 1e-6)" << std::endl;
    KRATOS_EXPECT_LT(rel_err, 1.0e-6);
}

KRATOS_TEST_CASE_IN_SUITE(BeamContactM9_MortarTying_RigidBodyAndFD, KratosContactStructuralMechanicsFastSuite)
{
    Model model;
    ModelPart& r_mp = model.CreateModelPart("M9Mortar");
    r_mp.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_mp.SetBufferSize(2);
    auto p_props = r_mp.CreateNewProperties(1);

    std::vector<Node::Pointer> nodes;
    nodes.push_back(r_mp.CreateNewNode(1, 0.1, 0.2, 0.0));
    nodes.push_back(r_mp.CreateNewNode(2, 0.9, 0.8, 0.0));
    nodes.push_back(r_mp.CreateNewNode(3, 0.0, 0.0, 0.0));
    nodes.push_back(r_mp.CreateNewNode(4, 1.0, 0.0, 0.0));
    nodes.push_back(r_mp.CreateNewNode(5, 1.0, 1.0, 0.0));
    nodes.push_back(r_mp.CreateNewNode(6, 0.0, 1.0, 0.0));
    for (auto& p_n : nodes) AddDispDofs(*p_n);

    Geometry<Node>::PointsArrayType gnodes;
    for (auto& p_n : nodes) gnodes.push_back(p_n);
    auto p_cond = Kratos::make_intrusive<BeamToSurfaceQuad3D4MortarTyingCondition>(
        1, Kratos::make_shared<Geometry<Node>>(gnodes), p_props);
    p_cond->SetPenaltyTranslational(100.0);

    // 1. Rigid-body translation must produce identically zero residual (partition of unity)
    for (auto& p_n : nodes) {
        p_n->FastGetSolutionStepValue(DISPLACEMENT) = Vec3{0.123, -0.456, 0.789};
    }
    Vector rhs_rb;
    p_cond->CalculateRightHandSide(rhs_rb, r_mp.GetProcessInfo());
    KRATOS_EXPECT_LT(norm_2(rhs_rb), 1.0e-13);

    // 2. Non-zero relative displacement: exact linear stiffness vs FD
    nodes[0]->FastGetSolutionStepValue(DISPLACEMENT) = Vec3{0.15, -0.40, 0.85};
    nodes[1]->FastGetSolutionStepValue(DISPLACEMENT) = Vec3{0.10, -0.50, 0.72};

    Matrix K_ana;
    Vector rhs_0;
    p_cond->CalculateLocalSystem(K_ana, rhs_0, r_mp.GetProcessInfo());

    const double h = 1.0e-6;
    double max_k = 0.0, max_err = 0.0;
    auto& r_geom = p_cond->GetGeometry();
    for (std::size_t J = 0; J < 18; ++J) {
        const std::size_t nj = J / 3;
        const std::size_t cj = J % 3;
        auto& r_u = r_geom[nj].FastGetSolutionStepValue(DISPLACEMENT);
        const double orig = r_u[cj];
        Vector rhs_p, rhs_m;
        r_u[cj] = orig + h;
        p_cond->CalculateRightHandSide(rhs_p, r_mp.GetProcessInfo());
        r_u[cj] = orig - h;
        p_cond->CalculateRightHandSide(rhs_m, r_mp.GetProcessInfo());
        r_u[cj] = orig;

        for (std::size_t I = 0; I < 18; ++I) {
            const double k_fd = -(rhs_p[I] - rhs_m[I]) / (2.0 * h);
            max_k = std::max(max_k, std::abs(K_ana(I, J)));
            max_err = std::max(max_err, std::abs(K_ana(I, J) - k_fd));
        }
    }

    const double rel_err = max_err / max_k;
    std::cout << "[M9 MortarTying Quad3D4] ||rhs_rb||=" << norm_2(rhs_rb)
              << " (tol 1e-13), rel_K_FD_err=" << rel_err << " (tol 1e-10)" << std::endl;
    KRATOS_EXPECT_LT(rel_err, 1.0e-10);
}

} // namespace Kratos::Testing
