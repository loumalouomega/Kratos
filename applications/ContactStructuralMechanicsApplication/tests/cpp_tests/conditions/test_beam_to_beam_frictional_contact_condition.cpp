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
#include <random>

// External includes

// Project includes
#include "containers/model.h"
#include "includes/variables.h"
#include "testing/testing.h"
#include "tests/cpp_tests/contact_structural_mechanics_fast_suite.h"
#include "contact_structural_mechanics_application_variables.h"
#include "custom_conditions/beam_contact/beam_to_beam_frictional_contact_condition.h"

namespace Kratos::Testing
{

namespace
{
using Vec3 = BeamContactKinematics::Vec3;

ModelPart& CreateFrictionalTestModelPart(Model& rModel)
{
    ModelPart& r_mp = rModel.CreateModelPart("FrictionalBeamTest");
    r_mp.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_mp.AddNodalSolutionStepVariable(ROTATION);
    r_mp.SetBufferSize(2);
    return r_mp;
}

void AddBeamDofs(Node& rNode)
{
    rNode.AddDof(DISPLACEMENT_X);
    rNode.AddDof(DISPLACEMENT_Y);
    rNode.AddDof(DISPLACEMENT_Z);
    rNode.AddDof(ROTATION_X);
    rNode.AddDof(ROTATION_Y);
    rNode.AddDof(ROTATION_Z);
}

BeamToBeamFrictionalContactCondition::Pointer CreateFrictionalCondition(
    ModelPart& rModelPart,
    const std::array<Vec3, 4>& rX,
    const std::array<Vec3, 4>& rRot,
    const double R1,
    const double R2,
    const double EpsN,
    const double EpsT,
    const double Mu,
    const double GBar)
{
    auto p_props = rModelPart.CreateNewProperties(1);
    std::vector<Node::Pointer> nodes(4);
    for (std::size_t i = 0; i < 4; ++i) {
        nodes[i] = rModelPart.CreateNewNode(i + 1, rX[i][0], rX[i][1], rX[i][2]);
        AddBeamDofs(*nodes[i]);
        auto& r_rot = nodes[i]->FastGetSolutionStepValue(ROTATION);
        r_rot[0] = rRot[i][0];
        r_rot[1] = rRot[i][1];
        r_rot[2] = rRot[i][2];
    }
    Geometry<Node>::PointsArrayType geom_nodes;
    for (auto& p_n : nodes) {
        geom_nodes.push_back(p_n);
    }
    auto p_geom = Kratos::make_shared<Geometry<Node>>(geom_nodes);
    auto p_cond = Kratos::make_intrusive<BeamToBeamFrictionalContactCondition>(1, p_geom, p_props);
    p_cond->SetRadii(R1, R2);
    p_cond->SetPenaltyNormal(EpsN);
    p_cond->SetPenaltyTangent(EpsT);
    p_cond->SetFrictionCoefficient(Mu);
    p_cond->SetRegularizationGap(GBar);
    return p_cond;
}

double ComputeRelativeFDTangentError24(
    BeamToBeamFrictionalContactCondition& rCond,
    const ProcessInfo& rPI,
    const double Step)
{
    Matrix K_ana;
    Vector rhs_0;
    rCond.CalculateLocalSystem(K_ana, rhs_0, rPI);

    const std::size_t n = 24;
    Matrix K_fd = ZeroMatrix(n, n);
    auto& r_geom = rCond.GetGeometry();

    for (std::size_t J = 0; J < n; ++J) {
        const std::size_t node_j = J / 6;
        const std::size_t comp_j = J % 6;
        Vector rhs_p, rhs_m;

        if (comp_j < 3) {
            const double orig = r_geom[node_j].Coordinates()[comp_j];
            r_geom[node_j].Coordinates()[comp_j] = orig + Step;
            rCond.CalculateRightHandSide(rhs_p, rPI);
            r_geom[node_j].Coordinates()[comp_j] = orig - Step;
            rCond.CalculateRightHandSide(rhs_m, rPI);
            r_geom[node_j].Coordinates()[comp_j] = orig;
        } else {
            const std::size_t rot_c = comp_j - 3;
            auto& r_rot = r_geom[node_j].FastGetSolutionStepValue(ROTATION);
            const double orig = r_rot[rot_c];
            r_rot[rot_c] = orig + Step;
            rCond.CalculateRightHandSide(rhs_p, rPI);
            r_rot[rot_c] = orig - Step;
            rCond.CalculateRightHandSide(rhs_m, rPI);
            r_rot[rot_c] = orig;
        }

        for (std::size_t I = 0; I < n; ++I) {
            K_fd(I, J) = -(rhs_p[I] - rhs_m[I]) / (2.0 * Step);
        }
    }

    double max_k = 0.0;
    double max_err = 0.0;
    for (std::size_t I = 0; I < n; ++I) {
        for (std::size_t J = 0; J < n; ++J) {
            max_k = std::max(max_k, std::abs(K_ana(I, J)));
            max_err = std::max(max_err, std::abs(K_ana(I, J) - K_fd(I, J)));
        }
    }
    return (max_k > 0.0) ? (max_err / max_k) : max_err;
}
} // anonymous namespace

KRATOS_TEST_CASE_IN_SUITE(BeamToBeamFrictional_FDTangentStickAndSlip, KratosContactStructuralMechanicsFastSuite)
{
    std::mt19937 rng(20260801);
    std::uniform_real_distribution<double> u_small(-0.08, 0.08);
    std::uniform_real_distribution<double> u_rot(-0.15, 0.15);
    std::uniform_real_distribution<double> u_slip(-0.008, 0.008);

    double max_rel_err_stick = 0.0;
    double max_rel_err_slip = 0.0;
    int stick_count = 0;
    int slip_count = 0;

    for (int trial = 0; trial < 30; ++trial) {
        Model model;
        ModelPart& r_mp = CreateFrictionalTestModelPart(model);
        const double r1 = 0.025;
        const double r2 = 0.020;
        const double eps_n = 1.0e6;
        const double eps_t = (trial < 15) ? 5.0e4 : 5.0e6; // First 15 -> stick, last 15 -> slip
        const double mu = 0.3;
        const double g_bar = 0.1 * std::min(r1, r2);

        std::array<Vec3, 4> x_old, x_cur, rot_old, rot_cur;
        x_old[0] = Vec3{-0.5 + u_small(rng), u_small(rng), 0.035 + 0.003 * u_small(rng)};
        x_old[1] = Vec3{ 0.5 + u_small(rng), u_small(rng), 0.035 + 0.003 * u_small(rng)};
        x_old[2] = Vec3{u_small(rng), -0.5 + u_small(rng), 0.0};
        x_old[3] = Vec3{u_small(rng),  0.5 + u_small(rng), 0.0};

        for (std::size_t i = 0; i < 4; ++i) {
            rot_old[i] = Vec3{u_rot(rng), u_rot(rng), u_rot(rng)};
            x_cur[i] = Vec3{x_old[i][0] + u_slip(rng), x_old[i][1] + u_slip(rng), x_old[i][2] + 0.2 * u_slip(rng)};
            rot_cur[i] = Vec3{rot_old[i][0] + 0.1 * u_rot(rng), rot_old[i][1] + 0.1 * u_rot(rng), rot_old[i][2] + 0.1 * u_rot(rng)};
        }

        auto p_cond = CreateFrictionalCondition(r_mp, x_cur, rot_cur, r1, r2, eps_n, eps_t, mu, g_bar);
        Vec3 old_t{10.0 * u_small(rng), 10.0 * u_small(rng), 5.0 * u_small(rng)};
        p_cond->SetPreviousState(x_old, rot_old, old_t);

        const double rel_err = ComputeRelativeFDTangentError24(*p_cond, r_mp.GetProcessInfo(), 1.0e-7);
        if (p_cond->IsSlipping()) {
            ++slip_count;
            max_rel_err_slip = std::max(max_rel_err_slip, rel_err);
        } else {
            ++stick_count;
            max_rel_err_stick = std::max(max_rel_err_stick, rel_err);
        }
    }

    std::cout << "[M8 FrictionalFD 24-DOF] stick_cases=" << stick_count
              << " max_err=" << max_rel_err_stick << " (tol 1e-6), slip_cases=" << slip_count
              << " max_err=" << max_rel_err_slip << " (tol 1e-6)" << std::endl;

    KRATOS_EXPECT_GT(stick_count, 5);
    KRATOS_EXPECT_GT(slip_count, 5);
    KRATOS_EXPECT_LT(max_rel_err_stick, 1.0e-6);
    KRATOS_EXPECT_LT(max_rel_err_slip, 1.0e-6);
}

KRATOS_TEST_CASE_IN_SUITE(BeamToBeamFrictional_MomentsAndMomentumAndCheck, KratosContactStructuralMechanicsFastSuite)
{
    Model model;
    ModelPart& r_mp = CreateFrictionalTestModelPart(model);

    const double r1 = 0.02;
    const double r2 = 0.02;
    const double eps_n = 1.0e6;
    const double eps_t = 5.0e6;
    const double mu = 0.25;
    const double g_bar = 0.002;

    // Exact g = 0 configuration: z = r1 + r2 = 0.04, with pure rotational spin on beam 1 inducing tangential traction
    std::array<Vec3, 4> x_old = {
        Vec3{-0.5, 0.0, 0.04}, Vec3{0.5, 0.0, 0.04},
        Vec3{0.0, -0.5, 0.0},  Vec3{0.0, 0.5, 0.0}
    };
    std::array<Vec3, 4> rot_old = {ZeroVector(3), ZeroVector(3), ZeroVector(3), ZeroVector(3)};
    std::array<Vec3, 4> rot_cur = {
        Vec3{0.1, 0.0, 0.0}, Vec3{0.1, 0.0, 0.0}, // Spin about x-axis -> surface moves in +y -> friction in -y
        ZeroVector(3), ZeroVector(3)
    };

    auto p_cond = CreateFrictionalCondition(r_mp, x_old, rot_cur, r1, r2, eps_n, eps_t, mu, g_bar);
    p_cond->SetPreviousState(x_old, rot_old, ZeroVector(3));

    KRATOS_EXPECT_EQ(p_cond->Check(r_mp.GetProcessInfo()), 0);

    Vector rhs;
    p_cond->CalculateRightHandSide(rhs, r_mp.GetProcessInfo());

    // Verify Coulomb cone limit in slip: ||t_T|| == mu * p_N
    const double p_n_expected = eps_n * (0.5 * g_bar); // g == 0
    const Vec3& t_T = p_cond->GetLastTangentialForce();
    const double t_norm = norm_2(t_T);
    KRATOS_EXPECT_TRUE(p_cond->IsSlipping());
    KRATOS_EXPECT_NEAR(t_norm, mu * p_n_expected, 1.0e-12 * p_n_expected);
    KRATOS_EXPECT_NEAR(t_T[2], 0.0, 1.0e-14); // Orthogonal to n = (0, 0, 1)

    // Verify linear momentum balance: sum f_i = 0
    Vec3 sum_f = ZeroVector(3);
    Vec3 sum_ang = ZeroVector(3);
    for (std::size_t i = 0; i < 4; ++i) {
        Vec3 fi{rhs[6 * i + 0], rhs[6 * i + 1], rhs[6 * i + 2]};
        Vec3 mi{rhs[6 * i + 3], rhs[6 * i + 4], rhs[6 * i + 5]};
        noalias(sum_f) += fi;
        Vec3 x_cross_f;
        x_cross_f[0] = x_old[i][1] * fi[2] - x_old[i][2] * fi[1];
        x_cross_f[1] = x_old[i][2] * fi[0] - x_old[i][0] * fi[2];
        x_cross_f[2] = x_old[i][0] * fi[1] - x_old[i][1] * fi[0];
        noalias(sum_ang) += x_cross_f + mi;
    }

    const double f_scale = std::sqrt(p_n_expected * p_n_expected + t_norm * t_norm);
    std::cout << "[M8 FrictionalMomentum g=0] ||sum_f||/||f||=" << norm_2(sum_f) / f_scale
              << " (tol 1e-12), ||sum_ang||/||f||=" << norm_2(sum_ang) / f_scale
              << " (tol 1e-12), ||t_T||=" << t_norm << " vs mu*p_N=" << mu * p_n_expected << std::endl;

    KRATOS_EXPECT_LT(norm_2(sum_f), 1.0e-12 * f_scale);
    KRATOS_EXPECT_LT(norm_2(sum_ang), 1.0e-12 * f_scale);

    // Check() must fail if mu > 0 and penalty_tangent == 0
    p_cond->SetPenaltyTangent(0.0);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(p_cond->Check(r_mp.GetProcessInfo()), "positive tangential penalty");
}

} // namespace Kratos::Testing
