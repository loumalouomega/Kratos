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
#include <vector>

// External includes

// Project includes
#include "testing/testing.h"
#include "containers/model.h"
#include "geometries/line_3d_2.h"
#include "geometries/triangle_3d_3.h"
#include "geometries/quadrilateral_3d_4.h"
#include "includes/element.h"
#include "includes/variables.h"
#include "utilities/quaternion.h"
#include "contact_structural_mechanics_application_variables.h"
#include "custom_conditions/beam_contact/beam_to_surface_contact_condition.h"
#include "custom_processes/beam_contact_search_process.h"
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

template<std::size_t TNumFacetNodes>
typename BeamToSurfaceContactCondition<TNumFacetNodes>::Pointer CreateB2SCondition(
    ModelPart& rModelPart,
    const std::vector<Vec3>& rCoords,
    Properties::Pointer pProps)
{
    const std::size_t base_id = rModelPart.NumberOfNodes() + 1;
    Geometry<Node>::PointsArrayType geom_nodes;
    for (std::size_t i = 0; i < rCoords.size(); ++i) {
        auto p_node = rModelPart.CreateNewNode(base_id + i, rCoords[i][0], rCoords[i][1], rCoords[i][2]);
        p_node->AddDof(DISPLACEMENT_X);
        p_node->AddDof(DISPLACEMENT_Y);
        p_node->AddDof(DISPLACEMENT_Z);
        p_node->FastGetSolutionStepValue(DISPLACEMENT) = ZeroVector(3);
        geom_nodes.push_back(p_node);
    }
    auto p_geom = Kratos::make_shared<Geometry<Node>>(geom_nodes);
    return Kratos::make_intrusive<BeamToSurfaceContactCondition<TNumFacetNodes>>(1, p_geom, pProps);
}

template<std::size_t TNumFacetNodes>
void VerifyB2SFDMomentumAndInvariance(
    const std::vector<Vec3>& rCoords,
    const double Radius,
    const double PenaltySurface,
    const double GBar,
    const double L,
    double& rMaxFdErr,
    double& rMaxLinErr,
    double& rMaxAngErr,
    double& rMaxRotErr)
{
    constexpr std::size_t kNumNodes = 2 + TNumFacetNodes;
    constexpr std::size_t kMatSize = 3 * kNumNodes;
    const double h = 1.0e-7 * L;

    Model model;
    auto& r_mp = model.CreateModelPart("B2STest");
    r_mp.AddNodalSolutionStepVariable(DISPLACEMENT);

    auto p_props = r_mp.CreateNewProperties(1);
    p_props->SetValue(BEAM_CONTACT_RADIUS, Radius);
    p_props->SetValue(BEAM_CONTACT_PENALTY_SURFACE, PenaltySurface);
    p_props->SetValue(BEAM_CONTACT_REGULARIZATION_GAP, GBar);

    auto p_cond = CreateB2SCondition<TNumFacetNodes>(r_mp, rCoords, p_props);
    p_cond->SetGaussPoints(5);

    Matrix lhs;
    Vector rhs;
    p_cond->CalculateLocalSystem(lhs, rhs, r_mp.GetProcessInfo());

    const Vec3 f_beam{rhs[0] + rhs[3], rhs[1] + rhs[4], rhs[2] + rhs[5]};
    const double f_mag = Norm2(f_beam);
    KRATOS_EXPECT_GT(f_mag, 0.0);

    // 1. Linear & angular momentum balance
    Vec3 sum_f = ZeroVector(3);
    Vec3 sum_xf = ZeroVector(3);
    for (std::size_t i = 0; i < kNumNodes; ++i) {
        Vec3 fi{rhs[3 * i + 0], rhs[3 * i + 1], rhs[3 * i + 2]};
        sum_f += fi;
        sum_xf += Cross3(rCoords[i], fi);
    }
    rMaxLinErr = std::max(rMaxLinErr, Norm2(sum_f) / f_mag);
    rMaxAngErr = std::max(rMaxAngErr, Norm2(sum_xf) / (f_mag * L));

    // 2. Central-FD tangent
    Matrix k_fd = ZeroMatrix(kMatSize, kMatSize);
    auto& r_geom = p_cond->GetGeometry();
    Vector rhs_p, rhs_m;
    for (std::size_t col = 0; col < kMatSize; ++col) {
        const std::size_t node_idx = col / 3;
        const std::size_t comp = col % 3;
        auto& r_u = r_geom[node_idx].FastGetSolutionStepValue(DISPLACEMENT);
        const double orig = r_u[comp];

        r_u[comp] = orig + h;
        p_cond->CalculateRightHandSide(rhs_p, r_mp.GetProcessInfo());
        r_u[comp] = orig - h;
        p_cond->CalculateRightHandSide(rhs_m, r_mp.GetProcessInfo());
        r_u[comp] = orig;

        for (std::size_t row = 0; row < kMatSize; ++row) {
            k_fd(row, col) = -(rhs_p[row] - rhs_m[row]) / (2.0 * h);
        }
    }

    double max_k = 0.0;
    double max_diff = 0.0;
    for (std::size_t r = 0; r < kMatSize; ++r) {
        for (std::size_t c = 0; c < kMatSize; ++c) {
            max_k = std::max(max_k, std::abs(lhs(r, c)));
            max_diff = std::max(max_diff, std::abs(lhs(r, c) - k_fd(r, c)));
        }
    }
    KRATOS_EXPECT_GT(max_k, 0.0);
    rMaxFdErr = std::max(rMaxFdErr, max_diff / max_k);

    // 3. Rigid-body rotation + translation invariance
    const auto q = Quaternion<double>::FromAxisAngle(-0.3, 0.8, 0.5, 1.15);
    Matrix R_mat(3, 3);
    q.ToRotationMatrix(R_mat);
    const Vec3 shift{1.7, -2.3, 0.9};

    std::vector<Vec3> rot_coords(kNumNodes);
    for (std::size_t i = 0; i < kNumNodes; ++i) {
        Vec3 rot = prod(R_mat, rCoords[i]);
        rot_coords[i] = rot + shift;
    }
    auto p_cond_rot = CreateB2SCondition<TNumFacetNodes>(r_mp, rot_coords, p_props);
    p_cond_rot->SetGaussPoints(5);
    Vector rhs_rot;
    p_cond_rot->CalculateRightHandSide(rhs_rot, r_mp.GetProcessInfo());

    for (std::size_t i = 0; i < kNumNodes; ++i) {
        Vec3 f1{rhs[3 * i + 0], rhs[3 * i + 1], rhs[3 * i + 2]};
        Vec3 f2{rhs_rot[3 * i + 0], rhs_rot[3 * i + 1], rhs_rot[3 * i + 2]};
        Vec3 Rf1 = prod(R_mat, f1);
        rMaxRotErr = std::max(rMaxRotErr, Norm2(f2 - Rf1) / f_mag);
    }
}

} // anonymous namespace

KRATOS_TEST_CASE_IN_SUITE(BeamToSurfaceTriangle3D3_FDTangentMomentumInvariance, KratosContactStructuralMechanicsFastSuite)
{
    const double R = 0.05;
    const double g_bar = 0.1 * R;
    const double eps = 1.0e7;
    const double L = 0.3;

    // Triangle in z = 0 plane, outward normal = +z
    const Vec3 s0{0.0, 0.0, 0.0};
    const Vec3 s1{1.0, 0.0, 0.0};
    const Vec3 s2{0.0, 1.0, 0.0};

    // Three configurations covering: (1) interior Face, (2) Edge (0->1), (3) Vertex 0
    const std::vector<std::vector<Vec3>> configs = {
        // 1. Face interior (tilted beam above triangle interior)
        {Vec3{0.2, 0.2, 0.045}, Vec3{0.45, 0.35, 0.048}, s0, s1, s2},
        // 2. Edge 0->1 (beam outside y < 0 projecting onto edge (s0, s1))
        {Vec3{0.3, -0.025, 0.035}, Vec3{0.6, -0.025, 0.038}, s0, s1, s2},
        // 3. Vertex 0 (beam in x < 0, y < 0 quadrant projecting onto s0)
        {Vec3{-0.03, -0.02, 0.025}, Vec3{-0.015, -0.025, 0.030}, s0, s1, s2}
    };

    // Confirm all three entity types are actually hit
    const auto p_face = BeamContactKinematics::ComputePointToTriangleClosestPoint(0.5*(configs[0][0]+configs[0][1]), s0, s1, s2);
    const auto p_edge = BeamContactKinematics::ComputePointToTriangleClosestPoint(0.5*(configs[1][0]+configs[1][1]), s0, s1, s2);
    const auto p_vert = BeamContactKinematics::ComputePointToTriangleClosestPoint(0.5*(configs[2][0]+configs[2][1]), s0, s1, s2);
    KRATOS_EXPECT_EQ(p_face.projection_type, BeamContactKinematics::FacetProjectionType::Face);
    KRATOS_EXPECT_EQ(p_edge.projection_type, BeamContactKinematics::FacetProjectionType::Edge);
    KRATOS_EXPECT_EQ(p_vert.projection_type, BeamContactKinematics::FacetProjectionType::Vertex);

    double max_fd = 0.0, max_lin = 0.0, max_ang = 0.0, max_rot = 0.0;
    for (const auto& cfg : configs) {
        VerifyB2SFDMomentumAndInvariance<3>(cfg, R, eps, g_bar, L, max_fd, max_lin, max_ang, max_rot);
    }

    std::cout << "[M5 Triangle3D3 Face+Edge+Vertex] max|K-K_FD|/max|K|=" << max_fd
              << " (tol 1e-6), max|sum_f|/|F|=" << max_lin
              << " (tol 1e-12), max|sum_xXf|/(|F|L)=" << max_ang
              << " (tol 1e-10), max|f_rot-R*f|/|F|=" << max_rot << " (tol 1e-12)" << std::endl;

    KRATOS_EXPECT_LT(max_fd, 1.0e-6);
    KRATOS_EXPECT_LT(max_lin, 1.0e-12);
    KRATOS_EXPECT_LT(max_ang, 1.0e-10);
    KRATOS_EXPECT_LT(max_rot, 1.0e-12);
}

KRATOS_TEST_CASE_IN_SUITE(BeamToSurfaceQuad3D4_FDTangentMomentumInvariance, KratosContactStructuralMechanicsFastSuite)
{
    const double R = 0.05;
    const double g_bar = 0.1 * R;
    const double eps = 1.0e7;
    const double L = 0.3;

    // Warped (non-planar) 3D quad so x_{s,xi eta} . d != 0 in A_{ab} is exercised!
    const Vec3 s0{0.0, 0.0, 0.0};
    const Vec3 s1{1.0, 0.0, 0.02};
    const Vec3 s2{1.0, 1.0, 0.12};
    const Vec3 s3{0.0, 1.0, 0.0};

    const std::vector<std::vector<Vec3>> configs = {
        // 1. Face interior on warped quad
        {Vec3{0.3, 0.3, 0.055}, Vec3{0.6, 0.5, 0.075}, s0, s1, s2, s3},
        // 2. Edge 0->1
        {Vec3{0.3, -0.025, 0.042}, Vec3{0.6, -0.025, 0.046}, s0, s1, s2, s3},
        // 3. Vertex 0
        {Vec3{-0.03, -0.02, 0.025}, Vec3{-0.015, -0.025, 0.030}, s0, s1, s2, s3}
    };

    const auto p_face = BeamContactKinematics::ComputePointToQuadClosestPoint(0.5*(configs[0][0]+configs[0][1]), s0, s1, s2, s3);
    const auto p_edge = BeamContactKinematics::ComputePointToQuadClosestPoint(0.5*(configs[1][0]+configs[1][1]), s0, s1, s2, s3);
    const auto p_vert = BeamContactKinematics::ComputePointToQuadClosestPoint(0.5*(configs[2][0]+configs[2][1]), s0, s1, s2, s3);
    KRATOS_EXPECT_EQ(p_face.projection_type, BeamContactKinematics::FacetProjectionType::Face);
    KRATOS_EXPECT_EQ(p_edge.projection_type, BeamContactKinematics::FacetProjectionType::Edge);
    KRATOS_EXPECT_EQ(p_vert.projection_type, BeamContactKinematics::FacetProjectionType::Vertex);

    double max_fd = 0.0, max_lin = 0.0, max_ang = 0.0, max_rot = 0.0;
    for (const auto& cfg : configs) {
        VerifyB2SFDMomentumAndInvariance<4>(cfg, R, eps, g_bar, L, max_fd, max_lin, max_ang, max_rot);
    }

    std::cout << "[M5 Warped Quad3D4 Face+Edge+Vertex] max|K-K_FD|/max|K|=" << max_fd
              << " (tol 1e-6), max|sum_f|/|F|=" << max_lin
              << " (tol 1e-12), max|sum_xXf|/(|F|L)=" << max_ang
              << " (tol 1e-10), max|f_rot-R*f|/|F|=" << max_rot << " (tol 1e-12)" << std::endl;

    KRATOS_EXPECT_LT(max_fd, 1.0e-6);
    KRATOS_EXPECT_LT(max_lin, 1.0e-12);
    KRATOS_EXPECT_LT(max_ang, 1.0e-10);
    KRATOS_EXPECT_LT(max_rot, 1.0e-12);
}

KRATOS_TEST_CASE_IN_SUITE(BeamToSurface_SignLossCheckAndMultiFacetSearch, KratosContactStructuralMechanicsFastSuite)
{
    Model model;
    auto& r_mp = model.CreateModelPart("Structure");
    r_mp.AddNodalSolutionStepVariable(DISPLACEMENT);

    auto p_props = r_mp.CreateNewProperties(1);
    const double R = 0.05;

    // 1. Centreline below facet (sign < 0) must raise clear error
    const std::vector<Vec3> crossed = {
        Vec3{0.2, 0.2, -0.01}, Vec3{0.4, 0.2, -0.01},
        Vec3{0.0, 0.0, 0.0}, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}
    };
    auto p_tri = CreateB2SCondition<3>(r_mp, crossed, p_props);

    // Check() fails on missing radius, then zero penalty
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(p_tri->Check(r_mp.GetProcessInfo()), "positive beam contact radius");
    p_props->SetValue(BEAM_CONTACT_RADIUS, R);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(p_tri->Check(r_mp.GetProcessInfo()), "BEAM_CONTACT_PENALTY_SURFACE must be strictly positive");
    p_props->SetValue(BEAM_CONTACT_PENALTY_SURFACE, 1.0e7);
    KRATOS_EXPECT_EQ(p_tri->Check(r_mp.GetProcessInfo()), 0);

    // DOFs: 15 DISPLACEMENT DOFs only
    Condition::DofsVectorType dofs;
    p_tri->GetDofList(dofs, r_mp.GetProcessInfo());
    KRATOS_EXPECT_EQ(dofs.size(), 15u);

    // Sign-loss error when centreline crosses surface
    Matrix lhs;
    Vector rhs;
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        p_tri->CalculateLocalSystem(lhs, rhs, r_mp.GetProcessInfo()),
        "beam centreline crossed or lies on solid surface");

    KRATOS_EXPECT_TRUE(KratosComponents<Condition>::Has("BeamToSurfaceTriangle3D3ContactCondition"));
    KRATOS_EXPECT_TRUE(KratosComponents<Condition>::Has("BeamToSurfaceQuad3D4ContactCondition"));

    // 2. Multi-facet search: beam spanning 2 adjacent triangles on z=0 must have ZERO double-counting
    Model m2;
    auto& r_main = m2.CreateModelPart("Structure");
    r_main.AddNodalSolutionStepVariable(DISPLACEMENT);
    auto& r_beams = r_main.CreateSubModelPart("Beams");
    auto& r_surf = r_main.CreateSubModelPart("Surface");

    auto p_bprops = r_main.CreateNewProperties(1);
    p_bprops->SetValue(BEAM_CONTACT_RADIUS, R);
    auto p_sprops = r_main.CreateNewProperties(2);

    // Surface square [0,1]x[0,1] split into 2 triangles along diagonal
    auto n1 = r_surf.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto n2 = r_surf.CreateNewNode(2, 1.0, 0.0, 0.0);
    auto n3 = r_surf.CreateNewNode(3, 1.0, 1.0, 0.0);
    auto n4 = r_surf.CreateNewNode(4, 0.0, 1.0, 0.0);
    for (auto p_n : {n1, n2, n3, n4}) {
        p_n->AddDof(DISPLACEMENT_X); p_n->AddDof(DISPLACEMENT_Y); p_n->AddDof(DISPLACEMENT_Z);
        p_n->FastGetSolutionStepValue(DISPLACEMENT) = ZeroVector(3);
    }
    r_surf.AddCondition(Kratos::make_intrusive<Condition>(1, Kratos::make_shared<Triangle3D3<Node>>(n1, n2, n3), p_sprops));
    r_surf.AddCondition(Kratos::make_intrusive<Condition>(2, Kratos::make_shared<Triangle3D3<Node>>(n1, n3, n4), p_sprops));

    // Straight beam of length L=0.8 at uniform z = 0.045 (g = -0.005) crossing both triangles
    auto nb1 = r_beams.CreateNewNode(5, 0.1, 0.5, 0.045);
    auto nb2 = r_beams.CreateNewNode(6, 0.9, 0.5, 0.045);
    for (auto p_n : {nb1, nb2}) {
        p_n->AddDof(DISPLACEMENT_X); p_n->AddDof(DISPLACEMENT_Y); p_n->AddDof(DISPLACEMENT_Z);
        p_n->FastGetSolutionStepValue(DISPLACEMENT) = ZeroVector(3);
    }
    r_beams.AddElement(Kratos::make_intrusive<Element>(1, Kratos::make_shared<Line3D2<Node>>(nb1, nb2), p_bprops));

    Parameters sparams(R"({
        "model_part_name": "Structure",
        "beam_model_part_names": ["Beams"],
        "solid_surface_model_part_names": ["Surface"],
        "beam_to_beam": {"active": false},
        "beam_to_surface": {
            "active": true,
            "formulation": "gpts_closest_point",
            "penalty": 1.0e7,
            "gauss_points_per_segment": 5
        },
        "regularization_gap_factor": 0.1,
        "search_margin_factor": 1.0
    })");

    BeamContactSearchProcess search(r_main, sparams);
    search.ExecuteInitialize();
    search.ExecuteInitializeSolutionStep();

    KRATOS_EXPECT_EQ(search.GetLastNumberOfSurfacePairs(), 2u);

    // Sum total z-force on the beam across both triangle conditions: must equal L * p(g) EXACTLY (zero double-counting!)
    double total_fz = 0.0;
    auto& r_pairs_mp = r_main.GetSubModelPart(BeamContactSearchProcess::kPairsSubModelPartName);
    for (auto& r_cond : r_pairs_mp.Conditions()) {
        Vector c_rhs;
        r_cond.CalculateRightHandSide(c_rhs, r_main.GetProcessInfo());
        total_fz += c_rhs[2] + c_rhs[5]; // beam nodes 0 and 1, z component
    }
    const double g_bar = 0.1 * R;
    const double expected_fz = 0.8 * BeamContactKinematics::EvaluatePenaltyLaw(-0.005, 1.0e7, g_bar).pressure;
    const double rel_err = std::abs(total_fz - expected_fz) / expected_fz;

    std::cout << "[M5 MultiFacetNoDoubleCount] total_fz=" << total_fz
              << ", expected=" << expected_fz << ", rel_err=" << rel_err << " (tol 1e-12)" << std::endl;
    KRATOS_EXPECT_LT(rel_err, 1.0e-12);
}

} // namespace Kratos::Testing
