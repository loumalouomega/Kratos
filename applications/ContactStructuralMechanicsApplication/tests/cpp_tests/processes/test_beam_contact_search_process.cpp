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
#include <vector>

// External includes

// Project includes
#include "testing/testing.h"
#include "containers/model.h"
#include "geometries/line_3d_2.h"
#include "includes/element.h"
#include "includes/variables.h"
#include "utilities/parallel_utilities.h"
#include "contact_structural_mechanics_application_variables.h"
#include "custom_utilities/beam_contact/beam_contact_kinematics.h"
#include "custom_processes/beam_contact_search_process.h"
#include "tests/cpp_tests/contact_structural_mechanics_fast_suite.h"

namespace Kratos::Testing
{

namespace
{

using Vec3 = BeamContactKinematics::Vec3;

void AddBeamChain(
    ModelPart& rModelPart,
    Properties::Pointer pProps,
    const std::vector<Vec3>& rPoints,
    std::size_t& rNextNodeId,
    std::size_t& rNextElemId)
{
    std::vector<Node::Pointer> nodes;
    nodes.reserve(rPoints.size());
    for (const auto& pt : rPoints) {
        auto p_node = rModelPart.CreateNewNode(rNextNodeId++, pt[0], pt[1], pt[2]);
        p_node->AddDof(DISPLACEMENT_X);
        p_node->AddDof(DISPLACEMENT_Y);
        p_node->AddDof(DISPLACEMENT_Z);
        p_node->FastGetSolutionStepValue(DISPLACEMENT) = ZeroVector(3);
        nodes.push_back(p_node);
    }
    for (std::size_t i = 0; i + 1 < nodes.size(); ++i) {
        auto p_geom = Kratos::make_shared<Line3D2<Node>>(nodes[i], nodes[i + 1]);
        auto p_elem = Kratos::make_intrusive<Element>(rNextElemId++, p_geom, pProps);
        rModelPart.AddElement(p_elem);
    }
}

Parameters MakeSearchParameters(
    const bool SelfContact = true,
    const double SelfExclFactor = 4.0,
    const bool EndpointContact = true,
    const bool TwoHalfPass = false,
    const double SearchMarginFactor = 1.0)
{
    Parameters params(R"({
        "model_part_name": "Structure",
        "beam_model_part_names": ["Beams"],
        "beam_to_beam": {
            "active": true,
            "formulation": "abc",
            "penalty_line": 1.0e7,
            "penalty_point": 1.0e6,
            "alpha_1_deg": 10.0,
            "alpha_2_deg": 20.0,
            "gauss_points_per_segment": 5,
            "integration_subsegments": 1,
            "endpoint_contact": true,
            "self_contact": true,
            "self_contact_exclusion_length_factor": 4.0,
            "two_half_pass": false
        },
        "regularization_gap_factor": 0.1,
        "search_margin_factor": 1.0
    })");
    params["beam_to_beam"]["self_contact"].SetBool(SelfContact);
    params["beam_to_beam"]["self_contact_exclusion_length_factor"].SetDouble(SelfExclFactor);
    params["beam_to_beam"]["endpoint_contact"].SetBool(EndpointContact);
    params["beam_to_beam"]["two_half_pass"].SetBool(TwoHalfPass);
    params["search_margin_factor"].SetDouble(SearchMarginFactor);
    return params;
}

} // anonymous namespace

KRATOS_TEST_CASE_IN_SUITE(BeamContactSearch_10BeamPackingVsBruteForceAndOpenMP, KratosContactStructuralMechanicsFastSuite)
{
    // Build a 10-beam random packing (5 segments per beam = 50 segments) inside a compact cube
    Model model;
    auto& r_main = model.CreateModelPart("Structure");
    r_main.AddNodalSolutionStepVariable(DISPLACEMENT);
    auto& r_beams = r_main.CreateSubModelPart("Beams");

    const double R = 0.02;
    auto p_props = r_main.CreateNewProperties(1);
    p_props->SetValue(BEAM_CONTACT_RADIUS, R);

    std::mt19937 rng(4040);
    std::uniform_real_distribution<double> u_pos(-0.15, 0.15);
    std::uniform_real_distribution<double> u_dir(-1.0, 1.0);

    std::size_t next_node = 1;
    std::size_t next_elem = 1;
    for (int b = 0; b < 10; ++b) {
        Vec3 start{u_pos(rng), u_pos(rng), u_pos(rng)};
        Vec3 dir{u_dir(rng), u_dir(rng), u_dir(rng)};
        dir /= norm_2(dir);
        std::vector<Vec3> pts;
        for (int s = 0; s <= 5; ++s) {
            pts.push_back(start + (0.06 * s) * dir);
        }
        AddBeamChain(r_beams, p_props, pts, next_node, next_elem);
    }

    const Parameters params = MakeSearchParameters(true, 4.0, true, false, 1.0);
    BeamContactSearchProcess proc(r_main, params);
    proc.ExecuteInitialize();

    // 1. Run with 1 OpenMP thread and compare against O(n^2) brute force
    const int orig_threads = ParallelUtilities::GetNumThreads();
    ParallelUtilities::SetNumThreads(1);
    std::vector<BeamContactSearchProcess::BeamPairRecord> pairs_1t;
    proc.FindBeamToBeamPairs(pairs_1t);

    // Brute-force O(n^2) reference for segment-segment pairs (pair_kind == 0)
    const double g_bar = 0.1 * R;
    const double cutoff = 2.0 * R + g_bar + 2.0 * R; // R1 + R2 + g_bar + search_margin_factor*(R1+R2)
    std::vector<std::pair<std::size_t, std::size_t>> bf_seg_pairs;

    std::vector<Element::Pointer> elems;
    for (auto it = r_beams.Elements().ptr_begin(); it != r_beams.Elements().ptr_end(); ++it) {
        elems.push_back(*it);
    }
    std::sort(elems.begin(), elems.end(),
        [](const Element::Pointer& rA, const Element::Pointer& rB) { return rA->Id() < rB->Id(); });

    for (std::size_t i = 0; i < elems.size(); ++i) {
        for (std::size_t j = i + 1; j < elems.size(); ++j) {
            if (proc.AreBeamsExcluded(i, j)) {
                continue;
            }
            const auto& g1 = elems[i]->GetGeometry();
            const auto& g2 = elems[j]->GetGeometry();
            const double d = BeamContactKinematics::ComputeSegmentToSegmentMinimumDistance(
                g1[0].Coordinates(), g1[1].Coordinates(),
                g2[0].Coordinates(), g2[1].Coordinates());
            if (d <= cutoff) {
                bf_seg_pairs.emplace_back(elems[i]->Id(), elems[j]->Id());
            }
        }
    }

    std::vector<std::pair<std::size_t, std::size_t>> search_seg_pairs;
    for (const auto& rec : pairs_1t) {
        if (rec.pair_kind == 0) {
            search_seg_pairs.emplace_back(rec.slave_elem_id, rec.master_elem_id);
        }
    }

    KRATOS_EXPECT_EQ(search_seg_pairs.size(), bf_seg_pairs.size());
    KRATOS_EXPECT_GT(search_seg_pairs.size(), 0u);
    for (std::size_t k = 0; k < std::min(search_seg_pairs.size(), bf_seg_pairs.size()); ++k) {
        KRATOS_EXPECT_EQ(search_seg_pairs[k].first, bf_seg_pairs[k].first);
        KRATOS_EXPECT_EQ(search_seg_pairs[k].second, bf_seg_pairs[k].second);
    }

    // 2. Run with N OpenMP threads and assert bit-for-bit identical pair list & condition IDs
    const int n_threads = std::max(2, orig_threads);
    ParallelUtilities::SetNumThreads(n_threads);
    std::vector<BeamContactSearchProcess::BeamPairRecord> pairs_nt;
    proc.FindBeamToBeamPairs(pairs_nt);

    KRATOS_EXPECT_EQ(pairs_1t.size(), pairs_nt.size());
    for (std::size_t k = 0; k < std::min(pairs_1t.size(), pairs_nt.size()); ++k) {
        KRATOS_EXPECT_TRUE(pairs_1t[k] == pairs_nt[k]);
    }

    // 3. Test full lifecycle: ExecuteInitializeSolutionStep creates conditions and cleans up on next step
    proc.ExecuteInitializeSolutionStep();
    const auto& r_pairs_mp = r_main.GetSubModelPart(BeamContactSearchProcess::kPairsSubModelPartName);
    KRATOS_EXPECT_EQ(r_pairs_mp.NumberOfConditions(), pairs_nt.size());
    KRATOS_EXPECT_EQ(r_main.NumberOfConditions(), pairs_nt.size());

    // Calling a second step replaces cleanly without duplicating conditions
    proc.ExecuteInitializeSolutionStep();
    KRATOS_EXPECT_EQ(r_pairs_mp.NumberOfConditions(), pairs_nt.size());
    KRATOS_EXPECT_EQ(r_main.NumberOfConditions(), pairs_nt.size());

    ParallelUtilities::SetNumThreads(orig_threads);

    std::cout << "[M4 10-Beam Packing] seg_pairs=" << search_seg_pairs.size()
              << " (brute_force=" << bf_seg_pairs.size() << "), total_pairs(incl_ep)="
              << pairs_nt.size() << ", 1T vs " << n_threads << "T exact match" << std::endl;
}

KRATOS_TEST_CASE_IN_SUITE(BeamContactSearch_SelfContactExclusionAndEndpoints, KratosContactStructuralMechanicsFastSuite)
{
    // Single hairpin-bent beam: 10 segments of length 0.02 m, R = 0.01 m -> exclusion = 4*R = 0.04 m (2 segments)
    // Segments 0..4 go along +x, bend around, segments 5..9 return parallel at y = 0.018 m (< 2*R = 0.02 m)
    Model model;
    auto& r_main = model.CreateModelPart("Structure");
    r_main.AddNodalSolutionStepVariable(DISPLACEMENT);
    auto& r_beams = r_main.CreateSubModelPart("Beams");

    const double R = 0.01;
    auto p_props = r_main.CreateNewProperties(1);
    p_props->SetValue(BEAM_CONTACT_RADIUS, R);

    std::vector<Vec3> pts = {
        Vec3{0.00, 0.000, 0.0},
        Vec3{0.02, 0.000, 0.0},
        Vec3{0.04, 0.000, 0.0},
        Vec3{0.06, 0.000, 0.0},
        Vec3{0.08, 0.000, 0.0},
        Vec3{0.08, 0.018, 0.0},
        Vec3{0.06, 0.018, 0.0},
        Vec3{0.04, 0.018, 0.0},
        Vec3{0.02, 0.018, 0.0},
        Vec3{0.00, 0.018, 0.0}
    };
    std::size_t next_node = 1, next_elem = 1;
    AddBeamChain(r_beams, p_props, pts, next_node, next_elem);

    // 1. Self-contact ON: nearby segments (< 4*R = 0.04 m arc length apart) excluded; far arms included!
    BeamContactSearchProcess proc_self_on(r_main, MakeSearchParameters(true, 4.0, true, false, 0.5));
    proc_self_on.ExecuteInitialize();

    // Adjacent elements (0, 1) share a node -> excluded
    KRATOS_EXPECT_TRUE(proc_self_on.AreBeamsExcluded(0, 1));
    // Elements (0, 2) separated by element 1 (L = 0.02 < 0.04) -> excluded
    KRATOS_EXPECT_TRUE(proc_self_on.AreBeamsExcluded(0, 2));
    // Elements (0, 3) separated by elements 1, 2 (L = 0.04 >= 0.04) -> NOT excluded
    KRATOS_EXPECT_FALSE(proc_self_on.AreBeamsExcluded(0, 3));
    // Far parallel arms (element 0 at x=[0,0.02], y=0 and element 8 at x=[0.02,0], y=0.018) -> NOT excluded
    KRATOS_EXPECT_FALSE(proc_self_on.AreBeamsExcluded(0, 8));

    std::vector<BeamContactSearchProcess::BeamPairRecord> pairs_on;
    proc_self_on.FindBeamToBeamPairs(pairs_on);
    KRATOS_EXPECT_GT(pairs_on.size(), 0u);

    // 2. Self-contact OFF: zero pairs on a single connected beam
    BeamContactSearchProcess proc_self_off(r_main, MakeSearchParameters(false, 4.0, true, false, 0.5));
    proc_self_off.ExecuteInitialize();
    std::vector<BeamContactSearchProcess::BeamPairRecord> pairs_off;
    proc_self_off.FindBeamToBeamPairs(pairs_off);
    KRATOS_EXPECT_EQ(pairs_off.size(), 0u);

    std::cout << "[M4 SelfContactExclusion] self_on_pairs=" << pairs_on.size()
              << ", self_off_pairs=" << pairs_off.size() << " (expected >0 and 0)" << std::endl;
}

KRATOS_TEST_CASE_IN_SUITE(BeamContactSearch_ScalingTimings1e3And1e4, KratosContactStructuralMechanicsFastSuite)
{
    // Report O(n log n) search timings for 1,000 and 10,000 segments (Section 9)
    for (const std::size_t n_segments : {1000u, 10000u}) {
        Model model;
        auto& r_main = model.CreateModelPart("Structure");
        r_main.AddNodalSolutionStepVariable(DISPLACEMENT);
        auto& r_beams = r_main.CreateSubModelPart("Beams");

        const double R = 0.005;
        auto p_props = r_main.CreateNewProperties(1);
        p_props->SetValue(BEAM_CONTACT_RADIUS, R);

        const std::size_t segs_per_beam = 10;
        const std::size_t n_beams = n_segments / segs_per_beam;
        const double box_size = std::cbrt(static_cast<double>(n_segments)) * 0.1;

        std::mt19937 rng(777 + static_cast<unsigned int>(n_segments));
        std::uniform_real_distribution<double> u_pos(0.0, box_size);
        std::uniform_real_distribution<double> u_dir(-1.0, 1.0);

        std::size_t next_node = 1, next_elem = 1;
        for (std::size_t b = 0; b < n_beams; ++b) {
            Vec3 start{u_pos(rng), u_pos(rng), u_pos(rng)};
            Vec3 dir{u_dir(rng), u_dir(rng), u_dir(rng)};
            dir /= norm_2(dir);
            std::vector<Vec3> pts;
            pts.reserve(segs_per_beam + 1);
            for (std::size_t s = 0; s <= segs_per_beam; ++s) {
                pts.push_back(start + (0.02 * s) * dir);
            }
            AddBeamChain(r_beams, p_props, pts, next_node, next_elem);
        }

        BeamContactSearchProcess proc(r_main, MakeSearchParameters(true, 4.0, true, false, 1.0));
        proc.ExecuteInitialize();
        proc.ExecuteInitializeSolutionStep();

        std::cout << "[M4 SearchTiming] n_segments=" << n_segments
                  << ", pairs=" << proc.GetLastNumberOfBeamPairs()
                  << ", search_time_ms=" << (proc.GetLastSearchTimeSeconds() * 1.0e3)
                  << " (" << ParallelUtilities::GetNumThreads() << " OpenMP threads)" << std::endl;

        KRATOS_EXPECT_LT(proc.GetLastSearchTimeSeconds(), 10.0);
    }
}

} // namespace Kratos::Testing
