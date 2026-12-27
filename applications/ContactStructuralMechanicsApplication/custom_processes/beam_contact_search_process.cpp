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
#include <chrono>
#include <cmath>
#include <limits>
#include <queue>

// External includes

// Project includes
#include "containers/pointer_vector.h"
#include "includes/kratos_flags.h"
#include "includes/variables.h"
#include "spatial_containers/geometrical_objects_bins.h"
#include "utilities/parallel_utilities.h"
#include "contact_structural_mechanics_application_variables.h"
#include "custom_utilities/beam_contact/beam_contact_kinematics.h"
#include "custom_conditions/beam_contact/beam_to_surface_contact_condition.h"
#include "custom_processes/beam_contact_search_process.h"

namespace Kratos
{

namespace
{

using Vec3 = BeamContactKinematics::Vec3;

inline Vec3 GetCurrentPosition(const Node& rNode)
{
    const auto& r_x0 = rNode.GetInitialPosition();
    if (rNode.SolutionStepsDataHas(DISPLACEMENT)) {
        const auto& r_u = rNode.FastGetSolutionStepValue(DISPLACEMENT);
        return Vec3{r_x0[0] + r_u[0], r_x0[1] + r_u[1], r_x0[2] + r_u[2]};
    }
    return Vec3{rNode.X(), rNode.Y(), rNode.Z()};
}

struct SegmentBox {
    Vec3 xA;
    Vec3 xB;
    Vec3 min_pt;
    Vec3 max_pt;
    Point midpoint;
    double half_len = 0.0;
};

inline bool BoxesOverlap(const SegmentBox& rA, const SegmentBox& rB)
{
    return (rA.min_pt[0] <= rB.max_pt[0] && rA.max_pt[0] >= rB.min_pt[0]) &&
           (rA.min_pt[1] <= rB.max_pt[1] && rA.max_pt[1] >= rB.min_pt[1]) &&
           (rA.min_pt[2] <= rB.max_pt[2] && rA.max_pt[2] >= rB.min_pt[2]);
}

struct PairSearchTLS {
    std::vector<GeometricalObjectsBins::ResultType> results;
    std::vector<BeamContactSearchProcess::BeamPairRecord> local_pairs;
    std::vector<BeamContactSearchProcess::BeamPairRecord>* p_global_pairs = nullptr;

    PairSearchTLS() = default;
    explicit PairSearchTLS(std::vector<BeamContactSearchProcess::BeamPairRecord>* pGlobal)
        : p_global_pairs(pGlobal)
    {
        results.reserve(64);
        local_pairs.reserve(128);
    }

    PairSearchTLS(const PairSearchTLS& rOther)
        : p_global_pairs(rOther.p_global_pairs)
    {
        results.reserve(64);
        local_pairs.reserve(128);
    }

    ~PairSearchTLS()
    {
        if (p_global_pairs != nullptr && !local_pairs.empty()) {
            KRATOS_CRITICAL_SECTION
            {
                p_global_pairs->insert(
                    p_global_pairs->end(), local_pairs.begin(), local_pairs.end());
            }
        }
    }
};

} // anonymous namespace

BeamContactSearchProcess::BeamContactSearchProcess(
    ModelPart& rMainModelPart,
    Parameters ThisParameters)
    : mrMainModelPart(rMainModelPart),
      mParameters(ThisParameters)
{
    mParameters.RecursivelyValidateAndAssignDefaults(GetDefaultParameters());
    ParseParameters();
}

const Parameters BeamContactSearchProcess::GetDefaultParameters() const
{
    return Parameters(R"({
        "model_part_name": "Structure",
        "beam_model_part_names": [],
        "solid_surface_model_part_names": [],
        "beam_to_beam": {
            "active": true,
            "formulation": "abc",
            "penalty_line": 0.0,
            "penalty_point": 0.0,
            "alpha_1_deg": 10.0,
            "alpha_2_deg": 20.0,
            "gauss_points_per_segment": 5,
            "integration_subsegments": 1,
            "endpoint_contact": true,
            "self_contact": true,
            "self_contact_exclusion_length_factor": 4.0,
            "two_half_pass": false
        },
        "beam_to_surface": {
            "active": false,
            "formulation": "gpts_closest_point",
            "penalty": 0.0,
            "gauss_points_per_segment": 5
        },
        "regularization_gap_factor": 0.1,
        "search_margin_factor": 1.0,
        "search_frequency": "step",
        "max_penetration_ratio": 0.1,
        "max_increment_ratio": 0.5,
        "echo_level": 0
    })");
}

void BeamContactSearchProcess::ParseParameters()
{
    mBeamModelPartNames = mParameters["beam_model_part_names"].GetStringArray();
    mSolidSurfaceModelPartNames = mParameters["solid_surface_model_part_names"].GetStringArray();

    const Parameters b2b = mParameters["beam_to_beam"];
    mB2BActive = b2b["active"].GetBool();
    const std::string form_str = b2b["formulation"].GetString();
    if (form_str == "abc") {
        mB2BFormulation = BeamToBeamContactCondition::Formulation::ABC;
    } else if (form_str == "abc_potential") {
        mB2BFormulation = BeamToBeamContactCondition::Formulation::ABCPotential;
    } else if (form_str == "point_only") {
        mB2BFormulation = BeamToBeamContactCondition::Formulation::PointOnly;
    } else if (form_str == "line_only") {
        mB2BFormulation = BeamToBeamContactCondition::Formulation::LineOnly;
    } else {
        KRATOS_ERROR << "BeamContactSearchProcess: unknown beam_to_beam.formulation '"
                     << form_str << "' (expected 'abc', 'abc_potential', 'point_only', or 'line_only')." << std::endl;
    }

    mPenaltyLine = b2b["penalty_line"].GetDouble();
    mPenaltyPoint = b2b["penalty_point"].GetDouble();
    mAlpha1Deg = b2b["alpha_1_deg"].GetDouble();
    mAlpha2Deg = b2b["alpha_2_deg"].GetDouble();
    mGaussPoints = b2b["gauss_points_per_segment"].GetInt();
    mIntegrationSubsegments = b2b["integration_subsegments"].GetInt();
    mEndpointContact = b2b["endpoint_contact"].GetBool();
    mSelfContact = b2b["self_contact"].GetBool();
    mSelfContactExclusionFactor = b2b["self_contact_exclusion_length_factor"].GetDouble();
    mTwoHalfPass = b2b["two_half_pass"].GetBool();

    const Parameters b2s = mParameters["beam_to_surface"];
    mB2SActive = b2s["active"].GetBool();
    mPenaltySurface = b2s["penalty"].GetDouble();
    mB2SGaussPoints = b2s["gauss_points_per_segment"].GetInt();

    mRegularizationGapFactor = mParameters["regularization_gap_factor"].GetDouble();
    mSearchMarginFactor = mParameters["search_margin_factor"].GetDouble();
    mMaxPenetrationRatio = mParameters["max_penetration_ratio"].GetDouble();
    mEchoLevel = mParameters["echo_level"].GetInt();
}

int BeamContactSearchProcess::Check()
{
    KRATOS_TRY

    KRATOS_ERROR_IF(mRegularizationGapFactor < 0.0)
        << "BeamContactSearchProcess: regularization_gap_factor must be >= 0." << std::endl;
    KRATOS_ERROR_IF(mSearchMarginFactor < 0.0)
        << "BeamContactSearchProcess: search_margin_factor must be >= 0." << std::endl;

    if (mB2BActive) {
        const bool is_abc = (mB2BFormulation == BeamToBeamContactCondition::Formulation::ABC ||
                             mB2BFormulation == BeamToBeamContactCondition::Formulation::ABCPotential);
        if (mB2BFormulation == BeamToBeamContactCondition::Formulation::PointOnly || is_abc) {
            KRATOS_ERROR_IF(mPenaltyPoint <= 0.0)
                << "BeamContactSearchProcess: beam_to_beam.penalty_point must be > 0 (0.0 means not set)."
                << std::endl;
        }
        if (mB2BFormulation == BeamToBeamContactCondition::Formulation::LineOnly || is_abc) {
            KRATOS_ERROR_IF(mPenaltyLine <= 0.0)
                << "BeamContactSearchProcess: beam_to_beam.penalty_line must be > 0 (0.0 means not set)."
                << std::endl;
        }
        if (is_abc) {
            KRATOS_ERROR_IF(mAlpha1Deg <= 0.0 || mAlpha2Deg <= mAlpha1Deg || mAlpha2Deg >= 90.0)
                << "BeamContactSearchProcess: alpha_1_deg and alpha_2_deg must satisfy 0 < alpha_1 < alpha_2 < 90."
                << std::endl;
        }
        if (mEndpointContact) {
            KRATOS_ERROR_IF(mPenaltyPoint <= 0.0)
                << "BeamContactSearchProcess: beam_to_beam.penalty_point must be > 0 when endpoint_contact is enabled."
                << std::endl;
        }
    }

    if (mB2SActive) {
        KRATOS_ERROR_IF(mPenaltySurface <= 0.0)
            << "BeamContactSearchProcess: beam_to_surface.penalty must be > 0 (0.0 means not set)."
            << std::endl;
        KRATOS_ERROR_IF(mSolidSurfaceModelPartNames.empty())
            << "BeamContactSearchProcess: solid_surface_model_part_names must be non-empty when beam_to_surface is active."
            << std::endl;
    }

    return 0;

    KRATOS_CATCH("")
}

double BeamContactSearchProcess::ResolveElementRadius(const Element& rElement)
{
    const auto& r_props = rElement.GetProperties();
    if (r_props.Has(BEAM_CONTACT_RADIUS) && r_props[BEAM_CONTACT_RADIUS] > 0.0) {
        return r_props[BEAM_CONTACT_RADIUS];
    }
    if (r_props.Has(CROSS_AREA) && r_props[CROSS_AREA] > 0.0) {
        KRATOS_WARNING_FIRST_N("BeamContactSearchProcess", 1)
            << "BEAM_CONTACT_RADIUS not found on beam Properties; falling back to sqrt(CROSS_AREA / pi)."
            << std::endl;
        return std::sqrt(r_props[CROSS_AREA] / Globals::Pi);
    }
    KRATOS_ERROR << "BeamContactSearchProcess: beam element #" << rElement.Id()
                 << " has neither BEAM_CONTACT_RADIUS nor positive CROSS_AREA on its Properties."
                 << std::endl;
}

void BeamContactSearchProcess::BuildBeamTopology()
{
    mBeams.clear();
    mElemIdToIdx.clear();
    mExcludedSameBeamNeighbors.clear();
    mMaxRadius = 0.0;

    std::unordered_set<IndexType> seen_elem_ids;
    auto collect_from_mp = [&](ModelPart& rMP) {
        for (auto it = rMP.Elements().ptr_begin(); it != rMP.Elements().ptr_end(); ++it) {
            const auto& r_elem = **it;
            if (r_elem.GetGeometry().size() != 2) {
                continue;
            }
            if (!seen_elem_ids.insert(r_elem.Id()).second) {
                continue;
            }
            BeamSegmentInfo info;
            info.p_element = *it;
            info.elem_id = r_elem.Id();
            info.node_ids[0] = r_elem.GetGeometry()[0].Id();
            info.node_ids[1] = r_elem.GetGeometry()[1].Id();
            info.radius = ResolveElementRadius(r_elem);
            info.ref_length = norm_2(
                r_elem.GetGeometry()[1].GetInitialPosition() -
                r_elem.GetGeometry()[0].GetInitialPosition());
            mMaxRadius = std::max(mMaxRadius, info.radius);
            mBeams.push_back(info);
        }
    };

    if (mBeamModelPartNames.empty()) {
        collect_from_mp(mrMainModelPart);
    } else {
        for (const auto& r_name : mBeamModelPartNames) {
            ModelPart& r_sub = (r_name == mrMainModelPart.Name())
                ? mrMainModelPart
                : mrMainModelPart.GetSubModelPart(r_name);
            collect_from_mp(r_sub);
        }
    }

    // Sort beams deterministically by element Id
    std::sort(mBeams.begin(), mBeams.end(),
        [](const BeamSegmentInfo& rA, const BeamSegmentInfo& rB) {
            return rA.elem_id < rB.elem_id;
        });

    const std::size_t n_beams = mBeams.size();
    mElemIdToIdx.reserve(n_beams * 2);
    for (std::size_t i = 0; i < n_beams; ++i) {
        mElemIdToIdx[mBeams[i].elem_id] = i;
    }

    // Build node -> incident beam indices map
    std::unordered_map<IndexType, std::vector<std::size_t>> node_to_beams;
    node_to_beams.reserve(n_beams * 2);
    for (std::size_t i = 0; i < n_beams; ++i) {
        node_to_beams[mBeams[i].node_ids[0]].push_back(i);
        node_to_beams[mBeams[i].node_ids[1]].push_back(i);
    }

    // Mark free endpoints (nodes with single beam neighbour)
    for (std::size_t i = 0; i < n_beams; ++i) {
        mBeams[i].free_endpoint[0] = (node_to_beams[mBeams[i].node_ids[0]].size() == 1);
        mBeams[i].free_endpoint[1] = (node_to_beams[mBeams[i].node_ids[1]].size() == 1);
    }

    // Build element adjacency and connected components (each beam chain = one component)
    std::vector<std::vector<std::size_t>> adj(n_beams);
    for (const auto& [node_id, inc] : node_to_beams) {
        for (std::size_t a = 0; a < inc.size(); ++a) {
            for (std::size_t b = a + 1; b < inc.size(); ++b) {
                adj[inc[a]].push_back(inc[b]);
                adj[inc[b]].push_back(inc[a]);
            }
        }
    }

    std::vector<bool> visited(n_beams, false);
    std::size_t comp_id = 0;
    for (std::size_t i = 0; i < n_beams; ++i) {
        if (visited[i]) continue;
        std::queue<std::size_t> q;
        q.push(i);
        visited[i] = true;
        while (!q.empty()) {
            const std::size_t u = q.front();
            q.pop();
            mBeams[u].component_id = comp_id;
            for (const std::size_t v : adj[u]) {
                if (!visited[v]) {
                    visited[v] = true;
                    q.push(v);
                }
            }
        }
        ++comp_id;
    }

    // Precompute self-contact exclusion sets via bounded Dijkstra along beam reference arc-length.
    // Two segments sharing a node have arc-length gap 0 (always excluded).
    // Two segments separated by intermediate elements of total length < exclusion_len are excluded.
    mExcludedSameBeamNeighbors.resize(n_beams);
    if (mSelfContact) {
        for (std::size_t i = 0; i < n_beams; ++i) {
            // Maximum possible cutoff for element i against same-component elements
            const double max_cutoff = mSelfContactExclusionFactor * mBeams[i].radius;
            auto& r_excl = mExcludedSameBeamNeighbors[i];
            r_excl.insert(i);

            // Dijkstra over adjacent elements measuring arc-length *between* element i and element v
            // Direct neighbours (sharing a node) have gap_dist = 0.0
            using QItem = std::pair<double, std::size_t>;
            std::priority_queue<QItem, std::vector<QItem>, std::greater<QItem>> pq;
            std::unordered_map<std::size_t, double> best_dist;
            best_dist[i] = 0.0;

            for (const std::size_t nb : adj[i]) {
                r_excl.insert(nb);
                best_dist[nb] = 0.0;
                pq.push({0.0, nb});
            }

            while (!pq.empty()) {
                const auto [dist_u, u] = pq.top();
                pq.pop();
                if (dist_u > best_dist[u]) {
                    continue;
                }
                const double next_dist = dist_u + mBeams[u].ref_length;
                if (next_dist >= max_cutoff * (1.0 - 1.0e-12)) {
                    continue;
                }
                for (const std::size_t v : adj[u]) {
                    const auto it_v = best_dist.find(v);
                    if (it_v == best_dist.end() || next_dist < it_v->second) {
                        best_dist[v] = next_dist;
                        const double pair_cutoff =
                            mSelfContactExclusionFactor * std::min(mBeams[i].radius, mBeams[v].radius);
                        if (next_dist < pair_cutoff * (1.0 - 1.0e-12)) {
                            r_excl.insert(v);
                        }
                        pq.push({next_dist, v});
                    }
                }
            }
        }
    }
}

bool BeamContactSearchProcess::AreBeamsExcluded(
    const std::size_t IdxI,
    const std::size_t IdxJ) const
{
    if (IdxI == IdxJ) {
        return true;
    }

    const auto& r_bi = mBeams[IdxI];
    const auto& r_bj = mBeams[IdxJ];

    // Always exclude pairs sharing a node
    if (r_bi.node_ids[0] == r_bj.node_ids[0] || r_bi.node_ids[0] == r_bj.node_ids[1] ||
        r_bi.node_ids[1] == r_bj.node_ids[0] || r_bi.node_ids[1] == r_bj.node_ids[1]) {
        return true;
    }

    if (r_bi.component_id == r_bj.component_id) {
        if (!mSelfContact) {
            return true;
        }
        if (mExcludedSameBeamNeighbors[IdxI].count(IdxJ) > 0 ||
            mExcludedSameBeamNeighbors[IdxJ].count(IdxI) > 0) {
            return true;
        }
    }

    return false;
}

void BeamContactSearchProcess::ExecuteInitialize()
{
    KRATOS_TRY

    Check();

    if (!mrMainModelPart.HasSubModelPart(kPairsSubModelPartName)) {
        mrMainModelPart.CreateSubModelPart(kPairsSubModelPartName);
    }

    // Reserve deterministic base condition Id above all existing conditions in main model part
    IndexType max_cond_id = 0;
    for (const auto& r_cond : mrMainModelPart.Conditions()) {
        max_cond_id = std::max(max_cond_id, r_cond.Id());
    }
    mBaseConditionId = max_cond_id + 1;

    // Create dedicated Properties for contact pair conditions
    IndexType max_prop_id = 0;
    for (const auto& r_prop : mrMainModelPart.rProperties()) {
        max_prop_id = std::max(max_prop_id, r_prop.Id());
    }
    mpContactProperties = mrMainModelPart.CreateNewProperties(max_prop_id + 1);
    mpContactProperties->SetValue(BEAM_CONTACT_PENALTY_LINE, mPenaltyLine);
    mpContactProperties->SetValue(BEAM_CONTACT_PENALTY_POINT, mPenaltyPoint);
    mpContactProperties->SetValue(BEAM_CONTACT_PENALTY_SURFACE, mPenaltySurface);

    BuildBeamTopology();
    if (mB2SActive) {
        BuildSurfaceTopology();
    }
    mIsInitialized = true;

    KRATOS_CATCH("")
}

void BeamContactSearchProcess::BuildSurfaceTopology()
{
    mSurfaceFacets.clear();
    mFacetIdToIdx.clear();

    std::unordered_set<IndexType> seen_ids;
    auto collect_facets = [&](ModelPart& rMP) {
        if (rMP.NumberOfConditions() > 0) {
            for (auto it = rMP.Conditions().ptr_begin(); it != rMP.Conditions().ptr_end(); ++it) {
                const SizeType nn = (*it)->GetGeometry().size();
                if ((nn == 3 || nn == 4) && seen_ids.insert((*it)->Id()).second) {
                    SurfaceFacetInfo info;
                    info.p_object = *it;
                    info.facet_id = (*it)->Id();
                    info.num_nodes = nn;
                    mSurfaceFacets.push_back(info);
                }
            }
        } else {
            for (auto it = rMP.Elements().ptr_begin(); it != rMP.Elements().ptr_end(); ++it) {
                const SizeType nn = (*it)->GetGeometry().size();
                if ((nn == 3 || nn == 4) && seen_ids.insert((*it)->Id()).second) {
                    SurfaceFacetInfo info;
                    info.p_object = *it;
                    info.facet_id = (*it)->Id();
                    info.num_nodes = nn;
                    mSurfaceFacets.push_back(info);
                }
            }
        }
    };

    for (const auto& r_name : mSolidSurfaceModelPartNames) {
        ModelPart& r_sub = (r_name == mrMainModelPart.Name())
            ? mrMainModelPart
            : mrMainModelPart.GetSubModelPart(r_name);
        collect_facets(r_sub);
    }

    std::sort(mSurfaceFacets.begin(), mSurfaceFacets.end(),
        [](const SurfaceFacetInfo& rA, const SurfaceFacetInfo& rB) {
            return rA.facet_id < rB.facet_id;
        });

    mFacetIdToIdx.reserve(mSurfaceFacets.size() * 2);
    for (std::size_t i = 0; i < mSurfaceFacets.size(); ++i) {
        mFacetIdToIdx[mSurfaceFacets[i].facet_id] = i;
    }
}

void BeamContactSearchProcess::ExecuteBeforeSolutionLoop()
{
    if (!mIsInitialized) {
        ExecuteInitialize();
    }
}

void BeamContactSearchProcess::FindBeamToBeamPairs(std::vector<BeamPairRecord>& rPairs) const
{
    rPairs.clear();
    const std::size_t n_beams = mBeams.size();
    if (!mB2BActive || n_beams < 2) {
        return;
    }

    // 1. Precompute current segment endpoints, midpoints, half-lengths, and inflated AABBs in parallel
    std::vector<SegmentBox> boxes(n_beams);
    IndexPartition<std::size_t>(n_beams).for_each([&](const std::size_t i) {
        const auto& r_geom = mBeams[i].p_element->GetGeometry();
        const Vec3 xA = GetCurrentPosition(r_geom[0]);
        const Vec3 xB = GetCurrentPosition(r_geom[1]);
        const double inflate = mBeams[i].radius * (1.0 + mSearchMarginFactor + mRegularizationGapFactor);

        auto& r_box = boxes[i];
        r_box.xA = xA;
        r_box.xB = xB;
        for (unsigned int d = 0; d < 3; ++d) {
            r_box.min_pt[d] = std::min(xA[d], xB[d]) - inflate;
            r_box.max_pt[d] = std::max(xA[d], xB[d]) + inflate;
            r_box.midpoint[d] = 0.5 * (xA[d] + xB[d]);
        }
        r_box.half_len = 0.5 * norm_2(xB - xA);
    });

    // 2. Build GeometricalObjectsBins over beam elements
    PointerVector<GeometricalObject> beam_objects;
    beam_objects.reserve(n_beams);
    for (std::size_t i = 0; i < n_beams; ++i) {
        beam_objects.push_back(mBeams[i].p_element);
    }
    GeometricalObjectsBins bins(beam_objects.begin(), beam_objects.end());

    // 3. Parallel broad-phase + narrow-phase search with thread-local pair buffers
    const double max_inflate = mMaxRadius * (1.0 + mSearchMarginFactor + mRegularizationGapFactor);
    PairSearchTLS tls_proto(&rPairs);

    IndexPartition<std::size_t>(n_beams).for_each(tls_proto, [&](const std::size_t i, PairSearchTLS& rTLS) {
        const auto& r_bi = mBeams[i];
        const auto& r_box_i = boxes[i];
        const double inflate_i = r_bi.radius * (1.0 + mSearchMarginFactor + mRegularizationGapFactor);
        const double query_radius = r_box_i.half_len + inflate_i + max_inflate;

        rTLS.results.clear();
        bins.SearchInRadius(r_box_i.midpoint, query_radius, rTLS.results);

        for (const auto& r_res : rTLS.results) {
            const auto p_obj = r_res.Get();
            if (p_obj.get() == nullptr) {
                continue;
            }
            const auto it_j = mElemIdToIdx.find(p_obj->Id());
            if (it_j == mElemIdToIdx.end()) {
                continue;
            }
            const std::size_t j = it_j->second;

            // Process each unordered pair once (i < j, which guarantees elem_id_i < elem_id_j)
            if (j <= i) {
                continue;
            }

            if (!BoxesOverlap(r_box_i, boxes[j])) {
                continue;
            }

            if (AreBeamsExcluded(i, j)) {
                continue;
            }

            const auto& r_bj = mBeams[j];
            const auto& r_box_j = boxes[j];
            const double r_min = std::min(r_bi.radius, r_bj.radius);
            const double g_bar = mRegularizationGapFactor * r_min;
            const double search_margin = mSearchMarginFactor * (r_bi.radius + r_bj.radius);
            const double dist_cutoff = r_bi.radius + r_bj.radius + g_bar + search_margin;

            const double min_dist = BeamContactKinematics::ComputeSegmentToSegmentMinimumDistance(
                r_box_i.xA, r_box_i.xB, r_box_j.xA, r_box_j.xB);
            if (min_dist > dist_cutoff) {
                continue;
            }

            // Segment-to-segment pair(s)
            if (!mTwoHalfPass) {
                BeamPairRecord rec;
                rec.slave_elem_id = r_bi.elem_id;
                rec.master_elem_id = r_bj.elem_id;
                rec.slave_idx = i;
                rec.master_idx = j;
                rec.pair_kind = 0;
                rec.line_scale = 1.0;
                rec.point_scale = 1.0;
                rTLS.local_pairs.push_back(rec);
            } else {
                BeamPairRecord rec1;
                rec1.slave_elem_id = r_bi.elem_id;
                rec1.master_elem_id = r_bj.elem_id;
                rec1.slave_idx = i;
                rec1.master_idx = j;
                rec1.pair_kind = 0;
                rec1.line_scale = 0.5;
                rec1.point_scale = 0.5;
                rTLS.local_pairs.push_back(rec1);

                BeamPairRecord rec2;
                rec2.slave_elem_id = r_bj.elem_id;
                rec2.master_elem_id = r_bi.elem_id;
                rec2.slave_idx = j;
                rec2.master_idx = i;
                rec2.pair_kind = 0;
                rec2.line_scale = 0.5;
                rec2.point_scale = 0.5;
                rTLS.local_pairs.push_back(rec2);
            }

            // Endpoint contact pairs for free endpoints of i onto j, and j onto i
            if (mEndpointContact) {
                auto try_add_endpoint = [&](
                    const std::size_t SlaveIdx,
                    const std::size_t MasterIdx,
                    const int EpNodeIdx) {
                    const auto& r_sb = mBeams[SlaveIdx];
                    if (!r_sb.free_endpoint[EpNodeIdx]) {
                        return;
                    }
                    const Vec3& r_ep = (EpNodeIdx == 0) ? boxes[SlaveIdx].xA : boxes[SlaveIdx].xB;
                    const auto p2s = BeamContactKinematics::ComputePointToSegmentClosestPoint(
                        r_ep, boxes[MasterIdx].xA, boxes[MasterIdx].xB, 0.0);
                    if (!p2s.is_degenerate && p2s.is_inside_segment && p2s.distance <= dist_cutoff) {
                        BeamPairRecord ep_rec;
                        ep_rec.slave_elem_id = r_sb.elem_id;
                        ep_rec.master_elem_id = mBeams[MasterIdx].elem_id;
                        ep_rec.slave_idx = SlaveIdx;
                        ep_rec.master_idx = MasterIdx;
                        ep_rec.pair_kind = 1;
                        ep_rec.endpoint_node_idx = EpNodeIdx;
                        rTLS.local_pairs.push_back(ep_rec);
                    }
                };
                try_add_endpoint(i, j, 0);
                try_add_endpoint(i, j, 1);
                try_add_endpoint(j, i, 0);
                try_add_endpoint(j, i, 1);
            }
        }
    });

    // 4. Deterministic sort & deduplicate (guarantees identical ordering for 1 and N OpenMP threads)
    std::sort(rPairs.begin(), rPairs.end());
    rPairs.erase(std::unique(rPairs.begin(), rPairs.end()), rPairs.end());
}

void BeamContactSearchProcess::FindBeamToSurfacePairs(
    std::vector<BeamSurfacePairRecord>& rPairs) const
{
    rPairs.clear();
    const std::size_t n_beams = mBeams.size();
    const std::size_t n_facets = mSurfaceFacets.size();
    if (!mB2SActive || n_beams == 0 || n_facets == 0) {
        return;
    }

    // Gauss-Legendre points on [0, 1] matching BeamToSurfaceContactCondition
    static constexpr double kXi1[1] = {0.5};
    static constexpr double kXi2[2] = {0.21132486540518711775, 0.78867513459481288225};
    static constexpr double kXi3[3] = {0.11270166537925831148, 0.5, 0.88729833462074168852};
    static constexpr double kXi4[4] = {
        0.06943184420297371239, 0.33000947820757186760,
        0.66999052179242813240, 0.93056815579702628761
    };
    static constexpr double kXi5[5] = {
        0.04691007703066800360, 0.23076534494715845448, 0.5,
        0.76923465505284154552, 0.95308992296933199640
    };
    const double* gp_xi = kXi5;
    switch (mB2SGaussPoints) {
        case 1: gp_xi = kXi1; break;
        case 2: gp_xi = kXi2; break;
        case 3: gp_xi = kXi3; break;
        case 4: gp_xi = kXi4; break;
        case 5: gp_xi = kXi5; break;
        default:
            KRATOS_ERROR << "BeamContactSearchProcess: unsupported beam_to_surface.gauss_points_per_segment = "
                         << mB2SGaussPoints << std::endl;
    }

    PointerVector<GeometricalObject> facet_objects;
    facet_objects.reserve(n_facets);
    for (std::size_t f = 0; f < n_facets; ++f) {
        facet_objects.push_back(mSurfaceFacets[f].p_object);
    }
    GeometricalObjectsBins facet_bins(facet_objects.begin(), facet_objects.end());

    struct B2STLS {
        std::vector<GeometricalObjectsBins::ResultType> results;
        std::vector<BeamSurfacePairRecord> local_pairs;
        std::vector<BeamSurfacePairRecord>* p_global = nullptr;

        explicit B2STLS(std::vector<BeamSurfacePairRecord>* pG = nullptr) : p_global(pG)
        {
            results.reserve(64);
            local_pairs.reserve(64);
        }
        B2STLS(const B2STLS& rO) : p_global(rO.p_global)
        {
            results.reserve(64);
            local_pairs.reserve(64);
        }
        ~B2STLS()
        {
            if (p_global != nullptr && !local_pairs.empty()) {
                KRATOS_CRITICAL_SECTION
                {
                    p_global->insert(p_global->end(), local_pairs.begin(), local_pairs.end());
                }
            }
        }
    };

    B2STLS tls_proto(&rPairs);
    IndexPartition<std::size_t>(n_beams).for_each(tls_proto, [&](const std::size_t i, B2STLS& rTLS) {
        const auto& r_bi = mBeams[i];
        const auto& r_geom = r_bi.p_element->GetGeometry();
        const Vec3 xA = GetCurrentPosition(r_geom[0]);
        const Vec3 xB = GetCurrentPosition(r_geom[1]);
        const Point mid(0.5 * (xA[0] + xB[0]), 0.5 * (xA[1] + xB[1]), 0.5 * (xA[2] + xB[2]));
        const double half_len = 0.5 * norm_2(xB - xA);
        const double cutoff = r_bi.radius * (1.0 + mRegularizationGapFactor + mSearchMarginFactor);

        rTLS.results.clear();
        facet_bins.SearchInRadius(mid, half_len + cutoff, rTLS.results);
        if (rTLS.results.empty()) {
            return;
        }

        // Collect unique candidate facet indices sorted deterministically by facet_id
        std::vector<std::size_t> cand_facets;
        cand_facets.reserve(rTLS.results.size());
        for (const auto& r_res : rTLS.results) {
            const auto p_obj = r_res.Get();
            if (p_obj.get() == nullptr) continue;
            const auto it = mFacetIdToIdx.find(p_obj->Id());
            if (it != mFacetIdToIdx.end()) {
                cand_facets.push_back(it->second);
            }
        }
        std::sort(cand_facets.begin(), cand_facets.end());
        cand_facets.erase(std::unique(cand_facets.begin(), cand_facets.end()), cand_facets.end());

        // Assign each Gauss point to its single closest facet (deterministic tie-break by facet_id)
        std::unordered_map<std::size_t, std::uint32_t> facet_to_mask;
        for (int gp = 0; gp < mB2SGaussPoints; ++gp) {
            const double xi = gp_xi[gp];
            const Vec3 r_gp = (1.0 - xi) * xA + xi * xB;

            double best_dist = cutoff;
            std::size_t best_facet = std::numeric_limits<std::size_t>::max();

            for (const std::size_t f_idx : cand_facets) {
                const auto& r_fi = mSurfaceFacets[f_idx];
                const auto& r_fg = r_fi.p_object->GetGeometry();
                BeamContactKinematics::PointToFacetResult proj;
                if (r_fi.num_nodes == 3) {
                    proj = BeamContactKinematics::ComputePointToTriangleClosestPoint(
                        r_gp,
                        GetCurrentPosition(r_fg[0]),
                        GetCurrentPosition(r_fg[1]),
                        GetCurrentPosition(r_fg[2]));
                } else {
                    proj = BeamContactKinematics::ComputePointToQuadClosestPoint(
                        r_gp,
                        GetCurrentPosition(r_fg[0]),
                        GetCurrentPosition(r_fg[1]),
                        GetCurrentPosition(r_fg[2]),
                        GetCurrentPosition(r_fg[3]));
                }
                if (proj.is_degenerate) continue;
                if (proj.distance <= best_dist) {
                    // Strict improvement, or tie-break by smaller facet index (already sorted by facet_id)
                    if (proj.distance < best_dist - 1.0e-12 * r_bi.radius || best_facet == std::numeric_limits<std::size_t>::max()) {
                        best_dist = proj.distance;
                        best_facet = f_idx;
                    }
                }
            }

            if (best_facet != std::numeric_limits<std::size_t>::max()) {
                facet_to_mask[best_facet] |= (1u << gp);
            }
        }

        for (const auto& [f_idx, mask] : facet_to_mask) {
            BeamSurfacePairRecord rec;
            rec.beam_elem_id = r_bi.elem_id;
            rec.facet_id = mSurfaceFacets[f_idx].facet_id;
            rec.beam_idx = i;
            rec.facet_idx = f_idx;
            rec.gp_mask = mask;
            rTLS.local_pairs.push_back(rec);
        }
    });

    std::sort(rPairs.begin(), rPairs.end());
}

void BeamContactSearchProcess::ClearPairConditions()
{
    if (!mrMainModelPart.HasSubModelPart(kPairsSubModelPartName)) {
        return;
    }
    auto& r_pairs_mp = mrMainModelPart.GetSubModelPart(kPairsSubModelPartName);
    if (r_pairs_mp.NumberOfConditions() == 0) {
        return;
    }

    block_for_each(r_pairs_mp.Conditions(), [](Condition& rCond) {
        rCond.Set(TO_ERASE, true);
    });
    mrMainModelPart.RemoveConditionsFromAllLevels(TO_ERASE);
}

void BeamContactSearchProcess::CreatePairConditions(
    const std::vector<BeamPairRecord>& rBeamPairs,
    const std::vector<BeamSurfacePairRecord>& rSurfacePairs)
{
    auto& r_pairs_mp = mrMainModelPart.GetSubModelPart(kPairsSubModelPartName);

    IndexType next_id = mBaseConditionId;
    for (const auto& r_rec : rBeamPairs) {
        const auto& r_slave = mBeams[r_rec.slave_idx];
        const auto& r_master = mBeams[r_rec.master_idx];
        auto& r_sgeom = r_slave.p_element->GetGeometry();
        auto& r_mgeom = r_master.p_element->GetGeometry();

        Geometry<Node>::PointsArrayType nodes;
        nodes.reserve(4);
        nodes.push_back(r_sgeom(0));
        nodes.push_back(r_sgeom(1));
        nodes.push_back(r_mgeom(0));
        nodes.push_back(r_mgeom(1));

        auto p_geom = Kratos::make_shared<Geometry<Node>>(nodes);
        auto p_cond = Kratos::make_intrusive<BeamToBeamContactCondition>(
            next_id++, p_geom, mpContactProperties);

        const double r_min = std::min(r_slave.radius, r_master.radius);
        p_cond->SetRadii(r_slave.radius, r_master.radius);
        p_cond->SetRegularizationGap(mRegularizationGapFactor * r_min);
        p_cond->SetPenaltyPoint(mPenaltyPoint);
        p_cond->SetPenaltyLine(mPenaltyLine);
        p_cond->SetABCAnglesDeg(mAlpha1Deg, mAlpha2Deg);
        p_cond->SetIntegrationParameters(mGaussPoints, mIntegrationSubsegments);

        if (r_rec.pair_kind == 0) {
            p_cond->SetFormulation(mB2BFormulation);
            p_cond->SetLineForceScale(r_rec.line_scale);
            p_cond->SetPointForceScale(r_rec.point_scale);
        } else {
            p_cond->SetFormulation(BeamToBeamContactCondition::Formulation::Endpoint);
            p_cond->SetEndpointNodeIndex(r_rec.endpoint_node_idx);
        }

        r_pairs_mp.AddCondition(p_cond);
    }

    for (const auto& r_rec : rSurfacePairs) {
        const auto& r_beam = mBeams[r_rec.beam_idx];
        const auto& r_facet = mSurfaceFacets[r_rec.facet_idx];
        auto& r_bgeom = r_beam.p_element->GetGeometry();
        auto& r_fgeom = r_facet.p_object->GetGeometry();

        Geometry<Node>::PointsArrayType nodes;
        nodes.reserve(2 + r_facet.num_nodes);
        nodes.push_back(r_bgeom(0));
        nodes.push_back(r_bgeom(1));
        for (SizeType k = 0; k < r_facet.num_nodes; ++k) {
            nodes.push_back(r_fgeom(k));
        }

        auto p_geom = Kratos::make_shared<Geometry<Node>>(nodes);
        if (r_facet.num_nodes == 3) {
            auto p_cond = Kratos::make_intrusive<BeamToSurfaceTriangle3D3ContactCondition>(
                next_id++, p_geom, mpContactProperties);
            p_cond->SetRadius(r_beam.radius);
            p_cond->SetPenaltySurface(mPenaltySurface);
            p_cond->SetRegularizationGap(mRegularizationGapFactor * r_beam.radius);
            p_cond->SetGaussPoints(mB2SGaussPoints);
            p_cond->SetActiveGaussPointMask(r_rec.gp_mask);
            r_pairs_mp.AddCondition(p_cond);
        } else {
            auto p_cond = Kratos::make_intrusive<BeamToSurfaceQuad3D4ContactCondition>(
                next_id++, p_geom, mpContactProperties);
            p_cond->SetRadius(r_beam.radius);
            p_cond->SetPenaltySurface(mPenaltySurface);
            p_cond->SetRegularizationGap(mRegularizationGapFactor * r_beam.radius);
            p_cond->SetGaussPoints(mB2SGaussPoints);
            p_cond->SetActiveGaussPointMask(r_rec.gp_mask);
            r_pairs_mp.AddCondition(p_cond);
        }
    }
}

void BeamContactSearchProcess::ExecuteInitializeSolutionStep()
{
    KRATOS_TRY

    if (!mIsInitialized) {
        ExecuteInitialize();
    }

    ClearPairConditions();

    const auto t0 = std::chrono::steady_clock::now();
    std::vector<BeamPairRecord> beam_pairs;
    std::vector<BeamSurfacePairRecord> surface_pairs;
    if (mB2BActive) {
        FindBeamToBeamPairs(beam_pairs);
    }
    if (mB2SActive) {
        FindBeamToSurfacePairs(surface_pairs);
    }
    const auto t1 = std::chrono::steady_clock::now();

    mLastSearchTimeSeconds = std::chrono::duration<double>(t1 - t0).count();
    mLastNumBeamPairs = beam_pairs.size();
    mLastNumSurfacePairs = surface_pairs.size();

    CreatePairConditions(beam_pairs, surface_pairs);

    if (mEchoLevel > 0) {
        KRATOS_INFO("BeamContactSearchProcess")
            << "Found " << mLastNumBeamPairs << " beam-to-beam and "
            << mLastNumSurfacePairs << " beam-to-surface pairs in "
            << (mLastSearchTimeSeconds * 1.0e3) << " ms." << std::endl;
    }

    KRATOS_CATCH("")
}

void BeamContactSearchProcess::ExecuteFinalizeSolutionStep()
{
    KRATOS_TRY

    if (!mrMainModelPart.HasSubModelPart(kPairsSubModelPartName)) {
        return;
    }
    const auto& r_pairs_mp = mrMainModelPart.GetSubModelPart(kPairsSubModelPartName);
    const auto& r_pi = mrMainModelPart.GetProcessInfo();

    double max_pen_ratio = 0.0;
    for (const auto& r_cond : r_pairs_mp.Conditions()) {
        if (const auto* p_b2b = dynamic_cast<const BeamToBeamContactCondition*>(&r_cond)) {
            max_pen_ratio = std::max(max_pen_ratio, p_b2b->CalculateMaxPenetrationRatio(r_pi));
        } else if (const auto* p_tri = dynamic_cast<const BeamToSurfaceTriangle3D3ContactCondition*>(&r_cond)) {
            max_pen_ratio = std::max(max_pen_ratio, p_tri->CalculateMaxPenetrationRatio(r_pi));
        } else if (const auto* p_quad = dynamic_cast<const BeamToSurfaceQuad3D4ContactCondition*>(&r_cond)) {
            max_pen_ratio = std::max(max_pen_ratio, p_quad->CalculateMaxPenetrationRatio(r_pi));
        }
    }

    if (max_pen_ratio > mMaxPenetrationRatio) {
        KRATOS_WARNING("BeamContactSearchProcess")
            << "Maximum penetration-to-radius ratio max(-g)/R = " << max_pen_ratio
            << " exceeds max_penetration_ratio = " << mMaxPenetrationRatio
            << ". Consider increasing penalty stiffness." << std::endl;
    }

    KRATOS_CATCH("")
}

double BeamContactSearchProcess::CalculateTotalContactPotential() const
{
    if (!mrMainModelPart.HasSubModelPart(kPairsSubModelPartName)) {
        return 0.0;
    }
    const auto& r_pairs_mp = mrMainModelPart.GetSubModelPart(kPairsSubModelPartName);
    const auto& r_pi = mrMainModelPart.GetProcessInfo();

    double total_pot = 0.0;
    for (const auto& r_cond : r_pairs_mp.Conditions()) {
        if (const auto* p_b2b = dynamic_cast<const BeamToBeamContactCondition*>(&r_cond)) {
            total_pot += p_b2b->CalculateContactPotential(r_pi);
        } else if (const auto* p_tri = dynamic_cast<const BeamToSurfaceTriangle3D3ContactCondition*>(&r_cond)) {
            total_pot += p_tri->CalculateContactPotential(r_pi);
        } else if (const auto* p_quad = dynamic_cast<const BeamToSurfaceQuad3D4ContactCondition*>(&r_cond)) {
            total_pot += p_quad->CalculateContactPotential(r_pi);
        }
    }
    return total_pot;
}

void BeamContactSearchProcess::Execute()
{
    ExecuteInitializeSolutionStep();
}

} // namespace Kratos
