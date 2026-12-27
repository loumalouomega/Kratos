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
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

// External includes

// Project includes
#include "includes/kratos_parameters.h"
#include "includes/model_part.h"
#include "processes/process.h"
#include "custom_conditions/beam_contact/beam_to_beam_contact_condition.h"

namespace Kratos
{

/**
 * @class BeamContactSearchProcess
 * @ingroup ContactStructuralMechanicsApplication
 * @brief Broad-phase and narrow-phase spatial search and pair management for 3D beam contact.
 *
 * Uses GeometricalObjectsBins with inflated segment bounding boxes and OpenMP block/index
 * partitioning with thread-local pair buffers merged deterministically. Creates and removes
 * contact pair conditions in the sub-model-part "BeamContactPairs".
 *
 * MPI design note (not implemented): Search and pair creation are kept rank-local. Future MPI
 * support would exchange a ghost layer of beam segments (and solid facets) of width at least
 * R_max + search_margin before building the bins, and assign ownership of each pair to the rank
 * owning the lower-ID (slave) element.
 */
class KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) BeamContactSearchProcess
    : public Process
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(BeamContactSearchProcess);

    using IndexType = std::size_t;
    using SizeType = std::size_t;

    /// Deterministic pair record produced by the search before condition instantiation.
    struct BeamPairRecord {
        IndexType slave_elem_id = 0;
        IndexType master_elem_id = 0;
        std::size_t slave_idx = 0;
        std::size_t master_idx = 0;
        int pair_kind = 0;          ///< 0 = segment-segment, 1 = endpoint
        int endpoint_node_idx = 0;  ///< 0 or 1 when pair_kind == 1
        double line_scale = 1.0;
        double point_scale = 1.0;

        bool operator<(const BeamPairRecord& rOther) const
        {
            if (slave_elem_id != rOther.slave_elem_id) return slave_elem_id < rOther.slave_elem_id;
            if (master_elem_id != rOther.master_elem_id) return master_elem_id < rOther.master_elem_id;
            if (pair_kind != rOther.pair_kind) return pair_kind < rOther.pair_kind;
            return endpoint_node_idx < rOther.endpoint_node_idx;
        }

        bool operator==(const BeamPairRecord& rOther) const
        {
            return slave_elem_id == rOther.slave_elem_id
                && master_elem_id == rOther.master_elem_id
                && pair_kind == rOther.pair_kind
                && endpoint_node_idx == rOther.endpoint_node_idx;
        }
    };

    BeamContactSearchProcess(
        ModelPart& rMainModelPart,
        Parameters ThisParameters = Parameters(R"({})"));

    ~BeamContactSearchProcess() override = default;

    void Execute() override;
    void ExecuteInitialize() override;
    void ExecuteBeforeSolutionLoop() override;
    void ExecuteInitializeSolutionStep() override;
    void ExecuteFinalizeSolutionStep() override;
    int Check() override;

    const Parameters GetDefaultParameters() const override;

    /// Name of the managed sub-model-part containing active contact pair conditions.
    static constexpr const char* kPairsSubModelPartName = "BeamContactPairs";

    /// Returns the number of beam-to-beam pair conditions created in the most recent search.
    SizeType GetLastNumberOfBeamPairs() const { return mLastNumBeamPairs; }

    /// Returns the last search wall-clock time in seconds (broad + narrow phase, excluding condition creation).
    double GetLastSearchTimeSeconds() const { return mLastSearchTimeSeconds; }

    /// Computes candidate beam-to-beam pairs (exposed for unit testing & verification against brute force).
    void FindBeamToBeamPairs(std::vector<BeamPairRecord>& rPairs) const;

    /// Returns true if two beam indices are excluded (shared node, self-contact off, or within exclusion arc length).
    bool AreBeamsExcluded(const std::size_t IdxI, const std::size_t IdxJ) const;

    /// Deterministic beam-to-surface pair record with per-GP active bitmask (no double-counting).
    struct BeamSurfacePairRecord {
        IndexType beam_elem_id = 0;
        IndexType facet_id = 0;
        std::size_t beam_idx = 0;
        std::size_t facet_idx = 0;
        std::uint32_t gp_mask = 0u;

        bool operator<(const BeamSurfacePairRecord& rOther) const
        {
            if (beam_elem_id != rOther.beam_elem_id) return beam_elem_id < rOther.beam_elem_id;
            return facet_id < rOther.facet_id;
        }
    };

    /// Returns the number of beam-to-surface pair conditions created in the most recent search.
    SizeType GetLastNumberOfSurfacePairs() const { return mLastNumSurfacePairs; }

    /// Computes total contact potential energy across all active beam contact conditions.
    double CalculateTotalContactPotential() const;

    /// Computes candidate beam-to-surface pairs with unique closest-facet assignment per Gauss point.
    void FindBeamToSurfacePairs(std::vector<BeamSurfacePairRecord>& rPairs) const;

    std::string Info() const override
    {
        return "BeamContactSearchProcess";
    }

    void PrintInfo(std::ostream& rOStream) const override
    {
        rOStream << Info();
    }

private:
    struct BeamSegmentInfo {
        Element::Pointer p_element;
        IndexType elem_id = 0;
        IndexType node_ids[2] = {0, 0};
        double radius = 0.0;
        double ref_length = 0.0;
        std::size_t component_id = 0;
        bool free_endpoint[2] = {false, false};
    };

    struct SurfaceFacetInfo {
        GeometricalObject::Pointer p_object;
        IndexType facet_id = 0;
        SizeType num_nodes = 0; // 3 or 4
    };

    ModelPart& mrMainModelPart;
    Parameters mParameters;

    // Parsed settings
    std::vector<std::string> mBeamModelPartNames;
    std::vector<std::string> mSolidSurfaceModelPartNames;
    bool mB2BActive = true;
    BeamToBeamContactCondition::Formulation mB2BFormulation = BeamToBeamContactCondition::Formulation::ABC;
    double mPenaltyLine = 0.0;
    double mPenaltyPoint = 0.0;
    double mAlpha1Deg = 10.0;
    double mAlpha2Deg = 20.0;
    int mGaussPoints = 5;
    int mIntegrationSubsegments = 1;
    bool mEndpointContact = true;
    bool mSelfContact = true;
    double mSelfContactExclusionFactor = 4.0;
    bool mTwoHalfPass = false;

    bool mB2SActive = false;
    double mPenaltySurface = 0.0;
    int mB2SGaussPoints = 5;

    double mRegularizationGapFactor = 0.1;
    double mSearchMarginFactor = 1.0;
    double mMaxPenetrationRatio = 0.1;
    int mEchoLevel = 0;

    // Topology & lookup data built in ExecuteInitialize()
    bool mIsInitialized = false;
    std::vector<BeamSegmentInfo> mBeams;
    std::unordered_map<IndexType, std::size_t> mElemIdToIdx;
    std::vector<std::unordered_set<std::size_t>> mExcludedSameBeamNeighbors;
    std::vector<SurfaceFacetInfo> mSurfaceFacets;
    std::unordered_map<IndexType, std::size_t> mFacetIdToIdx;
    double mMaxRadius = 0.0;
    IndexType mBaseConditionId = 1;
    Properties::Pointer mpContactProperties;

    // Diagnostics
    SizeType mLastNumBeamPairs = 0;
    SizeType mLastNumSurfacePairs = 0;
    double mLastSearchTimeSeconds = 0.0;

    void ParseParameters();
    void BuildBeamTopology();
    void BuildSurfaceTopology();
    void ClearPairConditions();
    void CreatePairConditions(
        const std::vector<BeamPairRecord>& rBeamPairs,
        const std::vector<BeamSurfacePairRecord>& rSurfacePairs);
    static double ResolveElementRadius(const Element& rElement);
};

} // namespace Kratos
