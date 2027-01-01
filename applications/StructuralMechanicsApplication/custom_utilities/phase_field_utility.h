//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//

#pragma once

// System includes
#include <array>
#include <vector>

// Project includes
#include "includes/model_part.h"

namespace Kratos
{

/**
 * @class PhaseFieldUtility
 * @ingroup StructuralMechanicsApplication
 * @brief What the alternate solution of the displacements and the phase field of fracture needs
 * @details The model part of the phase field has the nodes of the solid, and a PhaseFieldDamageElement with the id and the geometry of each element whose law has CRACK_DRIVING_ENERGY_HISTORY. The
 * condition that the cracks do not heal can be
 *
 * - The history field: the driving energy is the largest one until now, and never less than the one that starts the damage.
 * - The bound d >= d_old, with the active set: the nodes where the solution is less than d_old are fixed in this value, and they are free again when their reaction pushes the phase field up. Then
 *   the energy that is minimised is the right one.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) PhaseFieldUtility
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(PhaseFieldUtility);

    /// Both model parts must have their elements
    PhaseFieldUtility(
        ModelPart& rSolidModelPart,
        ModelPart& rPhaseFieldModelPart);

    /// Fills the model part of the phase field, which must be empty. Returns the number of elements
    static std::size_t CreateElements(
        ModelPart& rSolidModelPart,
        ModelPart& rPhaseFieldModelPart);

    /// Gives the driving energy of the current displacements to the elements of the phase field
    void TransferDrivingEnergy(const bool UseHistory);

    /// Fixes the nodes of the active set again, in case that something has released them, and limits the other ones with d_old. It must be called before each solution
    void ApplyActiveSet();

    /**
     * @brief Calculates REACTION_CRACK_PHASE_FIELD with the current phase field, without solving the system
     * @return The largest residual of the nodes that are not fixed, relative to the weight of the energy of the crack in the node. If it is zero there is nothing to solve
     */
    double CalculateReactions();

    /// Updates the active set with the solution and REACTION_CRACK_PHASE_FIELD. Returns the number of nodes that have changed, and if it is not zero the system must be solved again
    std::size_t UpdateActiveSet();

    std::size_t GetActiveSetSize() const;

    /// Limits the phase field of the free nodes to 1
    void LimitPhaseField();

    /// Frees the nodes of the active set, before the mesh changes
    void ReleaseActiveSet();

    /**
     * @brief Sizes for SimplexMeshEditor::RefineMesh: TargetSize in the elements that have a node with a phase field larger than the threshold, or a driving energy larger than a part of the one
     * that starts the damage (AT2 does not have it), and a very large one in the other nodes
     * @return The sizes of the nodes of the root model part. It is empty if all these elements are small enough
     */
    std::vector<double> CalculateNodalSizes(
        const double TargetSize,
        const double PhaseFieldThreshold,
        const double EnergyRatio);

    /// The strain energy of the solid and the energy of the cracks
    std::array<double, 2> CalculateEnergies();

private:
    enum class NodeState : char { Free, Active, FixedByUser };

    ModelPart& mrSolidModelPart;
    ModelPart& mrPhaseFieldModelPart;
    std::vector<Element*> mSolidElements; /// The ones of the phase field, in the same order
    std::vector<NodeState> mNodeStates;
    std::vector<double> mNodalScales; /// G_c / (c_0 l) multiplied by the volume of each node, for the tolerances
};

} // namespace Kratos
