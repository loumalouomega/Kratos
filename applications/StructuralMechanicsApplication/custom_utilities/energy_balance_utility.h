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

// Project includes
#include "includes/model_part.h"
#include "custom_utilities/entity_forces_utilities.h"

namespace Kratos
{

/**
 * @class EnergyBalanceUtility
 * @ingroup StructuralMechanicsApplication
 * @brief Energies of an analysis, from the forces that the elements and conditions give to their nodes
 * @details The works are sums of the mean force of each step by the increment of the displacements (and of the rotations), so they do not need any special support of the elements:
 *
 * - internal: work of the internal forces of the elements. It is the strain energy plus all that the material dissipates.
 * - kinetic: with the mass matrices and the velocities.
 * - damping: work of the damping matrices.
 * - external: work of the body forces, of the conditions and of the reactions where the displacement is given.
 * - contact: the opposite of the work of the conditions in "contact_model_part_name". With friction it is the dissipated energy. The forces are added in the nodes, so these conditions can change
 *   in each step, as the contact search does.
 * - strain: STRAIN_ENERGY of the constitutive laws. Dissipated is the internal work minus it, only in the elements that have it.
 * - residual: kinetic + internal + damping + contact - external. In an exact and converged integration in time it is zero. A positive or negative value is energy that the numerical method makes or
 *   destroys, like the one of the schemes with numerical dissipation, or the error of too large steps.
 *
 * Update must be called when the step is solved and before it is finalized, because after that some laws (creep, for example) give the response of a new step.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) EnergyBalanceUtility
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(EnergyBalanceUtility);

    struct Energies
    {
        double Kinetic = 0.0;
        double Internal = 0.0;
        double Strain = 0.0;
        double Dissipated = 0.0;
        double Damping = 0.0;
        double External = 0.0;
        double Contact = 0.0;

        /// Energy that is not explained
        double Residual() const { return Kinetic + Internal + Damping + Contact - External; }

        /// Largest of them, to compare the residual
        double Scale() const;
    };

    EnergyBalanceUtility(
        ModelPart& rModelPart,
        Parameters ThisParameters);

    static Parameters GetDefaultParameters();

    /// Saves the initial state. The energies are the ones from here
    void Initialize();

    /// Adds a step
    const Energies& Update();

    const Energies& GetEnergies() const { return mEnergies; }

private:
    /// Values of the last step
    struct EntityData
        : public EntityForcesUtilities::EntityForces
    {
        double InternalWork = 0.0;
        double InitialStrainEnergy = 0.0;
    };

    ModelPart& mrModelPart;
    std::string mContactModelPartName;
    bool mIsDynamic = false;
    Energies mEnergies;
    std::vector<EntityData> mElements, mConditions;
    std::vector<Condition::Pointer> mpConditions; /// Without the ones of the contact
    std::vector<std::vector<std::array<double, 2>>> mReactions; /// Displacement and reaction of the degrees of freedom of each node
    std::vector<std::vector<std::array<double, 2>>> mContactForces; /// The same with the contact force
    double mInitialKineticEnergy = 0.0;

    /// Adds the work from the last step, or only saves the values with IsFirst
    void Advance(const bool IsFirst);

    /// Work of the contact forces from the last step
    double AdvanceContact(const bool IsFirst);

    /// The conditions that are not contact
    std::vector<Condition::Pointer> GetConditions() const;
};

} // namespace Kratos
