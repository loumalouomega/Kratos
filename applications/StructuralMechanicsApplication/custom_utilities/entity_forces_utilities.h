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
#include <vector>

// Project includes
#include "includes/condition.h"
#include "includes/element.h"

namespace Kratos
{

/**
 * @namespace EntityForcesUtilities
 * @ingroup StructuralMechanicsApplication
 * @brief Nodal forces of one element or condition, separated by their origin
 */
namespace EntityForcesUtilities
{
    /// One value for each degree of freedom of the entity
    struct EntityForces
    {
        std::vector<std::size_t> NodeIds;
        std::vector<int> Components;        /// See GetMechanicalComponent
        Vector Displacement;                /// Zero in the degrees of freedom that are not mechanical
        Vector Force;                       /// The right hand side: body forces minus internal forces in an element, load in a condition
        Vector BodyForce;                   /// Part of the previous one from VOLUME_ACCELERATION, only in elements
        Vector DampingForce;                /// Damping matrix by velocity
        Vector InertiaForce;                /// Mass matrix by acceleration
        double KineticEnergy = 0.0;
    };

    /// 0, 1 and 2 for the displacements, 3, 4 and 5 for the rotations, and -1 for any other degree of freedom
    int KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) GetMechanicalComponent(const Node::DofType& rDof);

    /**
     * @brief Forces in the current state. It does not change the internal variables of the materials
     * @param IsDynamic Without it, the velocities and the accelerations are not used
     */
    template<class TEntity>
    void KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) CalculateForces(
        TEntity& rEntity,
        const bool IsDynamic,
        EntityForces& rForces,
        const ProcessInfo& rProcessInfo);

} // namespace EntityForcesUtilities

} // namespace Kratos
