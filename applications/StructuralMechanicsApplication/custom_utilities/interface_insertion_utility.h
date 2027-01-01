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

namespace Kratos
{

/**
 * @class InterfaceInsertionUtility
 * @ingroup StructuralMechanicsApplication
 * @brief Separates a mesh in the surface between two groups of elements, and adds elements of interface there
 * @details The nodes of the surface are duplicated, and the elements of the upper group use the new ones. A node in the border of the surface that is inside of the body is not duplicated, because both sides are still joined around it:
 * there the interface has the same node in both sides. The normal of the interface goes from the lower to the upper group.
 *
 * - The new nodes have the degrees of freedom, the values and the conditions (fixity) of the old ones.
 * - The conditions (and the elements of a lower dimension, such as bars) follow the elements that have them. If they have elements in both sides, they keep the nodes of the lower one.
 * - A sub model part has the nodes that its elements and conditions use. If it has a node without any of them, it will have the two nodes.
 *
 * It must be called before the initialization of the elements and before the calculation of neighbours.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) InterfaceInsertionUtility
{
public:
    /**
     * @param rLowerModelPart The elements of the lower side
     * @param rUpperModelPart The elements of the upper side, of the same model
     * @param rInterfaceModelPart A sub model part of the same model, for the new elements and its nodes
     * @param rElementName The name of the element without the dimension and the number of nodes, such as SmallDisplacementCohesiveElement
     * @return The number of new elements
     */
    static std::size_t Insert(
        ModelPart& rLowerModelPart,
        ModelPart& rUpperModelPart,
        ModelPart& rInterfaceModelPart,
        const std::string& rElementName,
        Properties::Pointer pProperties);
};

} // namespace Kratos
