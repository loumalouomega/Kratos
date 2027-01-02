// KRATOS    ______            __             __  _____ __                  __                   __
//          / ____/___  ____  / /_____ ______/ /_/ ___// /________  _______/ /___  ___________ _/ /
//         / /   / __ \/ __ \/ __/ __ `/ ___/ __/\__ \/ __/ ___/ / / / ___/ __/ / / / ___/ __ `/ / 
//        / /___/ /_/ / / / / /_/ /_/ / /__/ /_ ___/ / /_/ /  / /_/ / /__/ /_/ /_/ / /  / /_/ / /  
//        \____/\____/_/ /_/\__/\__,_/\___/\__//____/\__/_/   \__,_/\___/\__/\__,_/_/   \__,_/_/  MECHANICS
//
//  License:         BSD License
//                   license: ContactStructuralMechanicsApplication/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//
#pragma once

// System includes

// External includes

// Project includes
#include "includes/model_part.h"
#include "utilities/reduction_utilities.h"

// Application includes
#include "contact_structural_mechanics_application_variables.h"

/**
 * @brief Distance between the nodes and the surfaces that are in contact, along the normals
 * @details It is CONTACT_OFFSET - CONTACT_WEAR, both not historical: for example half of the thickness of a shell, a geometry that the mesh does not have, or the material lost by wear (negative)
 */
namespace Kratos::ContactOffsetUtilities
{

inline double GetOffset(const Node& rNode)
{
    return (rNode.Has(CONTACT_OFFSET) ? rNode.GetValue(CONTACT_OFFSET) : 0.0) - (rNode.Has(CONTACT_WEAR) ? rNode.GetValue(CONTACT_WEAR) : 0.0);
}

/// Point of the surface of contact of a node, in the current configuration
inline array_1d<double, 3> GetSurfacePosition(const Node& rNode)
{
    array_1d<double, 3> result = rNode.Coordinates();
    const double offset = GetOffset(rNode);
    if (offset != 0.0) noalias(result) += offset * rNode.FastGetSolutionStepValue(NORMAL);
    return result;
}

/// Move the coordinates (one node by row) to the surface of contact
template<std::size_t TDim, std::size_t TNumNodes>
void AddOffset(const Geometry<Node>& rGeometry, BoundedMatrix<double, TNumNodes, TDim>& rCoordinates)
{
    for (std::size_t i = 0; i < TNumNodes; ++i) {
        const double offset = GetOffset(rGeometry[i]);
        if (offset == 0.0) continue;
        const array_1d<double, 3>& r_normal = rGeometry[i].FastGetSolutionStepValue(NORMAL);
        for (std::size_t j = 0; j < TDim; ++j) rCoordinates(i, j) += offset * r_normal[j];
    }
}

inline double CalculateMaximumOffset(const ModelPart& rModelPart)
{
    return std::max(0.0, block_for_each<MaxReduction<double>>(rModelPart.Nodes(), [](const Node& rNode) { return std::abs(GetOffset(rNode)); }));
}

} // namespace Kratos::ContactOffsetUtilities
