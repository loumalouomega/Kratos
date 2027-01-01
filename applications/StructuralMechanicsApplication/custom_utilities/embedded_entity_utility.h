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
#include "includes/model_part.h"

namespace Kratos
{

/**
 * @class EmbeddedEntityUtility
 * @ingroup StructuralMechanicsApplication
 * @brief Points inside of other elements, for tendons, bars, beams and piles whose meshes do not match the ones of the host
 * @details The hosts can be solids, in 2D or 3D, or shells. In a shell the point is projected on the middle surface, and the distance to it is the eccentricity. The initial coordinates are the ones used.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) EmbeddedEntityUtility
{
public:
    /// The element that has the point
    struct Host
    {
        Element::Pointer pElement = nullptr;
        Vector ShapeFunctions;
        array_1d<double, 3> Eccentricity = ZeroVector(3); /// From the middle surface of the shells to the point
    };

    /// @param Tolerance For the points in the boundary, relative to the size of the element
    /// @param MaximumEccentricity Maximum distance to the middle surface of a shell. With zero, the size of the element
    /// @param AllowMissing If true, the points without an element have a null pointer. Otherwise there is an error
    static std::vector<Host> FindHosts(
        const std::vector<array_1d<double, 3>>& rPoints,
        ModelPart& rHostModelPart,
        const double Tolerance = 1.0e-4,
        const double MaximumEccentricity = 0.0,
        const bool AllowMissing = false);

    /**
     * @brief Ties the nodes of a model part to the host: u = sum N_i (u_i + r_i x e), where the second part only exists in shells
     * @param rEmbeddedModelPart Model part with the nodes. The constraints are added to it
     * @details The hosts cannot have slave nodes of other constraints. The builders give the force of the constraint in the reaction of the tied nodes: the reactions of the fixed nodes of the host do not include it
     * @param KeepRelativeDisplacement If true, the nodes keep the present difference of displacement with the host, for the parts that are installed during the analysis
     * @return The maximum eccentricity
     */
    static double TieNodes(
        ModelPart& rEmbeddedModelPart,
        ModelPart& rHostModelPart,
        const double Tolerance = 1.0e-4,
        const double MaximumEccentricity = 0.0,
        const bool KeepRelativeDisplacement = false);

    /**
     * @brief Activates truss elements with a given stress in the present configuration, which becomes their state without strain
     * @param rModelPart Linear truss elements with two nodes. Their laws are initialised again
     * @param rStresses One value for each element
     */
    static void ActivateTrusses(
        ModelPart& rModelPart,
        const Vector& rStresses);

    /**
     * @brief Finds the solids around the elements EmbeddedBeamInterfaceElement of a model part
     * @details With a radius, the displacement of the solid is the mean of the points of a circle around the beam, or of the points of both sides in 2D. Without it, the one of the axis. The stiffness of the connection with a line of forces decreases
     * without limit if the mesh is refined, so the axis is only valid with host elements of a size similar to the one of the pile. The points out of the model, for example over the surface or at the other side of a plane of symmetry, are ignored,
     * but there must be one.
     */
    static void LinkBeamInterfaces(
        ModelPart& rInterfaceModelPart,
        ModelPart& rHostModelPart,
        const double Radius = 0.0,
        const std::size_t NumberOfPoints = 8,
        const double Tolerance = 1.0e-4);

    /// The elements EmbeddedBeamInterfaceElement start from the present displacements, without forces
    static void ResetBeamInterfaces(ModelPart& rInterfaceModelPart);
};

} // namespace Kratos
