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
#include <functional>
#include <vector>

// Project includes
#include "includes/model_part.h"

namespace Kratos
{

/**
 * @class JunctionUtility
 * @ingroup StructuralMechanicsApplication
 * @brief Junctions between solids, shells and beams, which transfer the forces without additional stresses
 * @details The conditions are integrals in the section, and not the same motion of the nodes, so the section can have its warping and the contraction of Poisson.
 *
 * - Solid or shell with a beam: the beam has the mean motion of the section S, whose centroid is G, and x is the distance to it:
 *       U = 1/A int_S u dS,     Theta = I^-1 int_S x (cross) u dS,     I = int_S (|x|^2 1 - x (out) x) dS
 *   In the edge of a shell with the thickness t, S is the edge with its thickness, and it has the rotations r of the shell:
 *       int_S x (cross) u dS = int_L t x (cross) u + t^3/12 (r - n (n . r)) ds
 * - Solid with a shell, whose middle surface is z = 0: int_S l . (u_solid - u - z r (cross) n) dS = 0, with l = l_1(s) + z l_2(s), where l_2 is tangent to the shell. The functions of s are the dual ones of B.I. Wohlmuth, A mortar
 *   finite element method using dual spaces for the Lagrange multiplier, SIAM Journal on Numerical Analysis 38, 2000, so each node of the edge has its own equations. The rotation of the shell around its normal is free.
 *
 * In all of them the nodes of the beam or of the shell are the slaves. For large rotations Update has to be called before each step: the constraints are linear in the increments from the current configuration.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) JunctionUtility
{
public:
    ///@name Type Definitions
    ///@{

    KRATOS_CLASS_POINTER_DEFINITION(JunctionUtility);

    using IndexType = std::size_t;

    using GeometryType = Geometry<Node>;

    ///@}
    ///@name Life Cycle
    ///@{

    /// @param rConstraintModelPart The model part of the new constraints
    explicit JunctionUtility(ModelPart& rConstraintModelPart) : mrModelPart(rConstraintModelPart) {}

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief Joins a node of a beam to a section
     * @param rBeamNode The node, which does not have to be in the centroid
     * @param rSectionModelPart The nodes of the section
     * @param rHostModelPart The elements of the section. With solids, it has the faces with all their nodes in the section. With shells it has the elements with all their nodes in the section, for example the area of a slab over a
     * column, and if there are none, the edges
     * @return The area and the coordinates of the centroid
     */
    array_1d<double, 4> JoinBeam(
        Node& rBeamNode,
        const ModelPart& rSectionModelPart,
        ModelPart& rHostModelPart);

    /**
     * @brief Joins the edge of a shell to a solid
     * @param rEdgeModelPart The nodes of the edge
     * @param rShellModelPart The elements of the shell
     * @param rSolidModelPart The elements of the solid, whose mesh does not have to match. It must contain the section of the shell
     * @param NumberOfDivisions Parts of each side of the edge and of the thickness for the integrals, with four points in each one
     * @param Tolerance For the points that are not in the solid, relative to the size of its elements
     */
    void JoinShellToSolid(
        const ModelPart& rEdgeModelPart,
        ModelPart& rShellModelPart,
        ModelPart& rSolidModelPart,
        const IndexType NumberOfDivisions = 4,
        const double Tolerance = 1.0e-4);

    /// Calculates the constraints in the current configuration, for the increments of the next step
    void Update();

    ///@}

private:
    ///@name Type Definitions
    ///@{

    using DofsVectorType = MasterSlaveConstraint::DofPointerVectorType;

    struct Junction
    {
        MasterSlaveConstraint::Pointer pConstraint;
        DofsVectorType Masters, Slaves;
        std::function<Matrix()> CalculateRelation;
    };

    ///@}
    ///@name Member Variables
    ///@{

    ModelPart& mrModelPart;
    std::vector<Junction> mJunctions;

    ///@}
    ///@name Private Operations
    ///@{

    void AddJunction(
        const DofsVectorType& rMasters,
        const DofsVectorType& rSlaves,
        std::function<Matrix()> CalculateRelation);

    ///@}
};

} // namespace Kratos
