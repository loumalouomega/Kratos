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

// Application includes
#include "custom_utilities/free_field_motion.h"

namespace Kratos
{

/**
 * @class AbsorbingBoundaryUtility
 * @ingroup StructuralMechanicsApplication
 * @brief Operations with the AbsorbingBoundaryCondition of a model part
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) AbsorbingBoundaryUtility
{
public:
    /**
     * @brief Creates an absorbing condition over each condition of the boundary, which can be of any type
     * @details They are added to the boundary. Each one has the properties of the element behind it
     * @param pProperties If it is not null, the properties of all of them
     * @return The number of new conditions
     */
    static std::size_t CreateConditions(
        ModelPart& rBoundary,
        ModelPart& rDomain,
        Properties::Pointer pProperties = nullptr);

    /// The motion of the ground without the structure in an instant
    static void SetFreeField(
        ModelPart& rBoundary,
        const FreeFieldMotion& rMotion,
        const double Time);

    /**
     * @brief Changes the fixed displacements of the boundary into the forces of their reactions, at the end of a static stage
     * @details The springs work from the current displacement. The nodes that are also in the other model parts keep their supports
     * @param rKeep For example, the plane of a 2D model or an axis of symmetry
     */
    static void ReleaseSupports(
        ModelPart& rBoundary,
        const std::vector<ModelPart*>& rKeep = {});
};

/**
 * @class DomainReductionUtility
 * @ingroup StructuralMechanicsApplication
 * @brief Seismic input in a layer of elements around the structure
 * @details The displacement inside of the layer is the total one, and outside it is the one with respect to the motion without the structure. With the nodes b in the inner boundary of the layer and the other ones e,
 *
 *     P_b = - M_be u0_e'' - C_be u0_e' - K_be u0_e,      P_e = M_eb u0_b'' + C_eb u0_b' + K_eb u0_b
 *
 * So without structure there is no motion outside. The layer must be elastic, and its matrices are calculated once.
 *
 * Reference: J. Bielak, K. Loukakis, Y. Hisada, C. Yoshimura, Domain reduction method for three-dimensional earthquake modeling in localized regions, Part I: Theory, Bull. Seismol. Soc. Am. 93(2), 2003.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) DomainReductionUtility
{
public:
    /**
     * @param rInterior The elements inside of the layer. Their nodes that are also in the layer are b
     * @param rLoads The model part where a point load condition is created for each node of the layer
     * @param UseLumpedMass For the explicit schemes
     */
    DomainReductionUtility(
        ModelPart& rLayer,
        ModelPart& rInterior,
        ModelPart& rLoads,
        const bool UseLumpedMass = false);

    /// Calculates the forces in an instant
    void Apply(
        const FreeFieldMotion& rMotion,
        const double Time);

private:
    struct ElementData
    {
        std::vector<std::size_t> Nodes; /// Positions in mConditions
        Matrix Stiffness, Damping, Mass;
    };

    std::size_t mDimension;
    std::vector<ElementData> mElements;
    std::vector<char> mIsInner;
    std::vector<Condition::Pointer> mConditions;
};

} // namespace Kratos
