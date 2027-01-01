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
#include "custom_constitutive/fiber_section_constitutive_law.h"
#include "custom_utilities/concrete_section_design.h"

namespace Kratos
{

/**
 * @class ConcreteSectionInteraction
 * @ingroup StructuralMechanicsApplication
 * @brief Surface of the limit states of a beam section of reinforced concrete of any shape, under an axial force and two bending moments
 * @details The section is a FiberSection, and the materials and limits of the strains are the ones of ConcreteSectionDesign, where the covers are not used. The limit states have two parameters: the angle of
 * the direction of the curvature, and the coordinate of ConcreteSectionDesign::CalculateLimitStrains from the pure tension to the pure compression. The height of the section in each direction uses the corners
 * of the patches, not the centres of the fibres.
 *
 * The forces are N (tension is positive), My = sum(s z A) and Mz = -sum(s y A), like in FiberSectionConstitutiveLaw.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) ConcreteSectionInteraction
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(ConcreteSectionInteraction);

    using ForcesType = array_1d<double, 3>;

    struct Utilisation
    {
        double Value = 0.0;         /// |C - C0| / |C_Rd - C0|. Without meaning if the permanent load is outside
        bool IsInside = true;       /// The permanent load
        double Angle = 0.0;         /// Degrees, from the axis y to the compressed side
    };

    /**
     * @param Settings "section" (see FiberSection), "steel_properties_ids" with the identifiers of the bars, "materials" (see ConcreteSectionDesign) and "number_of_angles"
     */
    ConcreteSectionInteraction(
        Parameters Settings,
        const ConcreteSectionDesign::LimitState State);

    static Parameters GetDefaultParameters();

    /// Forces of a limit state. The angle is in radians, and the coordinate goes from 0 to 1
    ForcesType CalculateForces(
        const double Angle,
        const double Coordinate) const;

    /// Part of the resistance that a load uses in the straight path from the permanent load
    Utilisation CalculateUtilisation(
        const ForcesType& rPermanentLoad,
        const ForcesType& rLoad,
        const bool Refine = true) const;

private:
    struct Fiber { double Y, Z, Area; };

    ConcreteSectionDesign mMaterials;
    std::vector<Fiber> mConcrete, mSteel;
    std::vector<array_1d<double, 2>> mCorners;
    std::vector<double> mAngles;
    std::vector<ForcesType> mSurface;       /// For each angle, all the coordinates
    ForcesType mScale;
};

} // namespace Kratos
