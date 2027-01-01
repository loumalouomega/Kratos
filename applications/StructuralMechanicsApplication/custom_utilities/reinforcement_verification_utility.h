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
#include "custom_utilities/reinforcement_design_utility.h"

namespace Kratos
{

/**
 * @class ReinforcementVerificationUtility
 * @ingroup StructuralMechanicsApplication
 * @brief Margin of shells of reinforced concrete whose steel is known
 * @details Each facet, with its normal at the angle t from the first direction, is a rectangular section with the steel A(t) = Ax cos(t)^2 + Ay sin(t)^2 in each face, as in ReinforcementDesignUtility. Its
 * interaction curve has all the pairs (N, M) of the limit state. The load goes from the permanent one C0 to the one of the combination C in a straight line, and meets the curve in C_Rd:
 *
 *     margin = 1 - max_t |C - C0| / |C_Rd - C0|
 *
 * The margin is 1 if the load is the permanent one, 0 in the limit, and negative outside.
 *
 * The areas are STEEL_AREA_{X,Y}_{TOP,BOTTOM} of the elements, or of their properties.
 *
 * The transverse shear has its own check, with the rules of ReinforcementDesignUtility: the steel that it needs is compared with SHEAR_STEEL_RATIO (zero if it is not given). If it needs
 * steel, the tension of the struts is added to the membrane forces before the margin is calculated, as in the design.
 *
 * The results are not historical values of the elements: REINFORCEMENT_MARGIN, the smallest one of the points and combinations, with its REINFORCEMENT_COMBINATION and REINFORCEMENT_ANGLE, and
 * REINFORCEMENT_STATUS, the codes of all the combinations. If the permanent load is outside of the curve the margin has no meaning, so that load only gives its code.
 *
 * See A. Capra, J.F. Maury, Calcul automatique du ferraillage optimal des plaques ou coques en beton arme, Annales de l'ITBTP 367, 1978, for the facets, and EN 1992-1-1 for the limit states
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) ReinforcementVerificationUtility
    : public ReinforcementDesignUtility
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(ReinforcementVerificationUtility);

    /// Sum of the ones that happen
    enum VerificationStatus : int
    {
        PERMANENT_LOAD_OUTSIDE = 1,     /// The margin is not calculated
        CRUSHING_OF_CONCRETE = 2,       /// Inclined compression in the plane
        SHEAR_STEEL_TOO_SMALL = 4,
        CRUSHING_BY_SHEAR = 8           /// Struts of the transverse shear
    };

    struct Verification
    {
        double Margin = 1.0;            /// Without meaning if the permanent load is outside
        double Angle = 0.0;             /// Degrees, of the facet with the smallest margin
        double ShearSteel = 0.0;        /// The one that the transverse shear needs
        int Code = 0;
    };

    /// With the settings of ReinforcementDesignUtility, always with the facets
    ReinforcementVerificationUtility(
        ModelPart& rModelPart,
        Parameters ThisParameters);

    /// Verification for given forces. The areas are top in X, top in Y, bottom in X and bottom in Y
    Verification Verify(
        const ForcesType& rPermanentForces,
        const ForcesType& rForces,
        const array_1d<double, 4>& rAreas,
        const double ShearSteel,
        const ConcreteSectionDesign& rSection) const;

    Verification Verify(
        const ForcesType& rPermanentForces,
        const ForcesType& rForces,
        const array_1d<double, 4>& rAreas,
        const double ShearSteel,
        const double Thickness) const;

    /// The current forces of the model are the permanent ones
    void SetCurrentPermanentForces();

    /// The permanent forces are a combination of the stored cases
    void SetPermanentForces(const Vector& rFactors);

    void WriteResults() const override;

    /// Forgets the results, the cases and the permanent forces
    void Clear() override;

protected:
    void AddForces(const std::vector<std::vector<ForcesType>>& rForces) override;

private:
    struct ElementVerification
    {
        Verification Values;
        int Combination = -1;
    };

    std::vector<std::vector<ForcesType>> mPermanentForces;
    std::vector<array_1d<double, 4>> mAreas;
    std::vector<double> mShearSteel;
    std::vector<ElementVerification> mVerifications;
};

} // namespace Kratos
