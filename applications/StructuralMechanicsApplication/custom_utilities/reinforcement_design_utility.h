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
#include <map>

// Project includes
#include "containers/array_1d.h"
#include "includes/model_part.h"
#include "custom_utilities/concrete_section_design.h"

namespace Kratos
{

/**
 * @class ReinforcementDesignUtility
 * @ingroup StructuralMechanicsApplication
 * @brief Steel needed by shells of reinforced concrete, in two perpendicular directions of each face, and transverse steel
 * @details Two methods are available:
 *
 * - "facets": Capra and Maury (1978). Each facet, with its normal at the angle t from the first direction, is a rectangular section under N(t) and M(t), see ConcreteSectionDesign, that needs A(t) in each
 *   face. The areas are the ones with the smallest sum that fulfil Ax cos(t)^2 + Ay sin(t)^2 >= A(t) for all the angles.
 * - "sandwich": two external layers take the membrane forces and the moments, each one as a cracked membrane with compression fields (EN 1992-2, Annex LL, and EN 1992-1-1, Annex F).
 *
 * The transverse shear is the one of EN 1992-1-1, 6.2.2 and 6.2.3. If it needs steel, the tension of the strut and tie model is added to the membrane forces.
 *
 * The factors of the codes are input data, with the recommended values by default. The national ones can be others.
 *
 * Signs: tension is positive, and a positive moment gives tension in the top face, the one of the positive normal of the shell.
 *
 * The forces come from SHELL_FORCE_GLOBAL and SHELL_MOMENT_GLOBAL. The shells without transverse shear, like the thin ones, give zero shear, so they get no transverse steel.
 * The results are not historical values of the elements, the largest ones of their points and of all the combinations.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) ReinforcementDesignUtility
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(ReinforcementDesignUtility);

    /// Nx, Ny, Nxy, Mx, My, Mxy, Vx, Vy in the directions of the bars
    using ForcesType = array_1d<double, 8>;

    /// Sum of the ones that happen
    enum Status : int
    {
        POSSIBLE = 0,
        SECTION_TOO_SMALL = 1,      /// The forces are not possible with the largest area of steel
        CONCRETE_CRUSHING = 2,      /// Inclined compression in the plane
        SHEAR_CRUSHING = 4          /// Inclined compression of the transverse shear
    };

    struct Result
    {
        array_1d<double, 4> Areas = ZeroVector(4);      /// Top in X, top in Y, bottom in X, bottom in Y
        double ShearSteel = 0.0;                        /// Area per unit of area of the shell
        int Code = POSSIBLE;
        double Angle = 0.0;                             /// Degrees, of the facet with the largest area
    };

    ReinforcementDesignUtility(
        ModelPart& rModelPart,
        Parameters ThisParameters);

    virtual ~ReinforcementDesignUtility() = default;

    static Parameters GetDefaultParameters();

    /// Design for given forces
    Result Calculate(
        const ForcesType& rForces,
        const ConcreteSectionDesign& rSection) const;

    Result Calculate(
        const ForcesType& rForces,
        const double Thickness) const;

    /// Adds the current forces of the model as a combination
    void AddCurrentForces();

    /// Saves the current forces as a case
    void StoreUnitCase();

    /// Each row has the factors of the cases in a combination
    void AddCombinations(const Matrix& rFactors);

    /// Forces of a stored case. There is one row for each integration point, in the order of the elements
    Matrix GetUnitCase(const std::size_t Index) const;

    /// Adds a combination with other forces, with the rows of GetUnitCase
    void AddForces(const Matrix& rForces);

    /// Sets the results in the elements
    virtual void WriteResults() const;

    /// Forgets the results and the cases
    virtual void Clear();

protected:
    struct ElementResult
    {
        Result Values;
        int Combination = -1;
        double LargestSum = -1.0;
    };

    ModelPart& mrModelPart;
    Parameters mSectionSettings;
    ConcreteSectionDesign::LimitState mState;
    bool mIsSandwich, mOnlyPrincipalShear;
    array_1d<double, 3> mAxis, mSecondAxis;
    std::vector<array_1d<double, 2>> mDirections;       /// Cosine and sine
    double mMinimumRatio, mCrackedFactor;
    double mShearStrength, mCharacteristicStrength, mMegapascal, mMillimetre;
    double mShearFactor, mAxialFactor, mMinimumShearFactor, mStrutFactor, mLeverArmFactor, mMinimumCotangent, mMaximumCotangent;
    bool mCheckShear;

    std::map<double, ConcreteSectionDesign> mSections;  /// By thickness
    std::vector<std::vector<std::vector<ForcesType>>> mCases;
    std::vector<ElementResult> mResults;
    int mNumberOfCombinations = 0;

    std::vector<std::vector<ForcesType>> GetCurrentForces() const;

    /// Adds the forces of a combination in all the points
    virtual void AddForces(
        const std::vector<std::vector<ForcesType>>& rForces);

    /// If the membrane forces crush the concrete between the cracks
    bool IsConcreteCrushed(
        const ForcesType& rForces,
        const ConcreteSectionDesign& rSection) const;

    double GetThickness(const Element& rElement) const;

    /// Smallest Ax + Ay with Ax cos^2 + Ay sin^2 >= A in all the directions
    array_1d<double, 2> CombineFacets(const std::vector<double>& rAreas) const;

    void CalculateFacets(
        const ForcesType& rForces,
        const ConcreteSectionDesign& rSection,
        Result& rResult) const;

    void CalculateSandwich(
        const ForcesType& rForces,
        const ConcreteSectionDesign& rSection,
        Result& rResult) const;

    /**
     * @brief Transverse steel, with the longitudinal one of the result
     * @param rForces If transverse steel is needed, the tension that the struts need in the direction of the shear is added
     * @return If the forces changed
     */
    bool AddShear(
        ForcesType& rForces,
        const ConcreteSectionDesign& rSection,
        Result& rResult) const;

    /// Gives the cotangent of the struts, or zero without need of steel
    double CalculateShear(
        const double Shear,
        const double AxialForce,
        const double LongitudinalRatio,
        const ConcreteSectionDesign& rSection,
        Result& rResult) const;
};

} // namespace Kratos
