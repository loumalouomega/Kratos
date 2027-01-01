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
#include <array>
#include <vector>

// Project includes
#include "includes/define.h"
#include "includes/kratos_parameters.h"

namespace Kratos
{

/**
 * @class ConcreteSectionDesign
 * @ingroup StructuralMechanicsApplication
 * @brief Smallest steel of a rectangular section of reinforced concrete, one unit wide, with one layer of bars near each face, under an axial force and a bending moment
 * @details The strains are linear in the thickness. All the states of strain that reach a limit of a material form a family with only one parameter. For each one of them the two equations of equilibrium
 * give the areas of the two layers, and the solution is the state with positive areas and the smallest sum. It is valid for any combination of tension, compression and bending, without a list of cases.
 *
 * Ultimate state: concrete with the parabola and the constant part, without tension, and steel with two straight lines (EN 1992-1-1, 3.1.7 and 3.2.7). Service state: cracked section with elastic materials and
 * limits of the stresses (7.2).
 *
 * Signs: tension is positive, and a positive moment gives tension in the top face, the one of z > 0. The areas are per unit of width.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) ConcreteSectionDesign
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(ConcreteSectionDesign);

    enum class LimitState { Ultimate, Service };

    struct Result
    {
        double Top = 0.0;
        double Bottom = 0.0;
        bool IsPossible = true;
    };

    ConcreteSectionDesign(
        Parameters Settings,
        const double Thickness,
        const LimitState State);

    static Parameters GetDefaultParameters();

    /// Smallest areas of the two layers. Without solution under the largest area, IsPossible is false and the areas are the ones of the limit
    Result Calculate(
        const double AxialForce,
        const double Moment) const;

    /// True if the section without steel resists the forces
    bool IsInsideConcreteDomain(
        const double AxialForce,
        const double Moment) const;

    /// Largest force and moment for given areas. Each row has N, M and the strains of the top and bottom faces, along the closed curve of the limit states
    Matrix CalculateInteractionCurve(
        const double TopArea,
        const double BottomArea) const;

    double ConcreteStress(const double Strain) const;
    double SteelStress(const double Strain) const;

    /// Distance between the two layers
    double LeverArm() const { return mTopPosition - mBottomPosition; }
    double TopPosition() const { return mTopPosition; }
    double BottomPosition() const { return mBottomPosition; }
    double Thickness() const { return mThickness; }
    double MaximumArea() const { return mMaximumArea; }
    double DesignConcreteStrength() const { return mConcreteStrength; }
    double DesignSteelStrength() const { return mYieldStress; }

private:
    /// Resultants of a state
    struct StateData
    {
        double TopStrain, BottomStrain;         /// In the faces
        double ConcreteForce, ConcreteMoment;
        double TopStress, BottomStress;         /// In the steel
        bool IsAllowed;
    };

    double mThickness, mTopPosition, mBottomPosition;
    LimitState mState;
    double mConcreteStrength;       /// Design value, or limit of the stress in service
    double mPeakStrain;             /// Strain of the largest stress
    double mUltimateStrain;
    double mExponent;
    double mYieldStress, mSteelModulus, mHardeningModulus, mSteelLimitStrain;
    double mMaximumArea;
    double mMaximumNeutralAxisRatio;
    std::vector<StateData> mStates; /// Closed curve

    /// State of a position of the closed curve: [0, 1] with the largest compression in the bottom face, [2, 3] with it in the top one
    StateData CalculateState(const double Coordinate) const;

    /// Forces that the top and bottom steel need in a state
    std::array<double, 2> CalculateLayerForces(
        const StateData& rState,
        const double AxialForce,
        const double Moment) const;

    /// Areas that balance the forces in a state. False if they are negative
    bool CalculateAreas(
        const StateData& rState,
        const double AxialForce,
        const double Moment,
        double& rTop,
        double& rBottom) const;
};

} // namespace Kratos
