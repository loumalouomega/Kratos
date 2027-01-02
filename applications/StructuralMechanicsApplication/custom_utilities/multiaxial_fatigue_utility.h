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
#include <functional>
#include <string>
#include <vector>

// Project includes
#include "includes/model_part.h"

// Application includes
#include "custom_utilities/element_results_utilities.h"
#include "custom_utilities/fatigue_damage_model.h"

namespace Kratos
{

/**
 * @class MultiaxialFatigueCriterion
 * @ingroup StructuralMechanicsApplication
 * @brief Fatigue of a point with any history of the stress tensor
 * @details f and t are "tension_fatigue_limit" and "torsion_fatigue_limit", for loads that are completely reversed. "criterion" is one of these:
 *
 * - "dang_van": largest value in time of tau(t) + a p(t) <= t, where p is the mean stress, and tau is a norm of the deviator measured from the center of the smallest sphere that encloses its path. With "shear_measure" : "hypersphere" it is sqrt(J2), with
 *   a = (t - f / sqrt(3)) / (f / 3), and with "tresca" it is the largest shear stress, with a = (t - f / 2) / (f / 3)
 * - "crossland": R + a max p <= t, where R is the radius of the sphere, and a is the one of "hypersphere"
 * - "matake": ta + a max sn <= t in the plane with the largest shear amplitude ta, where sn is the normal stress and a = 2 t / f - 1
 * - "findley": largest value of ta + a max sn <= t sqrt(1 + a^2) in all the planes, with a = (2 - f / t) / (2 sqrt(f / t - 1))
 * - "fatemi_socie": in each plane, with the amplitude of the shear strain ga of each cycle and its largest normal stress sn,
 *       ga (1 + k sn / sy) = tf / G (2 N)^b + gf (2 N)^c
 *   with the parameters of "strain_life_settings"
 *
 * The shear amplitude in a plane is the radius of the smallest circle that encloses the path of the shear vector. Then there is not any counting of cycles, and the result is the fatigue index: the left side of the criterion divided by the
 * right one. It is smaller than 1 without failure.
 *
 * With "damage_settings", which are the ones of FatigueDamageModel, "matake" and "findley" also calculate the damage of histories with variable amplitude. In each plane, the shear stress is projected in both directions of the smallest rectangle that
 * encloses its path, and its cycles are counted with the rainflow method. Each one has the equivalent amplitude (ta + a max sn) f / L, where L is the right side of the criterion, which is the amplitude of an uniaxial reversed load. The result is
 * the plane and the direction with the largest sum of the damage, or the plane with the largest shear amplitude with "matake". "fatemi_socie" always does this, with the shear strain. With the constant a = 0 (f = 2 t) an uniaxial load has the same damage as FatigueAnalysisUtility without correction of the mean stress.
 *
 * References: K. Dang Van, in Biaxial/Multiaxial Fatigue and Fracture / High-Cycle Metal Fatigue, CISM 392, 1999; A. Fatemi, D.F. Socie, A critical plane approach to multiaxial fatigue damage including out-of-phase loading, Fatigue Fract. Engng.
 * Mater. Struct. 11(3), 1988; D.F. Socie, G.B. Marquis, Multiaxial Fatigue, SAE, 2000.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) MultiaxialFatigueCriterion
{
public:
    using TensorType = ElementResultsUtilities::SymmetricTensorType; /// xx, yy, zz, xy, yz, xz. The strains have engineering shear components

    struct Result
    {
        double Index = 0.0;
        double Damage = 0.0;
        array_1d<double, 3> Normal = ZeroVector(3); /// Zero in the criteria without planes
    };

    explicit MultiaxialFatigueCriterion(Parameters ThisParameters);

    static Parameters GetDefaultParameters();

    /// The strains are only used with "fatemi_socie"
    Result Calculate(
        const std::vector<TensorType>& rStresses,
        const std::vector<TensorType>& rStrains) const;

    /// A number that is never smaller than the index, without any search
    double CalculateUpperBound(const std::vector<TensorType>& rStresses) const;

    bool UsesStrains() const { return mType == Type::FatemiSocie; }

    bool CalculatesDamage() const { return mCalculateDamage; }

private:
    enum class Type {DangVan, Crossland, Matake, Findley, FatemiSocie};

    Type mType;
    bool mUseTresca = false, mCalculateDamage = false, mRepeatHistory = false;
    double mTensionLimit = 1.0, mFactor = 0.0, mLimit = 1.0, mMinimumRange = 0.0, mPlaneStep = 10.0, mAngularTolerance = 0.1;
    std::vector<FatigueDamageModel> mDamageModel; /// One or none
    double mShearModulus = 1.0, mYieldStress = 1.0, mNormalFactor = 0.0, mStrengthCoefficient = 1.0, mStrengthExponent = 0.0, mDuctilityCoefficient = 0.0, mDuctilityExponent = 0.0;

    using PlaneVectorType = std::array<double, 2>;

    /// Stress or strain vectors of the history in a plane
    struct PlaneHistory
    {
        std::vector<PlaneVectorType> Shear;
        std::vector<double> NormalStress;
    };

    void CalculatePlaneHistory(
        const std::vector<TensorType>& rStresses,
        const std::vector<TensorType>& rStrains,
        const array_1d<double, 3>& rNormal,
        PlaneHistory& rHistory) const;

    /// The plane with the largest value of a function
    array_1d<double, 3> FindPlane(const std::function<double(const array_1d<double, 3>&)>& rFunction) const;

    double CalculatePlaneDamage(const PlaneHistory& rHistory) const;

    double CalculateStrainLife(const double Amplitude) const;
};

/**
 * @class MultiaxialFatigueUtility
 * @ingroup StructuralMechanicsApplication
 * @brief MultiaxialFatigueCriterion in the integration points of the elements of a model part
 * @details The tensors of all the steps are stored. There are two ways to give them: Update, at the end of each step of an analysis, or Update after each unit load case, and then SetCombinations with a matrix whose rows are the times and whose
 * columns are the factors of the cases.
 *
 * With "only_worst_point" the points whose upper bound of the index is smaller than the largest index are not calculated. They keep the bound in the results.
 *
 * The results are the not historical values FATIGUE_INDEX, FATIGUE_DAMAGE, FATIGUE_LIFE and FATIGUE_PLANE_NORMAL of the elements, with the ones of their worst point.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) MultiaxialFatigueUtility
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(MultiaxialFatigueUtility);

    using TensorType = MultiaxialFatigueCriterion::TensorType;

    struct Summary
    {
        double Value = 0.0;             /// The damage if the criterion calculates it, or the index
        std::size_t ElementId = 0;
        std::size_t EvaluatedPoints = 0;
    };

    MultiaxialFatigueUtility(
        ModelPart& rModelPart,
        Parameters ThisParameters);

    static Parameters GetDefaultParameters();

    void Update();

    void SetCombinations(const Matrix& rFactors) { mFactors = rFactors; }

    Summary Calculate();

private:
    ModelPart& mrModelPart;
    MultiaxialFatigueCriterion mCriterion;
    bool mOnlyWorstPoint;
    std::vector<std::size_t> mOffsets;                      /// First point of each element
    std::vector<std::vector<TensorType>> mStresses, mStrains; /// For each step or case
    Matrix mFactors;

    void GetHistory(
        const std::vector<std::vector<TensorType>>& rCases,
        const std::size_t Index,
        std::vector<TensorType>& rHistory) const;
};

} // namespace Kratos
