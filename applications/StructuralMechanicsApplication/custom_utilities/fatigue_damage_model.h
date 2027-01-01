// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//

#pragma once

// System includes
#include <limits>
#include <vector>

// Project includes
#include "includes/kratos_parameters.h"

// Application includes
#include "custom_utilities/rainflow_counter.h"

namespace Kratos
{

/**
 * @class FatigueDamageModel
 * @ingroup StructuralMechanicsApplication
 * @brief Number of cycles to failure and accumulated damage of the cycles of a uniaxial history
 * @details The curve, "curve_type", is one of these:
 *
 * - "basquin": N = A S^(-b). "coefficients" and "exponents" can have several values, for a curve with several slopes. N is then the largest of them, because the
 *   curves have smaller slopes in the long lives.
 * - "table": pairs [S, N], with linear interpolation of the logarithms. Below the smallest S there is not damage, and above the largest one the last slope goes on.
 * - "strain_life", of Coffin and Manson: strain amplitude = (sf / E) (2 N)^b + ef (2 N)^c
 *
 * S is the range or the amplitude of the stress ("curve_variable"). Below "fatigue_limit" there is not damage. The limit has the same kind of value as S.
 *
 * The correction of the mean stress sm, "mean_correction", is "none", "goodman", sa / (1 - sm / Su), "gerber", sa / (1 - (sm / Su)^2), "morrow", sa / (1 - sm / sf), or
 * "smith_watson_topper", sqrt(smax sa). The first three do not take a compressive mean as a benefit. In the strain life curve, Morrow subtracts sm from sf and
 * Smith, Watson and Topper use smax ea = sf^2 / E (2 N)^(2 b) + sf ef (2 N)^(b + c).
 *
 * With "strain_life" the history can be an elastic stress or a strain ("history_type"). The stress and the strain in the notch are in the cyclic curve e = s / E + (s / K)^(1 / n),
 * and doubled in the ranges. The elastic stresses are corrected with the rule of Neuber, "notch_factor"^2 S^2 / E = s e. The largest stress of the cycle is the one of its
 * largest value in the curve. This is exact in constant amplitude, but for the cycles inside other ones it is an approximation.
 *
 * The damage, "accumulation", is "linear", of Miner, or "chaboche", J. L. Chaboche, P. M. Lesne, Fatigue Fract. Eng. Mater. Struct. 11 (1988) 1-17:
 *
 *     dD = [1 - (1 - D)^(beta + 1)]^alpha [ sa / (M (1 - D)) ]^beta dn,    1 - alpha = a (sa - sl) / (Su - smax)
 *
 * In this one the order of the cycles matters: the large cycles do more damage at the beginning.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) FatigueDamageModel
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(FatigueDamageModel);

    using Cycle = RainflowCounter::Cycle;

    explicit FatigueDamageModel(Parameters ThisParameters);

    static Parameters GetDefaultParameters();

    /// It is infinite without damage
    double CalculateCyclesToFailure(
        const double Minimum,
        const double Maximum) const;

    /// Adds a cycle to the damage of a point. The state is the value that must be stored, and it is one in the failure
    void AddCycle(const Cycle& rCycle, double& rState) const;

    /// Damage from the state
    double CalculateDamage(const double State) const;

private:
    enum class CurveType {Basquin, Table, StrainLife};
    enum class MeanCorrection {None, Goodman, Gerber, Morrow, SmithWatsonTopper};

    CurveType mCurveType;
    MeanCorrection mMeanCorrection;
    bool mUseRange;
    bool mIsStrainHistory;
    bool mIsChaboche;
    double mFatigueLimit;
    std::vector<double> mCoefficients;
    std::vector<double> mExponents;
    std::vector<std::pair<double, double>> mTable;      /// Logarithms of S and N, with S in order
    double mUltimateStress;
    double mStrengthCoefficient;
    double mStrengthExponent;
    double mDuctilityCoefficient;
    double mDuctilityExponent;
    double mYoungModulus;
    double mNotchFactor;
    double mCyclicStrength;
    double mCyclicExponent;
    double mChabocheA;
    double mChabocheBeta;

    double CalculateStrainLifeCycles(
        const double Minimum,
        const double Maximum) const;

    /// Stress in the cyclic curve, with Factor 1, or in the curve of the ranges, with Factor 2. Value is the strain or the elastic stress without the notch factor
    double CalculateNotchStress(
        const double Value,
        const double Factor) const;

    double CalculateCyclicStrain(
        const double Stress,
        const double Factor) const;

}; // Class FatigueDamageModel

} // namespace Kratos
