// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//

// System includes
#include <algorithm>
#include <cmath>

// Application includes
#include "custom_utilities/fatigue_damage_model.h"

namespace Kratos
{

namespace
{

/// Root of an increasing function, with Newton and bisection. rFunction gives the value and the derivative
template<class TFunction>
double SolveIncreasingFunction(
    const TFunction& rFunction,
    double Lower,
    double Upper,
    double Value)
{
    for (std::size_t i = 0; i < 200; ++i) {
        const auto [residual, derivative] = rFunction(Value);
        if (residual == 0.0) return Value;
        if (residual > 0.0) Upper = Value;
        else Lower = Value;
        double next = Value - residual / derivative;
        if (!(next > Lower && next < Upper)) next = 0.5 * (Lower + Upper);
        if (std::abs(next - Value) <= 1.0e-14 * std::abs(next)) return next;
        Value = next;
    }
    return Value;
}

} // namespace

/***********************************************************************************/
/***********************************************************************************/

Parameters FatigueDamageModel::GetDefaultParameters()
{
    return Parameters(R"({
        "curve_type"                     : "basquin",
        "curve_variable"                 : "range",
        "coefficients"                   : [],
        "exponents"                      : [],
        "table"                          : [],
        "fatigue_limit"                  : 0.0,
        "mean_correction"                : "none",
        "ultimate_stress"                : 0.0,
        "history_type"                   : "stress",
        "young_modulus"                  : 0.0,
        "fatigue_strength_coefficient"   : 0.0,
        "fatigue_strength_exponent"      : 0.0,
        "fatigue_ductility_coefficient"  : 0.0,
        "fatigue_ductility_exponent"     : 0.0,
        "notch_factor"                   : 1.0,
        "cyclic_strength_coefficient"    : 0.0,
        "cyclic_hardening_exponent"      : 0.0,
        "accumulation"                   : "linear",
        "chaboche_a"                     : 0.1,
        "chaboche_beta"                  : 2.0
    })");
}

/***********************************************************************************/
/***********************************************************************************/

FatigueDamageModel::FatigueDamageModel(Parameters ThisParameters)
{
    KRATOS_TRY

    ThisParameters.ValidateAndAssignDefaults(GetDefaultParameters());
    const auto choose = [&ThisParameters](const std::string& rName, const std::vector<std::string>& rOptions) {
        const std::string option = ThisParameters[rName].GetString();
        const auto it = std::find(rOptions.begin(), rOptions.end(), option);
        KRATOS_ERROR_IF(it == rOptions.end()) << "\"" << option << "\" is not an option of \"" << rName << "\". The options are: " << rOptions << std::endl;
        return static_cast<std::size_t>(it - rOptions.begin());
    };
    const auto get_positive = [&ThisParameters](const std::string& rName) {
        const double value = ThisParameters[rName].GetDouble();
        KRATOS_ERROR_IF_NOT(value > 0.0) << "\"" << rName << "\" must be positive." << std::endl;
        return value;
    };
    const auto get_negative = [&ThisParameters](const std::string& rName) {
        const double value = ThisParameters[rName].GetDouble();
        KRATOS_ERROR_IF_NOT(value < 0.0) << "\"" << rName << "\" must be negative." << std::endl;
        return value;
    };

    mCurveType = static_cast<CurveType>(choose("curve_type", {"basquin", "table", "strain_life"}));
    mMeanCorrection = static_cast<MeanCorrection>(choose("mean_correction", {"none", "goodman", "gerber", "morrow", "smith_watson_topper"}));
    mUseRange = choose("curve_variable", {"range", "amplitude"}) == 0;
    mIsStrainHistory = choose("history_type", {"stress", "strain"}) == 1;
    mIsChaboche = choose("accumulation", {"linear", "chaboche"}) == 1;
    mFatigueLimit = ThisParameters["fatigue_limit"].GetDouble();
    KRATOS_ERROR_IF(mIsStrainHistory && mCurveType != CurveType::StrainLife) << "A history of strains needs the curve \"strain_life\"." << std::endl;

    if (mCurveType == CurveType::Basquin) {
        const Vector coefficients = ThisParameters["coefficients"].GetVector(), exponents = ThisParameters["exponents"].GetVector();
        KRATOS_ERROR_IF(coefficients.size() == 0 || coefficients.size() != exponents.size()) << "\"coefficients\" and \"exponents\" must have the same number of values, at least one." << std::endl;
        mCoefficients.assign(coefficients.begin(), coefficients.end());
        mExponents.assign(exponents.begin(), exponents.end());
        for (std::size_t i = 0; i < mCoefficients.size(); ++i) {
            KRATOS_ERROR_IF_NOT(mCoefficients[i] > 0.0 && mExponents[i] > 0.0) << "\"coefficients\" and \"exponents\" must be positive." << std::endl;
        }
    } else if (mCurveType == CurveType::Table) {
        const Matrix table = ThisParameters["table"].size() > 0 ? ThisParameters["table"].GetMatrix() : Matrix(0, 0);
        KRATOS_ERROR_IF(table.size1() < 2 || table.size2() != 2) << "\"table\" must have at least two pairs [S, N]." << std::endl;
        for (std::size_t i = 0; i < table.size1(); ++i) {
            KRATOS_ERROR_IF_NOT(table(i, 0) > 0.0 && table(i, 1) > 0.0) << "The values of \"table\" must be positive." << std::endl;
            mTable.push_back({std::log(table(i, 0)), std::log(table(i, 1))});
        }
        std::sort(mTable.begin(), mTable.end());
        for (std::size_t i = 1; i < mTable.size(); ++i) {
            KRATOS_ERROR_IF(mTable[i].first == mTable[i - 1].first || mTable[i].second >= mTable[i - 1].second) << "In \"table\" the number of cycles must decrease when S increases." << std::endl;
        }
    } else {
        mYoungModulus = get_positive("young_modulus");
        mStrengthCoefficient = get_positive("fatigue_strength_coefficient");
        mStrengthExponent = get_negative("fatigue_strength_exponent");
        mDuctilityCoefficient = get_positive("fatigue_ductility_coefficient");
        mDuctilityExponent = get_negative("fatigue_ductility_exponent");
        mCyclicStrength = get_positive("cyclic_strength_coefficient");
        mCyclicExponent = get_positive("cyclic_hardening_exponent");
        KRATOS_ERROR_IF(mMeanCorrection == MeanCorrection::Goodman || mMeanCorrection == MeanCorrection::Gerber) << "The curve \"strain_life\" has the corrections \"morrow\" and \"smith_watson_topper\"." << std::endl;
    }
    mNotchFactor = get_positive("notch_factor");
    KRATOS_ERROR_IF(mNotchFactor != 1.0 && mIsStrainHistory) << "\"notch_factor\" is for a history of elastic stresses." << std::endl;
    if (mMeanCorrection == MeanCorrection::Goodman || mMeanCorrection == MeanCorrection::Gerber || mIsChaboche) mUltimateStress = get_positive("ultimate_stress");
    if (mMeanCorrection == MeanCorrection::Morrow) mStrengthCoefficient = get_positive("fatigue_strength_coefficient");
    if (mIsChaboche) {
        KRATOS_ERROR_IF(mIsStrainHistory) << "The accumulation \"chaboche\" needs a history of stresses." << std::endl;
        mChabocheA = get_positive("chaboche_a");
        mChabocheBeta = get_positive("chaboche_beta");
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

double FatigueDamageModel::CalculateCyclesToFailure(
    const double Minimum,
    const double Maximum) const
{
    constexpr double infinity = std::numeric_limits<double>::infinity();
    double amplitude = 0.5 * (Maximum - Minimum);
    if (amplitude <= 0.0) return infinity;
    if (mCurveType == CurveType::StrainLife) {
        return (mUseRange ? 2.0 * amplitude : amplitude) <= mFatigueLimit ? infinity : CalculateStrainLifeCycles(Minimum, Maximum);
    }

    // In these curves the factor of the notch multiplies the stress
    amplitude *= mNotchFactor;
    const double mean = 0.5 * mNotchFactor * (Maximum + Minimum);
    const double tensile_mean = std::max(mean, 0.0);
    double reduction = 1.0;
    switch (mMeanCorrection) {
        case MeanCorrection::None: break;
        case MeanCorrection::Goodman: reduction = 1.0 - tensile_mean / mUltimateStress; break;
        case MeanCorrection::Gerber: reduction = 1.0 - std::pow(tensile_mean / mUltimateStress, 2); break;
        case MeanCorrection::Morrow: reduction = 1.0 - tensile_mean / mStrengthCoefficient; break;
        case MeanCorrection::SmithWatsonTopper:
            if (mean + amplitude <= 0.0) return infinity;
            amplitude = std::sqrt((mean + amplitude) * amplitude);
            break;
    }
    // The mean stress is the resistance
    if (reduction <= 0.0) return 0.0;
    const double value = (mUseRange ? 2.0 : 1.0) * amplitude / reduction;
    if (value <= mFatigueLimit) return infinity;

    if (mCurveType == CurveType::Basquin) {
        double cycles = 0.0;
        for (std::size_t i = 0; i < mCoefficients.size(); ++i) cycles = std::max(cycles, mCoefficients[i] * std::pow(value, -mExponents[i]));
        return cycles;
    }
    const double logarithm = std::log(value);
    if (logarithm < mTable.front().first) return infinity;
    std::size_t i = 1;
    while (i + 1 < mTable.size() && logarithm > mTable[i].first) ++i;
    const double slope = (mTable[i].second - mTable[i - 1].second) / (mTable[i].first - mTable[i - 1].first);
    return std::exp(mTable[i - 1].second + slope * (logarithm - mTable[i - 1].first));
}

/***********************************************************************************/
/***********************************************************************************/

double FatigueDamageModel::CalculateCyclicStrain(
    const double Stress,
    const double Factor) const
{
    return Stress / mYoungModulus + Factor * std::pow(Stress / (Factor * mCyclicStrength), 1.0 / mCyclicExponent);
}

/***********************************************************************************/
/***********************************************************************************/

double FatigueDamageModel::CalculateNotchStress(
    const double Value,
    const double Factor) const
{
    if (Value == 0.0) return 0.0;
    const double value = std::abs(Value);
    const double elastic_stress = mIsStrainHistory ? mYoungModulus * value : mNotchFactor * value;
    const double stress = SolveIncreasingFunction([&](const double Stress) {
        const double strain = CalculateCyclicStrain(Stress, Factor);
        const double derivative = 1.0 / mYoungModulus + std::pow(Stress / (Factor * mCyclicStrength), 1.0 / mCyclicExponent - 1.0) / (mCyclicExponent * mCyclicStrength);
        if (mIsStrainHistory) return std::pair<double, double>{strain - value, derivative};
        return std::pair<double, double>{Stress * strain - elastic_stress * elastic_stress / mYoungModulus, strain + Stress * derivative};
    }, 0.0, elastic_stress * (1.0 + 1.0e-12), std::min(elastic_stress, Factor * mCyclicStrength * std::pow(elastic_stress / (Factor * mYoungModulus), mCyclicExponent)));
    return Value > 0.0 ? stress : -stress;
}

/***********************************************************************************/
/***********************************************************************************/

double FatigueDamageModel::CalculateStrainLifeCycles(
    const double Minimum,
    const double Maximum) const
{
    const double stress_range = CalculateNotchStress(Maximum - Minimum, 2.0);
    const double strain_amplitude = 0.5 * CalculateCyclicStrain(stress_range, 2.0);
    // The tip of the cycle with the largest absolute value is in the cyclic curve
    const double maximum_stress = std::abs(Maximum) >= std::abs(Minimum) ? CalculateNotchStress(Maximum, 1.0) : CalculateNotchStress(Minimum, 1.0) + stress_range;
    const double mean_stress = maximum_stress - 0.5 * stress_range;

    double first_coefficient = mStrengthCoefficient / mYoungModulus, first_exponent = mStrengthExponent;
    double second_coefficient = mDuctilityCoefficient, second_exponent = mDuctilityExponent;
    double value = strain_amplitude;
    if (mMeanCorrection == MeanCorrection::Morrow) {
        first_coefficient *= 1.0 - std::max(mean_stress, 0.0) / mStrengthCoefficient;
        if (first_coefficient <= 0.0) return 0.0;
    } else if (mMeanCorrection == MeanCorrection::SmithWatsonTopper) {
        if (maximum_stress <= 0.0) return std::numeric_limits<double>::infinity();
        value *= maximum_stress;
        first_coefficient *= mStrengthCoefficient;
        first_exponent *= 2.0;
        second_coefficient *= mStrengthCoefficient;
        second_exponent += mStrengthExponent;
    }

    // The unknown is ln(2 N), and the function is the logarithm of the value divided by the curve, which increases
    const double logarithm = SolveIncreasingFunction([&](const double X) {
        const double first = first_coefficient * std::exp(first_exponent * X), second = second_coefficient * std::exp(second_exponent * X);
        return std::pair<double, double>{std::log(value / (first + second)), -(first * first_exponent + second * second_exponent) / (first + second)};
    }, -700.0, 700.0, std::log(value / first_coefficient) / first_exponent);
    return 0.5 * std::exp(logarithm);
}

/***********************************************************************************/
/***********************************************************************************/

void FatigueDamageModel::AddCycle(
    const Cycle& rCycle,
    double& rState) const
{
    if (rState >= 1.0 && mIsChaboche) return;
    const double cycles = CalculateCyclesToFailure(rCycle.Minimum, rCycle.Maximum);
    if (std::isinf(cycles)) return;
    if (!mIsChaboche) {
        rState += cycles > 0.0 ? rCycle.Count / cycles : 1.0;
        return;
    }
    // With a constant amplitude the state is 1 - (1 - D)^(beta + 1) = (n / N)^(1 / (1 - alpha))
    const double amplitude = 0.5 * mNotchFactor * rCycle.Range(), maximum = mNotchFactor * rCycle.Maximum;
    const double limit = mUseRange ? 0.5 * mFatigueLimit : mFatigueLimit;
    if (cycles <= 0.0 || maximum >= mUltimateStress) {
        rState = 1.0;
    } else if (amplitude > limit) {
        const double exponent = mChabocheA * (amplitude - limit) / (mUltimateStress - maximum);
        rState = std::min(std::pow(std::pow(rState, exponent) + rCycle.Count / cycles, 1.0 / exponent), 1.0);
    }
}

double FatigueDamageModel::CalculateDamage(const double State) const
{
    return mIsChaboche ? 1.0 - std::pow(1.0 - std::min(State, 1.0), 1.0 / (1.0 + mChabocheBeta)) : State;
}

} // namespace Kratos
