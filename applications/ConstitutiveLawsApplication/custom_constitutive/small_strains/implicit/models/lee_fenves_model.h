// KRATOS ___                _   _ _         _   _             __                       _
//       / __\___  _ __  ___| |_(_) |_ _   _| |_(_)_   _____  / /  __ ___      _____   /_\  _ __  _ __
//      / /  / _ \| '_ \/ __| __| | __| | | | __| \ \ / / _ \/ /  / _` \ \ /\ / / __| //_\\| '_ \| '_  |
//     / /__| (_) | | | \__ \ |_| | |_| |_| | |_| |\ V /  __/ /__| (_| |\ V  V /\__ \/  _  \ |_) | |_) |
//     \____/\___/|_| |_|___/\__|_|\__|\__,_|\__|_| \_/ \___\____/\__,_| \_/\_/ |___/\_/ \_/ .__/| .__/
//                                                                                         |_|   |_|
//
//  License:         BSD License
//                   license: ConstitutiveLawsApplication/license.txt
//

#pragma once

// System includes
#include <algorithm>
#include <array>
#include <cmath>

// Project includes
#include "includes/constitutive_law.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/small_strains/implicit/implicit_model_utilities.h"
#include "custom_utilities/dual_number.h"
#include "custom_utilities/model_integrator.h"
#include "custom_utilities/voigt_operations.h"

namespace Kratos
{

/**
 * @class LeeFenvesModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Plastic damage of concrete: cracking, crushing, permanent strains and recovery of the stiffness when the cracks close
 * @details The plasticity works with the effective stress sb = C : (eps - eps_p), and the stress is sig = (1 - D) sb:
 *
 *     F = (sqrt(3 J2) + a I1 + b <sb_max> - g <-sb_max>) / (1 - a) - c_c <= 0,     G = sqrt((e f_t tan(psi))^2 + 3 J2) + I1 tan(psi) / 3
 *     a = (m - 1) / (2m - 1),   b = (1 - a) c_c / c_t - (1 + a),   g = 3 (1 - K) / (2K - 1)
 *     de_t = r <deps_p_max>,   de_c = (1 - r) <-deps_p_min>,   r = sum <sb_i> / sum |sb_i|
 *     D = 1 - (1 - D_c) (1 - s D_t),   s = 1 - w (1 - r)
 *
 * In uniaxial stress e_t and e_c are the plastic strains, and the stresses are
 *
 *     tension:       sig = f_t x_t,                                 1 - D_t = x_t^p_t,    c_t = sig / (1 - D_t),     x_t = exp(-b_t e_t)
 *     compression:   sig = f_0 ((1 + q) x_c - q x_c^2),             1 - D_c = x_c^p_c,    c_c = sig / (1 - D_c),     x_c = exp(-b_c e_c)
 *
 * q is the one that gives the strength f_c as the maximum. b_t and b_c are the ones that dissipate the fracture energies in the regularisation length. All the dissipation is taken into account: the one of
 * the plastic strains and the one of the loss of stiffness.
 *
 * The hardening variables of the publications are the dissipated parts of the energies, not the plastic strains. They are equivalent, and with the strains the uniaxial curves do not depend on the steps.
 *
 * In a step the principal directions are the ones of the elastic prediction, and everything is an explicit function of the plastic multiplier, so the local problem has only one equation. F is positive in the
 * prediction and negative with a large multiplier, so there is always a solution.
 *
 * Parameters: YOUNG_MODULUS, POISSON_RATIO, YIELD_STRESS_TENSION (f_t), YIELD_STRESS_COMPRESSION (f_c, the strength), DAMAGE_ONSET_STRESS_COMPRESSION (f_0), FRACTURE_ENERGY_TENSION, FRACTURE_ENERGY_COMPRESSION,
 * DILATANCY_ANGLE (psi, degrees), and with default values BIAXIAL_COMPRESSION_MULTIPLIER (m, 1.16), DAMAGE_AT_HALF_TENSILE_STRENGTH (D_t when sig = f_t / 2 after the peak, 0.5), DAMAGE_AT_COMPRESSIVE_STRENGTH
 * (D_c when sig = f_c, 0.4), STIFFNESS_RECOVERY_FACTOR (w, the part of the stiffness recovered in compression when the cracks close, 1), MERIDIAN_RATIO (K, 2/3), FLOW_POTENTIAL_ECCENTRICITY (e, 0.1) and
 * REGULARIZATION_LENGTH.
 *
 * References: J. Lee, G.L. Fenves, Plastic-damage model for cyclic loading of concrete structures, J. Eng. Mech. 124, 1998; J. Lubliner, J. Oliver, S. Oller, E. Onate, A plastic-damage model for concrete,
 * Int. J. Solids Struct. 25, 1989.
 */
class LeeFenvesModel
{
public:
    static constexpr bool IntegratesItself = true;
    static constexpr std::size_t StrainSize = 6;

    /// Elastic strain, e_t, e_c, D, D_t, D_c
    static constexpr std::size_t StateSize = 11;

    /// Smallest value of x_t and x_c. Below it there is no more damage
    static constexpr double ResidualFraction = 1.0e-5;

    using StrainType = std::array<double, StrainSize>;
    using StateType = std::array<double, StateSize>;
    using StateStrainMatrixType = std::array<StrainType, StateSize>;

    LeeFenvesModel(ConstitutiveLaw::Parameters& rValues, const double CharacteristicLength)
    {
        namespace Utilities = ImplicitModelUtilities;
        Utilities::CalculateElasticModuli(rValues, mBulkModulus, mShearModulus);
        const double young_modulus = Utilities::GetParameter(YOUNG_MODULUS, rValues);
        const double multiplier = Utilities::GetParameter(BIAXIAL_COMPRESSION_MULTIPLIER, rValues, 1.16);
        const double meridian_ratio = Utilities::GetParameter(MERIDIAN_RATIO, rValues, 2.0 / 3.0);
        mAlpha = (multiplier - 1.0) / (2.0 * multiplier - 1.0);
        mGamma = 3.0 * (1.0 - meridian_ratio) / (2.0 * meridian_ratio - 1.0);
        mRecovery = Utilities::GetParameter(STIFFNESS_RECOVERY_FACTOR, rValues, 1.0);

        mTension.Stress = Utilities::GetParameter(YIELD_STRESS_TENSION, rValues);
        mTension.DamageExponent = std::log(1.0 - Utilities::GetParameter(DAMAGE_AT_HALF_TENSILE_STRENGTH, rValues, 0.5)) / std::log(0.5);
        mTension.CalculateSoftening(Utilities::GetParameter(FRACTURE_ENERGY_TENSION, rValues), CharacteristicLength, young_modulus);

        mCompression.Stress = Utilities::GetParameter(DAMAGE_ONSET_STRESS_COMPRESSION, rValues);
        const double ratio = Utilities::GetParameter(YIELD_STRESS_COMPRESSION, rValues) / mCompression.Stress;
        mCompression.Shape = 2.0 * ratio - 1.0 + 2.0 * std::sqrt(ratio * (ratio - 1.0));
        mCompression.DamageExponent = std::log(1.0 - Utilities::GetParameter(DAMAGE_AT_COMPRESSIVE_STRENGTH, rValues, 0.4)) / std::log(0.5 * (1.0 + mCompression.Shape) / mCompression.Shape);
        mCompression.CalculateSoftening(Utilities::GetParameter(FRACTURE_ENERGY_COMPRESSION, rValues), CharacteristicLength, young_modulus);

        mDilatancy = std::tan(Utilities::GetParameter(DILATANCY_ANGLE, rValues) * Globals::Pi / 180.0);
        mRounding = Utilities::GetParameter(FLOW_POTENTIAL_ECCENTRICITY, rValues, 0.1) * mTension.Stress * mDilatancy;
    }

    static int Check(const Properties& rMaterialProperties)
    {
        namespace Utilities = ImplicitModelUtilities;
        Utilities::CheckElasticModuli(rMaterialProperties);
        for (const auto* p_variable : {&YIELD_STRESS_TENSION, &YIELD_STRESS_COMPRESSION, &DAMAGE_ONSET_STRESS_COMPRESSION, &FRACTURE_ENERGY_TENSION, &FRACTURE_ENERGY_COMPRESSION, &DILATANCY_ANGLE}) {
            Utilities::CheckPositive(*p_variable, rMaterialProperties);
        }
        auto check_range = [&rMaterialProperties](const Variable<double>& rVariable, const double Minimum, const double Maximum) {
            KRATOS_ERROR_IF(rMaterialProperties.Has(rVariable) && !(rMaterialProperties[rVariable] >= Minimum && rMaterialProperties[rVariable] < Maximum))
                << rVariable.Name() << " must be at least " << Minimum << " and smaller than " << Maximum << "." << std::endl;
        };
        if (rMaterialProperties.Has(DAMAGE_ONSET_STRESS_COMPRESSION) && rMaterialProperties.Has(YIELD_STRESS_COMPRESSION)) {
            check_range(DAMAGE_ONSET_STRESS_COMPRESSION, 0.0, rMaterialProperties[YIELD_STRESS_COMPRESSION]);
        }
        check_range(DILATANCY_ANGLE, 0.0, 57.0);
        check_range(BIAXIAL_COMPRESSION_MULTIPLIER, 1.0, 10.0);
        check_range(DAMAGE_AT_HALF_TENSILE_STRENGTH, 0.0, 0.74);    // The exponent must be smaller than 2
        check_range(DAMAGE_AT_COMPRESSIVE_STRENGTH, 0.0, 0.74);
        check_range(STIFFNESS_RECOVERY_FACTOR, 0.0, 1.0 + 1.0e-12);
        check_range(MERIDIAN_RATIO, 0.5 + 1.0e-6, 1.0 + 1.0e-12);
        if (Utilities::HasParameter(FLOW_POTENTIAL_ECCENTRICITY, rMaterialProperties)) Utilities::CheckPositive(FLOW_POTENTIAL_ECCENTRICITY, rMaterialProperties);
        return 0;
    }

    static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue)
    {
        if (rVariable == EQUIVALENT_PLASTIC_STRAIN_TENSION) rValue = rState[6];
        else if (rVariable == EQUIVALENT_PLASTIC_STRAIN_COMPRESSION) rValue = rState[7];
        else if (rVariable == DAMAGE) rValue = rState[8];
        else if (rVariable == DAMAGE_TENSION) rValue = rState[9];
        else if (rVariable == DAMAGE_COMPRESSION) rValue = rState[10];
        else return false;
        return true;
    }

    bool Integrate(
        const StateType& rPreviousState,
        const StrainType& rStrainIncrement,
        const double DeltaTime,
        StateType& rState,
        StateStrainMatrixType* pStateDerivative,
        std::size_t& rIterations) const
    {
        rIterations = 0;
        std::array<double, 6> trial_strain;
        for (std::size_t i = 0; i < 6; ++i) trial_strain[i] = rPreviousState[i] + rStrainIncrement[i];
        const auto prediction = CalculatePrediction(trial_strain);

        // The plastic multiplier
        double multiplier = 0.0, slope = -1.0;
        using ScalarDualType = DualNumber<1>;
        auto calculate_yield = [&](const double Multiplier) {
            return ReturnMapping(ScalarDualType::Variable(Multiplier, 0), Convert<ScalarDualType>(prediction), rPreviousState).Yield;
        };
        const double tolerance = 1.0e-13 * (mCompression.Stress + std::abs(prediction.Mean) + std::sqrt(prediction.VonMisesSquared));
        auto yield = calculate_yield(0.0);
        if (!std::isfinite(yield.Value)) return false;
        const bool is_plastic = yield.Value > 100.0 * tolerance;
        if (is_plastic) {
            double lower = 0.0, upper = yield.Value / (3.0 * mShearModulus);
            while (calculate_yield(upper).Value > 0.0) {
                lower = upper;
                upper *= 2.0;
                if (++rIterations > 200) return false;
            }
            multiplier = lower;
            yield = calculate_yield(multiplier);
            for (std::size_t i = 0; i < 100; ++i) {
                ++rIterations;
                (yield.Value > 0.0 ? lower : upper) = multiplier;
                double next = multiplier - yield.Value / yield.Derivatives[0];
                if (!(next > lower && next < upper)) next = 0.5 * (lower + upper);
                if (std::abs(yield.Value) <= tolerance || next == multiplier || upper - lower <= 1.0e-16 * upper) break;
                multiplier = next;
                yield = calculate_yield(multiplier);
            }
            slope = yield.Derivatives[0];
        }

        CalculateState(multiplier, prediction, trial_strain, rPreviousState, rState);

        if (pStateDerivative) {
            using DualType = DualNumber<6>;
            std::array<DualType, 6> dual_strain;
            for (std::size_t i = 0; i < 6; ++i) dual_strain[i] = DualType::Variable(trial_strain[i], i);
            const auto dual_prediction = CalculatePrediction(dual_strain);
            DualType dual_multiplier(multiplier);
            if (is_plastic) {
                // Implicit function F(multiplier, strain) = 0
                const auto derivatives = ReturnMapping(dual_multiplier, dual_prediction, rPreviousState).Yield.Derivatives;
                for (std::size_t i = 0; i < 6; ++i) dual_multiplier.Derivatives[i] = -derivatives[i] / slope;
            }
            std::array<DualType, StateSize> state;
            CalculateState(dual_multiplier, dual_prediction, dual_strain, rPreviousState, state);
            for (std::size_t i = 0; i < StateSize; ++i) (*pStateDerivative)[i] = state[i].Derivatives;
        }
        return true;
    }

    /// Without damage
    template<class T>
    void CalculateElasticStress(const std::array<T, StrainSize>& rElasticStrain, std::array<T, StrainSize>& rStress) const
    {
        rStress = VoigtOperations::ElasticStress(rElasticStrain, mBulkModulus, mShearModulus);
    }

    template<class T>
    void CalculateStress(const std::array<T, StateSize>& rState, std::array<T, StrainSize>& rStress) const
    {
        std::array<T, 6> elastic_strain;
        std::copy(rState.begin(), rState.begin() + 6, elastic_strain.begin());
        CalculateElasticStress(elastic_strain, rStress);
        for (auto& r_component : rStress) r_component *= 1.0 - rState[8];
    }

private:
    /// Curve sig = f ((1 + q) x - q x^2), x = exp(-b e), with the damage 1 - x^p
    struct UniaxialCurve
    {
        double Stress = 0.0;            /// f
        double Shape = 0.0;             /// q
        double Rate = 0.0;              /// b
        double DamageExponent = 0.0;    /// p

        /// The area of the curve, f (1 + q / 2) / b, plus the energy lost with the stiffness, which is the integral of c^2 / (2E) dD, is the fracture energy divided by the length
        void CalculateSoftening(const double Energy, const double Length, const double YoungModulus)
        {
            const double p = DamageExponent, q = Shape;
            const double stiffness_energy = 0.5 * p * Stress * Stress / YoungModulus * ((1.0 + q) * (1.0 + q) / (2.0 - p) - 2.0 * q * (1.0 + q) / (3.0 - p) + q * q / (4.0 - p));
            const double plastic_energy = Energy / Length - stiffness_energy;
            Rate = Stress * (1.0 + 0.5 * q) / plastic_energy;

            // The strain e + c / E must always increase. This is the steepest slope of the effective stress c = f ((1 + q) x^m - q x^(m + 1))
            const double m = 1.0 - p;
            double steepest = 0.0;
            if (m > 0.0) {
                const double x = q > 0.0 ? std::min(1.0, (1.0 + q) * m * m / (q * (m + 1.0) * (m + 1.0))) : 1.0;
                steepest = Stress * Rate * ((1.0 + q) * m * std::pow(x, m) - q * (m + 1.0) * std::pow(x, m + 1.0));
            }
            KRATOS_ERROR_IF(!(plastic_energy > 0.0) || steepest >= YoungModulus) << "The element is too large for the fracture energy " << Energy << ". Its length is " << Length
                << ", and with this energy the length must be smaller than " << Energy / (stiffness_energy + std::max(0.0, steepest / Rate) * Stress * (1.0 + 0.5 * q) / YoungModulus) << "." << std::endl;
        }

        template<class T>
        T Fraction(const T& rPlasticStrain) const
        {
            using std::exp;
            using std::max;
            return max(T(ResidualFraction), T(exp(-Rate * rPlasticStrain)));
        }

        template<class T>
        T EffectiveStress(const T& rPlasticStrain) const
        {
            using std::pow;
            const T x = Fraction(rPlasticStrain);
            return Stress * (1.0 + Shape - Shape * x) * pow(x, 1.0 - DamageExponent);
        }

        template<class T>
        T Damage(const T& rPlasticStrain) const
        {
            using std::pow;
            return 1.0 - pow(Fraction(rPlasticStrain), DamageExponent);
        }
    };

    /// Elastic prediction
    template<class T>
    struct Prediction
    {
        std::array<T, 3> Deviator;      /// Principal values
        T Mean, VonMisesSquared;
    };

    template<class T>
    struct MappingResult
    {
        T Ratio;                        /// Deviator of the stress, divided by the one of the prediction
        T Mean;
        T StrainTension, StrainCompression;
        T Weight;                       /// r
        T Yield;
    };

    double mBulkModulus, mShearModulus, mAlpha, mGamma, mRecovery, mDilatancy, mRounding;
    UniaxialCurve mTension, mCompression;

    template<class T>
    static T PositivePart(const T& rValue)
    {
        return rValue > T(0.0) ? rValue : T(0.0);
    }

    template<class T>
    Prediction<T> CalculatePrediction(const std::array<T, 6>& rStrain) const
    {
        Prediction<T> result;
        const auto stress = VoigtOperations::ElasticStress(rStrain, mBulkModulus, mShearModulus);
        const auto deviator = VoigtOperations::Deviator(stress);
        result.Mean = VoigtOperations::Trace(stress) / 3.0;
        result.VonMisesSquared = 1.5 * VoigtOperations::StressContraction(deviator, deviator);
        result.Deviator = VoigtOperations::PrincipalValues(deviator, false);
        return result;
    }

    template<class T>
    static Prediction<T> Convert(const Prediction<double>& rPrediction)
    {
        return {{T(rPrediction.Deviator[0]), T(rPrediction.Deviator[1]), T(rPrediction.Deviator[2])}, T(rPrediction.Mean), T(rPrediction.VonMisesSquared)};
    }

    /// All the variables are functions of the plastic multiplier
    template<class T>
    MappingResult<T> ReturnMapping(
        const T& rMultiplier,
        const Prediction<T>& rPrediction,
        const StateType& rPreviousState) const
    {
        using std::abs;
        using std::max;
        using std::min;
        using std::sqrt;
        MappingResult<T> result;
        result.Mean = rPrediction.Mean - mBulkModulus * mDilatancy * rMultiplier;

        // x (1 + 3G multiplier / sqrt(c^2 + x^2 q^2)) = 1. The function increases with x
        {
            const double shift = 3.0 * mShearModulus * GetScalarValue(rMultiplier), q2 = GetScalarValue(rPrediction.VonMisesSquared), c2 = mRounding * mRounding;
            double lower = 0.0, upper = 1.0, x = 1.0, derivative = 1.0;
            if (shift > 0.0) {
                x = std::max(0.0, 1.0 - shift / std::sqrt(c2 + q2));
                for (std::size_t i = 0; i < 100; ++i) {
                    const double root = std::sqrt(c2 + x * x * q2);
                    const double value = x * (1.0 + shift / root) - 1.0;
                    derivative = 1.0 + shift * c2 / (root * root * root);
                    (value < 0.0 ? lower : upper) = x;
                    double next = x - value / derivative;
                    if (!(next >= lower && next <= upper)) next = 0.5 * (lower + upper);
                    if (std::abs(next - x) <= 1.0e-16) break;
                    x = next;
                }
            }
            // One more iteration gives the derivatives
            const T root = sqrt(c2 + x * x * rPrediction.VonMisesSquared);
            result.Ratio = x - (x * (1.0 + 3.0 * mShearModulus * rMultiplier / root) - 1.0) / derivative;
        }

        const T largest = max(max(rPrediction.Deviator[0], rPrediction.Deviator[1]), rPrediction.Deviator[2]);
        const T smallest = min(min(rPrediction.Deviator[0], rPrediction.Deviator[1]), rPrediction.Deviator[2]);
        T tension(0.0), total(0.0);
        for (const auto& r_deviator : rPrediction.Deviator) {
            const T stress = result.Ratio * r_deviator + result.Mean;
            tension += PositivePart(stress);
            total += abs(stress);
        }
        result.Weight = total > T(0.0) ? tension / total : T(1.0);

        const T shear_factor = 1.5 * result.Ratio / sqrt(mRounding * mRounding + result.Ratio * result.Ratio * rPrediction.VonMisesSquared);
        result.StrainTension = rPreviousState[6] + result.Weight * PositivePart(T(rMultiplier * (shear_factor * largest + mDilatancy / 3.0)));
        result.StrainCompression = rPreviousState[7] + (1.0 - result.Weight) * PositivePart(T(-rMultiplier * (shear_factor * smallest + mDilatancy / 3.0)));

        const T strength_compression = mCompression.EffectiveStress(result.StrainCompression);
        const T strength_tension = mTension.EffectiveStress(result.StrainTension);
        const T largest_stress = result.Ratio * largest + result.Mean;
        const T von_mises = rPrediction.VonMisesSquared > T(0.0) ? T(result.Ratio * sqrt(rPrediction.VonMisesSquared)) : T(0.0);
        result.Yield = von_mises + 3.0 * mAlpha * result.Mean - (1.0 - mAlpha) * strength_compression;
        if (largest_stress > T(0.0)) result.Yield += ((1.0 - mAlpha) * strength_compression / strength_tension - (1.0 + mAlpha)) * largest_stress;
        else result.Yield += mGamma * largest_stress;
        result.Yield /= 1.0 - mAlpha;
        return result;
    }

    template<class T>
    void CalculateState(
        const T& rMultiplier,
        const Prediction<T>& rPrediction,
        const std::array<T, 6>& rTrialStrain,
        const StateType& rPreviousState,
        std::array<T, StateSize>& rState) const
    {
        const auto mapping = ReturnMapping(rMultiplier, rPrediction, rPreviousState);
        const auto deviator = VoigtOperations::Deviator(rTrialStrain);
        for (std::size_t i = 0; i < 6; ++i) rState[i] = mapping.Ratio * deviator[i];
        for (std::size_t i = 0; i < 3; ++i) rState[i] += mapping.Mean / (3.0 * mBulkModulus);
        rState[6] = mapping.StrainTension;
        rState[7] = mapping.StrainCompression;
        rState[9] = mTension.Damage(mapping.StrainTension);
        rState[10] = mCompression.Damage(mapping.StrainCompression);
        rState[8] = 1.0 - (1.0 - rState[10]) * (1.0 - (1.0 - mRecovery * (1.0 - mapping.Weight)) * rState[9]);
    }
};

} // namespace Kratos
