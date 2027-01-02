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
#include <limits>

// Project includes
#include "includes/constitutive_law.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/small_strains/implicit/implicit_model_utilities.h"
#include "custom_constitutive/small_strains/implicit/models/lemaitre_creep_model.h"
#include "custom_utilities/dual_number.h"
#include "custom_utilities/implicit_integrator.h"
#include "custom_utilities/voigt_operations.h"

namespace Kratos
{

/// The largest damage of the creep laws. The material keeps 1 % of its stiffness, until its element is removed
constexpr double MaximumCreepDamage = 0.99;

/**
 * @class KachanovCreepDamageModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Creep of metals with the damage of Kachanov and Rabotnov, for ModelIntegrator
 * @details The stress is (1 - D) times the effective one, which is the stress of the undamaged material. With J the von Mises stress of the effective one,
 *
 *     dp/dt = ( J / (CREEP_K p^CREEP_M_INVERSE) )^CREEP_N
 *     dD/dt = ( chi / CREEP_DAMAGE_RESISTANCE )^CREEP_DAMAGE_R (1 - D)^(-CREEP_DAMAGE_K)
 *     chi   = alpha s_1 + beta tr(s) + (1 - alpha - beta) J(s),  where s is the real stress (with the damage), s_1 is its largest principal value and chi is not negative
 *
 * alpha = CREEP_DAMAGE_ALPHA and beta = CREEP_DAMAGE_BETA are zero by default. The creep depends only on the effective stress, so it is the one of LemaitreCreepModel. Then the equation of D has an exact solution for a constant effective
 * stress, which is used in the step with the stress of its end, or the one of its middle with CREEP_THETA = 0.5. It is valid for any increment of time.
 *
 * References: J. Lemaitre, J.-L. Chaboche, Mechanics of Solid Materials, Cambridge University Press, 1990, chapter 7.
 * D.R. Hayhurst, Creep rupture under multi-axial states of stress, J. Mech. Phys. Solids 20, 1972.
 */
class KachanovCreepDamageModel
{
public:
    static constexpr bool IntegratesItself = true;
    static constexpr std::size_t StrainSize = 6;
    static constexpr std::size_t StateSize = 8; /// Elastic strain, p and D

    using StrainType = std::array<double, StrainSize>;
    using StateType = std::array<double, StateSize>;
    using StateStrainMatrixType = std::array<StrainType, StateSize>;

    explicit KachanovCreepDamageModel(ConstitutiveLaw::Parameters& rValues)
        : mCreep(rValues)
    {
        namespace Utilities = ImplicitModelUtilities;
        mResistance = Utilities::GetParameter(CREEP_DAMAGE_RESISTANCE, rValues);
        mStressExponent = Utilities::GetParameter(CREEP_DAMAGE_R, rValues);
        mDamageExponent = Utilities::GetParameter(CREEP_DAMAGE_K, rValues);
        mPrincipalFactor = Utilities::GetParameter(CREEP_DAMAGE_ALPHA, rValues, 0.0);
        mTraceFactor = Utilities::GetParameter(CREEP_DAMAGE_BETA, rValues, 0.0);
    }

    static int Check(const Properties& rMaterialProperties)
    {
        namespace Utilities = ImplicitModelUtilities;
        LemaitreCreepModel::Check(rMaterialProperties);
        Utilities::CheckPositive(CREEP_DAMAGE_RESISTANCE, rMaterialProperties);
        Utilities::CheckPositive(CREEP_DAMAGE_R, rMaterialProperties);
        Utilities::CheckNotNegative(CREEP_DAMAGE_K, rMaterialProperties);
        double sum = 0.0;
        for (const auto* p_variable : {&CREEP_DAMAGE_ALPHA, &CREEP_DAMAGE_BETA}) {
            if (!Utilities::HasParameter(*p_variable, rMaterialProperties)) continue;
            Utilities::CheckNotNegative(*p_variable, rMaterialProperties);
            if (rMaterialProperties.Has(*p_variable)) sum += rMaterialProperties[*p_variable];
        }
        KRATOS_ERROR_IF(sum > 1.0) << "The sum of CREEP_DAMAGE_ALPHA and CREEP_DAMAGE_BETA must not be larger than 1." << std::endl;
        return 0;
    }

    static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue)
    {
        if (rVariable == DAMAGE) rValue = rState[7];
        else if (rVariable == ACCUMULATED_PLASTIC_STRAIN || rVariable == EQUIVALENT_PLASTIC_STRAIN) rValue = rState[6];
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
        using IntegratorType = ImplicitIntegrator<LemaitreCreepModel>;
        typename IntegratorType::StateType previous_state, state;
        typename IntegratorType::StateStrainMatrixType derivative;
        std::copy(rPreviousState.begin(), rPreviousState.end() - 1, previous_state.begin());
        const auto result = IntegratorType::Integrate(mCreep, previous_state, rStrainIncrement, DeltaTime, typename IntegratorType::Settings(), state, pStateDerivative ? &derivative : nullptr);
        if (!result.Converged()) return false;
        rIterations += result.Iterations;
        std::copy(state.begin(), state.end(), rState.begin());

        if (!pStateDerivative) {
            StrainType elastic_strain;
            for (std::size_t i = 0; i < 6; ++i) elastic_strain[i] = previous_state[i] + mCreep.Theta * (state[i] - previous_state[i]);
            rState[7] = CalculateDamage(elastic_strain, rPreviousState[7], DeltaTime);
        } else {
            using DualType = DualNumber<6>;
            std::array<DualType, 6> elastic_strain;
            for (std::size_t i = 0; i < 6; ++i) {
                elastic_strain[i].Value = previous_state[i] + mCreep.Theta * (state[i] - previous_state[i]);
                for (std::size_t j = 0; j < 6; ++j) elastic_strain[i].Derivatives[j] = mCreep.Theta * derivative[i][j];
            }
            const DualType damage = CalculateDamage(elastic_strain, rPreviousState[7], DeltaTime);
            rState[7] = damage.Value;
            std::copy(derivative.begin(), derivative.end(), pStateDerivative->begin());
            (*pStateDerivative)[7] = damage.Derivatives;
        }
        return true;
    }

    template<class T>
    void CalculateStress(const std::array<T, StateSize>& rState, std::array<T, 6>& rStress) const
    {
        std::array<T, 6> elastic_strain;
        std::copy(rState.begin(), rState.begin() + 6, elastic_strain.begin());
        rStress = VoigtOperations::ElasticStress(elastic_strain, mCreep.BulkModulus, mCreep.ShearModulus);
        for (auto& r_stress : rStress) r_stress *= 1.0 - rState[7];
    }

private:
    LemaitreCreepModel mCreep;
    double mResistance, mStressExponent, mDamageExponent, mPrincipalFactor, mTraceFactor;

    /// With a constant effective stress, d(1 - D)/dt = -rate (1 - D)^(r - k)
    template<class T>
    T CalculateDamage(const std::array<T, 6>& rElasticStrain, const double PreviousDamage, const double DeltaTime) const
    {
        using std::exp;
        using std::log;
        using std::pow;
        const auto stress = VoigtOperations::ElasticStress(rElasticStrain, mCreep.BulkModulus, mCreep.ShearModulus);
        T equivalent_stress = mTraceFactor * VoigtOperations::Trace(stress);
        const auto deviator = VoigtOperations::Deviator(stress);
        if (GetScalarValue(VoigtOperations::StressContraction(deviator, deviator)) > 0.0) equivalent_stress += (1.0 - mPrincipalFactor - mTraceFactor) * VoigtOperations::VonMisesNormOfDeviator(deviator);
        if (mPrincipalFactor > 0.0) {
            const auto principal = VoigtOperations::PrincipalValues(stress, false);
            equivalent_stress += mPrincipalFactor * *std::max_element(principal.begin(), principal.end());
        }
        if (!(GetScalarValue(equivalent_stress) > 0.0) || !(DeltaTime > 0.0) || PreviousDamage >= MaximumCreepDamage) return T(PreviousDamage);

        const T advance = DeltaTime * pow(equivalent_stress / mResistance, mStressExponent);
        const double exponent = mDamageExponent - mStressExponent + 1.0, remaining = 1.0 - PreviousDamage;
        if (std::abs(exponent) < 1.0e-10) return Limit(T(1.0 - remaining * exp(-advance)));
        const T power = 1.0 - exponent * advance * std::pow(remaining, -exponent);
        if (!(GetScalarValue(power) > 0.0)) return T(MaximumCreepDamage);
        return Limit(T(1.0 - remaining * exp(log(power) / exponent)));
    }

    template<class T>
    static T Limit(const T& rDamage)
    {
        return GetScalarValue(rDamage) < MaximumCreepDamage ? rDamage : T(MaximumCreepDamage);
    }
};

/**
 * @class HayhurstCreepDamageModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Creep of ferritic steels with primary hardening, coarsening of the precipitates and cavitation, for ModelIntegrator
 * @details The stress s is (1 - w) times the effective one, and J and s_1 are its von Mises stress and its largest principal value.
 *
 *     dp/dt   = HAYHURST_STRAIN_RATE sinh( J (1 - H) / (CREEP_K (1 - Phi) (1 - w)) )
 *     dH/dt   = HAYHURST_HARDENING / J dp/dt (1 - H / HAYHURST_HARDENING_LIMIT)
 *     dPhi/dt = HAYHURST_COARSENING_RATE / 3 (1 - Phi)^4
 *     dw/dt   = HAYHURST_CAVITATION dp/dt ( max(s_1, 0) / J )^HAYHURST_TRIAXIALITY_EXPONENT
 *
 * HAYHURST_COARSENING_RATE, HAYHURST_CAVITATION and HAYHURST_TRIAXIALITY_EXPONENT are zero by default. The flow has the direction of the deviator, so all the variables of the end of the step are functions of the increment of p, and there
 * is only one equation, which is solved for its logarithm. Phi is exact. CREEP_THETA is 1 (backward Euler, the default value) or 0.5 (midpoint rule, of second order, for steps smaller than the relaxation time).
 *
 * Reference: Z.L. Kowalewski, D.R. Hayhurst, B.F. Dyson, Mechanisms-based creep constitutive equations for an aluminium alloy, J. Strain Analysis 29(4), 1994.
 */
class HayhurstCreepDamageModel
{
public:
    static constexpr bool IntegratesItself = true;
    static constexpr std::size_t StrainSize = 6;
    static constexpr std::size_t StateSize = 10; /// Elastic strain, p, H, Phi and w

    using StrainType = std::array<double, StrainSize>;
    using StateType = std::array<double, StateSize>;
    using StateStrainMatrixType = std::array<StrainType, StateSize>;

    explicit HayhurstCreepDamageModel(ConstitutiveLaw::Parameters& rValues)
    {
        namespace Utilities = ImplicitModelUtilities;
        Utilities::CalculateElasticModuli(rValues, mBulkModulus, mShearModulus);
        mStrainRate = Utilities::GetParameter(HAYHURST_STRAIN_RATE, rValues);
        mResistance = Utilities::GetParameter(CREEP_K, rValues);
        mHardening = Utilities::GetParameter(HAYHURST_HARDENING, rValues);
        mHardeningLimit = Utilities::GetParameter(HAYHURST_HARDENING_LIMIT, rValues);
        mCoarseningRate = Utilities::GetParameter(HAYHURST_COARSENING_RATE, rValues, 0.0);
        mCavitation = Utilities::GetParameter(HAYHURST_CAVITATION, rValues, 0.0);
        mTriaxialityExponent = Utilities::GetParameter(HAYHURST_TRIAXIALITY_EXPONENT, rValues, 0.0);
        mTheta = Utilities::GetParameter(CREEP_THETA, rValues, 1.0);
    }

    static int Check(const Properties& rMaterialProperties)
    {
        namespace Utilities = ImplicitModelUtilities;
        Utilities::CheckElasticModuli(rMaterialProperties);
        for (const auto* p_variable : {&HAYHURST_STRAIN_RATE, &CREEP_K, &HAYHURST_HARDENING_LIMIT}) Utilities::CheckPositive(*p_variable, rMaterialProperties);
        Utilities::CheckNotNegative(HAYHURST_HARDENING, rMaterialProperties);
        for (const auto* p_variable : {&HAYHURST_COARSENING_RATE, &HAYHURST_CAVITATION, &HAYHURST_TRIAXIALITY_EXPONENT}) {
            if (Utilities::HasParameter(*p_variable, rMaterialProperties)) Utilities::CheckNotNegative(*p_variable, rMaterialProperties);
        }
        KRATOS_ERROR_IF(rMaterialProperties.Has(HAYHURST_HARDENING_LIMIT) && !(rMaterialProperties[HAYHURST_HARDENING_LIMIT] < 1.0)) << "HAYHURST_HARDENING_LIMIT must be smaller than 1." << std::endl;
        KRATOS_ERROR_IF(rMaterialProperties.Has(CREEP_THETA) && !(rMaterialProperties[CREEP_THETA] >= 0.5 && rMaterialProperties[CREEP_THETA] <= 1.0)) << "CREEP_THETA must be between 0.5 and 1." << std::endl;
        return 0;
    }

    static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue)
    {
        if (rVariable == DAMAGE) rValue = rState[9];
        else if (rVariable == ACCUMULATED_PLASTIC_STRAIN || rVariable == EQUIVALENT_PLASTIC_STRAIN) rValue = rState[6];
        else if (rVariable == HAYHURST_HARDENING_STATE) rValue = rState[7];
        else if (rVariable == HAYHURST_COARSENING) rValue = rState[8];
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
        rState = rPreviousState;
        rState[8] = CalculateCoarsening(rPreviousState[8], DeltaTime);
        const auto set_elastic = [&]() {
            for (std::size_t i = 0; i < 6; ++i) rState[i] += rStrainIncrement[i];
            if (pStateDerivative) {
                *pStateDerivative = StateStrainMatrixType{};
                for (std::size_t i = 0; i < 6; ++i) (*pStateDerivative)[i][i] = 1.0;
            }
            return true;
        };
        if (!(DeltaTime > 0.0)) return set_elastic();

        const Trial<double> trial = CalculateTrial<double>(rPreviousState, rStrainIncrement);
        if (!(trial.EquivalentStress > 0.0)) return set_elastic();
        const double coarsening = CalculateCoarsening(rPreviousState[8], mTheta * DeltaTime);

        // The function of the logarithm of the increment of p has the sign of the rate of the step minus the one of the equations
        const auto function = [&](const double X, double& rDerivative) {
            const auto value = CalculateResidual(trial, DualNumber<1>::Variable(X, 0), rPreviousState, coarsening, DeltaTime);
            rDerivative = value.Derivatives[0];
            return value.Value;
        };
        double upper = std::log(trial.EquivalentStress / (3.0 * mShearModulus * mTheta)), derivative = 0.0, lower = upper - 1.0;
        for (double width = 2.0; function(lower, derivative) > 0.0; width *= 2.0) {
            upper = lower;
            lower -= width;
            if (lower < -700.0) return set_elastic(); // The increment is too small for a real number
        }
        double x = lower;
        for (std::size_t iteration = 0; iteration < 200; ++iteration) {
            ++rIterations;
            const double value = function(x, derivative);
            if (value == 0.0) break;
            (value > 0.0 ? upper : lower) = x;
            const double previous = x;
            x = std::isfinite(value) ? x - value / derivative : 0.5 * (lower + upper);
            if (!(x > lower && x < upper)) x = 0.5 * (lower + upper);
            if (std::abs(x - previous) <= 2.0e-16 * std::max(1.0, std::abs(x)) || x == lower || x == upper) break;
        }

        if (!pStateDerivative) {
            UpdateState(trial, std::exp(x), rPreviousState, rStrainIncrement, rState);
            return true;
        }

        // Derivatives of the equation with respect to the strain and to its unknown
        using DualType = DualNumber<6>;
        std::array<DualType, 6> strain_increment;
        for (std::size_t i = 0; i < 6; ++i) strain_increment[i] = DualType::Variable(rStrainIncrement[i], i);
        const Trial<DualType> dual_trial = CalculateTrial<DualType>(rPreviousState, strain_increment);
        const auto residual = CalculateResidual(dual_trial, DualType(x), rPreviousState, coarsening, DeltaTime);
        function(x, derivative);
        DualType unknown(x);
        for (std::size_t i = 0; i < 6; ++i) unknown.Derivatives[i] = -residual.Derivatives[i] / derivative;
        std::array<DualType, StateSize> state;
        state[8] = DualType(rState[8]);
        UpdateState(dual_trial, exp(unknown), rPreviousState, strain_increment, state);
        for (std::size_t i = 0; i < StateSize; ++i) {
            rState[i] = state[i].Value;
            (*pStateDerivative)[i] = state[i].Derivatives;
        }
        return true;
    }

    template<class T>
    void CalculateStress(const std::array<T, StateSize>& rState, std::array<T, 6>& rStress) const
    {
        std::array<T, 6> elastic_strain;
        std::copy(rState.begin(), rState.begin() + 6, elastic_strain.begin());
        rStress = VoigtOperations::ElasticStress(elastic_strain, mBulkModulus, mShearModulus);
        for (auto& r_stress : rStress) r_stress *= 1.0 - rState[9];
    }

private:
    double mBulkModulus, mShearModulus, mStrainRate, mResistance, mHardening, mHardeningLimit, mCoarseningRate, mCavitation, mTriaxialityExponent, mTheta;

    /// Effective stress at the time theta without creep
    template<class T>
    struct Trial
    {
        std::array<T, 6> Deviator;
        T MeanStress = T(0.0), EquivalentStress = T(0.0), PrincipalDeviator = T(0.0);
    };

    template<class T>
    struct Variables
    {
        T EffectiveStress, Hardening, Damage; /// At the time theta
    };

    template<class T>
    Trial<T> CalculateTrial(const StateType& rPreviousState, const std::array<T, 6>& rStrainIncrement) const
    {
        std::array<T, 6> elastic_strain;
        for (std::size_t i = 0; i < 6; ++i) elastic_strain[i] = rPreviousState[i] + mTheta * rStrainIncrement[i];
        const auto stress = VoigtOperations::ElasticStress(elastic_strain, mBulkModulus, mShearModulus);
        Trial<T> trial;
        trial.Deviator = VoigtOperations::Deviator(stress);
        if (!(GetScalarValue(VoigtOperations::StressContraction(trial.Deviator, trial.Deviator)) > 0.0)) return trial;
        trial.MeanStress = VoigtOperations::Trace(stress) / 3.0;
        trial.EquivalentStress = VoigtOperations::VonMisesNormOfDeviator(trial.Deviator);
        if (mCavitation > 0.0) {
            const auto principal = VoigtOperations::PrincipalValues(trial.Deviator, false);
            trial.PrincipalDeviator = *std::max_element(principal.begin(), principal.end());
        }
        return trial;
    }

    double CalculateCoarsening(const double Previous, const double DeltaTime) const
    {
        return 1.0 - 1.0 / std::cbrt(std::pow(1.0 - Previous, -3) + mCoarseningRate * DeltaTime);
    }

    /// The increment must be smaller than the one that removes all the stress
    template<class TTrial, class T>
    Variables<T> CalculateVariables(const TTrial& rTrial, const T& rIncrement, const StateType& rPreviousState) const
    {
        using std::pow;
        Variables<T> result;
        const T factor = 1.0 - 3.0 * mShearModulus * mTheta * rIncrement / rTrial.EquivalentStress;
        result.EffectiveStress = factor * rTrial.EquivalentStress;
        result.Damage = T(rPreviousState[9]);
        if (mCavitation > 0.0) {
            const T principal = rTrial.MeanStress + factor * rTrial.PrincipalDeviator;
            if (GetScalarValue(principal) > 0.0) {
                const T quotient = principal / result.EffectiveStress;
                result.Damage += mTheta * mCavitation * rIncrement * (mTriaxialityExponent > 0.0 ? pow(quotient, mTriaxialityExponent) : T(1.0));
            }
            // At the end of the step it is not larger than the maximum
            const double limit = rPreviousState[9] + mTheta * (MaximumCreepDamage - rPreviousState[9]);
            if (!(GetScalarValue(result.Damage) < limit)) result.Damage = T(limit);
        }
        const T slope = mHardening * rIncrement / ((1.0 - result.Damage) * result.EffectiveStress);
        result.Hardening = (rPreviousState[7] + mTheta * slope) / (1.0 + mTheta * slope / mHardeningLimit);
        return result;
    }

    /// Logarithm of the quotient between the increment and the one of the equation
    template<class TTrial, class T>
    T CalculateResidual(const TTrial& rTrial, const T& rLogarithm, const StateType& rPreviousState, const double Coarsening, const double DeltaTime) const
    {
        using std::exp;
        using std::log;
        const T increment = exp(rLogarithm);
        if (!(GetScalarValue(rTrial.EquivalentStress) > 3.0 * mShearModulus * mTheta * GetScalarValue(increment))) return T(std::numeric_limits<double>::infinity());
        const Variables<T> variables = CalculateVariables(rTrial, increment, rPreviousState);
        const T argument = variables.EffectiveStress * (1.0 - variables.Hardening) / (mResistance * (1.0 - Coarsening));
        // log(sinh), without overflow nor cancellation
        const T logarithm = GetScalarValue(argument) < 1.0e-3 ? log(argument) + argument * argument / 6.0 : argument + log(0.5 * (1.0 - exp(-2.0 * argument)));
        return rLogarithm - std::log(DeltaTime * mStrainRate) - logarithm;
    }

    template<class T>
    void UpdateState(const Trial<T>& rTrial, const T& rIncrement, const StateType& rPreviousState, const std::array<T, 6>& rStrainIncrement, std::array<T, StateSize>& rState) const
    {
        const auto flow = VoigtOperations::StressToStrainComponents(rTrial.Deviator);
        for (std::size_t i = 0; i < 6; ++i) rState[i] = rPreviousState[i] + rStrainIncrement[i] - 1.5 * rIncrement * flow[i] / rTrial.EquivalentStress;
        rState[6] = rPreviousState[6] + rIncrement;
        const Variables<T> variables = CalculateVariables(rTrial, rIncrement, rPreviousState);
        rState[7] = rPreviousState[7] + (variables.Hardening - rPreviousState[7]) / mTheta;
        rState[9] = rPreviousState[9] + (variables.Damage - rPreviousState[9]) / mTheta;
    }
};

} // namespace Kratos
