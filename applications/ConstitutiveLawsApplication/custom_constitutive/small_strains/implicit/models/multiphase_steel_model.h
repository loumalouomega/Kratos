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
#include "includes/mat_variables.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/small_strains/implicit/implicit_model_utilities.h"
#include "custom_utilities/dual_number.h"
#include "custom_utilities/voigt_operations.h"

namespace Kratos
{

/**
 * @class MultiphaseSteelModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Plasticity of a steel with transformations of phase, for SmallStrainImplicitLaw
 * @details TEMPERATURE and the shares of the cold phases (FERRITE_FRACTION, PEARLITE_FRACTION, BAINITE_FRACTION, MARTENSITE_FRACTION, and the rest is austenite) are nodal historical variables, see MetallurgicalPhasesUtility. With z = sum of z_k:
 *
 *     thermal strain          z a_f (T - T_ref) + (1 - z) (a_a (T - T_ref) - D)
 *     transformation strain   d eps_tp = 3/2 s sum_k K_k F'(z) <dz_k> ,   F(z) = z (2 - z)
 *     yield stress            (1 - h(z)) s_a(p_a) + h(z) sum_k (z_k / z) s_k(p_k) ,   s_k(p) = yield stress + hardening modulus p
 *
 * with the coefficients a_f = THERMAL_EXPANSION_COEFFICIENT and a_a = AUSTENITE_THERMAL_EXPANSION, D = AUSTENITE_COMPACTNESS_STRAIN (the strain between both at T_ref = REFERENCE_TEMPERATURE) and K_k = FERRITE_TRANSFORMATION_PLASTICITY, etc.
 * So the strain is zero in the cold phases at T_ref. The parameters of each phase are FERRITE_YIELD_STRESS, FERRITE_HARDENING_MODULUS, etc. All can depend on the temperature with accessors.
 *
 * - h(z) is the numerical result of Leblond, or z^PHASE_MIXTURE_EXPONENT if it is given.
 * - Each phase has its own hardening p_k. The new part of a phase has the one of its parent multiplied by HARDENING_TRANSMISSION (0 by default).
 * - Annealing, with ANNEALING_TIME (without it there is none): dp_k/dt = -(p_k - r p_k0) / ANNEALING_TIME, where p_k0 is the hardening without annealing and r = ANNEALING_RESIDUAL_HARDENING. It is integrated exactly.
 * - The yield stresses of bainite and martensite change with TEMPERED_BAINITE_SHARE and TEMPERED_MARTENSITE_SHARE until TEMPERED_BAINITE_YIELD_STRESS and TEMPERED_MARTENSITE_YIELD_STRESS, if they are given.
 *
 * All the equations of the step are linear in the increment of the plastic strain, so there are no iterations. With a constant stress, a full transformation gives eps_tp = K sigma for any number of steps.
 *
 * Reference: J.B. Leblond, Mathematical modelling of transformation plasticity in steels II: coupling with strain hardening phenomena, International Journal of Plasticity 5, 1989.
 */
class MultiphaseSteelModel
{
public:
    static constexpr bool IntegratesItself = true;
    static constexpr std::size_t StrainSize = 6;
    static constexpr std::size_t StateSize = 21; /// Elastic strain, p, the hardening of the 5 phases, the ones without annealing, and the 4 shares
    static constexpr std::size_t Austenite = 4;

    using StrainType = std::array<double, StrainSize>;
    using StateType = std::array<double, StateSize>;
    using StateStrainMatrixType = std::array<StrainType, StateSize>;

    explicit MultiphaseSteelModel(ConstitutiveLaw::Parameters& rValues)
    {
        namespace Utilities = ImplicitModelUtilities;
        Utilities::CalculateElasticModuli(rValues, mBulkModulus, mShearModulus);

        const auto& r_node = rValues.GetElementGeometry()[0];
        const auto fractions = Fractions();
        KRATOS_ERROR_IF(std::none_of(fractions.begin(), fractions.end(), [&](const Variable<double>* pVariable) { return r_node.SolutionStepsDataHas(*pVariable); }))
            << "The law of the steel needs the shares of the phases, such as FERRITE_FRACTION, as nodal variables." << std::endl;
        for (std::size_t i = 0; i < 4; ++i) {
            mFractions[i] = std::clamp(GetField(*Fractions()[i], rValues, 0), 0.0, 1.0);
            mPreviousFractions[i] = r_node.GetBufferSize() > 1 ? std::clamp(GetField(*Fractions()[i], rValues, 1), 0.0, 1.0) : mFractions[i];
        }
        mColdFraction = std::min(1.0, mFractions[0] + mFractions[1] + mFractions[2] + mFractions[3]);

        for (std::size_t i = 0; i < 5; ++i) {
            mYieldStress[i] = Utilities::GetParameter(*YieldStresses()[i], rValues);
            mHardening[i] = Utilities::GetParameter(*HardeningModuli()[i], rValues, 0.0);
            if (i < 4) mTransformationPlasticity[i] = Utilities::GetParameter(*TransformationPlasticities()[i], rValues, 0.0);
        }
        const double bainite = GetField(TEMPERED_BAINITE_SHARE, rValues, 0), martensite = GetField(TEMPERED_MARTENSITE_SHARE, rValues, 0);
        mYieldStress[2] += bainite * (Utilities::GetParameter(TEMPERED_BAINITE_YIELD_STRESS, rValues, mYieldStress[2]) - mYieldStress[2]);
        mYieldStress[3] += martensite * (Utilities::GetParameter(TEMPERED_MARTENSITE_YIELD_STRESS, rValues, mYieldStress[3]) - mYieldStress[3]);

        const double mixture_exponent = Utilities::GetParameter(PHASE_MIXTURE_EXPONENT, rValues, 0.0);
        mMixture = mixture_exponent > 0.0 ? std::pow(mColdFraction, mixture_exponent) : CalculateLeblondMixture(mColdFraction);
        mTransmission = Utilities::GetParameter(HARDENING_TRANSMISSION, rValues, 0.0);
        mAnnealingTime = Utilities::GetParameter(ANNEALING_TIME, rValues, 0.0);
        mResidualHardening = Utilities::GetParameter(ANNEALING_RESIDUAL_HARDENING, rValues, 0.0);

        const double expansion = Utilities::GetParameter(THERMAL_EXPANSION_COEFFICIENT, rValues, 0.0);
        const double reference_temperature = Utilities::GetParameter(REFERENCE_TEMPERATURE, rValues, 0.0);
        const double increment = GetField(TEMPERATURE, rValues, 0, reference_temperature) - reference_temperature;
        mFreeStrain = mColdFraction * expansion * increment + (1.0 - mColdFraction) * (Utilities::GetParameter(AUSTENITE_THERMAL_EXPANSION, rValues, expansion) * increment - Utilities::GetParameter(AUSTENITE_COMPACTNESS_STRAIN, rValues, 0.0));
    }

    static int Check(const Properties& rMaterialProperties)
    {
        namespace Utilities = ImplicitModelUtilities;
        Utilities::CheckElasticModuli(rMaterialProperties);
        for (const auto* p_variable : YieldStresses()) Utilities::CheckPositive(*p_variable, rMaterialProperties);
        for (const auto& r_variables : {HardeningModuli(), std::array<const Variable<double>*, 5>{&PHASE_MIXTURE_EXPONENT, &HARDENING_TRANSMISSION, &ANNEALING_TIME, &ANNEALING_RESIDUAL_HARDENING, &AUSTENITE_COMPACTNESS_STRAIN}}) {
            for (const auto* p_variable : r_variables) if (Utilities::HasParameter(*p_variable, rMaterialProperties)) Utilities::CheckNotNegative(*p_variable, rMaterialProperties);
        }
        for (const auto* p_variable : TransformationPlasticities()) if (Utilities::HasParameter(*p_variable, rMaterialProperties)) Utilities::CheckNotNegative(*p_variable, rMaterialProperties);
        for (const auto* p_variable : {&HARDENING_TRANSMISSION, &ANNEALING_RESIDUAL_HARDENING}) KRATOS_ERROR_IF(rMaterialProperties.Has(*p_variable) && rMaterialProperties[*p_variable] > 1.0) << p_variable->Name() << " must not be larger than 1." << std::endl;
        if (Utilities::HasParameter(THERMAL_EXPANSION_COEFFICIENT, rMaterialProperties)) Utilities::CheckDefined(REFERENCE_TEMPERATURE, rMaterialProperties);
        return 0;
    }

    static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue)
    {
        if (rVariable == ACCUMULATED_PLASTIC_STRAIN || rVariable == EQUIVALENT_PLASTIC_STRAIN) {
            rValue = rState[6];
            return true;
        }
        return false;
    }

    double CalculateFreeStrain() const { return mFreeStrain; }

    StateType CalculateInitialState(const StrainType& rInitialStress) const
    {
        StateType state{};
        const double mean = VoigtOperations::Trace(rInitialStress) / 3.0;
        for (std::size_t i = 0; i < 3; ++i) state[i] = (rInitialStress[i] - mean) / (2.0 * mShearModulus) + mean / (3.0 * mBulkModulus);
        for (std::size_t i = 3; i < 6; ++i) state[i] = rInitialStress[i] / mShearModulus;
        for (std::size_t i = 0; i < 4; ++i) state[17 + i] = mPreviousFractions[i];
        return state;
    }

    template<class T>
    void CalculateElasticStress(const std::array<T, 6>& rElasticStrain, std::array<T, 6>& rStress) const
    {
        rStress = VoigtOperations::ElasticStress(rElasticStrain, mBulkModulus, mShearModulus);
    }

    bool Integrate(
        const StateType& rPreviousState,
        const StrainType& rStrainIncrement,
        const double DeltaTime,
        StateType& rState,
        StateStrainMatrixType* pStateDerivative,
        std::size_t& rIterations) const
    {
        using DualType = DualNumber<6>;
        std::array<double, 5> hardening, full_hardening;
        std::copy_n(rPreviousState.begin() + 7, 5, hardening.begin());
        std::copy_n(rPreviousState.begin() + 12, 5, full_hardening.begin());
        std::array<double, 4> old_fractions;
        std::copy_n(rPreviousState.begin() + 17, 4, old_fractions.begin());
        TransferHardening(old_fractions, hardening);
        TransferHardening(old_fractions, full_hardening);
        const double transformation = CalculateTransformationFactor(old_fractions);

        const double decay = mAnnealingTime > 0.0 ? std::exp(-DeltaTime / mAnnealingTime) : 1.0;
        for (std::size_t i = 0; i < 5; ++i) hardening[i] = mResidualHardening * full_hardening[i] + (hardening[i] - mResidualHardening * full_hardening[i]) * decay;
        const double kept = mResidualHardening + (1.0 - mResidualHardening) * decay; // Of the hardening of the step

        // Yield stress, which is linear in the increment of p
        const auto weights = CalculateWeights();
        double yield_stress = 0.0, modulus = 0.0;
        for (std::size_t i = 0; i < 5; ++i) {
            yield_stress += weights[i] * (mYieldStress[i] + mHardening[i] * hardening[i]);
            modulus += weights[i] * mHardening[i] * kept;
        }

        std::array<DualType, 6> trial;
        for (std::size_t i = 0; i < 6; ++i) trial[i] = DualType::Variable(rPreviousState[i] + rStrainIncrement[i], i);
        const DualType volumetric = VoigtOperations::Trace(trial) / 3.0;
        const auto deviator = VoigtOperations::Deviator(trial);
        const auto stress_deviator = VoigtOperations::StrainToStressComponents(deviator);
        const DualType square = VoigtOperations::StressContraction(stress_deviator, stress_deviator);
        const double relaxation = 1.0 + 3.0 * mShearModulus * transformation; // Of the plasticity of transformation
        DualType factor(1.0 / relaxation), plastic_increment(0.0);
        if (square.Value > 0.0) {
            const DualType trial_stress = 2.0 * mShearModulus * sqrt(1.5 * square);
            if (trial_stress.Value / relaxation > yield_stress * (1.0 + 1.0e-14)) {
                plastic_increment = (trial_stress - relaxation * yield_stress) / (3.0 * mShearModulus + relaxation * modulus);
                factor = (yield_stress + modulus * plastic_increment) / trial_stress;
                rIterations = 1;
            }
        }

        rState = rPreviousState;
        if (pStateDerivative) for (auto& r_row : *pStateDerivative) r_row.fill(0.0);
        for (std::size_t i = 0; i < 6; ++i) {
            DualType strain = factor * deviator[i];
            if (i < 3) strain += volumetric;
            rState[i] = strain.Value;
            if (pStateDerivative) (*pStateDerivative)[i] = strain.Derivatives;
        }
        rState[6] += plastic_increment.Value;
        for (std::size_t i = 0; i < 5; ++i) {
            rState[7 + i] = hardening[i] + kept * plastic_increment.Value;
            rState[12 + i] = full_hardening[i] + plastic_increment.Value;
        }
        std::copy(mFractions.begin(), mFractions.end(), rState.begin() + 17);
        return true;
    }

private:
    using VariablesType = std::array<const Variable<double>*, 5>;

    double mBulkModulus, mShearModulus, mColdFraction, mMixture, mTransmission, mAnnealingTime, mResidualHardening, mFreeStrain;
    std::array<double, 4> mFractions, mPreviousFractions, mTransformationPlasticity;
    std::array<double, 5> mYieldStress, mHardening;

    static std::array<const Variable<double>*, 4> Fractions() { return {&FERRITE_FRACTION, &PEARLITE_FRACTION, &BAINITE_FRACTION, &MARTENSITE_FRACTION}; }
    static VariablesType YieldStresses() { return {&FERRITE_YIELD_STRESS, &PEARLITE_YIELD_STRESS, &BAINITE_YIELD_STRESS, &MARTENSITE_YIELD_STRESS, &AUSTENITE_YIELD_STRESS}; }
    static VariablesType HardeningModuli() { return {&FERRITE_HARDENING_MODULUS, &PEARLITE_HARDENING_MODULUS, &BAINITE_HARDENING_MODULUS, &MARTENSITE_HARDENING_MODULUS, &AUSTENITE_HARDENING_MODULUS}; }
    static std::array<const Variable<double>*, 4> TransformationPlasticities() { return {&FERRITE_TRANSFORMATION_PLASTICITY, &PEARLITE_TRANSFORMATION_PLASTICITY, &BAINITE_TRANSFORMATION_PLASTICITY, &MARTENSITE_TRANSFORMATION_PLASTICITY}; }

    static double GetField(const Variable<double>& rVariable, ConstitutiveLaw::Parameters& rValues, const std::size_t Step, const double DefaultValue = 0.0)
    {
        const auto& r_geometry = rValues.GetElementGeometry();
        if (!r_geometry[0].SolutionStepsDataHas(rVariable)) return DefaultValue;
        const Vector& r_N = rValues.GetShapeFunctionsValues();
        double value = 0.0;
        for (std::size_t i = 0; i < r_geometry.size(); ++i) value += r_N[i] * r_geometry[i].FastGetSolutionStepValue(rVariable, Step);
        return value;
    }

    /// Part of the yield stress that is given by the cold phases
    static double CalculateLeblondMixture(const double ColdFraction)
    {
        constexpr std::array<std::array<double, 2>, 6> table{{{0.0, 0.0}, {0.125, 0.044}, {0.25, 0.124}, {0.5, 0.391}, {0.75, 0.668}, {1.0, 1.0}}};
        std::size_t i = 0;
        while (i < 4 && ColdFraction > table[i + 1][0]) ++i;
        return table[i][1] + (ColdFraction - table[i][0]) * (table[i + 1][1] - table[i][1]) / (table[i + 1][0] - table[i][0]);
    }

    std::array<double, 5> CalculateWeights() const
    {
        std::array<double, 5> weights{};
        weights[Austenite] = 1.0 - mMixture;
        if (mColdFraction > 0.0) for (std::size_t i = 0; i < 4; ++i) weights[i] = mMixture * mFractions[i] / mColdFraction;
        return weights;
    }

    /// Mean hardening of each phase with its new part
    void TransferHardening(const std::array<double, 4>& rOldFractions, std::array<double, 5>& rHardening) const
    {
        const double austenite = rHardening[Austenite];
        double lost = 0.0, lost_hardening = 0.0, old_cold = 0.0;
        for (std::size_t i = 0; i < 4; ++i) {
            const double increment = mFractions[i] - rOldFractions[i];
            old_cold += rOldFractions[i];
            if (increment > 0.0) {
                rHardening[i] = (rOldFractions[i] * rHardening[i] + increment * mTransmission * austenite) / mFractions[i];
            } else {
                lost -= increment;
                lost_hardening -= increment * rHardening[i];
            }
        }
        const double old_austenite = std::max(0.0, 1.0 - old_cold), new_austenite = 1.0 - mColdFraction;
        if (new_austenite > old_austenite && lost > 0.0) {
            rHardening[Austenite] = (old_austenite * austenite + (new_austenite - old_austenite) * mTransmission * lost_hardening / lost) / new_austenite;
        }
    }

    /// Strain of transformation divided by 3/2 of the deviatoric stress
    double CalculateTransformationFactor(const std::array<double, 4>& rOldFractions) const
    {
        double old_cold = 0.0, formed = 0.0, plasticity = 0.0;
        for (std::size_t i = 0; i < 4; ++i) {
            const double increment = std::max(0.0, mFractions[i] - rOldFractions[i]);
            old_cold += rOldFractions[i];
            formed += increment;
            plasticity += mTransformationPlasticity[i] * increment;
        }
        const double increment = mColdFraction - old_cold;
        if (!(increment > 0.0)) return 0.0;
        return plasticity / formed * (mColdFraction * (2.0 - mColdFraction) - old_cold * (2.0 - old_cold));
    }
};

} // namespace Kratos
