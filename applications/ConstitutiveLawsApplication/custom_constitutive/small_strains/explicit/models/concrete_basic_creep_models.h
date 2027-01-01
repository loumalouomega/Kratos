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
#include "custom_utilities/voigt_operations.h"

namespace Kratos
{

/// Conditions of a step for the basic creep
struct ConcreteCreepStep
{
    double DeltaTime = 0.0;
    double Humidity = 1.0;              /// At the end of the step
    double TemperatureFactor = 1.0;     /// exp(Q / R (1 / T - 1 / T_ref)), smaller than 1 with a high temperature
    double MeanCompliance = 0.0;        /// Mean strain divided by the mean stress, without the basic creep
    double DeviatoricCompliance = 0.0;  /// The same with the deviators, as tensors
};

/**
 * @class KelvinChainCreep
 * @ingroup ConstitutiveLawsApplication
 * @brief Basic creep of concrete with a chain of Kelvin units, for ConcreteCreepModel
 * @details Each unit has the compliance J_s and the time tau_s:
 *
 *     tau_s deps_s/dt + eps_s = J_s A sb,    sb = int k(age) d(h sig),    A sig = (1 + nu_c) sig - nu_c tr(sig) I
 *     k = (c + a_ref^m) / (c + a^m)
 *
 * with the relative humidity h, the age of the concrete a, and the Poisson ratio of the creep nu_c. In a step sb is linear, and the equations are integrated exactly, so with constant stress the result does
 * not depend on the steps. The temperature changes the speed of the time, and also the one of the age.
 *
 * Parameters: KELVIN_COMPLIANCES and KELVIN_TIMES (up to MaximumNumberOfUnits values), and with default values CREEP_POISSON_RATIO (POISSON_RATIO), CREEP_AGE_EXPONENT (m, 0: without ageing),
 * CREEP_AGE_CONSTANT (c, 0), CREEP_REFERENCE_AGE (a_ref, 1) and CONCRETE_AGE (the age when the analysis starts, 0). The script concrete_creep_tools.py calculates them from the creep functions of the codes.
 *
 * Reference: L. Granger, Comportement differe du beton dans les enceintes de centrales nucleaires, LCPC, 1995. Z.P. Bazant, S.T. Wu, Rate-type creep law of aging concrete based on Maxwell chain, Mater. Struct. 7,
 * 1974, for the exponential algorithm.
 */
class KelvinChainCreep
{
public:
    static constexpr std::size_t MaximumNumberOfUnits = 10;

    /// The last h sig, the last sb, the age after the start and the strains of the units
    static constexpr std::size_t StateSize = 13 + 6 * MaximumNumberOfUnits;

    using StateType = std::array<double, StateSize>;

    explicit KelvinChainCreep(ConstitutiveLaw::Parameters& rValues)
    {
        namespace Utilities = ImplicitModelUtilities;
        const Properties& r_properties = rValues.GetMaterialProperties();
        const Vector& r_compliances = r_properties[KELVIN_COMPLIANCES];
        const Vector& r_times = r_properties[KELVIN_TIMES];
        mNumberOfUnits = r_compliances.size();
        std::copy(r_compliances.begin(), r_compliances.end(), mCompliances.begin());
        std::copy(r_times.begin(), r_times.end(), mTimes.begin());
        mPoissonRatio = Utilities::GetParameter(Utilities::HasParameter(CREEP_POISSON_RATIO, r_properties) ? CREEP_POISSON_RATIO : POISSON_RATIO, rValues);
        mAgeExponent = Utilities::GetParameter(CREEP_AGE_EXPONENT, rValues, 0.0);
        mAgeConstant = Utilities::GetParameter(CREEP_AGE_CONSTANT, rValues, 0.0);
        mReferenceAge = Utilities::GetParameter(CREEP_REFERENCE_AGE, rValues, 1.0);
        mInitialAge = Utilities::GetParameter(CONCRETE_AGE, rValues, 0.0);
    }

    static int Check(const Properties& rMaterialProperties)
    {
        namespace Utilities = ImplicitModelUtilities;
        KRATOS_ERROR_IF_NOT(rMaterialProperties.Has(KELVIN_COMPLIANCES) && rMaterialProperties.Has(KELVIN_TIMES)) << "KELVIN_COMPLIANCES and KELVIN_TIMES must be defined." << std::endl;
        const Vector& r_compliances = rMaterialProperties[KELVIN_COMPLIANCES];
        const Vector& r_times = rMaterialProperties[KELVIN_TIMES];
        KRATOS_ERROR_IF(r_compliances.size() != r_times.size() || r_times.size() == 0 || r_times.size() > MaximumNumberOfUnits)
            << "KELVIN_COMPLIANCES and KELVIN_TIMES must have the same size, from 1 to " << MaximumNumberOfUnits << "." << std::endl;
        for (const double compliance : r_compliances) KRATOS_ERROR_IF_NOT(compliance >= 0.0) << "KELVIN_COMPLIANCES has negative values." << std::endl;
        for (const double time : r_times) KRATOS_ERROR_IF_NOT(time > 0.0) << "KELVIN_TIMES must have positive values." << std::endl;
        if (rMaterialProperties.Has(CREEP_POISSON_RATIO)) {
            KRATOS_ERROR_IF_NOT(rMaterialProperties[CREEP_POISSON_RATIO] > -1.0 && rMaterialProperties[CREEP_POISSON_RATIO] <= 0.5) << "CREEP_POISSON_RATIO must be between -1 and 0.5." << std::endl;
        }
        if (rMaterialProperties.Has(CREEP_AGE_EXPONENT)) {
            Utilities::CheckNotNegative(CREEP_AGE_EXPONENT, rMaterialProperties);
            Utilities::CheckPositive(CREEP_REFERENCE_AGE, rMaterialProperties);
            if (Utilities::HasParameter(CREEP_AGE_CONSTANT, rMaterialProperties)) Utilities::CheckNotNegative(CREEP_AGE_CONSTANT, rMaterialProperties);
            if (Utilities::HasParameter(CONCRETE_AGE, rMaterialProperties)) Utilities::CheckNotNegative(CONCRETE_AGE, rMaterialProperties);
        }
        return 0;
    }

    /**
     * @brief Stress at the end of a step
     * @param rStrain Sum of the elastic strain and the creep strains, as a tensor (without the factor 2 in the shear components)
     */
    template<class T>
    void Solve(
        const std::array<T, 6>& rStrain,
        const ConcreteCreepStep& rStep,
        const StateType& rPreviousState,
        std::array<T, 6>& rStress,
        std::array<T, StateSize>& rState) const
    {
        const double delta_time = rStep.DeltaTime / rStep.TemperatureFactor;
        const double age = mInitialAge + rPreviousState[12] + 0.5 * delta_time;
        const double ageing = mAgeExponent > 0.0 ? (mAgeConstant + std::pow(mReferenceAge, mAgeExponent)) / (mAgeConstant + std::pow(age, mAgeExponent)) : 1.0;

        // The strains of the units without the part of the new stress
        std::array<double, MaximumNumberOfUnits> decays{}, factors{};
        std::array<double, 6> history{}, driving;
        double sum = 0.0;
        for (std::size_t s = 0; s < mNumberOfUnits; ++s) {
            const double x = delta_time / mTimes[s];
            decays[s] = std::exp(-x);
            factors[s] = mCompliances[s] * (x > 1.0e-5 ? 1.0 + std::expm1(-x) / x : 0.5 * x - x * x / 6.0);
            sum += factors[s];
            for (std::size_t i = 0; i < 6; ++i) driving[i] = mCompliances[s] * (1.0 - decays[s]) * rPreviousState[6 + i] - factors[s] * ageing * rPreviousState[i];
            const auto strain = ApplyPoisson(driving);
            for (std::size_t i = 0; i < 6; ++i) history[i] += decays[s] * rPreviousState[13 + 6 * s + i] + strain[i];
        }

        std::array<T, 6> strain = rStrain;
        for (std::size_t i = 0; i < 6; ++i) strain[i] -= history[i];
        const T mean_strain = VoigtOperations::Trace(strain) / 3.0;
        const T mean_stress = mean_strain / (rStep.MeanCompliance + sum * ageing * rStep.Humidity * (1.0 - 2.0 * mPoissonRatio));
        const double deviatoric_compliance = rStep.DeviatoricCompliance + sum * ageing * rStep.Humidity * (1.0 + mPoissonRatio);
        for (std::size_t i = 0; i < 6; ++i) rStress[i] = (i < 3 ? T(strain[i] - mean_strain) : strain[i]) / deviatoric_compliance + (i < 3 ? mean_stress : T(0.0));

        // The state
        for (std::size_t i = 0; i < 6; ++i) {
            rState[i] = rStep.Humidity * rStress[i];
            rState[6 + i] = rPreviousState[6 + i] + ageing * (rState[i] - rPreviousState[i]);
        }
        rState[12] = rPreviousState[12] + delta_time;
        for (std::size_t s = 0; s < MaximumNumberOfUnits; ++s) {
            std::array<T, 6> unit_driving;
            for (std::size_t i = 0; i < 6; ++i) unit_driving[i] = s < mNumberOfUnits ? T(mCompliances[s] * (1.0 - decays[s]) * rPreviousState[6 + i] + factors[s] * (rState[6 + i] - rPreviousState[6 + i])) : T(0.0);
            const auto unit_strain = ApplyPoisson(unit_driving);
            for (std::size_t i = 0; i < 6; ++i) rState[13 + 6 * s + i] = decays[s] * rPreviousState[13 + 6 * s + i] + unit_strain[i];
        }
    }

private:
    std::size_t mNumberOfUnits;
    std::array<double, MaximumNumberOfUnits> mCompliances, mTimes;
    double mPoissonRatio, mAgeExponent, mAgeConstant, mReferenceAge, mInitialAge;

    /// Strain of an elastic material with a unit modulus, as a tensor
    template<class T>
    std::array<T, 6> ApplyPoisson(const std::array<T, 6>& rStress) const
    {
        const T volumetric = mPoissonRatio * VoigtOperations::Trace(rStress);
        std::array<T, 6> strain;
        for (std::size_t i = 0; i < 6; ++i) strain[i] = (1.0 + mPoissonRatio) * rStress[i] - (i < 3 ? volumetric : T(0.0));
        return strain;
    }
};

/**
 * @class BurgersCreep
 * @ingroup ConstitutiveLawsApplication
 * @brief Basic creep of concrete with the Burgers model, for ConcreteCreepModel
 * @details The spherical (mean value) and the deviatoric parts have a Kelvin unit and a dashpot each one. With s = h sig, where h is the relative humidity,
 *
 *     eta_r deps_r/dt + k_r eps_r = s,    deps_i/dt = s / (eta_i exp(e_i / kappa)),    de_i/dt = |deps_i/dt|
 *
 * e_i is the length of the path of the permanent strain, the same one for both parts. It is the norm of the permanent strain if its direction does not change. The viscosity grows with it, so the creep is a
 * logarithm of the time. Kelvin units are integrated exactly for a linear stress, and the dashpots for a constant one.
 *
 * The factor of the temperature multiplies the stiffnesses, the viscosities and kappa.
 *
 * Parameters: BURGERS_SPHERICAL_STIFFNESS, BURGERS_SPHERICAL_VISCOSITY (the Kelvin unit), BURGERS_SPHERICAL_PERMANENT_VISCOSITY, BURGERS_DEVIATORIC_STIFFNESS, BURGERS_DEVIATORIC_VISCOSITY,
 * BURGERS_DEVIATORIC_PERMANENT_VISCOSITY and BURGERS_CONSOLIDATION_STRAIN (kappa).
 *
 * References: F. Benboudjema, F. Meftah, J.M. Torrenti, Interaction between drying, shrinkage, creep and cracking phenomena in concrete, Eng. Struct. 27, 2005. A. Sellier, L. Buffo-Lacarriere, Towards a simple
 * and unified modelling of basic creep, shrinkage and drying creep for concrete, Eur. J. Environ. Civ. Eng. 13, 2009, for the consolidation.
 */
class BurgersCreep
{
public:
    /// The last h sig, the strain of the Kelvin units, the permanent strain and the length of its path
    static constexpr std::size_t StateSize = 19;

    using StateType = std::array<double, StateSize>;

    explicit BurgersCreep(ConstitutiveLaw::Parameters& rValues)
    {
        namespace Utilities = ImplicitModelUtilities;
        mStiffness = {Utilities::GetParameter(BURGERS_SPHERICAL_STIFFNESS, rValues), Utilities::GetParameter(BURGERS_DEVIATORIC_STIFFNESS, rValues)};
        mViscosity = {Utilities::GetParameter(BURGERS_SPHERICAL_VISCOSITY, rValues), Utilities::GetParameter(BURGERS_DEVIATORIC_VISCOSITY, rValues)};
        mPermanentViscosity = {Utilities::GetParameter(BURGERS_SPHERICAL_PERMANENT_VISCOSITY, rValues), Utilities::GetParameter(BURGERS_DEVIATORIC_PERMANENT_VISCOSITY, rValues)};
        mConsolidation = Utilities::GetParameter(BURGERS_CONSOLIDATION_STRAIN, rValues);
    }

    static int Check(const Properties& rMaterialProperties)
    {
        for (const auto* p_variable : {&BURGERS_SPHERICAL_STIFFNESS, &BURGERS_SPHERICAL_VISCOSITY, &BURGERS_SPHERICAL_PERMANENT_VISCOSITY, &BURGERS_DEVIATORIC_STIFFNESS, &BURGERS_DEVIATORIC_VISCOSITY,
                &BURGERS_DEVIATORIC_PERMANENT_VISCOSITY, &BURGERS_CONSOLIDATION_STRAIN}) ImplicitModelUtilities::CheckPositive(*p_variable, rMaterialProperties);
        return 0;
    }

    /// See KelvinChainCreep
    template<class T>
    void Solve(
        const std::array<T, 6>& rStrain,
        const ConcreteCreepStep& rStep,
        const StateType& rPreviousState,
        std::array<T, 6>& rStress,
        std::array<T, StateSize>& rState) const
    {
        const double consolidation = mConsolidation * rStep.TemperatureFactor;
        const auto previous_stress = Split(Extract(rPreviousState, 0)), previous_reversible = Split(Extract(rPreviousState, 6));
        const auto permanent = Split(Extract(rPreviousState, 12));
        const auto strain = Split(rStrain);

        // The strain without the history, and the compliance of each part: a + b psi
        SplitVector<T> target;
        std::array<double, 2> decays, factors, compliances, dashpots, amplitudes;
        const double inverse_growth = std::exp(-rPreviousState[18] / consolidation);
        for (std::size_t k = 0; k < 2; ++k) {
            const double x = rStep.DeltaTime * mStiffness[k] / mViscosity[k];
            decays[k] = std::exp(-x);
            amplitudes[k] = 1.0 / (mStiffness[k] * rStep.TemperatureFactor);
            factors[k] = amplitudes[k] * (x > 1.0e-5 ? 1.0 + std::expm1(-x) / x : 0.5 * x - x * x / 6.0);
            compliances[k] = (k == 0 ? rStep.MeanCompliance : rStep.DeviatoricCompliance) + factors[k] * rStep.Humidity;
            dashpots[k] = rStep.DeltaTime * inverse_growth * rStep.Humidity / (mPermanentViscosity[k] * rStep.TemperatureFactor);
        }
        auto get_history = [&](const std::size_t k, const double Stress, const double Reversible) { return decays[k] * Reversible + (amplitudes[k] * (1.0 - decays[k]) - factors[k]) * Stress; };
        target.Mean = strain.Mean - get_history(0, previous_stress.Mean, previous_reversible.Mean) - permanent.Mean;
        for (std::size_t i = 0; i < 6; ++i) target.Deviator[i] = strain.Deviator[i] - get_history(1, previous_stress.Deviator[i], previous_reversible.Deviator[i]) - permanent.Deviator[i];

        // psi = ln(1 + w) / w, where w = |rate of the permanent strain at the beginning| dt / kappa with the final stress. The increment of the permanent strain is psi multiplied by the one with that rate.
        // w decreases with psi, so there is only one solution, between 0 and 1
        const T mean_square = 3.0 * target.Mean * target.Mean;
        const T deviatoric_square = VoigtOperations::StressContraction(target.Deviator, target.Deviator);
        double psi = 1.0, slope = 1.0;
        if (rStep.DeltaTime > 0.0) {
            using ScalarDualType = DualNumber<1>;
            auto calculate = [&](const double Psi) {
                return Residual(ScalarDualType::Variable(Psi, 0), ScalarDualType(GetScalarValue(mean_square)), ScalarDualType(GetScalarValue(deviatoric_square)), compliances, dashpots, consolidation);
            };
            double lower = 0.0, upper = 1.0;
            auto residual = calculate(psi);
            for (std::size_t i = 0; i < 100; ++i) {
                (residual.Value > 0.0 ? upper : lower) = psi;
                double next = psi - residual.Value / residual.Derivatives[0];
                if (!(next >= lower && next <= upper)) next = 0.5 * (lower + upper);
                if (std::abs(next - psi) <= 1.0e-16 || residual.Value == 0.0) break;
                psi = next;
                residual = calculate(psi);
            }
            slope = residual.Derivatives[0];
        }
        // One more iteration has the derivatives
        const T factor = psi - Residual(T(psi), mean_square, deviatoric_square, compliances, dashpots, consolidation) / slope;

        // The state
        SplitVector<T> stress;
        stress.Mean = target.Mean / (compliances[0] + dashpots[0] * factor);
        for (std::size_t i = 0; i < 6; ++i) stress.Deviator[i] = target.Deviator[i] / (compliances[1] + dashpots[1] * factor);
        for (std::size_t i = 0; i < 6; ++i) {
            const double is_normal = i < 3 ? 1.0 : 0.0;
            rStress[i] = stress.Deviator[i] + is_normal * stress.Mean;
            rState[i] = rStep.Humidity * rStress[i];
            rState[6 + i] = get_history(1, previous_stress.Deviator[i], previous_reversible.Deviator[i]) + factors[1] * rStep.Humidity * stress.Deviator[i]
                + is_normal * (get_history(0, previous_stress.Mean, previous_reversible.Mean) + factors[0] * rStep.Humidity * stress.Mean);
            rState[12 + i] = rPreviousState[12 + i] + factor * (dashpots[1] * stress.Deviator[i] + is_normal * dashpots[0] * stress.Mean);
        }
        using std::log;
        rState[18] = rPreviousState[18] + consolidation * log(1.0 + CalculateRate(factor, mean_square, deviatoric_square, compliances, dashpots, consolidation));
    }

private:
    template<class T>
    struct SplitVector
    {
        T Mean;
        std::array<T, 6> Deviator;
    };

    std::array<double, 2> mStiffness, mViscosity, mPermanentViscosity; /// Spherical and deviatoric
    double mConsolidation;

    template<class T>
    static SplitVector<T> Split(const std::array<T, 6>& rTensor)
    {
        return {VoigtOperations::Trace(rTensor) / 3.0, VoigtOperations::Deviator(rTensor)};
    }

    static std::array<double, 6> Extract(const StateType& rState, const std::size_t Begin)
    {
        std::array<double, 6> result;
        std::copy(rState.begin() + Begin, rState.begin() + Begin + 6, result.begin());
        return result;
    }

    /// w, see Solve
    template<class T>
    static T CalculateRate(
        const T& rPsi,
        const T& rMeanSquare,
        const T& rDeviatoricSquare,
        const std::array<double, 2>& rCompliances,
        const std::array<double, 2>& rDashpots,
        const double Consolidation)
    {
        using std::sqrt;
        const T mean = rDashpots[0] / (rCompliances[0] + rDashpots[0] * rPsi), deviatoric = rDashpots[1] / (rCompliances[1] + rDashpots[1] * rPsi);
        const T square = mean * mean * rMeanSquare + deviatoric * deviatoric * rDeviatoricSquare;
        return square > T(0.0) ? T(sqrt(square) / Consolidation) : T(0.0);
    }

    template<class T>
    static T Residual(
        const T& rPsi,
        const T& rMeanSquare,
        const T& rDeviatoricSquare,
        const std::array<double, 2>& rCompliances,
        const std::array<double, 2>& rDashpots,
        const double Consolidation)
    {
        using std::log;
        const T w = CalculateRate(rPsi, rMeanSquare, rDeviatoricSquare, rCompliances, rDashpots, Consolidation);
        if (w < T(1.0e-4)) return rPsi - (1.0 - w * (0.5 - w * (1.0 / 3.0 - 0.25 * w)));
        return rPsi - log(1.0 + w) / w;
    }
};

} // namespace Kratos
