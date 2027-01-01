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
#include <cstddef>
#include <limits>

// Project includes
#include "includes/constitutive_law.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/small_strains/implicit/implicit_model_utilities.h"
#include "custom_constitutive/small_strains/implicit/models/von_mises_flow_model.h"

namespace Kratos
{

/**
 * @class LemaitreCreepModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Creep of metals with strain hardening (Lemaitre) or without it (Norton), for ImplicitIntegrator
 * @details The rate of the accumulated creep strain p is, with J the von Mises stress,
 *
 *     dp/dt = ( J / (CREEP_K p^CREEP_M_INVERSE) )^CREEP_N
 *
 * With CREEP_M_INVERSE = 0, which is the default value, it is the law of Norton. The parameters can depend on the temperature
 * with a table. There is not a threshold. The units of CREEP_K depend on the unit of time.
 *
 * In a step the equation for dp is
 *
 *     J_trial - 3 mu theta dp - K (dp/dt)^(1/n) (p_n + theta dp)^(1/m) = 0
 *
 * The left side always decreases with dp, so the logarithm of dp is found with a Newton method inside an interval, which
 * converges for any increment of time. CREEP_THETA is 1 (backward Euler, the default value) or a smaller number down to 0.5,
 * which is the midpoint rule, of second order. The midpoint rule needs steps smaller than the relaxation time.
 *
 * Reference: J. Lemaitre, J.-L. Chaboche, Mechanics of Solid Materials, Cambridge University Press, 1990, chapter 6.
 */
class LemaitreCreepModel
    : public VonMisesFlowModel<LemaitreCreepModel>
{
public:
    double Resistance = 0.0;
    double Exponent = 1.0;
    double HardeningExponent = 0.0; /// 1/m

    LemaitreCreepModel() = default;

    explicit LemaitreCreepModel(ConstitutiveLaw::Parameters& rValues)
    {
        ImplicitModelUtilities::CalculateElasticModuli(rValues, BulkModulus, ShearModulus);
        Resistance = ImplicitModelUtilities::GetParameter(CREEP_K, rValues);
        Exponent = ImplicitModelUtilities::GetParameter(CREEP_N, rValues);
        HardeningExponent = ImplicitModelUtilities::GetParameter(CREEP_M_INVERSE, rValues, 0.0);
        Theta = ImplicitModelUtilities::GetParameter(CREEP_THETA, rValues, 1.0);
    }

    static int Check(const Properties& rMaterialProperties)
    {
        ImplicitModelUtilities::CheckElasticModuli(rMaterialProperties);
        ImplicitModelUtilities::CheckPositive(CREEP_K, rMaterialProperties);
        ImplicitModelUtilities::CheckPositive(CREEP_N, rMaterialProperties);
        if (ImplicitModelUtilities::HasParameter(CREEP_M_INVERSE, rMaterialProperties)) {
            ImplicitModelUtilities::CheckNotNegative(CREEP_M_INVERSE, rMaterialProperties);
        }
        KRATOS_ERROR_IF(rMaterialProperties.Has(CREEP_THETA) && !(rMaterialProperties[CREEP_THETA] >= 0.5 && rMaterialProperties[CREEP_THETA] <= 1.0))
            << "CREEP_THETA must be between 0.5 and 1." << std::endl;
        return 0;
    }

    /// Internal variables that can be written. Returns false if the model does not have the variable
    static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue)
    {
        if (rVariable == ACCUMULATED_PLASTIC_STRAIN || rVariable == EQUIVALENT_PLASTIC_STRAIN) {
            rValue = rState[6];
            return true;
        }
        return false;
    }

    template<class T>
    T CalculateResistance(const T& rPlasticIncrement, const T& rPlasticStrain, const double DeltaTime) const
    {
        using std::exp;
        using std::log;
        T exponent = log(rPlasticIncrement / DeltaTime) / Exponent;
        if (HardeningExponent > 0.0) exponent += HardeningExponent * log(rPlasticStrain);
        return Resistance * exp(exponent);
    }

    std::array<double, 2> CalculateResistanceSlopes(const double PlasticIncrement, const double PlasticStrain, const double DeltaTime) const
    {
        const double resistance = CalculateResistance(PlasticIncrement, PlasticStrain, DeltaTime);
        return {resistance / (Exponent * PlasticIncrement), HardeningExponent > 0.0 ? resistance * HardeningExponent / PlasticStrain : 0.0};
    }

    /// There is always creep, except without time, without stress, or when the increment is too small for a real number
    bool IsElastic(const StateType& rPreviousState, const StrainType& rStrainIncrement, const double DeltaTime) const
    {
        const double trial_stress = CalculateTrialStress(rPreviousState, rStrainIncrement);
        return !(DeltaTime > 0.0) || !(trial_stress > 0.0) || SolveLogarithmOfIncrement(trial_stress, rPreviousState[6], DeltaTime) < MinimumLogarithm;
    }

    /// The solution of the equations of the step, up to rounding errors
    void CalculateInitialGuess(
        const StateType& rPreviousState,
        const StrainType& rStrainIncrement,
        const double DeltaTime,
        StateType& rIncrement) const
    {
        const double trial_stress = CalculateTrialStress(rPreviousState, rStrainIncrement);
        rIncrement[6] = std::exp(SolveLogarithmOfIncrement(trial_stress, rPreviousState[6], DeltaTime));

        // The flow has the direction of the trial deviator
        StateType trial_state = rPreviousState;
        for (std::size_t i = 0; i < StrainSize; ++i) trial_state[i] += Theta * rStrainIncrement[i];
        StrainType stress;
        CalculateStress(trial_state, stress);
        const auto flow = VoigtOperations::StressToStrainComponents(VoigtOperations::Deviator(stress));
        for (std::size_t i = 0; i < StrainSize; ++i) {
            rIncrement[i] = rStrainIncrement[i] - 1.5 * rIncrement[6] * flow[i] / trial_stress;
        }
    }

    /// When the stress has almost disappeared, its direction has large rounding errors
    double CalculateRoundingFactor(const StateType& rPreviousState, const StateType& rIncrement) const
    {
        StateType state;
        for (std::size_t i = 0; i < StateSize; ++i) state[i] = rPreviousState[i] + Theta * rIncrement[i];
        StrainType stress;
        CalculateStress(state, stress);
        const double equivalent_stress = VoigtOperations::VonMisesNormOfDeviator(VoigtOperations::Deviator(stress));
        return 1.0 + 3.0 * ShearModulus * rIncrement[6] / equivalent_stress;
    }

private:
    static constexpr double MinimumLogarithm = -600.0;

    /// Logarithm of the increment of p. The function of it is the logarithm of the quotient between the resistance and the stress
    double SolveLogarithmOfIncrement(const double TrialStress, const double PreviousStrain, const double DeltaTime) const
    {
        const double stiffness = 3.0 * ShearModulus * Theta;
        const double logarithm_of_resistance = std::log(Resistance) - std::log(DeltaTime) / Exponent;
        const auto function = [&](const double X, double& rDerivative) {
            const double increment = std::exp(X);
            const double stress = TrialStress - stiffness * increment;
            if (!(stress > 0.0)) return std::numeric_limits<double>::infinity();
            double value = logarithm_of_resistance + X / Exponent - std::log(stress);
            rDerivative = 1.0 / Exponent + stiffness * increment / stress;
            if (HardeningExponent > 0.0) {
                const double strain = PreviousStrain + Theta * increment;
                // Without previous strain the logarithm is known also when the increment is very small
                value += HardeningExponent * (PreviousStrain > 0.0 ? std::log(strain) : X + std::log(Theta));
                rDerivative += HardeningExponent * Theta * increment / strain;
            }
            return value;
        };

        // The largest increment is the one of the complete relaxation
        double upper = std::log(TrialStress / stiffness), derivative = 0.0;
        double lower = upper - 1.0;
        for (double width = 2.0; function(lower, derivative) > 0.0; width *= 2.0) {
            upper = lower;
            lower -= width;
            if (lower < 2.0 * MinimumLogarithm) return lower;
        }

        double x = lower;
        for (std::size_t iteration = 0; iteration < 200; ++iteration) {
            const double value = function(x, derivative);
            if (value == 0.0) return x;
            (value > 0.0 ? upper : lower) = x;
            const double previous = x;
            x = std::isfinite(value) ? x - value / derivative : 0.5 * (lower + upper);
            if (!(x > lower && x < upper)) x = 0.5 * (lower + upper);
            if (std::abs(x - previous) <= 2.0e-16 * std::max(1.0, std::abs(x)) || x == lower || x == upper) break;
        }
        return x;
    }
};

} // namespace Kratos
