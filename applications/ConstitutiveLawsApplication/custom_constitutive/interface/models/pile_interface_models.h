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
#include <array>
#include <cmath>

// Project includes
#include "includes/constitutive_law.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/small_strains/implicit/implicit_model_utilities.h"
#include "custom_utilities/dual_number.h"

namespace Kratos
{

/**
 * @class PileShaftModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Interface between the shaft of a pile, an anchor or a bolt and the solid around it. For CohesiveLaw and EmbeddedBeamInterfaceElement
 * @details The opening is the displacement of the solid minus the one of the beam, with the axial component first and then one (2D) or two lateral ones. The traction s is a force per unit length of the beam:
 *
 *     s = C (u - u_p),   C = diag(k_t, k_n, k_n)
 *     f = ((s_t - r_t) / s_yt)^2 + ((s_n1 - r_n1) / s_yn)^2 + ((s_n2 - r_n2) / s_yn)^2 - 1 <= 0,   r = G u_p
 *
 * with associated flow and linear kinematic hardening. The implicit return has one scalar equation. The strengths are optional: a direction without strength is elastic.
 *
 * Parameters: PILE_SHAFT_AXIAL_STIFFNESS, PILE_SHAFT_LATERAL_STIFFNESS (force / length^2), PILE_SHAFT_AXIAL_STRENGTH, PILE_SHAFT_LATERAL_STRENGTH (force / length) and PILE_SHAFT_HARDENING_MODULUS (force / length^2, zero by
 * default). All of them can change along the pile with accessors.
 */
class PileShaftModel
{
public:
    static constexpr std::size_t StateSize = 4; /// u_p and the plastic work by unit of length
    using StateType = std::array<double, StateSize>;

    explicit PileShaftModel(ConstitutiveLaw::Parameters& rValues)
    {
        namespace Utilities = ImplicitModelUtilities;
        const double axial = Utilities::GetParameter(PILE_SHAFT_AXIAL_STIFFNESS, rValues), lateral = Utilities::GetParameter(PILE_SHAFT_LATERAL_STIFFNESS, rValues);
        mStiffness = {axial, lateral, lateral};
        const double axial_strength = Utilities::GetParameter(PILE_SHAFT_AXIAL_STRENGTH, rValues, 0.0), lateral_strength = Utilities::GetParameter(PILE_SHAFT_LATERAL_STRENGTH, rValues, 0.0);
        const auto get_factor = [](const double Strength) { return Strength > 0.0 ? 1.0 / (Strength * Strength) : 0.0; };
        mFactors = {get_factor(axial_strength), get_factor(lateral_strength), get_factor(lateral_strength)};
        mHardening = Utilities::GetParameter(PILE_SHAFT_HARDENING_MODULUS, rValues, 0.0);
    }

    static int Check(const Properties& rMaterialProperties)
    {
        namespace Utilities = ImplicitModelUtilities;
        Utilities::CheckPositive(PILE_SHAFT_AXIAL_STIFFNESS, rMaterialProperties);
        Utilities::CheckPositive(PILE_SHAFT_LATERAL_STIFFNESS, rMaterialProperties);
        for (const auto* p_variable : {&PILE_SHAFT_AXIAL_STRENGTH, &PILE_SHAFT_LATERAL_STRENGTH}) {
            if (rMaterialProperties.Has(*p_variable)) Utilities::CheckPositive(*p_variable, rMaterialProperties);
        }
        if (rMaterialProperties.Has(PILE_SHAFT_HARDENING_MODULUS)) Utilities::CheckNotNegative(PILE_SHAFT_HARDENING_MODULUS, rMaterialProperties);
        return 0;
    }

    static bool GetInternalVariable(
        const StateType& rState,
        const Variable<double>& rVariable,
        double& rValue)
    {
        if (rVariable != PLASTIC_DISSIPATION) return false;
        rValue = rState[3];
        return true;
    }

    template<class T>
    void CalculateTraction(
        const std::array<T, 3>& rOpening,
        const StateType& rPreviousState,
        const ProcessInfo&,
        std::array<T, 3>& rTraction,
        std::array<T, StateSize>& rState) const
    {
        std::array<T, 3> relative; // s - r with the previous plastic displacement
        T trial(0.0);
        for (std::size_t i = 0; i < 3; ++i) {
            rState[i] = T(rPreviousState[i]);
            relative[i] = mStiffness[i] * (rOpening[i] - rPreviousState[i]) - mHardening * rPreviousState[i];
            trial += mFactors[i] * relative[i] * relative[i];
        }
        rState[3] = T(rPreviousState[3]);

        if (GetScalarValue(trial) > 1.0) {
            // du_p = m dF/ds: each component is the trial one divided by 1 + a m. The equation for m is concave and almost linear with the inverse of the norm
            std::array<double, 3> a;
            for (std::size_t i = 0; i < 3; ++i) a[i] = 2.0 * mFactors[i] * (mStiffness[i] + mHardening);
            const auto calculate = [&](const auto& rMultiplier, const auto& rRelative, double& rDerivative) {
                using ScalarType = std::decay_t<decltype(rRelative[0] * rMultiplier)>;
                ScalarType sum(0.0);
                double derivative = 0.0;
                for (std::size_t i = 0; i < 3; ++i) {
                    const ScalarType denominator = 1.0 + a[i] * rMultiplier;
                    const ScalarType term = mFactors[i] * rRelative[i] * rRelative[i] / (denominator * denominator);
                    sum += term;
                    derivative -= 2.0 * a[i] * GetScalarValue(term) / GetScalarValue(denominator);
                }
                const ScalarType result = 1.0 / sqrt(sum) - 1.0;
                rDerivative = -0.5 * derivative * std::pow(GetScalarValue(sum), -1.5);
                return result;
            };
            std::array<double, 3> values;
            for (std::size_t i = 0; i < 3; ++i) values[i] = GetScalarValue(relative[i]);
            double multiplier = 0.0, derivative = 1.0;
            for (std::size_t iteration = 0; iteration < 50; ++iteration) {
                const double increment = -GetScalarValue(calculate(multiplier, values, derivative)) / derivative;
                multiplier += increment;
                if (std::abs(increment) <= 1.0e-15 * multiplier) break;
            }
            // One more iteration with the derivatives of the trial traction
            const T final_multiplier = multiplier - calculate(multiplier, relative, derivative) / derivative;
            for (std::size_t i = 0; i < 3; ++i) {
                const T increment = 2.0 * mFactors[i] * final_multiplier * relative[i] / (1.0 + a[i] * final_multiplier);
                rState[i] += increment;
                rState[3] += increment * mStiffness[i] * (rOpening[i] - rState[i]);
            }
        }
        for (std::size_t i = 0; i < 3; ++i) rTraction[i] = mStiffness[i] * (rOpening[i] - rState[i]);
    }

    /// Without the energy of the hardening
    double CalculateStrainEnergy(
        const std::array<double, 3>& rOpening,
        const StateType& rState) const
    {
        double energy = 0.0;
        for (std::size_t i = 0; i < 3; ++i) energy += 0.5 * mStiffness[i] * std::pow(rOpening[i] - rState[i], 2);
        return energy;
    }

private:
    std::array<double, 3> mStiffness, mFactors;
    double mHardening;
};

/**
 * @class PileTipModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Base of a pile, for CohesiveLaw and EmbeddedBeamInterfaceElement with one node
 * @details The first component of the opening is the axial one, in the outward direction, so it is negative if the pile pushes the solid. There is only force in compression, with a limit. The settlement over the limit is permanent, so after an unloading
 * the base has a gap. There is no lateral force.
 *
 * Parameters: PILE_TIP_STIFFNESS (force / length) and, optionally, PILE_TIP_STRENGTH (force)
 */
class PileTipModel
{
public:
    static constexpr std::size_t StateSize = 2; /// The permanent settlement and the plastic work
    using StateType = std::array<double, StateSize>;

    explicit PileTipModel(ConstitutiveLaw::Parameters& rValues)
        : mStiffness(ImplicitModelUtilities::GetParameter(PILE_TIP_STIFFNESS, rValues)),
          mStrength(ImplicitModelUtilities::GetParameter(PILE_TIP_STRENGTH, rValues, 0.0))
    {
    }

    static int Check(const Properties& rMaterialProperties)
    {
        ImplicitModelUtilities::CheckPositive(PILE_TIP_STIFFNESS, rMaterialProperties);
        if (rMaterialProperties.Has(PILE_TIP_STRENGTH)) ImplicitModelUtilities::CheckPositive(PILE_TIP_STRENGTH, rMaterialProperties);
        return 0;
    }

    static bool GetInternalVariable(
        const StateType& rState,
        const Variable<double>& rVariable,
        double& rValue)
    {
        if (rVariable != PLASTIC_DISSIPATION) return false;
        rValue = rState[1];
        return true;
    }

    template<class T>
    void CalculateTraction(
        const std::array<T, 3>& rOpening,
        const StateType& rPreviousState,
        const ProcessInfo&,
        std::array<T, 3>& rTraction,
        std::array<T, StateSize>& rState) const
    {
        rTraction = {T(0.0), T(0.0), T(0.0)};
        rState = {T(rPreviousState[0]), T(rPreviousState[1])};
        const T force = mStiffness * (rOpening[0] - rPreviousState[0]);
        if (mStrength > 0.0 && GetScalarValue(force) < -mStrength) {
            rTraction[0] = T(-mStrength);
            rState[0] = rOpening[0] + mStrength / mStiffness;
            rState[1] += -mStrength * (rState[0] - rPreviousState[0]);
        } else if (GetScalarValue(force) < 0.0) {
            rTraction[0] = force;
        }
    }

    double CalculateStrainEnergy(
        const std::array<double, 3>& rOpening,
        const StateType& rState) const
    {
        return 0.5 * mStiffness * std::pow(std::min(rOpening[0] - rState[0], 0.0), 2);
    }

private:
    double mStiffness, mStrength;
};

} // namespace Kratos
