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
#include <utility>

// Project includes
#include "includes/constitutive_law.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/small_strains/implicit/implicit_model_utilities.h"
#include "custom_constitutive/small_strains/uniaxial/uniaxial_law.h"

namespace Kratos
{

/**
 * @class MenegottoPintoModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Cyclic law of steel bars, for UniaxialLaw
 * @details Each branch starts in the last reversal (eps_r, sig_r) with the elastic modulus E, and tends to an asymptote with the
 * slope b E. With (eps_0, sig_0) the intersection of both lines,
 *
 *     e = (eps - eps_r) / (eps_0 - eps_r),   s = (sig - sig_r) / (sig_0 - sig_r)
 *     s = b e + (1 - b) e / (1 + |e|^R)^(1/R),   R = R_0 - A_1 xi / (A_2 + xi)
 *
 * and xi = |eps_m - eps_0| / eps_y, where eps_m is the largest strain reached in the direction of the branch.
 *
 * Parameters: YOUNG_MODULUS, YIELD_STRESS, STRAIN_HARDENING_RATIO (b, 0 by default), MENEGOTTO_PINTO_R0 (20), MENEGOTTO_PINTO_A1 (18.5) and
 * MENEGOTTO_PINTO_A2 (0.15). Optional parameters, without effect by default:
 * - Isotropic hardening: after the strain eps_max, in absolute value, the asymptotes move MENEGOTTO_PINTO_A3 (eps_max / eps_y - MENEGOTTO_PINTO_A4) sig_y.
 * - Buckling: BAR_SLENDERNESS is the quotient between the free length and the diameter of the bar. It reduces the compression with
 *   the average envelope of Dhakal and Maekawa. The compressive strain is measured from the last change of sign of the stress.
 * - Rupture: when the tensile strain is larger than ULTIMATE_STRAIN the stress is zero from then on.
 * The corrosion of a bar is represented with the remaining area in the element, and a smaller ULTIMATE_STRAIN.
 *
 * The law only remembers the last reversal. When a bar is unloaded and loaded again before the yield of the opposite sign, the new branch goes
 * above the previous one by a part of the stress, as in the original model.
 *
 * References: M. Menegotto, P.E. Pinto, IABSE Symposium on Resistance and Ultimate Deformability of Structures, 1973.
 * F.C. Filippou, E.P. Popov, V.V. Bertero, Effects of bond deterioration on hysteretic behavior of reinforced concrete joints, UCB/EERC-83/19, 1983.
 * R.P. Dhakal, K. Maekawa, Modeling for postyield buckling of reinforcement, J. Struct. Eng. 128, 2002.
 */
class MenegottoPintoModel
{
public:
    static constexpr std::size_t StateSize = 11;
    using StateType = std::array<double, StateSize>;

    /// Components of the state
    enum Component : std::size_t {STRAIN, STRESS, DIRECTION, REVERSAL_STRAIN, REVERSAL_STRESS, ASYMPTOTE_STRAIN, CURVATURE,
        MAXIMUM_STRAIN, MINIMUM_STRAIN, BUCKLING_ORIGIN, IS_BROKEN};

    explicit MenegottoPintoModel(ConstitutiveLaw::Parameters& rValues)
    {
        namespace Utilities = ImplicitModelUtilities;
        mYoungModulus = Utilities::GetParameter(YOUNG_MODULUS, rValues);
        mYieldStress = Utilities::GetParameter(YIELD_STRESS, rValues);
        mHardeningRatio = Utilities::GetParameter(STRAIN_HARDENING_RATIO, rValues, 0.0);
        mR0 = Utilities::GetParameter(MENEGOTTO_PINTO_R0, rValues, DefaultR0);
        mA1 = Utilities::GetParameter(MENEGOTTO_PINTO_A1, rValues, DefaultA1);
        mA2 = Utilities::GetParameter(MENEGOTTO_PINTO_A2, rValues, DefaultA2);
        mA3 = Utilities::GetParameter(MENEGOTTO_PINTO_A3, rValues, 0.0);
        mA4 = Utilities::GetParameter(MENEGOTTO_PINTO_A4, rValues, 0.0);
        mSlenderness = Utilities::GetParameter(BAR_SLENDERNESS, rValues, 0.0);
        mUltimateStrain = Utilities::GetParameter(ULTIMATE_STRAIN, rValues, 0.0);
    }

    static int Check(const Properties& rMaterialProperties)
    {
        ImplicitModelUtilities::CheckPositive(YOUNG_MODULUS, rMaterialProperties);
        ImplicitModelUtilities::CheckPositive(YIELD_STRESS, rMaterialProperties);
        const auto value = [&](const Variable<double>& rVariable, const double Default) {
            return rMaterialProperties.Has(rVariable) ? rMaterialProperties[rVariable] : Default;
        };
        const double hardening_ratio = value(STRAIN_HARDENING_RATIO, 0.0);
        KRATOS_ERROR_IF_NOT(hardening_ratio >= 0.0 && hardening_ratio < 1.0) << "STRAIN_HARDENING_RATIO must be between 0 and 1." << std::endl;
        KRATOS_ERROR_IF_NOT(value(MENEGOTTO_PINTO_A1, DefaultA1) >= 0.0 && value(MENEGOTTO_PINTO_A2, DefaultA2) > 0.0
            && value(MENEGOTTO_PINTO_R0, DefaultR0) > value(MENEGOTTO_PINTO_A1, DefaultA1))
            << "The parameters of the curve must satisfy MENEGOTTO_PINTO_R0 > MENEGOTTO_PINTO_A1 >= 0 and MENEGOTTO_PINTO_A2 > 0." << std::endl;
        for (const auto* p_variable : {&MENEGOTTO_PINTO_A3, &BAR_SLENDERNESS, &ULTIMATE_STRAIN}) {
            KRATOS_ERROR_IF(value(*p_variable, 0.0) < 0.0) << p_variable->Name() << " is negative." << std::endl;
        }
        return 0;
    }

    double GetYoungModulus() const { return mYoungModulus; }

    static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue)
    {
        return false;
    }

    UniaxialResponse Calculate(const double Strain, const double DeltaTime, const StateType& rPreviousState, StateType& rState) const
    {
        rState = rPreviousState;
        rState[STRAIN] = Strain;
        if (rPreviousState[IS_BROKEN] > 0.0 || (mUltimateStrain > 0.0 && Strain > mUltimateStrain)) {
            rState[IS_BROKEN] = 1.0;
            rState[STRESS] = 0.0;
            return {0.0, 0.0};
        }

        // The changes of the strain due to rounding errors are not reversals
        const double yield_strain = mYieldStress / mYoungModulus;
        const double increment = Strain - rPreviousState[STRAIN];
        const double direction = rPreviousState[DIRECTION];
        if (std::abs(increment) <= 1.0e-12 * yield_strain) {
            if (direction == 0.0) {
                rState[STRESS] = mYoungModulus * Strain;
                return {rState[STRESS], mYoungModulus};
            }
        } else if (increment * direction <= 0.0) {
            StartBranch(increment > 0.0 ? 1.0 : -1.0, rPreviousState, rState);
        }

        // Curve of the branch
        UniaxialResponse response;
        const double reversal_strain = rState[REVERSAL_STRAIN];
        const double length = rState[ASYMPTOTE_STRAIN] - reversal_strain;
        if (length * rState[DIRECTION] > 1.0e-9 * yield_strain) {
            const double e = (Strain - reversal_strain) / length;
            const double base = 1.0 + std::pow(std::abs(e), rState[CURVATURE]);
            const double root = std::pow(base, -1.0 / rState[CURVATURE]);
            response.Stress = rState[REVERSAL_STRESS] + mYoungModulus * length * e * (mHardeningRatio + (1.0 - mHardeningRatio) * root);
            response.Tangent = mYoungModulus * (mHardeningRatio + (1.0 - mHardeningRatio) * root / base);
        } else { // The branch starts in its asymptote
            response.Tangent = mHardeningRatio * mYoungModulus;
            response.Stress = rState[REVERSAL_STRESS] + response.Tangent * (Strain - reversal_strain);
        }

        // The unloading of a buckled bar is elastic
        if (mSlenderness > 0.0 && rState[DIRECTION] < 0.0 && response.Stress < 0.0) {
            const auto [factor, slope] = CalculateBucklingFactor(rState[BUCKLING_ORIGIN] - Strain);
            response.Tangent = factor * response.Tangent - slope * response.Stress;
            response.Stress *= factor;
        }

        rState[MAXIMUM_STRAIN] = std::max(rPreviousState[MAXIMUM_STRAIN], Strain);
        rState[MINIMUM_STRAIN] = std::min(rPreviousState[MINIMUM_STRAIN], Strain);
        rState[STRESS] = response.Stress;
        return response;
    }

private:
    static constexpr double DefaultR0 = 20.0;
    static constexpr double DefaultA1 = 18.5;
    static constexpr double DefaultA2 = 0.15;

    double mYoungModulus, mYieldStress, mHardeningRatio, mR0, mA1, mA2, mA3, mA4, mSlenderness, mUltimateStrain;

    void StartBranch(const double Direction, const StateType& rPreviousState, StateType& rState) const
    {
        const double yield_strain = mYieldStress / mYoungModulus;
        const double maximum = std::max(rPreviousState[MAXIMUM_STRAIN], yield_strain);
        const double minimum = std::min(rPreviousState[MINIMUM_STRAIN], -yield_strain);
        const double reversal_strain = rPreviousState[STRAIN];
        double reversal_stress = rPreviousState[STRESS];

        if (mSlenderness > 0.0 && Direction < 0.0) {
            if (reversal_stress >= 0.0) {
                rState[BUCKLING_ORIGIN] = reversal_strain - reversal_stress / mYoungModulus;
            } else {
                reversal_stress /= CalculateBucklingFactor(rPreviousState[BUCKLING_ORIGIN] - reversal_strain).first;
            }
        }

        // Without previous load there is not a hardening
        const double largest_strain = rPreviousState[DIRECTION] == 0.0 ? 0.0 : std::max(maximum, -minimum) / yield_strain;
        const double shift = 1.0 + mA3 * std::max(0.0, largest_strain - mA4);
        const double asymptote_strain = (Direction * shift * mYieldStress * (1.0 - mHardeningRatio) - reversal_stress + mYoungModulus * reversal_strain)
            / (mYoungModulus * (1.0 - mHardeningRatio));
        const double excursion = std::abs((Direction > 0.0 ? maximum : minimum) - asymptote_strain) / yield_strain;

        rState[DIRECTION] = Direction;
        rState[REVERSAL_STRAIN] = reversal_strain;
        rState[REVERSAL_STRESS] = reversal_stress;
        rState[ASYMPTOTE_STRAIN] = asymptote_strain;
        rState[CURVATURE] = mR0 - mA1 * excursion / (mA2 + excursion);
    }

    /// Quotient between the average stress of a buckled bar and the one without buckling, and its derivative with respect to the compressive strain
    std::pair<double, double> CalculateBucklingFactor(const double CompressiveStrain) const
    {
        const double yield_strain = mYieldStress / mYoungModulus;
        if (CompressiveStrain <= yield_strain) return {1.0, 0.0};
        // In the original expression it is the square root of the yield stress divided by 100 MPa, with E = 200000 MPa
        const double slenderness = std::sqrt(2000.0 * yield_strain) * mSlenderness;
        const double intermediate_strain = std::max(7.0, 55.0 - 2.3 * slenderness) * yield_strain;
        const auto envelope = [&](const double Strain) { return mYieldStress * (1.0 + mHardeningRatio * (Strain / yield_strain - 1.0)); };
        const double alpha = mHardeningRatio > 0.0 ? 1.0 : 0.75;
        const double intermediate_envelope = envelope(intermediate_strain);
        const double intermediate_factor = std::min(1.0, std::max(alpha * (1.1 - 0.016 * slenderness), 0.2 * mYieldStress / intermediate_envelope));
        if (CompressiveStrain <= intermediate_strain) {
            const double slope = (1.0 - intermediate_factor) / (intermediate_strain - yield_strain);
            return {1.0 - slope * (CompressiveStrain - yield_strain), -slope};
        }
        const double stress = intermediate_factor * intermediate_envelope - 0.02 * mYoungModulus * (CompressiveStrain - intermediate_strain);
        const double reference = envelope(CompressiveStrain);
        const double reference_slope = mHardeningRatio * mYoungModulus;
        if (stress > 0.2 * mYieldStress) return {stress / reference, (-0.02 * mYoungModulus - stress * reference_slope / reference) / reference};
        return {0.2 * mYieldStress / reference, -0.2 * mYieldStress * reference_slope / (reference * reference)};
    }
};

} // namespace Kratos
