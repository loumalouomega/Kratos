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

namespace Kratos
{

/**
 * @class FrictionalJointModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Joint of a dam, or of rock: hyperbolic closure, friction, a bond that breaks with the opening and the slip, pressure of the water, sawing and grouting. For CohesiveLaw
 * @details With the sliding s and the opening o of the element, g = o - o_c is the opening with respect to the one where the two sides touch, o_c.
 *
 *     closure, g <= 0:   t_n = K_n g / (1 + g / w_max)                                           Bandis. It is linear without w_max
 *     opening, g > 0:    t_n = (1 - D) f_t g / max(g_max, g_0),   g_0 = f_t / K_n                 bond. It unloads to the origin
 *     friction:          t_s = K_s (s - s_p),   |t_s| <= (1 - D) c - t_n tan(phi)                 ds_p in the direction of t_s: no dilatancy
 *     bond:              D = min(1, sqrt( (<g_max - g_0> / (g_c - g_0))^2 + (slip / s_c)^2 )),    slip = integral |ds_p|,   and D is never less than INITIAL_JOINT_DAMAGE
 *
 * The slip has one scalar equation with one solution. The matrix is not symmetric during the slip.  A joint that has not moved has the stiffness of the closure, so the first iteration is not singular.
 *
 * Water: with JOINT_UPLIFT_COEFFICIENT (b) the total traction is t_n - b p, with the nodal historical variable WATER_PRESSURE, positive in compression. It is a given field: use it with the cohesive elements of StructuralMechanicsApplication and
 * the ones of DamApplication. The elements of PoromechanicsApplication have the coupling with their own pressure, also the flow with the opening, and do not need it.
 *
 * Construction, which joint_construction_process.py can do:
 * - JOINT_GROUTING_TIME: the points that are open, and without bond, are filled with grout. They touch at the present opening and have a new bond.
 * - JOINT_SAWING_TIME: the joint loses its bond and a thickness JOINT_SAWING_WIDTH, so it can close before the sides touch.
 * They take place at the start of the step that reaches the time, which must be positive.
 *
 * Parameters: COHESIVE_NORMAL_STIFFNESS (K_n), COHESIVE_SHEAR_STIFFNESS (K_s), FRICTION_ANGLE (in degrees). Optional: MAXIMUM_JOINT_CLOSURE (w_max), COHESION (c) with CRITICAL_JOINT_SLIP (s_c), COHESIVE_NORMAL_STRENGTH (f_t) with
 * CRITICAL_JOINT_OPENING (g_c), INITIAL_JOINT_DAMAGE, JOINT_UPLIFT_COEFFICIENT.
 * Results: DAMAGE (D), JOINT_SLIP, JOINT_CONTACT_OPENING (o_c), and JOINT_GROUTED, which is 1 in the points with grout and does not exist in the rest.
 *
 * S.C. Bandis, A.C. Lumsden, N.R. Barton, Fundamentals of rock joint deformation, Int. J. Rock Mech. Min. Sci. 20, 1983.
 */
class FrictionalJointModel
{
public:
    /// s_p (2), slip, g_max, o_c, the smallest D, D, the opening, and if there is grout, and the times of the last grouting and sawing
    static constexpr std::size_t StateSize = 11;
    using StateType = std::array<double, StateSize>;

    explicit FrictionalJointModel(ConstitutiveLaw::Parameters& rValues)
    {
        namespace Utilities = ImplicitModelUtilities;
        mNormalStiffness = Utilities::GetParameter(COHESIVE_NORMAL_STIFFNESS, rValues);
        mShearStiffness = Utilities::GetParameter(COHESIVE_SHEAR_STIFFNESS, rValues);
        mFriction = std::tan(Utilities::GetParameter(FRICTION_ANGLE, rValues) * Globals::Pi / 180.0);
        mMaximumClosure = Utilities::GetParameter(MAXIMUM_JOINT_CLOSURE, rValues, 0.0);
        mCohesion = Utilities::GetParameter(COHESION, rValues, 0.0);
        mStrength = Utilities::GetParameter(COHESIVE_NORMAL_STRENGTH, rValues, 0.0);
        mCriticalSlip = mCohesion > 0.0 ? Utilities::GetParameter(CRITICAL_JOINT_SLIP, rValues) : 0.0;
        mCriticalOpening = mStrength > 0.0 ? Utilities::GetParameter(CRITICAL_JOINT_OPENING, rValues) : 0.0;
        mInitialDamage = Utilities::GetParameter(INITIAL_JOINT_DAMAGE, rValues, 0.0);
        mGroutingTime = Utilities::GetParameter(JOINT_GROUTING_TIME, rValues, 0.0);
        mSawingTime = Utilities::GetParameter(JOINT_SAWING_TIME, rValues, 0.0);
        mSawingWidth = Utilities::GetParameter(JOINT_SAWING_WIDTH, rValues, 0.0);

        const double coefficient = Utilities::GetParameter(JOINT_UPLIFT_COEFFICIENT, rValues, 0.0);
        if (coefficient > 0.0) {
            const auto& r_geometry = rValues.GetElementGeometry();
            const Vector& r_N = rValues.GetShapeFunctionsValues();
            KRATOS_ERROR_IF_NOT(r_geometry[0].SolutionStepsDataHas(WATER_PRESSURE)) << "JOINT_UPLIFT_COEFFICIENT needs the nodal variable WATER_PRESSURE in the model part" << std::endl;
            for (std::size_t i = 0; i < r_geometry.size(); ++i) mUplift += coefficient * r_N[i] * r_geometry[i].FastGetSolutionStepValue(WATER_PRESSURE);
        }
    }

    static int Check(const Properties& rMaterialProperties)
    {
        namespace Utilities = ImplicitModelUtilities;
        const auto& r_properties = rMaterialProperties;
        for (const auto* p_variable : {&COHESIVE_NORMAL_STIFFNESS, &COHESIVE_SHEAR_STIFFNESS}) Utilities::CheckPositive(*p_variable, r_properties);
        Utilities::CheckNotNegative(FRICTION_ANGLE, r_properties);
        KRATOS_ERROR_IF(r_properties[FRICTION_ANGLE] >= 90.0) << "FRICTION_ANGLE has to be less than 90 degrees" << std::endl;
        if (r_properties.Has(MAXIMUM_JOINT_CLOSURE)) Utilities::CheckPositive(MAXIMUM_JOINT_CLOSURE, r_properties);
        for (const auto* p_variable : {&COHESION, &COHESIVE_NORMAL_STRENGTH, &JOINT_UPLIFT_COEFFICIENT, &JOINT_GROUTING_TIME, &JOINT_SAWING_TIME, &JOINT_SAWING_WIDTH}) if (r_properties.Has(*p_variable)) Utilities::CheckNotNegative(*p_variable, r_properties);
        if (r_properties.Has(INITIAL_JOINT_DAMAGE)) KRATOS_ERROR_IF_NOT(r_properties[INITIAL_JOINT_DAMAGE] >= 0.0 && r_properties[INITIAL_JOINT_DAMAGE] <= 1.0) << "INITIAL_JOINT_DAMAGE has to be between 0 and 1" << std::endl;
        const double cohesion = r_properties.Has(COHESION) ? r_properties[COHESION] : 0.0, strength = r_properties.Has(COHESIVE_NORMAL_STRENGTH) ? r_properties[COHESIVE_NORMAL_STRENGTH] : 0.0;
        if (cohesion > 0.0) {
            Utilities::CheckPositive(CRITICAL_JOINT_SLIP, r_properties);
            KRATOS_ERROR_IF(r_properties[COHESIVE_SHEAR_STIFFNESS] * r_properties[CRITICAL_JOINT_SLIP] <= cohesion) << "The bond has a snap-back: COHESIVE_SHEAR_STIFFNESS * CRITICAL_JOINT_SLIP has to be larger than COHESION" << std::endl;
        }
        if (strength > 0.0) {
            Utilities::CheckPositive(CRITICAL_JOINT_OPENING, r_properties);
            KRATOS_ERROR_IF(r_properties[COHESIVE_NORMAL_STIFFNESS] * r_properties[CRITICAL_JOINT_OPENING] <= strength) << "The bond has a snap-back: COHESIVE_NORMAL_STIFFNESS * CRITICAL_JOINT_OPENING has to be larger than COHESIVE_NORMAL_STRENGTH" << std::endl;
            KRATOS_ERROR_IF(strength * std::tan(r_properties[FRICTION_ANGLE] * Globals::Pi / 180.0) > cohesion) << "COHESIVE_NORMAL_STRENGTH cannot be larger than COHESION / tan(FRICTION_ANGLE), the apex of the friction cone" << std::endl;
        }
        return 0;
    }

    static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue)
    {
        if (rVariable == DAMAGE || rVariable == DAMAGE_VARIABLE) rValue = rState[6];
        else if (rVariable == JOINT_SLIP) rValue = rState[2];
        else if (rVariable == JOINT_CONTACT_OPENING) rValue = rState[4];
        else if (rVariable == JOINT_GROUTED && rState[8] > 0.0) rValue = 1.0;
        else return false;
        return true;
    }

    template<class T>
    void CalculateTraction(
        const std::array<T, 3>& rOpening,
        const StateType& rPreviousState,
        const ProcessInfo& rProcessInfo,
        std::array<T, 3>& rTraction,
        std::array<T, StateSize>& rState) const
    {
        StateType previous = rPreviousState;
        ApplyConstruction(previous, rProcessInfo.Has(TIME) ? rProcessInfo[TIME] : 0.0);
        for (std::size_t i = 0; i < StateSize; ++i) rState[i] = T(previous[i]);

        const double smallest_damage = previous[8] > 0.0 ? previous[5] : std::max(previous[5], mInitialDamage);
        const T opening = rOpening[2] - previous[4];
        if (GetScalarValue(opening) > previous[3]) rState[3] = opening;
        const double onset = mStrength / mNormalStiffness;
        T opening_ratio(0.0);
        if (mStrength > 0.0 && GetScalarValue(rState[3]) > onset) opening_ratio = (rState[3] - onset) / (mCriticalOpening - onset);

        // The damage for a slip, and the traction by unit of 1 - D
        const auto calculate_damage = [&](const auto& rRatio, const auto& rSlip) {
            using ScalarType = std::decay_t<decltype(rRatio * rSlip)>;
            ScalarType square = rRatio * rRatio + ScalarType(0.0);
            if (mCohesion > 0.0) square = square + rSlip * rSlip / (mCriticalSlip * mCriticalSlip);
            ScalarType damage(smallest_damage);
            if (GetScalarValue(square) > smallest_damage * smallest_damage) damage = sqrt(square);
            if (GetScalarValue(damage) >= 1.0) damage = ScalarType(1.0);
            return damage;
        };
        T closure_traction(0.0), bond_traction(0.0);
        if (GetScalarValue(opening) <= 0.0) closure_traction = CalculateClosure(opening);
        else if (mStrength > 0.0) bond_traction = GetScalarValue(rState[3]) > onset ? T(mStrength * opening / rState[3]) : T(mNormalStiffness * opening);

        std::array<T, 2> trial;
        for (std::size_t i = 0; i < 2; ++i) trial[i] = mShearStiffness * (rOpening[i] - previous[i]);
        const double square = GetScalarValue(trial[0]) * GetScalarValue(trial[0]) + GetScalarValue(trial[1]) * GetScalarValue(trial[1]);
        const T norm = square > 0.0 ? T(sqrt(trial[0] * trial[0] + trial[1] * trial[1])) : T(0.0);

        // Excess of the shear traction for an increment of the slip
        const auto calculate_excess = [&](const auto& rIncrement, const auto& rNorm, const auto& rRatio, const auto& rClosure, const auto& rBond) {
            const auto slip = rIncrement + previous[2];
            return rNorm - mShearStiffness * rIncrement - (1.0 - calculate_damage(rRatio, slip)) * (mCohesion - mFriction * rBond) + mFriction * rClosure;
        };
        T increment(0.0);
        if (GetScalarValue(calculate_excess(T(0.0), norm, opening_ratio, closure_traction, bond_traction)) > 0.0) {
            const double values[4] = {GetScalarValue(norm), GetScalarValue(opening_ratio), GetScalarValue(closure_traction), GetScalarValue(bond_traction)};
            double low = 0.0, high = values[0] / mShearStiffness, solution = std::min((values[0] + mFriction * values[2]) / mShearStiffness, high), derivative = -mShearStiffness;
            for (std::size_t iteration = 0; iteration < 100; ++iteration) {
                const auto excess = calculate_excess(DualNumber<1>::Variable(solution, 0), values[0], values[1], values[2], values[3]);
                derivative = excess.Derivatives[0];
                (excess.Value > 0.0 ? low : high) = solution;
                double next = solution - excess.Value / derivative;
                if (!(next >= low && next <= high)) next = 0.5 * (low + high);
                const bool has_converged = std::abs(next - solution) <= 1.0e-14 * high;
                solution = next;
                if (has_converged) break;
            }
            // The derivatives of the solution are the ones of one more iteration
            increment = solution - calculate_excess(T(solution), norm, opening_ratio, closure_traction, bond_traction) / derivative;
            rState[2] += increment;
            for (std::size_t i = 0; i < 2; ++i) rState[i] += increment * trial[i] / norm;
        }
        rState[6] = calculate_damage(opening_ratio, rState[2]);
        if (mStrength == 0.0 && mCohesion == 0.0) rState[6] = T(1.0);
        rState[7] = rOpening[2];

        for (std::size_t i = 0; i < 2; ++i) rTraction[i] = mShearStiffness * (rOpening[i] - rState[i]);
        rTraction[2] = closure_traction + (1.0 - rState[6]) * bond_traction - mUplift;
    }

    /// Without the work of the water
    double CalculateStrainEnergy(
        const std::array<double, 3>& rOpening,
        const StateType& rState) const
    {
        const double opening = rOpening[2] - rState[4];
        double energy = 0.0;
        for (std::size_t i = 0; i < 2; ++i) energy += 0.5 * mShearStiffness * std::pow(rOpening[i] - rState[i], 2);
        if (opening >= 0.0) {
            const double onset = mStrength / mNormalStiffness;
            if (mStrength > 0.0) energy += 0.5 * (1.0 - rState[6]) * mStrength * opening * opening / std::max(rState[3], onset);
        } else if (mMaximumClosure > 0.0) {
            const double ratio = std::min(-opening / mMaximumClosure, LargestClosure), excess = -opening - ratio * mMaximumClosure;
            energy += mNormalStiffness * mMaximumClosure * mMaximumClosure * (-std::log1p(-ratio) - ratio);
            energy += mNormalStiffness * excess * (ratio * mMaximumClosure / (1.0 - ratio) + 0.5 * excess / ((1.0 - ratio) * (1.0 - ratio)));
        } else {
            energy += 0.5 * mNormalStiffness * opening * opening;
        }
        return energy;
    }

private:
    static constexpr double LargestClosure = 0.999; /// By unit of the maximum one. Over it the traction is linear, so the iterations can exceed the maximum

    double mNormalStiffness, mShearStiffness, mFriction, mMaximumClosure, mCohesion, mStrength, mCriticalSlip, mCriticalOpening, mInitialDamage, mGroutingTime, mSawingTime, mSawingWidth;
    double mUplift = 0.0;

    template<class T>
    T CalculateClosure(const T& rOpening) const
    {
        if (mMaximumClosure <= 0.0) return mNormalStiffness * rOpening;
        const double limit = -LargestClosure * mMaximumClosure;
        if (GetScalarValue(rOpening) > limit) return mNormalStiffness * rOpening / (1.0 + rOpening / mMaximumClosure);
        constexpr double remaining = 1.0 - LargestClosure;
        return mNormalStiffness * (limit / remaining + (rOpening - limit) / (remaining * remaining));
    }

    /// Changes the state of the last step if the time of a construction event has come
    void ApplyConstruction(StateType& rState, const double Time) const
    {
        const double time = Time * (1.0 + 1.0e-12);
        if (mSawingTime > rState[10] && mSawingTime <= time) {
            rState[10] = mSawingTime;
            rState[4] -= mSawingWidth;
            rState[5] = rState[6] = 1.0;
        }
        if (mGroutingTime > rState[9] && mGroutingTime <= time) {
            rState[9] = mGroutingTime;
            const bool is_open = rState[7] > rState[4], has_bond = (mStrength > 0.0 || mCohesion > 0.0) && std::max(rState[6], rState[8] > 0.0 ? 0.0 : mInitialDamage) < 1.0;
            if (is_open && !has_bond) {
                rState[4] = rState[7];
                rState[8] = 1.0;
                rState[2] = rState[3] = rState[5] = rState[6] = 0.0;
            }
        }
    }
};

} // namespace Kratos
