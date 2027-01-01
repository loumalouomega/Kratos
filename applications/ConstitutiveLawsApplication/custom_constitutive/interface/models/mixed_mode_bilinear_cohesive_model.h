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
#include "includes/process_info.h"
#include "includes/variables.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/small_strains/implicit/implicit_model_utilities.h"

namespace Kratos
{

/**
 * @class MixedModeBilinearCohesiveModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Bilinear law with damage for delamination and adhesives, with the energy of Benzeggagh and Kenane in mixed mode and optional fatigue. For CohesiveLaw
 * @details With the stiffnesses K_n and K_s, the positive opening o and the sliding s:
 *
 *     t = (1 - d) K opening,   and K_n without damage if the opening is negative
 *     B = K_s s^2 / (K_n o^2 + K_s s^2)            part of the shear
 *     K_B = (1 - B) K_n + B K_s,   l = sqrt((K_n o^2 + K_s s^2) / K_B)                equivalent opening
 *     G_c = G_I + (G_II - G_I) B^eta
 *     K_B l_0^2 = K_n o_0^2 + (K_s s_0^2 - K_n o_0^2) B^eta     onset, with o_0 = f_n / K_n and s_0 = f_s / K_s
 *     l_f = 2 G_c / (K_B l_0),     d = max of l_f (l - l_0) / (l (l_f - l_0))
 *
 * With QUADRATIC_COHESIVE_ONSET the onset is (t_n / f_n)^2 + (t_s / f_s)^2 = 1. With the first one the surfaces of damage do not intersect if the mode changes. The damage is the history variable, so it never decreases.
 *
 * Parameters: COHESIVE_NORMAL_STIFFNESS (K_n), COHESIVE_SHEAR_STIFFNESS (K_s, optional: K_n G_I f_s^2 / (G_II f_n^2), with which the energy is also right if the mode changes), COHESIVE_NORMAL_STRENGTH (f_n), COHESIVE_SHEAR_STRENGTH (f_s),
 * FRACTURE_ENERGY_MODE_I, FRACTURE_ENERGY_MODE_II, BENZEGGAGH_KENANE_EXPONENT (eta, 2 by default), QUADRATIC_COHESIVE_ONSET (bool).
 *
 * With DAMAGE_RELAXATION_TIME the damage tends to the one of these equations with this time, which helps the convergence. VISCOUS_STABILISATION_DISSIPATION is the additional energy, by unit of area. It must be small.
 *
 * Fatigue, for a load between R P and P, where the analysis has the constant load P: each point has a crack growth of
 *
 *     da/dN = C ((1 - R^2) G / G_c)^m       if G_th < G < G_c, where G is the work of the tractions of the point
 *     dd/dN = (l_f (1 - d) + d l_0)^2 / (l_f l_0 l_cz) da/dN,      l_cz = 9 pi / 32  E G / f^2
 *
 * Parameters: PARIS_COEFFICIENT (C), PARIS_EXPONENT (m), YOUNG_MODULUS of the sides (E), and the optional ones FATIGUE_THRESHOLD_ENERGY (G_th), FATIGUE_LOAD_RATIO (R), CYCLES_PER_UNIT_TIME (1 by default) and FATIGUE_START_TIME (the
 * load P must be applied before this time). l_cz is an estimation for large bodies, with which the crack can be several times slower than the law of Paris. Give the length with FATIGUE_PROCESS_ZONE_LENGTH, or calculate it during the
 * analysis with cohesive_fatigue_process.py. PARIS_CRACK_GROWTH_RATE is da/dN of each point.
 *
 * P.P. Camanho, C.G. Davila, M.F. de Moura, Numerical simulation of mixed-mode progressive delamination in composite materials, J. Compos. Mater. 37, 2003.
 * A. Turon, P.P. Camanho, J. Costa, C.G. Davila, A damage model for the simulation of delamination in advanced composites under variable-mode loading, Mech. Mater. 38, 2006.
 * A. Turon, J. Costa, P.P. Camanho, C.G. Davila, Simulation of delamination in composites under high-cycle fatigue, Compos. Part A 38, 2007.
 */
class MixedModeBilinearCohesiveModel
{
public:
    static constexpr std::size_t StateSize = 11; /// Damage, damage without the relaxation, viscous energy, the opening and the viscous traction of the last step, the crack growth, and the work of the tractions
    using StateType = std::array<double, StateSize>;

    explicit MixedModeBilinearCohesiveModel(const Properties& rMaterialProperties)
    {
        const auto& r_properties = rMaterialProperties;
        const auto get = [&](const Variable<double>& rVariable, const double Default) { return r_properties.Has(rVariable) ? r_properties[rVariable] : Default; };
        mNormalStiffness = r_properties[COHESIVE_NORMAL_STIFFNESS];
        mNormalStrength = r_properties[COHESIVE_NORMAL_STRENGTH];
        mShearStrength = r_properties[COHESIVE_SHEAR_STRENGTH];
        mEnergyI = r_properties[FRACTURE_ENERGY_MODE_I];
        mEnergyII = r_properties[FRACTURE_ENERGY_MODE_II];
        mShearStiffness = get(COHESIVE_SHEAR_STIFFNESS, GetDefaultShearStiffness(r_properties));
        mExponent = get(BENZEGGAGH_KENANE_EXPONENT, 2.0);
        mIsQuadraticOnset = r_properties.Has(QUADRATIC_COHESIVE_ONSET) && r_properties[QUADRATIC_COHESIVE_ONSET];
        mRelaxationTime = get(DAMAGE_RELAXATION_TIME, 0.0);
        if (r_properties.Has(PARIS_COEFFICIENT)) {
            mParisCoefficient = r_properties[PARIS_COEFFICIENT];
            mParisExponent = r_properties[PARIS_EXPONENT];
            mZoneLength = get(FATIGUE_PROCESS_ZONE_LENGTH, 0.0);
            mYoungModulus = get(YOUNG_MODULUS, 0.0);
            mThresholdEnergy = get(FATIGUE_THRESHOLD_ENERGY, 0.0);
            mLoadRatio = get(FATIGUE_LOAD_RATIO, 0.0);
            mCyclesPerTime = get(CYCLES_PER_UNIT_TIME, 1.0);
            mStartTime = get(FATIGUE_START_TIME, 0.0);
        }
    }

    static int Check(const Properties& rMaterialProperties)
    {
        namespace Utilities = ImplicitModelUtilities;
        const auto& r_properties = rMaterialProperties;
        for (const auto* p_variable : {&COHESIVE_NORMAL_STIFFNESS, &COHESIVE_NORMAL_STRENGTH, &COHESIVE_SHEAR_STRENGTH, &FRACTURE_ENERGY_MODE_I, &FRACTURE_ENERGY_MODE_II}) Utilities::CheckPositive(*p_variable, r_properties);
        for (const auto* p_variable : {&COHESIVE_SHEAR_STIFFNESS, &BENZEGGAGH_KENANE_EXPONENT}) if (r_properties.Has(*p_variable)) Utilities::CheckPositive(*p_variable, r_properties);
        const double shear_stiffness = r_properties.Has(COHESIVE_SHEAR_STIFFNESS) ? r_properties[COHESIVE_SHEAR_STIFFNESS] : GetDefaultShearStiffness(r_properties);
        CheckSoftening(r_properties[COHESIVE_NORMAL_STIFFNESS], r_properties[COHESIVE_NORMAL_STRENGTH], r_properties[FRACTURE_ENERGY_MODE_I], "I");
        CheckSoftening(shear_stiffness, r_properties[COHESIVE_SHEAR_STRENGTH], r_properties[FRACTURE_ENERGY_MODE_II], "II");
        if (r_properties.Has(DAMAGE_RELAXATION_TIME)) Utilities::CheckNotNegative(DAMAGE_RELAXATION_TIME, r_properties);
        if (r_properties.Has(PARIS_COEFFICIENT)) {
            for (const auto* p_variable : {&PARIS_COEFFICIENT, &PARIS_EXPONENT, r_properties.Has(FATIGUE_PROCESS_ZONE_LENGTH) ? &FATIGUE_PROCESS_ZONE_LENGTH : &YOUNG_MODULUS}) Utilities::CheckPositive(*p_variable, r_properties);
            if (r_properties.Has(FATIGUE_LOAD_RATIO)) KRATOS_ERROR_IF(std::abs(r_properties[FATIGUE_LOAD_RATIO]) >= 1.0) << "FATIGUE_LOAD_RATIO must be between -1 and 1." << std::endl;
        }
        return 0;
    }

    static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue)
    {
        if (rVariable == DAMAGE) rValue = rState[0];
        else if (rVariable == VISCOUS_STABILISATION_DISSIPATION) rValue = rState[2];
        else if (rVariable == PARIS_CRACK_GROWTH_RATE) rValue = rState[9];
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
        using std::pow;
        using std::sqrt;
        for (std::size_t i = 0; i < StateSize; ++i) rState[i] = T(rPreviousState[i]);
        const T shear = mShearStiffness * (rOpening[0] * rOpening[0] + rOpening[1] * rOpening[1]);
        const T energy = shear + (rOpening[2] > 0.0 ? mNormalStiffness * rOpening[2] * rOpening[2] : T(0.0));
        rState[9] = T(0.0);
        const double delta_time = rProcessInfo.Has(DELTA_TIME) ? rProcessInfo[DELTA_TIME] : 0.0;
        if (energy > 0.0) {
            const auto [stiffness, opening, onset, final, onset_energy, fracture_energy] = CalculateCurve(shear, energy);

            T& r_damage = rState[1];
            if (opening >= final) {
                r_damage = T(1.0);
            } else if (opening > onset) {
                const T damage = final * (opening - onset) / (opening * (final - onset));
                if (damage > r_damage) r_damage = damage;
            }
            if (mParisCoefficient > 0.0 && r_damage < 1.0) {
                const double cycles = rProcessInfo.Has(TIME) ? mCyclesPerTime * std::max(0.0, std::min(delta_time, rProcessInfo[TIME] - mStartTime)) : 0.0;
                // Work of the tractions until now, with the damage without these cycles
                T current_energy(rPreviousState[10]);
                for (std::size_t i = 0; i < 3; ++i) {
                    if (i == 2 && rOpening[2] < 0.0) continue;
                    const double previous = i == 2 ? std::max(rPreviousState[5], 0.0) : rPreviousState[3 + i], stiffness_i = i == 2 ? mNormalStiffness : mShearStiffness;
                    current_energy += 0.5 * stiffness_i * ((1.0 - r_damage) * rOpening[i] + (1.0 - rPreviousState[1]) * previous) * (rOpening[i] - previous);
                }
                if (current_energy > mThresholdEnergy) {
                    const T growth = mParisCoefficient * pow(T((1.0 - mLoadRatio * mLoadRatio) * current_energy / fracture_energy), mParisExponent);
                    rState[9] = growth;
                    const T length = mZoneLength > 0.0 ? T(mZoneLength) : T(9.0 * Globals::Pi / 32.0 * mYoungModulus * current_energy / (stiffness * onset_energy));
                    // Exact solution with a constant opening. The variable is the part of the area that is broken
                    const T area = r_damage * onset / (final * (1.0 - r_damage) + r_damage * onset) + cycles * growth / length;
                    r_damage = area < 1.0 ? T(area * final / (onset + area * (final - onset))) : T(1.0);
                }
            }
        }

        // Viscous damage
        rState[0] = rState[1];
        if (mRelaxationTime > 0.0) rState[0] = rPreviousState[0] + delta_time / (mRelaxationTime + delta_time) * (rState[1] - rPreviousState[0]);
        const std::array<double, 3> stiffnesses{mShearStiffness, mShearStiffness, mNormalStiffness};
        for (std::size_t i = 0; i < 3; ++i) {
            const bool is_closed = i == 2 && rOpening[2] < 0.0;
            rTraction[i] = (is_closed ? T(1.0) : T(1.0 - (1.0 - ResidualStiffness) * rState[0])) * stiffnesses[i] * rOpening[i];
            rState[3 + i] = rOpening[i];
            rState[6 + i] = is_closed ? T(0.0) : T((rState[1] - rState[0]) * stiffnesses[i] * rOpening[i]);
            if (!is_closed) {
                const double previous = i == 2 ? std::max(rPreviousState[5], 0.0) : rPreviousState[3 + i];
                rState[10] += 0.5 * (rTraction[i] + (1.0 - rPreviousState[0]) * stiffnesses[i] * previous) * (rOpening[i] - previous);
            }
            rState[2] += 0.5 * (rState[6 + i] + rPreviousState[6 + i]) * (rOpening[i] - rPreviousState[3 + i]);
        }
    }

    /// The step size is the increment of the opening, relative to the one of the whole softening. The damage is not used because it is almost one soon after the onset, if the initial stiffness is large
    double CalculateElasticPredictorFunction(const std::array<double, 3>& rOpening, const StateType& rPreviousState, const double StepSize) const
    {
        const double shear = mShearStiffness * (rOpening[0] * rOpening[0] + rOpening[1] * rOpening[1]);
        const double energy = shear + (rOpening[2] > 0.0 ? mNormalStiffness * rOpening[2] * rOpening[2] : 0.0);
        if (energy <= 0.0) return -1.0;
        const auto curve = CalculateCurve(shear, energy);
        const double softening = curve.Final - curve.Onset;
        const double previous = curve.Final * curve.Onset / (curve.Final - rPreviousState[1] * softening);
        // A broken point does not limit the step
        if (previous > curve.Final - 1.0e-3 * softening) return -1.0;
        return curve.Opening / (previous + StepSize * softening) - 1.0;
    }

    double CalculateStrainEnergy(const std::array<double, 3>& rOpening, const StateType& rState) const
    {
        const double normal = 0.5 * mNormalStiffness * rOpening[2] * rOpening[2], shear = 0.5 * mShearStiffness * (rOpening[0] * rOpening[0] + rOpening[1] * rOpening[1]);
        const double factor = 1.0 - (1.0 - ResidualStiffness) * rState[0];
        return factor * shear + (rOpening[2] < 0.0 ? 1.0 : factor) * normal;
    }

private:
    static constexpr double ResidualStiffness = 1.0e-9;

    double mNormalStiffness, mShearStiffness, mNormalStrength, mShearStrength, mEnergyI, mEnergyII, mExponent, mRelaxationTime;
    bool mIsQuadraticOnset;
    double mParisCoefficient = 0.0, mParisExponent = 0.0, mYoungModulus = 0.0, mZoneLength = 0.0, mThresholdEnergy = 0.0, mLoadRatio = 0.0, mCyclesPerTime = 0.0, mStartTime = 0.0;

    /// The bilinear curve with the current mixed mode
    template<class T>
    struct Curve { T Stiffness, Opening, Onset, Final, OnsetEnergy, FractureEnergy; };

    /// With the squares K_s s^2, and K_n o^2 + K_s s^2, which must be positive
    template<class T>
    Curve<T> CalculateCurve(const T& rShear, const T& rEnergy) const
    {
        using std::pow;
        using std::sqrt;
        const T mode = rShear / rEnergy, stiffness = (1.0 - mode) * mNormalStiffness + mode * mShearStiffness;
        const T factor = mode > 0.0 ? T(pow(mode, mExponent)) : T(0.0), fracture_energy = mEnergyI + (mEnergyII - mEnergyI) * factor;
        const double onset_I = mNormalStrength * mNormalStrength / mNormalStiffness, onset_II = mShearStrength * mShearStrength / mShearStiffness;
        const T onset_energy = mIsQuadraticOnset ? T(1.0 / ((1.0 - mode) / onset_I + mode / onset_II)) : T(onset_I + (onset_II - onset_I) * factor);
        const T onset = sqrt(onset_energy / stiffness);
        return {stiffness, T(sqrt(rEnergy / stiffness)), onset, T(2.0 * fracture_energy / (stiffness * onset)), onset_energy, fracture_energy};
    }

    static double GetDefaultShearStiffness(const Properties& rProperties)
    {
        const double ratio = rProperties[COHESIVE_SHEAR_STRENGTH] / rProperties[COHESIVE_NORMAL_STRENGTH];
        return rProperties[COHESIVE_NORMAL_STIFFNESS] * ratio * ratio * rProperties[FRACTURE_ENERGY_MODE_I] / rProperties[FRACTURE_ENERGY_MODE_II];
    }

    static void CheckSoftening(const double Stiffness, const double Strength, const double Energy, const std::string& rMode)
    {
        KRATOS_ERROR_IF(2.0 * Energy * Stiffness <= Strength * Strength) << "The fracture energy in mode " << rMode << " is smaller than the elastic energy at the strength. The stiffness must be larger than " << 0.5 * Strength * Strength / Energy << "." << std::endl;
    }
};

} // namespace Kratos
