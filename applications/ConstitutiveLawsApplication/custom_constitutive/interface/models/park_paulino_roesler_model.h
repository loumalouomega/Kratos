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
 * @class ParkPaulinoRoeslerModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Cohesive law from a potential (PPR), with different fracture energies, strengths and shapes in mode I and mode II. For CohesiveLaw
 * @details With x = opening / d_n and y = sliding / d_t, and the functions g_n(x) = (alpha / m)^m (1 - x)^alpha (m / alpha + x)^m and g_t(y) (with beta and n), which are 1 in the origin and 0 at 1, the potential is
 *
 *     G_I <= G_II:   g_n(x) (-G_II g_t(y) + G_II - G_I) + G_I
 *     G_I >  G_II:   (-G_I g_n(x) + G_I - G_II) g_t(y) + G_II
 *
 * and the tractions are its derivatives. m = alpha (alpha - 1) l_n^2 / (1 - alpha l_n^2), and d_n is the opening with which the largest traction is the strength. l_n and l_t are the opening of the largest traction divided by the final one.
 * The traction of a mode is zero if the one of these formulas is negative, which is after a given opening of the other mode when the energies are different.
 * In the unloading each component of the traction is proportional to its opening, with the largest one in the history. With compression the stiffness is the initial one, or COHESIVE_NORMAL_STIFFNESS.
 *
 * Parameters: FRACTURE_ENERGY_MODE_I, FRACTURE_ENERGY_MODE_II, COHESIVE_NORMAL_STRENGTH, COHESIVE_SHEAR_STRENGTH, and the optional ones PPR_NORMAL_EXPONENT and PPR_SHEAR_EXPONENT (alpha and beta. 2 by default, almost linear softening; more than 2
 * gives a concave curve as in quasi-brittle materials), PPR_NORMAL_INITIAL_SLOPE and PPR_SHEAR_INITIAL_SLOPE (l_n and l_t, 0.02 by default).
 *
 * K. Park, G.H. Paulino, J.R. Roesler, A unified potential-based cohesive model of mixed-mode fracture, J. Mech. Phys. Solids 57, 2009.
 */
class ParkPaulinoRoeslerModel
{
public:
    static constexpr std::size_t StateSize = 2; /// The largest opening and sliding
    using StateType = std::array<double, StateSize>;

    explicit ParkPaulinoRoeslerModel(const Properties& rMaterialProperties)
        : mEnergyI(rMaterialProperties[FRACTURE_ENERGY_MODE_I]),
          mEnergyII(rMaterialProperties[FRACTURE_ENERGY_MODE_II]),
          mNormal(mEnergyI, rMaterialProperties[COHESIVE_NORMAL_STRENGTH], Get(PPR_NORMAL_EXPONENT, rMaterialProperties, 2.0), Get(PPR_NORMAL_INITIAL_SLOPE, rMaterialProperties, 0.02)),
          mShear(mEnergyII, rMaterialProperties[COHESIVE_SHEAR_STRENGTH], Get(PPR_SHEAR_EXPONENT, rMaterialProperties, 2.0), Get(PPR_SHEAR_INITIAL_SLOPE, rMaterialProperties, 0.02))
    {
        mCompressionStiffness = Get(COHESIVE_NORMAL_STIFFNESS, rMaterialProperties, mEnergyI * mNormal.CalculateSecant(0.0) / (mNormal.FinalOpening * mNormal.FinalOpening));
    }

    static int Check(const Properties& rMaterialProperties)
    {
        const auto& r_properties = rMaterialProperties;
        for (const auto* p_variable : {&COHESIVE_NORMAL_STRENGTH, &COHESIVE_SHEAR_STRENGTH, &FRACTURE_ENERGY_MODE_I, &FRACTURE_ENERGY_MODE_II}) ImplicitModelUtilities::CheckPositive(*p_variable, r_properties);
        for (const auto& [p_exponent, p_slope] : {std::make_pair(&PPR_NORMAL_EXPONENT, &PPR_NORMAL_INITIAL_SLOPE), std::make_pair(&PPR_SHEAR_EXPONENT, &PPR_SHEAR_INITIAL_SLOPE)}) {
            const double exponent = Get(*p_exponent, r_properties, 2.0), slope = Get(*p_slope, r_properties, 0.02);
            KRATOS_ERROR_IF(exponent <= 1.0) << p_exponent->Name() << " must be larger than 1." << std::endl;
            KRATOS_ERROR_IF(slope <= 0.0 || slope * slope * exponent >= 1.0) << p_slope->Name() << " must be positive, and smaller than " << 1.0 / std::sqrt(exponent) << "." << std::endl;
        }
        if (r_properties.Has(COHESIVE_NORMAL_STIFFNESS)) ImplicitModelUtilities::CheckPositive(COHESIVE_NORMAL_STIFFNESS, r_properties);
        return 0;
    }

    static bool GetInternalVariable(const StateType&, const Variable<double>&, double&) { return false; }

    template<class T>
    void CalculateTraction(
        const std::array<T, 3>& rOpening,
        const StateType& rPreviousState,
        const ProcessInfo&,
        std::array<T, 3>& rTraction,
        std::array<T, StateSize>& rState) const
    {
        using std::sqrt;
        const T opening = rOpening[2] >= 0.0 ? rOpening[2] : T(0.0), square = rOpening[0] * rOpening[0] + rOpening[1] * rOpening[1];
        const T sliding = square > 0.0 ? T(sqrt(square)) : T(0.0);
        rState[0] = opening > rPreviousState[0] ? opening : T(rPreviousState[0]);
        rState[1] = sliding > rPreviousState[1] ? sliding : T(rPreviousState[1]);

        // The effect of each mode in the other one, which is zero after the final sliding or opening
        const double difference = mEnergyII - mEnergyI;
        const T shear_potential = mShear.CalculateFunction(sliding / mShear.FinalOpening), normal_potential = mNormal.CalculateFunction(opening / mNormal.FinalOpening);
        T normal_factor = difference > 0.0 ? T(mEnergyII * shear_potential - difference) : T(mEnergyI * shear_potential);
        T shear_factor = difference < 0.0 ? T(mEnergyI * normal_potential + difference) : T(mEnergyII * normal_potential);
        if (normal_factor < 0.0) normal_factor = T(0.0);
        if (shear_factor < 0.0) shear_factor = T(0.0);

        const T shear_stiffness = shear_factor * mShear.CalculateSecant(T(rState[1] / mShear.FinalOpening)) / (mShear.FinalOpening * mShear.FinalOpening);
        rTraction[0] = shear_stiffness * rOpening[0];
        rTraction[1] = shear_stiffness * rOpening[1];
        rTraction[2] = rOpening[2] < 0.0 ? T(mCompressionStiffness * rOpening[2]) : T(normal_factor * mNormal.CalculateSecant(T(rState[0] / mNormal.FinalOpening)) / (mNormal.FinalOpening * mNormal.FinalOpening) * opening);
    }

    double CalculateStrainEnergy(const std::array<double, 3>& rOpening, const StateType& rState) const
    {
        std::array<double, 3> traction;
        StateType state;
        CalculateTraction(rOpening, rState, ProcessInfo(), traction, state);
        return 0.5 * (traction[0] * rOpening[0] + traction[1] * rOpening[1] + traction[2] * rOpening[2]);
    }

private:
    /// Function of one of the modes
    struct ModeFunction
    {
        double Alpha, M, FinalOpening;

        ModeFunction(const double Energy, const double Strength, const double Exponent, const double Slope)
            : Alpha(Exponent),
              M(Exponent * (Exponent - 1.0) * Slope * Slope / (1.0 - Exponent * Slope * Slope)),
              FinalOpening(Energy / Strength * Exponent * Slope * std::pow(1.0 - Slope, Exponent - 1.0) * (Exponent / M + 1.0) * std::pow(Exponent / M * Slope + 1.0, M - 1.0))
        {
        }

        template<class T>
        T CalculateFunction(const T& rX) const
        {
            using std::pow;
            if (rX >= 1.0) return T(0.0);
            return pow(T(1.0 - rX), Alpha) * pow(T(1.0 + Alpha / M * rX), M);
        }

        /// -g'(x) / x = alpha (alpha + m) / m (1 - x)^(alpha - 1) (1 + alpha x / m)^(m - 1)
        template<class T>
        T CalculateSecant(const T& rX) const
        {
            using std::pow;
            if (rX >= 1.0) return T(0.0);
            return Alpha * (Alpha + M) / M * pow(T(1.0 - rX), Alpha - 1.0) * pow(T(1.0 + Alpha / M * rX), M - 1.0);
        }
    };

    double mEnergyI, mEnergyII, mCompressionStiffness;
    ModeFunction mNormal, mShear;

    static double Get(const Variable<double>& rVariable, const Properties& rProperties, const double Default)
    {
        return rProperties.Has(rVariable) ? rProperties[rVariable] : Default;
    }
};

} // namespace Kratos
