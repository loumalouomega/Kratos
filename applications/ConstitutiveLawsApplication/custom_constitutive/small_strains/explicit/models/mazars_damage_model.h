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
#include "custom_constitutive/small_strains/explicit/models/isotropic_damage_model.h"

namespace Kratos
{

/**
 * @class MazarsDamageModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Damage of concrete of Mazars
 * @details With the principal strains eps_i,
 *
 *     eps_eq = sqrt(sum <eps_i>^2),   Y = largest value of eps_eq in the history, or the threshold eps_d0
 *     D_x = 1 - (1 - A_x) eps_d0 / Y - A_x exp(-B_x (Y - eps_d0)),   x = t (tension), c (compression)
 *     D = a_t^beta D_t + a_c^beta D_c,   a_t = sum <eps_i> eps_ti / eps_eq^2,   a_c = 1 - a_t
 *
 * where eps_t is the elastic strain of the positive principal stresses. The damage does not decrease, and it acts in tension and compression, so the
 * stiffness is not recovered when the cracks close. MuDamageModel does it.
 *
 * Parameters: YOUNG_MODULUS, POISSON_RATIO, MAZARS_THRESHOLD_TENSION (eps_d0), MAZARS_A_TENSION, MAZARS_A_COMPRESSION, MAZARS_BETA (1.06 by default),
 * and MAZARS_B_TENSION, MAZARS_B_COMPRESSION. In the place of the last two, FRACTURE_ENERGY_TENSION and FRACTURE_ENERGY_COMPRESSION make the
 * dissipation independent of the size of the elements.
 *
 * Reference: J. Mazars, A description of micro- and macroscale damage of concrete structures, Eng. Fract. Mech. 25, 1986.
 */
class MazarsDamageModel
    : public IsotropicDamageModel<MazarsDamageModel, 2>
{
public:
    MazarsDamageModel(ConstitutiveLaw::Parameters& rValues, const double CharacteristicLength)
        : IsotropicDamageModel(rValues)
    {
        namespace Utilities = ImplicitModelUtilities;
        const Properties& r_properties = rValues.GetMaterialProperties();
        mThreshold = Utilities::GetParameter(MAZARS_THRESHOLD_TENSION, rValues);
        mATension = Utilities::GetParameter(MAZARS_A_TENSION, rValues);
        mACompression = Utilities::GetParameter(MAZARS_A_COMPRESSION, rValues);
        mBeta = Utilities::GetParameter(MAZARS_BETA, rValues, 1.06);
        mBTension = Utilities::HasParameter(FRACTURE_ENERGY_TENSION, r_properties)
            ? CalculateExponent(Utilities::GetParameter(FRACTURE_ENERGY_TENSION, rValues), CharacteristicLength, mThreshold, mATension)
            : Utilities::GetParameter(MAZARS_B_TENSION, rValues);
        // In uniaxial compression the equivalent strain is sqrt(2) nu times the strain
        mBCompression = Utilities::HasParameter(FRACTURE_ENERGY_COMPRESSION, r_properties)
            ? CalculateExponent(Utilities::GetParameter(FRACTURE_ENERGY_COMPRESSION, rValues), CharacteristicLength, mThreshold, mACompression, std::sqrt(2.0) * GetPoissonRatio())
            : Utilities::GetParameter(MAZARS_B_COMPRESSION, rValues);
    }

    static int Check(const Properties& rMaterialProperties)
    {
        namespace Utilities = ImplicitModelUtilities;
        Utilities::CheckElasticModuli(rMaterialProperties);
        for (const auto* p_variable : {&MAZARS_THRESHOLD_TENSION, &MAZARS_A_TENSION, &MAZARS_A_COMPRESSION}) Utilities::CheckPositive(*p_variable, rMaterialProperties);
        Utilities::CheckPositive(Utilities::HasParameter(FRACTURE_ENERGY_TENSION, rMaterialProperties) ? FRACTURE_ENERGY_TENSION : MAZARS_B_TENSION, rMaterialProperties);
        Utilities::CheckPositive(Utilities::HasParameter(FRACTURE_ENERGY_COMPRESSION, rMaterialProperties) ? FRACTURE_ENERGY_COMPRESSION : MAZARS_B_COMPRESSION, rMaterialProperties);
        KRATOS_ERROR_IF(rMaterialProperties.Has(MAZARS_BETA) && !(rMaterialProperties[MAZARS_BETA] >= 1.0)) << "MAZARS_BETA must be 1 or larger." << std::endl;
        return 0;
    }

    /// Square of the equivalent strain. Its root does not have derivative at zero
    template<class T>
    static T CalculateSquaredEquivalentStrain(const std::array<T, 3>& rPrincipalStrains)
    {
        T value(0.0);
        for (const auto& r_strain : rPrincipalStrains) {
            const T positive = PositivePart(r_strain);
            value += positive * positive;
        }
        return value;
    }

    /// The state is the damage and Y
    template<class T>
    T CalculateDamage(const std::array<T, 6>& rStrain, const StateType& rPreviousState, std::array<T, StateSize>& rState) const
    {
        using std::sqrt;
        const auto principal_strains = VoigtOperations::PrincipalValues(rStrain, true);
        const T squared_strain = CalculateSquaredEquivalentStrain(principal_strains);
        const double previous = std::max(mThreshold, rPreviousState[1]);
        const T y = squared_strain > T(previous * previous) ? sqrt(squared_strain) : T(previous);
        rState[1] = y;
        if (y == T(mThreshold) || squared_strain == T(0.0)) return T(rPreviousState[0]);

        // Share of the tension
        const double lame = mBulkModulus - 2.0 * mShearModulus / 3.0;
        const double young_modulus = GetYoungModulus(), poisson_ratio = GetPoissonRatio();
        const T volumetric = lame * (principal_strains[0] + principal_strains[1] + principal_strains[2]);
        std::array<T, 3> positive_stresses;
        T trace(0.0), tension(0.0);
        for (std::size_t i = 0; i < 3; ++i) {
            positive_stresses[i] = PositivePart(volumetric + 2.0 * mShearModulus * principal_strains[i]);
            trace += positive_stresses[i];
        }
        for (std::size_t i = 0; i < 3; ++i) {
            tension += PositivePart(principal_strains[i]) * ((1.0 + poisson_ratio) * positive_stresses[i] - poisson_ratio * trace) / young_modulus;
        }
        tension = tension / squared_strain;
        if (tension > T(1.0)) tension = T(1.0);

        const T damage = Power(tension) * CalculateExponentialDamage(y, mThreshold, mATension, mBTension) + Power(1.0 - tension) * CalculateExponentialDamage(y, mThreshold, mACompression, mBCompression);
        return damage > T(rPreviousState[0]) ? damage : T(rPreviousState[0]);
    }

    /// The step size is the increment of the damage in tension, relative to the part without damage. A point that is almost broken does not limit the step
    double CalculateElasticPredictorFunction(const std::array<double, 6>& rStrain, const StateType& rPreviousState, const double StepSize) const
    {
        if (rPreviousState[0] > 0.99) return -1.0;
        const double y = std::sqrt(CalculateSquaredEquivalentStrain(VoigtOperations::PrincipalValues(rStrain, true)));
        return y / CalculateAdvancedThreshold(rPreviousState[1], mThreshold, mATension, mBTension, StepSize) - 1.0;
    }

private:
    double mThreshold, mATension, mBTension, mACompression, mBCompression, mBeta;

    template<class T>
    T Power(const T& rValue) const
    {
        using std::pow;
        return rValue > T(0.0) ? pow(rValue, mBeta) : T(0.0);
    }
};

} // namespace Kratos
