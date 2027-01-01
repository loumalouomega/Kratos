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
 * @class MuDamageModel
 * @ingroup ConstitutiveLawsApplication
 * @brief The mu model of Mazars, Hamon and Grange: damage of concrete with closure of the cracks
 * @details There are two history variables,
 *
 *     Y_t = max( I / (2 (1 - 2 nu)) + sqrt(J) / (2 (1 + nu)) ),   Y_c = max( I / (5 (1 - 2 nu)) + 6 sqrt(J) / (5 (1 + nu)) )
 *     I = eps_1 + eps_2 + eps_3,   J = ((eps_1 - eps_2)^2 + (eps_2 - eps_3)^2 + (eps_3 - eps_1)^2) / 2
 *
 * which start in the thresholds e_0t and e_0c. In uniaxial stress Y_t is the strain in tension, and Y_c its absolute value in compression. The share of
 * the tension is r = sum <sig_i> / sum |sig_i|, with the effective stress, and then
 *
 *     Y = r Y_t + (1 - r) Y_c,   Y_0 = r e_0t + (1 - r) e_0c,   D = 1 - (1 - A) Y_0 / Y - A exp(-B (Y - Y_0))
 *     A = A_t (2 r^2 (1 - 2k) - r (1 - 4k)) + A_c (2 r^2 - 3r + 1),   B = q B_t + (1 - q) B_c,   q = r^(r^2 - 2r + 2)
 *
 * The damage D depends on the current r, so the stiffness is recovered in compression after a damage in tension.
 *
 * Parameters: YOUNG_MODULUS, POISSON_RATIO, MAZARS_THRESHOLD_TENSION, MAZARS_THRESHOLD_COMPRESSION, MAZARS_A_TENSION, MAZARS_A_COMPRESSION, MAZARS_K (k, the
 * part of the shear strength that remains, 0.7 by default), MAZARS_B_TENSION and MAZARS_B_COMPRESSION. In the place of the last two,
 * FRACTURE_ENERGY_TENSION and FRACTURE_ENERGY_COMPRESSION make the dissipation independent of the size of the elements.
 *
 * Reference: J. Mazars, F. Hamon, S. Grange, A new 3D damage model for concrete under monotonic, cyclic and dynamic loadings, Mater. Struct. 48, 2015.
 */
class MuDamageModel
    : public IsotropicDamageModel<MuDamageModel, 3>
{
public:
    MuDamageModel(ConstitutiveLaw::Parameters& rValues, const double CharacteristicLength)
        : IsotropicDamageModel(rValues)
    {
        namespace Utilities = ImplicitModelUtilities;
        const Properties& r_properties = rValues.GetMaterialProperties();
        mThresholdTension = Utilities::GetParameter(MAZARS_THRESHOLD_TENSION, rValues);
        mThresholdCompression = Utilities::GetParameter(MAZARS_THRESHOLD_COMPRESSION, rValues);
        mATension = Utilities::GetParameter(MAZARS_A_TENSION, rValues);
        mACompression = Utilities::GetParameter(MAZARS_A_COMPRESSION, rValues);
        mK = Utilities::GetParameter(MAZARS_K, rValues, 0.7);
        mBTension = Utilities::HasParameter(FRACTURE_ENERGY_TENSION, r_properties)
            ? CalculateExponent(Utilities::GetParameter(FRACTURE_ENERGY_TENSION, rValues), CharacteristicLength, mThresholdTension, mATension)
            : Utilities::GetParameter(MAZARS_B_TENSION, rValues);
        mBCompression = Utilities::HasParameter(FRACTURE_ENERGY_COMPRESSION, r_properties)
            ? CalculateExponent(Utilities::GetParameter(FRACTURE_ENERGY_COMPRESSION, rValues), CharacteristicLength, mThresholdCompression, mACompression)
            : Utilities::GetParameter(MAZARS_B_COMPRESSION, rValues);
    }

    static int Check(const Properties& rMaterialProperties)
    {
        namespace Utilities = ImplicitModelUtilities;
        Utilities::CheckElasticModuli(rMaterialProperties);
        for (const auto* p_variable : {&MAZARS_THRESHOLD_TENSION, &MAZARS_THRESHOLD_COMPRESSION, &MAZARS_A_TENSION, &MAZARS_A_COMPRESSION}) Utilities::CheckPositive(*p_variable, rMaterialProperties);
        Utilities::CheckPositive(Utilities::HasParameter(FRACTURE_ENERGY_TENSION, rMaterialProperties) ? FRACTURE_ENERGY_TENSION : MAZARS_B_TENSION, rMaterialProperties);
        Utilities::CheckPositive(Utilities::HasParameter(FRACTURE_ENERGY_COMPRESSION, rMaterialProperties) ? FRACTURE_ENERGY_COMPRESSION : MAZARS_B_COMPRESSION, rMaterialProperties);
        return 0;
    }

    static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue)
    {
        if (rVariable == THRESHOLD_TENSION) rValue = rState[1];
        else if (rVariable == THRESHOLD_COMPRESSION) rValue = rState[2];
        else return IsotropicDamageModel::GetInternalVariable(rState, rVariable, rValue);
        return true;
    }

    /// The equivalent strains of tension and compression
    template<class T>
    std::array<T, 2> CalculateEquivalentStrains(const std::array<T, 3>& rPrincipalStrains) const
    {
        using std::sqrt;
        const double poisson_ratio = GetPoissonRatio();
        const T i = rPrincipalStrains[0] + rPrincipalStrains[1] + rPrincipalStrains[2];
        const T a = rPrincipalStrains[0] - rPrincipalStrains[1], b = rPrincipalStrains[1] - rPrincipalStrains[2], c = rPrincipalStrains[2] - rPrincipalStrains[0];
        const T j = 0.5 * (a * a + b * b + c * c);
        const T root = j > T(0.0) ? sqrt(j) : T(0.0);
        return {i / (2.0 * (1.0 - 2.0 * poisson_ratio)) + root / (2.0 * (1.0 + poisson_ratio)), i / (5.0 * (1.0 - 2.0 * poisson_ratio)) + 6.0 * root / (5.0 * (1.0 + poisson_ratio))};
    }

    /// The state is the damage, Y_t and Y_c
    template<class T>
    T CalculateDamage(const std::array<T, 6>& rStrain, const StateType& rPreviousState, std::array<T, StateSize>& rState) const
    {
        using std::abs;
        using std::exp;
        using std::max;
        using std::pow;
        const auto principal_strains = VoigtOperations::PrincipalValues(rStrain, true);
        const auto equivalent_strains = CalculateEquivalentStrains(principal_strains);
        rState[1] = max(T(std::max(mThresholdTension, rPreviousState[1])), equivalent_strains[0]);
        rState[2] = max(T(std::max(mThresholdCompression, rPreviousState[2])), equivalent_strains[1]);
        if (rState[1] == T(mThresholdTension) && rState[2] == T(mThresholdCompression)) return T(0.0);

        const T volumetric = (mBulkModulus - 2.0 * mShearModulus / 3.0) * (principal_strains[0] + principal_strains[1] + principal_strains[2]);
        T tension(0.0), total(0.0);
        for (const auto& r_strain : principal_strains) {
            const T stress = volumetric + 2.0 * mShearModulus * r_strain;
            tension += PositivePart(stress);
            total += abs(stress);
        }
        const T r = total > T(0.0) ? tension / total : T(1.0);

        const T y = r * rState[1] + (1.0 - r) * rState[2];
        const T y_0 = r * mThresholdTension + (1.0 - r) * mThresholdCompression;
        const T q = r > T(0.0) ? pow(r, r * r - 2.0 * r + 2.0) : T(0.0);
        const T a = mATension * (2.0 * r * r * (1.0 - 2.0 * mK) - r * (1.0 - 4.0 * mK)) + mACompression * (2.0 * r * r - 3.0 * r + 1.0);
        const T b = q * mBTension + (1.0 - q) * mBCompression;
        return 1.0 - (1.0 - a) * y_0 / y - a * exp(-b * (y - y_0));
    }

    /// The step size is the increment of the damage in uniaxial tension or compression, relative to the part without damage. A point that is almost broken does not limit the step
    double CalculateElasticPredictorFunction(const std::array<double, 6>& rStrain, const StateType& rPreviousState, const double StepSize) const
    {
        if (rPreviousState[0] > 0.99) return -1.0;
        const auto equivalent_strains = CalculateEquivalentStrains(VoigtOperations::PrincipalValues(rStrain, true));
        return std::max(equivalent_strains[0] / CalculateAdvancedThreshold(rPreviousState[1], mThresholdTension, mATension, mBTension, StepSize),
            equivalent_strains[1] / CalculateAdvancedThreshold(rPreviousState[2], mThresholdCompression, mACompression, mBCompression, StepSize)) - 1.0;
    }

private:
    double mThresholdTension, mThresholdCompression, mATension, mBTension, mACompression, mBCompression, mK;
};

} // namespace Kratos
