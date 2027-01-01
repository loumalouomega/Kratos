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
#include "custom_constitutive/small_strains/uniaxial/uniaxial_law.h"
#include "custom_utilities/dual_number.h"
#include "custom_utilities/voigt_operations.h"

namespace Kratos
{

/**
 * @class IsotropicDamageModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Common part of the models with one damage variable, sigma = (1 - D) C : eps, for SmallStrainExplicitLaw and UniaxialDamageModel
 * @details The first component of the state is the damage.
 * @tparam TDerived The model, with
 *     template<class T> T CalculateDamage(const std::array<T, 6>& rStrain, const std::array<double, TStateSize>& rPreviousState, std::array<T, TStateSize>& rState) const;
 */
template<class TDerived, std::size_t TStateSize>
class IsotropicDamageModel
{
public:
    static constexpr std::size_t StateSize = TStateSize;
    using StateType = std::array<double, StateSize>;

    /// The matrix with all the damage is not singular
    static constexpr double MaximumDamage = 1.0 - 1.0e-8;

    explicit IsotropicDamageModel(ConstitutiveLaw::Parameters& rValues)
    {
        ImplicitModelUtilities::CalculateElasticModuli(rValues, mBulkModulus, mShearModulus);
    }

    double GetYoungModulus() const { return 9.0 * mBulkModulus * mShearModulus / (3.0 * mBulkModulus + mShearModulus); }

    double GetPoissonRatio() const { return (3.0 * mBulkModulus - 2.0 * mShearModulus) / (6.0 * mBulkModulus + 2.0 * mShearModulus); }

    static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue)
    {
        if (rVariable == DAMAGE) {
            rValue = rState[0];
            return true;
        }
        return false;
    }

    template<class T>
    void CalculateStress(
        const std::array<T, 6>& rStrain,
        const StateType& rPreviousState,
        const double DeltaTime,
        std::array<T, 6>& rStress,
        std::array<T, StateSize>& rState) const
    {
        using std::max;
        using std::min;
        const T damage = min(T(MaximumDamage), max(T(0.0), static_cast<const TDerived&>(*this).CalculateDamage(rStrain, rPreviousState, rState)));
        rState[0] = damage;
        rStress = VoigtOperations::ElasticStress(rStrain, mBulkModulus, mShearModulus);
        for (auto& r_component : rStress) r_component *= 1.0 - damage;
    }

    void CalculateSecantMatrix(const std::array<double, 6>& rStrain, const StateType& rState, std::array<std::array<double, 6>, 6>& rMatrix) const
    {
        for (std::size_t j = 0; j < 6; ++j) {
            std::array<double, 6> strain{};
            strain[j] = 1.0;
            const auto stress = VoigtOperations::ElasticStress(strain, mBulkModulus, mShearModulus);
            for (std::size_t i = 0; i < 6; ++i) rMatrix[i][j] = (1.0 - rState[0]) * stress[i];
        }
    }

    /// Damage of 1 - (1 - A) Y_0 / Y - A exp(-B (Y - Y_0))
    template<class T>
    static T CalculateExponentialDamage(const T& rY, const double Threshold, const double A, const double B)
    {
        using std::exp;
        return 1.0 - (1.0 - A) * Threshold / rY - A * exp(-B * (rY - Threshold));
    }

    /// The Y for which the damage of this curve is d_n + StepSize (1 - d_n), where d_n is the one of PreviousY
    static double CalculateAdvancedThreshold(const double PreviousY, const double Threshold, const double A, const double B, const double StepSize)
    {
        double lower = std::max(PreviousY, Threshold);
        const double damage = CalculateExponentialDamage(lower, Threshold, A, B);
        const double target = damage + StepSize * (1.0 - damage);
        double upper = 2.0 * lower;
        for (std::size_t i = 0; i < 200 && CalculateExponentialDamage(upper, Threshold, A, B) < target; ++i) {
            lower = upper;
            upper *= 2.0;
        }
        for (std::size_t i = 0; i < 45; ++i) {
            const double middle = 0.5 * (lower + upper);
            (CalculateExponentialDamage(middle, Threshold, A, B) < target ? lower : upper) = middle;
        }
        return upper;
    }

    /**
     * @brief The exponent of the softening that dissipates a fracture energy in uniaxial stress
     * @details The stress is E ((1 - A) Y_0 + A Y exp(-B (Y - Y_0))), where Y is the strain multiplied by a factor. Without the part that
     * is constant, which is zero with A = 1, the energy per unit volume is E (Y_0^2 / 2 + A (Y_0 / B + 1 / B^2)) divided by the square of the factor
     */
    double CalculateExponent(const double Energy, const double Length, const double Threshold, const double A, const double StrainFactor = 1.0) const
    {
        const double product = (StrainFactor * StrainFactor * Energy / (Length * GetYoungModulus()) - 0.5 * Threshold * Threshold) / A;
        KRATOS_ERROR_IF_NOT(product > 0.0) << "The element is too large for the fracture energy " << Energy << ". Its length is " << Length
            << ", and it must be smaller than " << 2.0 * StrainFactor * StrainFactor * Energy / (GetYoungModulus() * Threshold * Threshold) << "." << std::endl;
        return 2.0 / (std::sqrt(Threshold * Threshold + 4.0 * product) - Threshold);
    }

protected:
    double mBulkModulus, mShearModulus;

    template<class T>
    static T PositivePart(const T& rValue)
    {
        return rValue > T(0.0) ? rValue : T(0.0);
    }
};

/**
 * @class UniaxialDamageModel
 * @ingroup ConstitutiveLawsApplication
 * @brief A model with one damage variable in uniaxial stress, for UniaxialLaw
 * @details The transversal strain is known, because the damage does not change the Poisson effect
 */
template<class TModel>
class UniaxialDamageModel
    : public TModel
{
public:
    explicit UniaxialDamageModel(ConstitutiveLaw::Parameters& rValues)
        : TModel(rValues, ImplicitModelUtilities::CalculateRegularizationLength(rValues.GetMaterialProperties(), rValues.GetElementGeometry()))
    {
    }

    UniaxialResponse Calculate(const double Strain, const double DeltaTime, const typename TModel::StateType& rPreviousState, typename TModel::StateType& rState) const
    {
        using DualType = DualNumber<1>;
        const DualType axial_strain = DualType::Variable(Strain, 0);
        const DualType transversal_strain = -this->GetPoissonRatio() * axial_strain;
        const std::array<DualType, 6> strain = {axial_strain, transversal_strain, transversal_strain, DualType(0.0), DualType(0.0), DualType(0.0)};
        std::array<DualType, 6> stress;
        std::array<DualType, TModel::StateSize> state;
        this->CalculateStress(strain, rPreviousState, DeltaTime, stress, state);
        for (std::size_t i = 0; i < TModel::StateSize; ++i) rState[i] = state[i].Value;
        return {stress[0].Value, stress[0].Derivatives[0]};
    }
};

} // namespace Kratos
