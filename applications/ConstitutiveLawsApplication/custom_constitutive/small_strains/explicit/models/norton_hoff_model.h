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
#include "custom_utilities/voigt_operations.h"

namespace Kratos
{

/**
 * @class NortonHoffModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Viscous regularisation of a rigid-plastic material, for the limit analysis of SmallStrainExplicitLaw
 * @details The displacements are velocities, and the strains e are strain rates. The criterion is q + a tr(sig) <= k, of Von Mises if a = 0 and of Drucker-Prager otherwise, with q the equivalent stress. The stress is the
 * derivative of
 *
 *     W = k h + f(tr(e) - 3 a h),   h = (e0 / m) (e_eq / e0)^m,   e_eq = sqrt(2/3 e_d : e_d)
 *     f(y) = K y^2 / 2   if K y < r,   r y - r^2 / (2 K)   if not,   r = k / (3 a)
 *
 * When m -> 1 it is the dissipation of the rigid-plastic material, k max(e_eq, tr(e) / (3 a)), where f penalises the strains that the normality rule does not allow: the changes of volume in Von Mises. The mean stress is f' <= r, the one of
 * the apex, so W is convex. With Von Mises the stress is k (e_eq / e0)^(m - 1) in the direction of the strain.
 *
 * Parameters: YIELD_STRESS (k), DRUCKER_PRAGER_COEFFICIENT (a, zero by default). NORTON_HOFF_EXPONENT (m, between 1 and 2), NORTON_HOFF_REFERENCE_RATE (e0) and NORTON_HOFF_VOLUMETRIC_PENALTY (K e0 / k, 1e5 by default) are in the ProcessInfo, where limit_analysis.py of
 * StructuralMechanicsApplication changes them, or in the properties.
 * Results: PLASTIC_DISSIPATION, the one of the rigid-plastic material for the strain rate, and UNIAXIAL_STRESS, q + a tr(sig).
 */
class NortonHoffModel
{
public:
    static constexpr std::size_t StateSize = 0;

    using StateType = std::array<double, StateSize>;

    NortonHoffModel(ConstitutiveLaw::Parameters& rValues, const double CharacteristicLength)
    {
        namespace Utilities = ImplicitModelUtilities;
        mYieldStress = Utilities::GetParameter(YIELD_STRESS, rValues);
        mFriction = Utilities::GetParameter(DRUCKER_PRAGER_COEFFICIENT, rValues, 0.0);
        const auto& r_process_info = rValues.GetProcessInfo();
        mExponent = r_process_info.Has(NORTON_HOFF_EXPONENT) ? r_process_info[NORTON_HOFF_EXPONENT] : Utilities::GetParameter(NORTON_HOFF_EXPONENT, rValues);
        mReferenceRate = r_process_info.Has(NORTON_HOFF_REFERENCE_RATE) ? r_process_info[NORTON_HOFF_REFERENCE_RATE] : Utilities::GetParameter(NORTON_HOFF_REFERENCE_RATE, rValues);
        KRATOS_ERROR_IF(mExponent <= 1.0 || mExponent > 2.0) << "NORTON_HOFF_EXPONENT has to be defined in the ProcessInfo or in the properties, greater than 1, and 2 or less. It is " << mExponent << std::endl;
        KRATOS_ERROR_IF(mReferenceRate <= 0.0) << "NORTON_HOFF_REFERENCE_RATE has to be defined in the ProcessInfo or in the properties, and positive. It is " << mReferenceRate << std::endl;
        const double penalty = r_process_info.Has(NORTON_HOFF_VOLUMETRIC_PENALTY) ? r_process_info[NORTON_HOFF_VOLUMETRIC_PENALTY] : Utilities::GetParameter(NORTON_HOFF_VOLUMETRIC_PENALTY, rValues, 1.0e5);
        mPenalty = penalty * mYieldStress / mReferenceRate;
    }

    static int Check(const Properties& rMaterialProperties)
    {
        namespace Utilities = ImplicitModelUtilities;
        Utilities::CheckPositive(YIELD_STRESS, rMaterialProperties);
        if (rMaterialProperties.Has(DRUCKER_PRAGER_COEFFICIENT)) Utilities::CheckNotNegative(DRUCKER_PRAGER_COEFFICIENT, rMaterialProperties);
        if (rMaterialProperties.Has(NORTON_HOFF_REFERENCE_RATE)) Utilities::CheckPositive(NORTON_HOFF_REFERENCE_RATE, rMaterialProperties);
        KRATOS_ERROR_IF(rMaterialProperties.Has(NORTON_HOFF_EXPONENT) && (rMaterialProperties[NORTON_HOFF_EXPONENT] <= 1.0 || rMaterialProperties[NORTON_HOFF_EXPONENT] > 2.0))
            << "NORTON_HOFF_EXPONENT has to be greater than 1, and 2 or less, in the properties " << rMaterialProperties.Id() << std::endl;
        return 0;
    }

    static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue)
    {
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
        const T trace = VoigtOperations::Trace(rStrain);
        const T rate = CalculateEquivalentRate(rStrain);
        const T power = pow(rate / mReferenceRate, mExponent - 1.0); // h'
        const T function = rate * power / mExponent - mReferenceRate / mExponent * std::pow(Regularisation, mExponent); // h, without the value of the regularisation: the stress is zero without strain

        T mean_stress = mPenalty * (trace - 3.0 * mFriction * function);
        if (mFriction > 0.0 && GetScalarValue(mean_stress) > mYieldStress / (3.0 * mFriction)) mean_stress = T(mYieldStress / (3.0 * mFriction));
        const T factor = (mYieldStress - 3.0 * mFriction * mean_stress) * power / rate * (2.0 / 3.0);
        for (std::size_t i = 0; i < 3; ++i) rStress[i] = factor * (rStrain[i] - trace / 3.0) + mean_stress;
        for (std::size_t i = 3; i < 6; ++i) rStress[i] = factor * 0.5 * rStrain[i];
    }

    void CalculateSecantMatrix(const std::array<double, 6>& rStrain, const StateType& rState, std::array<std::array<double, 6>, 6>& rMatrix) const
    {
        const double rate = CalculateEquivalentRate(rStrain);
        const double shear = mYieldStress * std::pow(rate / mReferenceRate, mExponent - 1.0) / (3.0 * rate);
        for (std::size_t j = 0; j < 6; ++j) {
            std::array<double, 6> strain{};
            strain[j] = 1.0;
            const auto stress = VoigtOperations::ElasticStress(strain, mPenalty, shear);
            for (std::size_t i = 0; i < 6; ++i) rMatrix[i][j] = stress[i];
        }
    }

    bool CalculateResponseValue(const std::array<double, 6>& rStrain, const Variable<double>& rVariable, double& rValue) const
    {
        const double trace = VoigtOperations::Trace(rStrain);
        if (rVariable == PLASTIC_DISSIPATION) {
            rValue = mYieldStress * CalculateEquivalentRate(rStrain, 0.0);
            if (mFriction > 0.0) rValue = std::max(rValue, mYieldStress * trace / (3.0 * mFriction));
            return true;
        } else if (rVariable == UNIAXIAL_STRESS) {
            std::array<double, 6> stress;
            StateType state;
            CalculateStress(rStrain, StateType{}, 0.0, stress, state);
            rValue = VoigtOperations::VonMisesNormOfDeviator(VoigtOperations::Deviator(stress)) + mFriction * VoigtOperations::Trace(stress);
            return true;
        }
        return false;
    }

private:
    static constexpr double Regularisation = 1.0e-6; /// Smallest equivalent rate, by unit of the reference one. The derivatives are infinite without strain

    double mYieldStress, mFriction, mExponent, mReferenceRate, mPenalty;

    template<class T>
    T CalculateEquivalentRate(const std::array<T, 6>& rStrain, const double Minimum = Regularisation) const
    {
        const T mean = VoigtOperations::Trace(rStrain) / 3.0;
        T square(Minimum * Minimum * mReferenceRate * mReferenceRate);
        for (std::size_t i = 0; i < 3; ++i) square = square + (2.0 / 3.0) * (rStrain[i] - mean) * (rStrain[i] - mean);
        for (std::size_t i = 3; i < 6; ++i) square = square + (1.0 / 3.0) * rStrain[i] * rStrain[i];
        return sqrt(square);
    }
};

} // namespace Kratos
