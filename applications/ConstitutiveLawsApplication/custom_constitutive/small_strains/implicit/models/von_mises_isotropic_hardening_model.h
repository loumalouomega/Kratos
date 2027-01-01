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
#pragma once

// System includes
#include <array>
#include <cmath>
#include <cstddef>

// Project includes
#include "includes/constitutive_law.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/small_strains/implicit/implicit_model_utilities.h"
#include "custom_utilities/voigt_operations.h"

namespace Kratos
{

/**
 * @class VonMisesIsotropicHardeningModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Von Mises plasticity with linear and exponential isotropic hardening, for ImplicitIntegrator
 * @details The yield stress is
 *
 *     k(p) = YIELD_STRESS + ISOTROPIC_HARDENING_MODULUS p + (EXPONENTIAL_SATURATION_YIELD_STRESS - YIELD_STRESS) (1 - exp(-HARDENING_EXPONENT p))
 *
 * where p is the accumulated plastic strain. The last three parameters are optional. It is the reference model of the implicit
 * integrator, because its solution and its consistent tangent have a closed form, see
 * J.C. Simo, T.J.R. Hughes, Computational Inelasticity, 1998, chapter 3.
 */
class VonMisesIsotropicHardeningModel
{
public:
    static constexpr std::size_t StrainSize = 6;
    static constexpr std::size_t StateSize = 7; /// Elastic strain and accumulated plastic strain
    static constexpr bool HasAnalyticalJacobian = true;

    using StrainType = std::array<double, StrainSize>;
    using StateType = std::array<double, StateSize>;
    using StateMatrixType = std::array<StateType, StateSize>;

    double BulkModulus = 0.0;
    double ShearModulus = 0.0;
    double YieldStress = 0.0;
    double HardeningModulus = 0.0;
    double SaturationStress = 0.0;      /// Final increment of the yield stress due to the exponential hardening
    double HardeningExponent = 0.0;

    VonMisesIsotropicHardeningModel() = default;

    explicit VonMisesIsotropicHardeningModel(ConstitutiveLaw::Parameters& rValues)
    {
        ImplicitModelUtilities::CalculateElasticModuli(rValues, BulkModulus, ShearModulus);
        YieldStress = ImplicitModelUtilities::GetParameter(YIELD_STRESS, rValues);
        HardeningModulus = ImplicitModelUtilities::GetParameter(ISOTROPIC_HARDENING_MODULUS, rValues, 0.0);
        SaturationStress = ImplicitModelUtilities::GetParameter(EXPONENTIAL_SATURATION_YIELD_STRESS, rValues, YieldStress) - YieldStress;
        HardeningExponent = ImplicitModelUtilities::GetParameter(HARDENING_EXPONENT, rValues, 0.0);
    }

    static int Check(const Properties& rMaterialProperties)
    {
        ImplicitModelUtilities::CheckElasticModuli(rMaterialProperties);
        ImplicitModelUtilities::CheckPositive(YIELD_STRESS, rMaterialProperties);
        KRATOS_ERROR_IF(rMaterialProperties.Has(EXPONENTIAL_SATURATION_YIELD_STRESS) != rMaterialProperties.Has(HARDENING_EXPONENT))
            << "EXPONENTIAL_SATURATION_YIELD_STRESS and HARDENING_EXPONENT must be defined together." << std::endl;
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
    T CalculateYieldStress(const T& rPlasticStrain) const
    {
        using std::exp;
        return YieldStress + HardeningModulus * rPlasticStrain + SaturationStress * (1.0 - exp(-HardeningExponent * rPlasticStrain));
    }

    double CalculateHardeningSlope(const double PlasticStrain) const
    {
        return HardeningModulus + SaturationStress * HardeningExponent * std::exp(-HardeningExponent * PlasticStrain);
    }

    template<class T>
    void CalculateStress(const std::array<T, StateSize>& rState, std::array<T, StrainSize>& rStress) const
    {
        std::array<T, StrainSize> elastic_strain;
        for (std::size_t i = 0; i < StrainSize; ++i) elastic_strain[i] = rState[i];
        rStress = VoigtOperations::ElasticStress(elastic_strain, BulkModulus, ShearModulus);
    }

    bool IsElastic(const StateType& rPreviousState, const StrainType& rStrainIncrement, const double DeltaTime) const
    {
        StateType trial_state = rPreviousState;
        for (std::size_t i = 0; i < StrainSize; ++i) trial_state[i] += rStrainIncrement[i];
        StrainType stress;
        CalculateStress(trial_state, stress);
        return VoigtOperations::VonMisesNormOfDeviator(VoigtOperations::Deviator(stress)) <= CalculateYieldStress(rPreviousState[6]);
    }

    bool IsAdmissible(const StateType& rIncrement, const StateType& rPreviousState) const
    {
        return rIncrement[6] >= 0.0;
    }

    template<class T>
    void CalculateResidual(
        const std::array<T, StateSize>& rIncrement,
        const std::array<T, StateSize>& rPreviousState,
        const StrainType& rStrainIncrement,
        const double DeltaTime,
        std::array<T, StateSize>& rResidual) const
    {
        std::array<T, StateSize> state;
        for (std::size_t i = 0; i < StateSize; ++i) state[i] = rPreviousState[i] + rIncrement[i];
        std::array<T, StrainSize> stress;
        CalculateStress(state, stress);
        const auto deviator = VoigtOperations::Deviator(stress);
        const T equivalent_stress = VoigtOperations::VonMisesNormOfDeviator(deviator);
        const auto flow = VoigtOperations::StressToStrainComponents(deviator);
        const T factor = 1.5 * rIncrement[6] / equivalent_stress;
        for (std::size_t i = 0; i < StrainSize; ++i) rResidual[i] = rIncrement[i] + factor * flow[i] - rStrainIncrement[i];
        rResidual[6] = (equivalent_stress - CalculateYieldStress(state[6])) / (3.0 * ShearModulus);
    }

    void CalculateJacobian(
        const StateType& rIncrement,
        const StateType& rPreviousState,
        const StrainType& rStrainIncrement,
        const double DeltaTime,
        StateMatrixType& rIncrementDerivative,
        StateMatrixType& rPreviousStateDerivative) const
    {
        StateType state;
        for (std::size_t i = 0; i < StateSize; ++i) state[i] = rPreviousState[i] + rIncrement[i];
        StrainType stress;
        CalculateStress(state, stress);
        const auto deviator = VoigtOperations::Deviator(stress);
        const double equivalent_stress = VoigtOperations::VonMisesNormOfDeviator(deviator);
        const double slope = CalculateHardeningSlope(state[6]);

        // Derivative of the equivalent stress with respect to the elastic strain, and flow direction
        StrainType stress_derivative, flow;
        for (std::size_t i = 0; i < StrainSize; ++i) {
            stress_derivative[i] = 3.0 * ShearModulus * deviator[i] / equivalent_stress;
            flow[i] = (i < 3 ? 1.5 : 3.0) * deviator[i] / equivalent_stress;
        }

        for (std::size_t i = 0; i < StrainSize; ++i) {
            for (std::size_t j = 0; j < StrainSize; ++j) {
                const double projection = (i == j ? 1.0 : 0.0) - (i < 3 && j < 3 ? 1.0 / 3.0 : 0.0);
                const double derivative = rIncrement[6] * (3.0 * ShearModulus * projection - flow[i] * stress_derivative[j]) / equivalent_stress;
                rPreviousStateDerivative[i][j] = derivative;
                rIncrementDerivative[i][j] = derivative + (i == j ? 1.0 : 0.0);
            }
            rPreviousStateDerivative[i][6] = 0.0;
            rIncrementDerivative[i][6] = flow[i];
            rPreviousStateDerivative[6][i] = rIncrementDerivative[6][i] = stress_derivative[i] / (3.0 * ShearModulus);
        }
        rPreviousStateDerivative[6][6] = rIncrementDerivative[6][6] = -slope / (3.0 * ShearModulus);
    }
};

} // namespace Kratos
