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
#include <cstddef>

// Application includes
#include "custom_utilities/voigt_operations.h"

namespace Kratos
{

/**
 * @class VonMisesFlowModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Common equations of the models of ImplicitIntegrator with isotropic elasticity and the flow rule of von Mises
 * @details The state has the elastic strain and the accumulated plastic strain p. The equations are, with J the von Mises stress,
 *
 *     d_eps_e + 3/2 dp s / J - d_eps = 0
 *     J - H(dp, p, dt) = 0
 *
 * where the stress and p are the ones of the time t_n + theta dt. With theta = 1 it is the backward Euler rule.
 * @tparam TDerived The model, with the resistance H and its derivatives with respect to dp and p:
 *     template<class T> T CalculateResistance(const T& rPlasticIncrement, const T& rPlasticStrain, double DeltaTime) const;
 *     std::array<double, 2> CalculateResistanceSlopes(double PlasticIncrement, double PlasticStrain, double DeltaTime) const;
 */
template<class TDerived>
class VonMisesFlowModel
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
    double Theta = 1.0;

    template<class T>
    void CalculateStress(const std::array<T, StateSize>& rState, std::array<T, StrainSize>& rStress) const
    {
        std::array<T, StrainSize> elastic_strain;
        for (std::size_t i = 0; i < StrainSize; ++i) elastic_strain[i] = rState[i];
        rStress = VoigtOperations::ElasticStress(elastic_strain, BulkModulus, ShearModulus);
    }

    /// Von Mises stress at t_n + theta dt without plastic flow in the step
    double CalculateTrialStress(const StateType& rPreviousState, const StrainType& rStrainIncrement) const
    {
        StateType trial_state = rPreviousState;
        for (std::size_t i = 0; i < StrainSize; ++i) trial_state[i] += Theta * rStrainIncrement[i];
        StrainType stress;
        CalculateStress(trial_state, stress);
        return VoigtOperations::VonMisesNormOfDeviator(VoigtOperations::Deviator(stress));
    }

    /// The ratio between the plastic and the final elastic deviatoric strains. If it is known, the stress is linear with the strain
    double CalculateImplexVariable(const StateType& rPreviousState, const StateType& rState) const
    {
        StrainType stress;
        CalculateStress(rState, stress);
        const double equivalent_stress = VoigtOperations::VonMisesNormOfDeviator(VoigtOperations::Deviator(stress));
        return equivalent_stress > 0.0 ? 3.0 * ShearModulus * (rState[6] - rPreviousState[6]) / equivalent_stress : 0.0;
    }

    void CalculateImplexResponse(
        const StateType& rPreviousState,
        const StrainType& rStrainIncrement,
        const double Variable,
        StrainType& rStress,
        std::array<StrainType, StrainSize>& rTangent) const
    {
        const double shear_modulus = ShearModulus / (1.0 + Variable);
        StrainType strain;
        for (std::size_t i = 0; i < StrainSize; ++i) strain[i] = rPreviousState[i] + rStrainIncrement[i];
        rStress = VoigtOperations::ElasticStress(strain, BulkModulus, shear_modulus);
        for (std::size_t j = 0; j < StrainSize; ++j) {
            StrainType unit{};
            unit[j] = 1.0;
            const auto column = VoigtOperations::ElasticStress(unit, BulkModulus, shear_modulus);
            for (std::size_t i = 0; i < StrainSize; ++i) rTangent[i][j] = column[i];
        }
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
        for (std::size_t i = 0; i < StateSize; ++i) state[i] = rPreviousState[i] + Theta * rIncrement[i];
        std::array<T, StrainSize> stress;
        CalculateStress(state, stress);
        const auto deviator = VoigtOperations::Deviator(stress);
        const T equivalent_stress = VoigtOperations::VonMisesNormOfDeviator(deviator);
        const auto flow = VoigtOperations::StressToStrainComponents(deviator);
        const T factor = 1.5 * rIncrement[6] / equivalent_stress;
        for (std::size_t i = 0; i < StrainSize; ++i) rResidual[i] = rIncrement[i] + factor * flow[i] - rStrainIncrement[i];
        rResidual[6] = (equivalent_stress - Derived().CalculateResistance(rIncrement[6], state[6], DeltaTime)) / (3.0 * ShearModulus);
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
        for (std::size_t i = 0; i < StateSize; ++i) state[i] = rPreviousState[i] + Theta * rIncrement[i];
        StrainType stress;
        CalculateStress(state, stress);
        const auto deviator = VoigtOperations::Deviator(stress);
        const double equivalent_stress = VoigtOperations::VonMisesNormOfDeviator(deviator);
        const auto slopes = Derived().CalculateResistanceSlopes(rIncrement[6], state[6], DeltaTime);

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
                rIncrementDerivative[i][j] = Theta * derivative + (i == j ? 1.0 : 0.0);
            }
            rPreviousStateDerivative[i][6] = 0.0;
            rIncrementDerivative[i][6] = flow[i];
            rPreviousStateDerivative[6][i] = stress_derivative[i] / (3.0 * ShearModulus);
            rIncrementDerivative[6][i] = Theta * rPreviousStateDerivative[6][i];
        }
        rPreviousStateDerivative[6][6] = -slopes[1] / (3.0 * ShearModulus);
        rIncrementDerivative[6][6] = -(slopes[0] + Theta * slopes[1]) / (3.0 * ShearModulus);
    }

private:
    const TDerived& Derived() const { return static_cast<const TDerived&>(*this); }
};

} // namespace Kratos
