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

// Application includes
#include "custom_constitutive/small_strains/implicit/models/chaboche_model.h"
#include "custom_utilities/model_integrator.h"
#include "tests/cpp_tests/constitutive_laws_fast_suite.h"

namespace Kratos::Testing
{

namespace
{
    /// All the equations of the step of ChabocheModel with one back stress, without the reduction to one unknown.
    /// The state has the elastic strain, p, the isotropic hardening and the back strain
    class FullChabocheModel
    {
    public:
        static constexpr std::size_t StrainSize = 6;
        static constexpr std::size_t StateSize = 14;
        static constexpr bool HasAnalyticalJacobian = false;
        using StrainType = std::array<double, StrainSize>;
        using StateType = std::array<double, StateSize>;

        double BulkModulus, ShearModulus, YieldStress, Saturation, Exponent, C, Gamma, Delta, NortonK, NortonN;

        template<class T>
        void CalculateStress(const std::array<T, StateSize>& rState, std::array<T, StrainSize>& rStress) const
        {
            std::array<T, StrainSize> strain;
            for (std::size_t i = 0; i < 6; ++i) strain[i] = rState[i];
            rStress = VoigtOperations::ElasticStress(strain, BulkModulus, ShearModulus);
        }

        bool IsElastic(const StateType&, const StrainType&, double) const { return false; }

        template<class T>
        void CalculateResidual(const std::array<T, StateSize>& rIncrement, const std::array<T, StateSize>& rPreviousState, const StrainType& rStrainIncrement,
            const double DeltaTime, std::array<T, StateSize>& rResidual) const
        {
            using std::exp;
            using std::log;
            std::array<T, StateSize> state;
            for (std::size_t i = 0; i < StateSize; ++i) state[i] = rPreviousState[i] + rIncrement[i];
            std::array<T, 6> stress, previous_back_strain;
            CalculateStress(state, stress);
            auto direction = VoigtOperations::Deviator(stress);
            for (std::size_t i = 0; i < 6; ++i) {
                direction[i] -= 2.0 / 3.0 * C * state[8 + i];
                previous_back_strain[i] = rPreviousState[8 + i];
            }
            const T equivalent_stress = VoigtOperations::VonMisesNormOfDeviator(direction);
            for (auto& r_value : direction) r_value *= 1.5 / equivalent_stress;

            const T dp = rIncrement[6];
            for (std::size_t i = 0; i < 6; ++i) rResidual[i] = rIncrement[i] + (i < 3 ? 1.0 : 2.0) * dp * direction[i] - rStrainIncrement[i];
            const T viscous_stress = NortonK * exp(log(dp / DeltaTime) / NortonN);
            rResidual[6] = (equivalent_stress - YieldStress - state[7] - viscous_stress) / (3.0 * ShearModulus);
            rResidual[7] = (rIncrement[7] - (Saturation - rPreviousState[7]) * (1.0 - exp(-Exponent * dp))) / (3.0 * ShearModulus);
            const T projection = 2.0 / 3.0 * VoigtOperations::StressContraction(previous_back_strain, direction);
            const T decay = exp(-Delta * Gamma * dp), total_decay = exp(-Gamma * dp);
            for (std::size_t i = 0; i < 6; ++i) {
                rResidual[8 + i] = state[8 + i] - decay * (previous_back_strain[i] - projection * direction[i]) - (projection * total_decay + (1.0 - total_decay) / Gamma) * direction[i];
            }
        }
    };
}

KRATOS_TEST_CASE_IN_SUITE(ChabocheModelReducedEquations, KratosConstitutiveLawsFastSuite)
{
    Properties properties;
    properties[YOUNG_MODULUS] = 200000.0;
    properties[POISSON_RATIO] = 0.3;
    properties[YIELD_STRESS] = 100.0;
    properties[YIELD_STRESS_INFINITY] = 150.0;
    properties[ISOTROPIC_HARDENING_EXPONENT] = 30.0;
    properties[CHABOCHE_C] = Vector(1, 40000.0);
    properties[CHABOCHE_GAMMA] = Vector(1, 300.0);
    properties[CHABOCHE_DELTA] = Vector(1, 0.4);
    properties[NORTON_K] = 80.0;
    properties[NORTON_N] = 4.0;
    KRATOS_EXPECT_EQ(ChabocheModel::Check(properties), 0);
    ConstitutiveLaw::Parameters values;
    values.SetMaterialProperties(properties);
    const ChabocheModel model(values);
    const FullChabocheModel full_model{200000.0 / 1.2, 200000.0 / 2.6, 100.0, 50.0, 30.0, 40000.0, 300.0, 0.4, 80.0, 4.0};

    using Integrator = ModelIntegrator<ChabocheModel>;
    using FullIntegrator = ImplicitIntegrator<FullChabocheModel>;
    Integrator::StateType state{};
    FullIntegrator::StateType full_state{};
    const std::array<Integrator::StrainType, 3> increments = {{{0.002, -0.0005, -0.0002, 0.001, 0.0, 0.0003}, {-0.001, 0.0015, 0.0002, -0.003, 0.002, 0.0}, {0.0005, -0.003, 0.001, 0.002, -0.001, 0.004}}};
    const double delta_time = 0.1;
    for (std::size_t step = 0; step < increments.size(); ++step) {
        Integrator::StateStrainMatrixType derivative;
        FullIntegrator::StateStrainMatrixType full_derivative;
        KRATOS_EXPECT_TRUE(Integrator::Integrate(model, state, increments[step], delta_time, {}, state, &derivative).Converged());

        // The Newton method of the full system starts near the solution of the reduced one, but not in it
        const auto guess = [&](FullIntegrator::StateType& rIncrement) {
            for (std::size_t i = 0; i < 7; ++i) rIncrement[i] = state[i] - full_state[i];
            rIncrement[7] = state[8] - full_state[7];
            for (std::size_t i = 0; i < 6; ++i) rIncrement[8 + i] = state[22 + i] - full_state[8 + i];
        };
        FullIntegrator::StateType increment;
        guess(increment);
        for (auto& r_value : increment) r_value *= 1.01;
        FullIntegrator::StateMatrixType jacobian, previous_derivative;
        const auto residual = [&](const FullIntegrator::StateType& rIncrement, FullIntegrator::StateType& rResidual) {
            full_model.CalculateResidual(rIncrement, full_state, increments[step], delta_time, rResidual);
        };
        const auto jacobian_function = [&](const FullIntegrator::StateType& rIncrement, FullIntegrator::StateMatrixType& rJacobian) {
            FullIntegrator::CalculateJacobianWithDualNumbers(full_model, rIncrement, full_state, increments[step], delta_time, rJacobian, previous_derivative);
        };
        LocalNewtonSolver<14>::Settings settings;
        settings.Tolerance = 1.0e-15;
        KRATOS_EXPECT_TRUE((LocalNewtonSolver<14>::Solve(residual, jacobian_function, increment, settings).Status == LocalSolverStatus::Converged));
        jacobian_function(increment, jacobian);
        SmallMatrixFactorization<14> factorization;
        KRATOS_EXPECT_TRUE(factorization.Factorize(jacobian));
        for (std::size_t j = 0; j < 6; ++j) {
            FullIntegrator::StateType right_hand_side{};
            right_hand_side[j] = 1.0;
            const auto solution = factorization.Solve(right_hand_side);
            for (std::size_t i = 0; i < 14; ++i) full_derivative[i][j] = solution[i];
        }
        for (std::size_t i = 0; i < 14; ++i) full_state[i] += increment[i];

        const auto stress = Integrator::CalculateStress(model, state);
        const auto full_stress = FullIntegrator::CalculateStress(full_model, full_state);
        const auto tangent = Integrator::CalculateTangent(model, state, derivative);
        const auto full_tangent = FullIntegrator::CalculateTangent(full_model, full_state, full_derivative);
        KRATOS_EXPECT_GT(increment[6], 1.0e-4);
        for (std::size_t i = 0; i < 6; ++i) {
            KRATOS_EXPECT_NEAR(stress[i], full_stress[i], 1.0e-9 * 200.0);
            for (std::size_t j = 0; j < 6; ++j) KRATOS_EXPECT_NEAR(tangent[i][j], full_tangent[i][j], 1.0e-10 * 200000.0);
        }
    }
}

} // namespace Kratos::Testing
