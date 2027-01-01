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
#include <cmath>
#include <limits>
#include <vector>

// Application includes
#include "custom_constitutive/small_strains/implicit/models/lemaitre_creep_model.h"
#include "custom_constitutive/small_strains/implicit/models/von_mises_isotropic_hardening_model.h"
#include "custom_utilities/implicit_integrator.h"
#include "tests/cpp_tests/constitutive_laws_fast_suite.h"

namespace Kratos::Testing
{

namespace
{
    using VonMisesModel = VonMisesIsotropicHardeningModel;
    using VonMisesIntegrator = ImplicitIntegrator<VonMisesModel>;

    VonMisesModel CreateVonMisesModel()
    {
        VonMisesModel model;
        const double young_modulus = 200.0e9, poisson_ratio = 0.3;
        model.BulkModulus = young_modulus / (3.0 * (1.0 - 2.0 * poisson_ratio));
        model.ShearModulus = young_modulus / (2.0 * (1.0 + poisson_ratio));
        model.YieldStress = 200.0e6;
        model.HardeningModulus = 1.0e9;
        model.SaturationStress = 150.0e6;
        model.HardeningExponent = 60.0;
        return model;
    }

    /// Radial return with one scalar equation and its consistent tangent, boxes 3.1 and 3.2 of Simo and Hughes
    void CalculateRadialReturn(
        const VonMisesModel& rModel,
        const VonMisesIntegrator::StateType& rPreviousState,
        const VonMisesIntegrator::StrainType& rStrainIncrement,
        VonMisesIntegrator::StrainType& rStress,
        double& rPlasticStrain,
        VonMisesIntegrator::TangentType& rTangent)
    {
        const double mu = rModel.ShearModulus;
        VonMisesIntegrator::StrainType trial_strain;
        for (std::size_t i = 0; i < 6; ++i) trial_strain[i] = rPreviousState[i] + rStrainIncrement[i];
        const auto trial_stress = VoigtOperations::ElasticStress(trial_strain, rModel.BulkModulus, mu);
        const auto trial_deviator = VoigtOperations::Deviator(trial_stress);
        const double trial_norm = VoigtOperations::VonMisesNormOfDeviator(trial_deviator);

        double increment = 0.0;
        for (std::size_t i = 0; i < 100; ++i) {
            const double residual = trial_norm - 3.0 * mu * increment - rModel.CalculateYieldStress(rPreviousState[6] + increment);
            if (std::abs(residual) < 1.0e-15 * trial_norm) break;
            increment += residual / (3.0 * mu + rModel.CalculateHardeningSlope(rPreviousState[6] + increment));
        }
        rPlasticStrain = rPreviousState[6] + increment;

        const double theta = 1.0 - 3.0 * mu * increment / trial_norm;
        const double theta_bar = 1.0 / (1.0 + rModel.CalculateHardeningSlope(rPlasticStrain) / (3.0 * mu)) - (1.0 - theta);
        const double deviator_norm = std::sqrt(2.0 / 3.0) * trial_norm;
        for (std::size_t i = 0; i < 6; ++i) {
            rStress[i] = theta * trial_deviator[i] + (i < 3 ? VoigtOperations::Trace(trial_stress) / 3.0 : 0.0);
            for (std::size_t j = 0; j < 6; ++j) {
                const double identity = i == j ? (i < 3 ? 1.0 : 0.5) : 0.0;
                const double volumetric = i < 3 && j < 3 ? 1.0 : 0.0;
                rTangent[i][j] = rModel.BulkModulus * volumetric + 2.0 * mu * theta * (identity - volumetric / 3.0)
                    - 2.0 * mu * theta_bar * trial_deviator[i] * trial_deviator[j] / (deviator_norm * deviator_norm);
            }
        }
    }

    const VonMisesIntegrator::StrainType strain_increment = {0.004, -0.001, 0.0005, 0.003, -0.002, 0.001};
    const VonMisesIntegrator::StateType previous_state = {2.0e-4, -1.0e-4, 0.5e-4, 3.0e-4, 1.0e-4, -2.0e-4, 0.01};
}

KRATOS_TEST_CASE_IN_SUITE(LocalNewtonSolverScalar, KratosConstitutiveLawsFastSuite)
{
    // x + exp(x) = 0. The number of correct digits is doubled in each iteration
    std::vector<double> errors;
    const double solution = -0.56714329040978387;
    const auto residual = [&](const std::array<double, 1>& rX, std::array<double, 1>& rR) { rR[0] = rX[0] + std::exp(rX[0]); };
    const auto jacobian = [&](const std::array<double, 1>& rX, std::array<std::array<double, 1>, 1>& rJ) {
        errors.push_back(std::abs(rX[0] - solution));
        rJ[0][0] = 1.0 + std::exp(rX[0]);
    };
    std::array<double, 1> x = {1.0};
    const auto result = LocalNewtonSolver<1>::Solve(residual, jacobian, x, {});
    KRATOS_EXPECT_TRUE(result.Status == LocalSolverStatus::Converged);
    KRATOS_EXPECT_NEAR(x[0], solution, 1.0e-14);
    KRATOS_EXPECT_LT(result.Iterations, 7);
    for (std::size_t i = 1; i + 1 < errors.size(); ++i) {
        KRATOS_EXPECT_LT(errors[i + 1], errors[i] * errors[i]);
    }

    // x^2 + 1 = 0 does not have a solution. The status says it, and there is no exception
    const auto residual_without_solution = [](const std::array<double, 1>& rX, std::array<double, 1>& rR) { rR[0] = rX[0] * rX[0] + 1.0; };
    const auto jacobian_without_solution = [](const std::array<double, 1>& rX, std::array<std::array<double, 1>, 1>& rJ) { rJ[0][0] = 2.0 * rX[0]; };
    x[0] = 0.7;
    KRATOS_EXPECT_FALSE(LocalNewtonSolver<1>::Solve(residual_without_solution, jacobian_without_solution, x, {}).Status == LocalSolverStatus::Converged);
    x[0] = 0.0;
    KRATOS_EXPECT_TRUE(LocalNewtonSolver<1>::Solve(residual_without_solution, jacobian_without_solution, x, {}).Status == LocalSolverStatus::SingularMatrix);
}

KRATOS_TEST_CASE_IN_SUITE(LocalNewtonSolverTwoEquations, KratosConstitutiveLawsFastSuite)
{
    // Circle and hyperbola: x^2 + y^2 = 4, x y = 1. The factor checks the row scaling
    std::vector<double> errors;
    const double solution_x = 0.5 * (std::sqrt(6.0) + std::sqrt(2.0)), solution_y = 0.5 * (std::sqrt(6.0) - std::sqrt(2.0));
    const auto residual = [](const std::array<double, 2>& rX, std::array<double, 2>& rR) {
        rR[0] = 1.0e-3 * (rX[0] * rX[0] + rX[1] * rX[1] - 4.0);
        rR[1] = rX[0] * rX[1] - 1.0;
    };
    const auto jacobian = [&](const std::array<double, 2>& rX, std::array<std::array<double, 2>, 2>& rJ) {
        errors.push_back(std::hypot(rX[0] - solution_x, rX[1] - solution_y));
        rJ = {{{2.0e-3 * rX[0], 2.0e-3 * rX[1]}, {rX[1], rX[0]}}};
    };
    std::array<double, 2> x = {3.0, 0.1};
    const auto result = LocalNewtonSolver<2>::Solve(residual, jacobian, x, {});
    KRATOS_EXPECT_TRUE(result.Status == LocalSolverStatus::Converged);
    KRATOS_EXPECT_NEAR(x[0], solution_x, 1.0e-9);
    KRATOS_EXPECT_NEAR(x[1], solution_y, 1.0e-9);
    KRATOS_EXPECT_LT(errors.back(), 2.0 * errors[errors.size() - 2] * errors[errors.size() - 2]);
}

KRATOS_TEST_CASE_IN_SUITE(ImplicitIntegratorRadialReturn, KratosConstitutiveLawsFastSuite)
{
    const VonMisesModel model = CreateVonMisesModel();
    VonMisesIntegrator::StrainType reference_stress;
    VonMisesIntegrator::TangentType reference_tangent;
    double reference_plastic_strain;
    CalculateRadialReturn(model, previous_state, strain_increment, reference_stress, reference_plastic_strain, reference_tangent);

    for (const bool use_dual_numbers : {false, true}) {
        VonMisesIntegrator::Settings settings;
        settings.UseDualNumbers = use_dual_numbers;
        VonMisesIntegrator::StateType state;
        VonMisesIntegrator::StateStrainMatrixType state_derivative;
        const auto result = VonMisesIntegrator::Integrate(model, previous_state, strain_increment, 0.0, settings, state, &state_derivative);
        KRATOS_EXPECT_TRUE(result.Converged());
        KRATOS_EXPECT_FALSE(result.IsElastic);
        KRATOS_EXPECT_EQ(result.Substeps, 1);

        const auto stress = VonMisesIntegrator::CalculateStress(model, state);
        const auto tangent = VonMisesIntegrator::CalculateTangent(model, state, state_derivative);
        KRATOS_EXPECT_NEAR(state[6], reference_plastic_strain, 1.0e-12 * reference_plastic_strain);
        for (std::size_t i = 0; i < 6; ++i) {
            KRATOS_EXPECT_NEAR(stress[i], reference_stress[i], 1.0e-12 * 1.0e9);
            for (std::size_t j = 0; j < 6; ++j) KRATOS_EXPECT_NEAR(tangent[i][j], reference_tangent[i][j], 1.0e-12 * 3.0e11);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(ImplicitIntegratorSubsteps, KratosConstitutiveLawsFastSuite)
{
    const VonMisesModel model = CreateVonMisesModel();
    // 5 % of strain
    VonMisesIntegrator::StrainType large_increment = strain_increment;
    for (auto& r_value : large_increment) r_value *= 0.05 / 0.004;

    VonMisesIntegrator::Settings settings;
    settings.InitialSubsteps = 8;
    VonMisesIntegrator::StateType state;
    VonMisesIntegrator::StateStrainMatrixType state_derivative;
    KRATOS_EXPECT_TRUE(VonMisesIntegrator::Integrate(model, previous_state, large_increment, 0.0, settings, state, &state_derivative).Converged());

    // The same as 8 steps
    VonMisesIntegrator::StrainType fraction = large_increment;
    for (auto& r_value : fraction) r_value /= 8.0;
    VonMisesIntegrator::StateType state_by_steps = previous_state;
    for (std::size_t i = 0; i < 8; ++i) {
        KRATOS_EXPECT_TRUE(VonMisesIntegrator::Integrate(model, state_by_steps, fraction, 0.0, VonMisesIntegrator::Settings(), state_by_steps).Converged());
    }
    for (std::size_t i = 0; i < 7; ++i) KRATOS_EXPECT_NEAR(state[i], state_by_steps[i], 1.0e-15);

    // The tangent is the derivative of the whole step
    const auto tangent = VonMisesIntegrator::CalculateTangent(model, state, state_derivative);
    const double perturbation = 1.0e-7;
    for (std::size_t j = 0; j < 6; ++j) {
        VonMisesIntegrator::StrainType perturbed_increment = large_increment;
        VonMisesIntegrator::StateType upper_state, lower_state;
        perturbed_increment[j] += perturbation;
        VonMisesIntegrator::Integrate(model, previous_state, perturbed_increment, 0.0, settings, upper_state);
        perturbed_increment[j] -= 2.0 * perturbation;
        VonMisesIntegrator::Integrate(model, previous_state, perturbed_increment, 0.0, settings, lower_state);
        const auto upper_stress = VonMisesIntegrator::CalculateStress(model, upper_state);
        const auto lower_stress = VonMisesIntegrator::CalculateStress(model, lower_state);
        for (std::size_t i = 0; i < 6; ++i) {
            KRATOS_EXPECT_NEAR(tangent[i][j], (upper_stress[i] - lower_stress[i]) / (2.0 * perturbation), 1.0e-7 * 3.0e11);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(ImplicitIntegratorDualNumbers, KratosConstitutiveLawsFastSuite)
{
    const VonMisesModel model = CreateVonMisesModel();
    const VonMisesIntegrator::StateType increment = {0.001, -0.0005, 0.0002, 0.0007, -0.0003, 0.0004, 0.002};
    VonMisesIntegrator::StateMatrixType analytical, analytical_previous, dual, dual_previous;
    model.CalculateJacobian(increment, previous_state, strain_increment, 0.0, analytical, analytical_previous);
    VonMisesIntegrator::CalculateJacobianWithDualNumbers(model, increment, previous_state, strain_increment, 0.0, dual, dual_previous);
    for (std::size_t i = 0; i < 7; ++i) {
        for (std::size_t j = 0; j < 7; ++j) {
            KRATOS_EXPECT_NEAR(analytical[i][j], dual[i][j], 1.0e-12);
            KRATOS_EXPECT_NEAR(analytical_previous[i][j], dual_previous[i][j], 1.0e-12);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(ImplicitIntegratorFailure, KratosConstitutiveLawsFastSuite)
{
    // Softening faster than the elastic unloading: the only solution has a negative plastic multiplier. The state is not modified
    VonMisesModel model = CreateVonMisesModel();
    model.HardeningModulus = -5.0 * model.ShearModulus;
    model.SaturationStress = 0.0;
    VonMisesIntegrator::StateType state = previous_state;
    const auto result = VonMisesIntegrator::Integrate(model, previous_state, strain_increment, 0.0, VonMisesIntegrator::Settings(), state);
    KRATOS_EXPECT_TRUE(result.Status == LocalSolverStatus::Inadmissible);
    KRATOS_EXPECT_EQ(result.Substeps, 64);
    for (std::size_t i = 0; i < 7; ++i) KRATOS_EXPECT_EQ(state[i], previous_state[i]);

    // Strains that are not finite
    VonMisesIntegrator::StrainType wrong_increment = strain_increment;
    wrong_increment[2] = std::numeric_limits<double>::quiet_NaN();
    state = previous_state;
    KRATOS_EXPECT_FALSE(VonMisesIntegrator::Integrate(CreateVonMisesModel(), previous_state, wrong_increment, 0.0, VonMisesIntegrator::Settings(), state).Converged());
    for (std::size_t i = 0; i < 7; ++i) KRATOS_EXPECT_EQ(state[i], previous_state[i]);
}

KRATOS_TEST_CASE_IN_SUITE(LemaitreCreepLocalSolver, KratosConstitutiveLawsFastSuite)
{
    using Integrator = ImplicitIntegrator<LemaitreCreepModel>;
    LemaitreCreepModel model;
    model.BulkModulus = 150000.0 / (3.0 * (1.0 - 2.0 * 0.3));
    model.ShearModulus = 150000.0 / (2.0 * (1.0 + 0.3));
    model.Resistance = 500.0;

    for (const double exponent : {1.0, 2.0, 5.0, 10.0, 15.0}) {
        for (const double hardening_exponent : {0.0, 0.1, 0.5}) {
            for (const double previous_strain : {0.0, 0.01}) {
                for (const double theta : {1.0, 0.5}) {
                    model.Exponent = exponent;
                    model.HardeningExponent = hardening_exponent;
                    model.Theta = theta;
                    Integrator::StateType initial_state = {2.0e-3, -1.0e-3, 0.5e-3, 3.0e-3, 1.0e-3, -2.0e-3, previous_strain};
                    for (int power = -6; power <= 6; ++power) {
                        const double delta_time = std::pow(10.0, power);
                        Integrator::StateType state;
                        Integrator::StateStrainMatrixType derivative, other_derivative;
                        const Integrator::StrainType increment = {1.0e-3, 0.0, -0.5e-3, 1.0e-3, 0.0, 0.0};
                        const auto result = Integrator::Integrate(model, initial_state, increment, delta_time, {}, state, &derivative);
                        KRATOS_EXPECT_TRUE(result.Converged());
                        if (!result.Converged()) continue;
                        KRATOS_EXPECT_EQ(result.Substeps, 1);

                        // The rate is the one of the stress at t_n + theta dt
                        Integrator::StateType middle_state;
                        for (std::size_t i = 0; i < 7; ++i) middle_state[i] = (1.0 - theta) * initial_state[i] + theta * state[i];
                        const auto stress = Integrator::CalculateStress(model, middle_state);
                        const double equivalent_stress = VoigtOperations::VonMisesNormOfDeviator(VoigtOperations::Deviator(stress));
                        const double trial_stress = model.CalculateTrialStress(initial_state, increment);
                        const double plastic_increment = state[6] - previous_strain;
                        if (plastic_increment > 1.0e-10) { // The rest are lost in the rounding of the previous strain
                            KRATOS_EXPECT_NEAR(equivalent_stress, 500.0 * std::pow(plastic_increment / delta_time, 1.0 / exponent)
                                * std::pow(middle_state[6], hardening_exponent), 1.0e-5 * trial_stress);
                        }
                        KRATOS_EXPECT_LT(equivalent_stress, trial_stress * (1.0 + 1.0e-12));

                        if (equivalent_stress > 1.0e-4 * trial_stress) {
                            // Derivatives of the model
                            Integrator::Settings settings;
                            settings.UseDualNumbers = true;
                            Integrator::Integrate(model, initial_state, increment, delta_time, settings, state, &other_derivative);
                            for (std::size_t i = 0; i < 7; ++i) {
                                for (std::size_t j = 0; j < 6; ++j) KRATOS_EXPECT_NEAR(derivative[i][j], other_derivative[i][j], 1.0e-8);
                            }
                        } else {
                            // Complete relaxation. Only the volumetric strain is elastic
                            for (std::size_t i = 0; i < 6; ++i) {
                                for (std::size_t j = 0; j < 6; ++j) KRATOS_EXPECT_NEAR(derivative[i][j], (i < 3 && j < 3 ? 1.0 / 3.0 : 0.0), 1.0e-3);
                            }
                        }
                    }
                }
            }
        }
    }
}

} // namespace Kratos::Testing
