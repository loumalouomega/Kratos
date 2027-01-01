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
#include <cstddef>

// Application includes
#include "custom_utilities/dual_number.h"
#include "custom_utilities/local_newton_solver.h"

namespace Kratos
{

/**
 * @class ImplicitIntegrator
 * @ingroup ConstitutiveLawsApplication
 * @brief Backward Euler integration of small strain laws, with the consistent tangent
 * @details The state y of a law has the elastic strain in its first components, and then the internal variables. In a step
 * its increment x is the solution of
 *
 *     R(x, y_n, d_eps) = 0,    y_(n+1) = y_n + x
 *
 * where the first equations are x_e + d_eps_p(x, y_n) - d_eps = 0, and d_eps does not appear in the rest of them. Then
 *
 *     dx/d_eps = - J^-1 ( dR/d_eps + dR/dy_n dy_n/d_eps ),    J = dR/dx
 *
 * With substeps dy_n/d_eps comes from the previous one, so the tangent is also consistent, see
 * J.C. Simo, T.J.R. Hughes, Computational Inelasticity, 1998, chapter 3, and A. Perez-Foguet, A. Rodriguez-Ferran, A. Huerta,
 * Consistent tangent matrices for substepping schemes, Comput. Methods Appl. Mech. Engrg. 190, 2001.
 *
 * @tparam TModel The equations of the law. It must have
 *     static constexpr std::size_t StrainSize, StateSize;
 *     static constexpr bool HasAnalyticalJacobian;
 *     bool IsElastic(const State& rPreviousState, const Strain& rStrainIncrement, double DeltaTime) const;
 *     template<class T> void CalculateResidual(const std::array<T, StateSize>& rIncrement, const std::array<T, StateSize>& rPreviousState,
 *         const Strain& rStrainIncrement, double DeltaTime, std::array<T, StateSize>& rResidual) const;
 *     template<class T> void CalculateStress(const std::array<T, StateSize>& rState, std::array<T, StrainSize>& rStress) const;
 * It can have, to reject solutions without physical meaning, such as the ones with a negative plastic multiplier,
 *     bool IsAdmissible(const State& rIncrement, const State& rPreviousState) const;
 * to start from a better guess than the elastic prediction,
 *     void CalculateInitialGuess(const State& rPreviousState, const Strain& rStrainIncrement, double DeltaTime, State& rIncrement) const;
 * to increase the absolute tolerance when the residual amplifies the rounding errors of the strains,
 *     double CalculateRoundingFactor(const State& rPreviousState, const State& rIncrement) const;
 * and, if HasAnalyticalJacobian is true,
 *     void CalculateJacobian(const State& rIncrement, const State& rPreviousState, const Strain& rStrainIncrement, double DeltaTime,
 *         StateMatrix& rIncrementDerivative, StateMatrix& rPreviousStateDerivative) const;
 * The residual must be dimensionless, with the size of a strain.
 */
template<class TModel>
class ImplicitIntegrator
{
public:
    static constexpr std::size_t StrainSize = TModel::StrainSize;
    static constexpr std::size_t StateSize = TModel::StateSize;

    using StrainType = std::array<double, StrainSize>;
    using StateType = std::array<double, StateSize>;
    using StateMatrixType = std::array<StateType, StateSize>;                       /// [i][j] = d()_i / dy_j
    using StateStrainMatrixType = std::array<StrainType, StateSize>;                /// [i][j] = dy_i / d_eps_j
    using TangentType = std::array<StrainType, StrainSize>;                         /// [i][j] = d_sigma_i / d_eps_j

    struct Settings
    {
        double RelativeTolerance = 1.0e-12;         /// Relative to the strain increment
        double AbsoluteTolerance = 1.0e-17;         /// Rounding errors of the strains
        std::size_t MaximumIterations = 25;
        std::size_t InitialSubsteps = 1;
        std::size_t MaximumSubsteps = 64;           /// If the local problem does not converge, the substeps are doubled up to this number
        bool UseDualNumbers = false;                /// Ignores the analytical Jacobian of the model
    };

    struct Result
    {
        LocalSolverStatus Status = LocalSolverStatus::Converged;
        std::size_t Substeps = 0;
        std::size_t Iterations = 0;                 /// Sum of the iterations of the substeps
        bool IsElastic = true;                      /// If all the substeps are elastic

        bool Converged() const { return Status == LocalSolverStatus::Converged; }
    };

    /**
     * @brief Computes the state at the end of a step
     * @param rModel The equations of the law
     * @param rPreviousState The state at the beginning of the step
     * @param rStrainIncrement The increment of strain, with engineering shear components
     * @param DeltaTime The increment of time
     * @param rSettings The settings
     * @param rState The state at the end of the step. It is not modified if the integration fails
     * @param pStateDerivative If it is not null, the derivative of the state with respect to the strain
     */
    static Result Integrate(
        const TModel& rModel,
        const StateType& rPreviousState,
        const StrainType& rStrainIncrement,
        const double DeltaTime,
        const Settings& rSettings,
        StateType& rState,
        StateStrainMatrixType* pStateDerivative = nullptr)
    {
        Result result;
        for (std::size_t substeps = std::max<std::size_t>(1, rSettings.InitialSubsteps); ; substeps *= 2) {
            StateType state = rPreviousState;
            result = IntegrateWithSubsteps(rModel, rStrainIncrement, DeltaTime, substeps, rSettings, state, pStateDerivative);
            if (result.Converged()) {
                rState = state;
                return result;
            }
            if (2 * substeps > rSettings.MaximumSubsteps) return result;
        }
    }

    static StrainType CalculateStress(
        const TModel& rModel,
        const StateType& rState)
    {
        StrainType stress;
        rModel.CalculateStress(rState, stress);
        return stress;
    }

    /// Tangent matrix from the derivative of the state given by Integrate
    static TangentType CalculateTangent(
        const TModel& rModel,
        const StateType& rState,
        const StateStrainMatrixType& rStateDerivative)
    {
        using DualType = DualNumber<StateSize>;
        std::array<DualType, StateSize> state;
        for (std::size_t i = 0; i < StateSize; ++i) state[i] = DualType::Variable(rState[i], i);
        std::array<DualType, StrainSize> stress;
        rModel.CalculateStress(state, stress);

        TangentType tangent{};
        for (std::size_t i = 0; i < StrainSize; ++i) {
            for (std::size_t k = 0; k < StateSize; ++k) {
                const double derivative = stress[i].Derivatives[k];
                if (derivative == 0.0) continue;
                for (std::size_t j = 0; j < StrainSize; ++j) tangent[i][j] += derivative * rStateDerivative[k][j];
            }
        }
        return tangent;
    }

    /// Derivatives of the residual with dual numbers. They can be used to check the analytical ones
    static void CalculateJacobianWithDualNumbers(
        const TModel& rModel,
        const StateType& rIncrement,
        const StateType& rPreviousState,
        const StrainType& rStrainIncrement,
        const double DeltaTime,
        StateMatrixType& rIncrementDerivative,
        StateMatrixType& rPreviousStateDerivative)
    {
        using DualType = DualNumber<2 * StateSize>;
        std::array<DualType, StateSize> increment, previous_state, residual;
        for (std::size_t i = 0; i < StateSize; ++i) {
            increment[i] = DualType::Variable(rIncrement[i], i);
            previous_state[i] = DualType::Variable(rPreviousState[i], StateSize + i);
        }
        rModel.CalculateResidual(increment, previous_state, rStrainIncrement, DeltaTime, residual);
        for (std::size_t i = 0; i < StateSize; ++i) {
            for (std::size_t j = 0; j < StateSize; ++j) {
                rIncrementDerivative[i][j] = residual[i].Derivatives[j];
                rPreviousStateDerivative[i][j] = residual[i].Derivatives[StateSize + j];
            }
        }
    }

private:
    static void CalculateJacobian(
        const TModel& rModel,
        const StateType& rIncrement,
        const StateType& rPreviousState,
        const StrainType& rStrainIncrement,
        const double DeltaTime,
        const Settings& rSettings,
        StateMatrixType& rIncrementDerivative,
        StateMatrixType& rPreviousStateDerivative)
    {
        if constexpr (TModel::HasAnalyticalJacobian) {
            if (!rSettings.UseDualNumbers) {
                rModel.CalculateJacobian(rIncrement, rPreviousState, rStrainIncrement, DeltaTime, rIncrementDerivative, rPreviousStateDerivative);
                return;
            }
        }
        CalculateJacobianWithDualNumbers(rModel, rIncrement, rPreviousState, rStrainIncrement, DeltaTime, rIncrementDerivative, rPreviousStateDerivative);
    }

    static Result IntegrateWithSubsteps(
        const TModel& rModel,
        const StrainType& rStrainIncrement,
        const double DeltaTime,
        const std::size_t Substeps,
        const Settings& rSettings,
        StateType& rState,
        StateStrainMatrixType* pStateDerivative)
    {
        Result result;
        result.Substeps = Substeps;
        const double fraction = 1.0 / static_cast<double>(Substeps);
        const double delta_time = fraction * DeltaTime;
        StrainType strain_increment;
        double largest_strain = 0.0;
        for (std::size_t i = 0; i < StrainSize; ++i) {
            strain_increment[i] = fraction * rStrainIncrement[i];
            largest_strain = std::max(largest_strain, std::abs(strain_increment[i]));
        }
        if (pStateDerivative) *pStateDerivative = StateStrainMatrixType{};

        typename LocalNewtonSolver<StateSize>::Settings newton_settings;
        const double tolerance = std::max(rSettings.AbsoluteTolerance, rSettings.RelativeTolerance * largest_strain);
        newton_settings.Tolerance = tolerance;
        newton_settings.MaximumIterations = rSettings.MaximumIterations;

        StateMatrixType previous_state_derivative;
        for (std::size_t substep = 0; substep < Substeps; ++substep) {
            // Elastic predictor, which is also the initial guess
            StateType increment{};
            for (std::size_t i = 0; i < StrainSize; ++i) increment[i] = strain_increment[i];

            if (rModel.IsElastic(rState, strain_increment, delta_time)) {
                for (std::size_t i = 0; i < StrainSize; ++i) {
                    rState[i] += strain_increment[i];
                    if (pStateDerivative) (*pStateDerivative)[i][i] += fraction;
                }
                continue;
            }
            result.IsElastic = false;

            const StateType previous_state = rState;
            if constexpr (requires { rModel.CalculateInitialGuess(previous_state, strain_increment, delta_time, increment); }) {
                rModel.CalculateInitialGuess(previous_state, strain_increment, delta_time, increment);
            }
            if constexpr (requires { rModel.CalculateRoundingFactor(previous_state, increment); }) {
                newton_settings.Tolerance = std::max(tolerance, rSettings.AbsoluteTolerance * rModel.CalculateRoundingFactor(previous_state, increment));
            }
            const auto residual_function = [&](const StateType& rIncrement, StateType& rResidual) {
                rModel.CalculateResidual(rIncrement, previous_state, strain_increment, delta_time, rResidual);
            };
            const auto jacobian_function = [&](const StateType& rIncrement, StateMatrixType& rJacobian) {
                CalculateJacobian(rModel, rIncrement, previous_state, strain_increment, delta_time, rSettings, rJacobian, previous_state_derivative);
            };
            const auto newton_result = LocalNewtonSolver<StateSize>::Solve(residual_function, jacobian_function, increment, newton_settings);
            result.Iterations += newton_result.Iterations;
            result.Status = newton_result.Status;
            if constexpr (requires { rModel.IsAdmissible(increment, previous_state); }) {
                if (result.Converged() && !rModel.IsAdmissible(increment, previous_state)) result.Status = LocalSolverStatus::Inadmissible;
            }
            if (!result.Converged()) return result;

            for (std::size_t i = 0; i < StateSize; ++i) rState[i] = previous_state[i] + increment[i];

            if (pStateDerivative) {
                StateMatrixType jacobian;
                jacobian_function(increment, jacobian);
                SmallMatrixFactorization<StateSize> factorization;
                if (!factorization.Factorize(jacobian)) {
                    result.Status = LocalSolverStatus::SingularMatrix;
                    return result;
                }
                for (std::size_t j = 0; j < StrainSize; ++j) {
                    StateType right_hand_side{};
                    right_hand_side[j] = fraction;
                    if (substep > 0) {
                        for (std::size_t i = 0; i < StateSize; ++i) {
                            for (std::size_t k = 0; k < StateSize; ++k) {
                                right_hand_side[i] -= previous_state_derivative[i][k] * (*pStateDerivative)[k][j];
                            }
                        }
                    }
                    const StateType increment_derivative = factorization.Solve(right_hand_side);
                    for (std::size_t i = 0; i < StateSize; ++i) (*pStateDerivative)[i][j] += increment_derivative[i];
                }
            }
        }
        return result;
    }

}; // Class ImplicitIntegrator

} // namespace Kratos
