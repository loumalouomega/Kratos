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
#include <limits>
#include <utility>

namespace Kratos
{

/// Result of a local solver. The failures are reported, not thrown, because the caller can try again with a smaller increment
enum class LocalSolverStatus
{
    Converged,
    MaximumIterations,
    SingularMatrix,
    Inadmissible,
    NotFinite
};

/**
 * @class SmallMatrixFactorization
 * @ingroup ConstitutiveLawsApplication
 * @brief LU factorisation with partial pivoting of a small matrix, without heap memory
 */
template<std::size_t TSize>
class SmallMatrixFactorization
{
public:
    using VectorType = std::array<double, TSize>;
    using MatrixType = std::array<VectorType, TSize>;

    /// Returns false if the matrix is singular to working precision or it has values that are not finite
    bool Factorize(const MatrixType& rMatrix)
    {
        mMatrix = rMatrix;
        // The pivots are compared with the size of their rows, so the result does not depend on the scaling of the equations
        VectorType row_scales;
        for (std::size_t i = 0; i < TSize; ++i) {
            double largest = 0.0;
            for (std::size_t j = 0; j < TSize; ++j) {
                if (!std::isfinite(mMatrix[i][j])) return false;
                largest = std::max(largest, std::abs(mMatrix[i][j]));
            }
            if (largest == 0.0) return false;
            row_scales[i] = 1.0 / largest;
            mPermutation[i] = i;
        }
        for (std::size_t k = 0; k < TSize; ++k) {
            std::size_t pivot = k;
            for (std::size_t i = k + 1; i < TSize; ++i) {
                if (std::abs(mMatrix[i][k]) * row_scales[i] > std::abs(mMatrix[pivot][k]) * row_scales[pivot]) pivot = i;
            }
            if (std::abs(mMatrix[pivot][k]) * row_scales[pivot] < 1.0e-15) return false;
            if (pivot != k) {
                std::swap(mMatrix[pivot], mMatrix[k]);
                std::swap(row_scales[pivot], row_scales[k]);
                std::swap(mPermutation[pivot], mPermutation[k]);
            }
            for (std::size_t i = k + 1; i < TSize; ++i) {
                const double factor = mMatrix[i][k] / mMatrix[k][k];
                mMatrix[i][k] = factor;
                if (factor != 0.0) {
                    for (std::size_t j = k + 1; j < TSize; ++j) mMatrix[i][j] -= factor * mMatrix[k][j];
                }
            }
        }
        return true;
    }

    VectorType Solve(const VectorType& rRightHandSide) const
    {
        VectorType solution;
        for (std::size_t i = 0; i < TSize; ++i) {
            solution[i] = rRightHandSide[mPermutation[i]];
            for (std::size_t j = 0; j < i; ++j) solution[i] -= mMatrix[i][j] * solution[j];
        }
        for (std::size_t i = TSize; i-- > 0;) {
            for (std::size_t j = i + 1; j < TSize; ++j) solution[i] -= mMatrix[i][j] * solution[j];
            solution[i] /= mMatrix[i][i];
        }
        return solution;
    }

private:
    MatrixType mMatrix;
    std::array<std::size_t, TSize> mPermutation;
};

/**
 * @class LocalNewtonSolver
 * @ingroup ConstitutiveLawsApplication
 * @brief Newton-Raphson method with a line search for the small systems of equations of the constitutive laws
 * @details The line search halves the step until the squared norm of the residual decreases enough (Armijo rule), see
 * J. Nocedal, S. Wright, Numerical Optimization, 2006, chapter 11. The equations must have similar units.
 * @tparam TSize The number of unknowns
 */
template<std::size_t TSize>
class LocalNewtonSolver
{
public:
    using VectorType = std::array<double, TSize>;
    using MatrixType = std::array<VectorType, TSize>;

    struct Settings
    {
        double Tolerance = 1.0e-12;                 /// Largest component of the residual
        std::size_t MaximumIterations = 30;
        std::size_t MaximumLineSearchIterations = 8;
    };

    struct Result
    {
        LocalSolverStatus Status = LocalSolverStatus::MaximumIterations;
        std::size_t Iterations = 0;
        double ResidualNorm = std::numeric_limits<double>::max();
    };

    /**
     * @brief Solves R(x) = 0
     * @param rResidual Function (x, R) that computes the residual
     * @param rJacobian Function (x, J) that computes dR/dx, with J[i][j] = dR_i / dx_j
     * @param rUnknowns The initial guess, and the solution if it converges
     * @param rSettings The settings
     */
    template<class TResidual, class TJacobian>
    static Result Solve(
        const TResidual& rResidual,
        const TJacobian& rJacobian,
        VectorType& rUnknowns,
        const Settings& rSettings)
    {
        Result result;
        VectorType residual, trial_unknowns, trial_residual;
        MatrixType jacobian;
        SmallMatrixFactorization<TSize> factorization;

        rResidual(rUnknowns, residual);
        while (true) {
            result.ResidualNorm = InfinityNorm(residual);
            if (!std::isfinite(result.ResidualNorm)) {
                result.Status = LocalSolverStatus::NotFinite;
                return result;
            }
            if (result.ResidualNorm <= rSettings.Tolerance) {
                result.Status = LocalSolverStatus::Converged;
                return result;
            }
            if (result.Iterations == rSettings.MaximumIterations) {
                result.Status = LocalSolverStatus::MaximumIterations;
                return result;
            }
            ++result.Iterations;

            rJacobian(rUnknowns, jacobian);
            if (!factorization.Factorize(jacobian)) {
                result.Status = LocalSolverStatus::SingularMatrix;
                return result;
            }
            const VectorType increment = factorization.Solve(residual);

            const double squared_norm = SquaredNorm(residual);
            double factor = 1.0;
            for (std::size_t i = 0; ; ++i) {
                for (std::size_t j = 0; j < TSize; ++j) trial_unknowns[j] = rUnknowns[j] - factor * increment[j];
                rResidual(trial_unknowns, trial_residual);
                const double trial_squared_norm = SquaredNorm(trial_residual);
                // The slope of the squared norm along the Newton step is -2 times its value
                if (trial_squared_norm <= (1.0 - 2.0e-4 * factor) * squared_norm || i == rSettings.MaximumLineSearchIterations) break;
                factor *= 0.5;
            }
            rUnknowns = trial_unknowns;
            residual = trial_residual;
        }
    }

private:
    static double InfinityNorm(const VectorType& rVector)
    {
        double norm = 0.0;
        for (const double value : rVector) {
            if (!std::isfinite(value)) return std::numeric_limits<double>::quiet_NaN();
            norm = std::max(norm, std::abs(value));
        }
        return norm;
    }

    static double SquaredNorm(const VectorType& rVector)
    {
        double norm = 0.0;
        for (const double value : rVector) norm += value * value;
        return norm;
    }
};

} // namespace Kratos
