/* KRATOS  _     _                       ____        _
//        | |   (_)_ __   ___  __ _ _ __/ ___|  ___ | |_   _____ _ __ ___
//        | |   | | '_ \ / _ \/ _` | '__\___ \ / _ \| \ \ / / _ \ '__/ __|
//        | |___| | | | |  __/ (_| | |   ___) | (_) | |\ V /  __/ |  \__ |
//        |_____|_|_| |_|\___|\__,_|_|  |____/ \___/|_| \_/ \___|_|  |___/ Application
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
*/

#pragma once

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <random>
#include <vector>

// External includes
#include <Eigen/Dense>

// Project includes
#include "includes/define.h"
#include "includes/kratos_parameters.h"
#include "input_output/logger.h"

// Application includes
#include "custom_utilities/complex_matrix_combination.h"

namespace Kratos
{

/**
 * @class QuadraticEigenvalueSolver
 * @ingroup LinearSolversApplication
 * @brief Eigenvalues l nearest to a complex shift s, and their vectors, of (l^2 M + l C + K) x = 0
 * @details The problem is linear in y = (x, l x / g), where g is a scale factor. The method of Arnoldi is applied to the inverse of the problem moved to the shift, whose largest eigenvalues are 1 / (l - s), and it only needs the factorisation of
 * s^2 M + s C + K. The matrices do not need to be symmetric, and M can be singular. The space grows until all the pairs converge. A single vector does not find repeated eigenvalues, so afterwards the method begins again, orthogonal to the vectors that
 * have been found, until the new eigenvalues are not nearer to the shift.
 *
 * Without damping, l = +- i w. To find the modes with a frequency near w, the shift is i w. With real matrices the eigenvalues are conjugated pairs, and each one of them is a different solution here.
 *
 * Reference: F. Tisseur, K. Meerbergen, The quadratic eigenvalue problem, SIAM Review 43(2), 2001.
 */
class QuadraticEigenvalueSolver
{
public:
    using ComplexType = std::complex<double>;

    struct Result
    {
        Eigen::VectorXcd Eigenvalues;       /// From the nearest to the shift
        Eigen::MatrixXcd Eigenvectors;      /// In the columns, with unit norm
        Eigen::VectorXd Residuals;          /// |(l^2 M + l C + K) x| / ((|l|^2 |M| + |l| |C| + |K|) |x|)
    };

    static Parameters GetDefaultParameters()
    {
        return Parameters(R"({
            "solver_type"            : "quadratic_eigenvalue_solver",
            "number_of_eigenvalues"  : 10,
            "shift"                  : [0.0, 0.0],
            "tolerance"              : 1.0e-10,
            "maximum_space_size"     : 0,
            "search_repeated_values" : true,
            "echo_level"             : 0
        })");
    }

    explicit QuadraticEigenvalueSolver(Parameters ThisParameters)
    {
        ThisParameters.ValidateAndAssignDefaults(GetDefaultParameters());
        mNumber = ThisParameters["number_of_eigenvalues"].GetInt();
        const Vector shift = ThisParameters["shift"].GetVector();
        KRATOS_ERROR_IF(shift.size() != 2) << "\"shift\" has the real and the imaginary parts." << std::endl;
        mShift = ComplexType(shift[0], shift[1]);
        mTolerance = ThisParameters["tolerance"].GetDouble();
        mMaximumSize = ThisParameters["maximum_space_size"].GetInt();
        mSearchRepeated = ThisParameters["search_repeated_values"].GetBool();
        mEchoLevel = ThisParameters["echo_level"].GetInt();
        KRATOS_ERROR_IF(mNumber < 1 || !(mTolerance > 0.0)) << "\"number_of_eigenvalues\" and \"tolerance\" must be positive." << std::endl;
    }

    /// With Transpose, the problem of the transposed matrices, whose vectors are the left ones of the first problem
    Result Solve(
        const CompressedMatrix& rStiffness,
        const CompressedMatrix& rDamping,
        const CompressedMatrix& rMass,
        const bool Transpose = false)
    {
        KRATOS_TRY

        ComplexMatrixCombination system({&rStiffness, &rDamping, &rMass}, Transpose);
        const Eigen::Index n = system.Size(), size = 2 * n;
        const std::array<double, 3> norms{system.CalculateNorm(0), system.CalculateNorm(1), system.CalculateNorm(2)};
        KRATOS_ERROR_IF_NOT(norms[2] > 0.0) << "The mass matrix is zero." << std::endl;
        const double scale = norms[0] > 0.0 ? std::sqrt(norms[0] / norms[2]) : 1.0;
        const ComplexType shift = mShift;
        KRATOS_ERROR_IF_NOT(system.Factorize({1.0, shift, shift * shift})) << "The matrix of the shift " << shift << " is singular. Use other value, for example i w with a frequency w of the range of interest." << std::endl;

        const auto apply = [&](const Eigen::VectorXcd& rY) {
            const Eigen::VectorXcd x = rY.head(n), z = scale * rY.tail(n);
            const Eigen::VectorXcd mass_x = system.Multiply(2, x);
            Eigen::VectorXcd result(size);
            result.head(n) = -system.Solve(system.Multiply(2, z) + system.Multiply(1, x) + shift * mass_x);
            result.tail(n) = (x + shift * result.head(n)) / scale;
            return result;
        };

        const Eigen::Index wanted = std::min<Eigen::Index>(mNumber, size);
        const Eigen::Index maximum_size = std::min<Eigen::Index>(size, mMaximumSize > 0 ? mMaximumSize : std::max<Eigen::Index>(20 * wanted, 300));
        Eigen::MatrixXcd locked(size, 0);
        Eigen::VectorXcd values;
        std::mt19937 generator(1);
        for (std::size_t round = 0; ; ++round) {
            const Eigen::Index target = std::min<Eigen::Index>(round == 0 ? wanted : 1, size - locked.cols());
            if (target == 0) break;
            Eigen::VectorXcd new_values;
            const Eigen::MatrixXcd vectors = Arnoldi(apply, locked, target, maximum_size, generator, new_values);
            if (vectors.cols() == 0) break;
            if (round > 0) {
                // Value of 1 / (l - s) of the last wanted eigenvalue
                Eigen::VectorXd sizes = values.cwiseAbs();
                std::sort(sizes.data(), sizes.data() + sizes.size(), std::greater<double>());
                if (sizes.size() >= wanted && !(std::abs(new_values[0]) > sizes[wanted - 1] * (1.0 + 1.0e-8))) break;
            }
            AddToBasis(vectors, locked);

            // Eigenvalues in the space of all the vectors
            Eigen::MatrixXcd image(size, locked.cols());
            for (Eigen::Index j = 0; j < locked.cols(); ++j) image.col(j) = apply(locked.col(j));
            values = Eigen::ComplexEigenSolver<Eigen::MatrixXcd>(locked.adjoint() * image, false).eigenvalues();
            if (!mSearchRepeated) break;
        }
        KRATOS_ERROR_IF(locked.cols() == 0) << "No eigenvalue has been found." << std::endl;

        Eigen::MatrixXcd image(size, locked.cols());
        for (Eigen::Index j = 0; j < locked.cols(); ++j) image.col(j) = apply(locked.col(j));
        const Eigen::ComplexEigenSolver<Eigen::MatrixXcd> solver(locked.adjoint() * image);
        KRATOS_ERROR_IF_NOT(solver.info() == Eigen::Success) << "The eigenvalue problem of the reduced matrix has not converged." << std::endl;
        std::vector<Eigen::Index> order;
        const double largest = solver.eigenvalues().cwiseAbs().maxCoeff();
        for (Eigen::Index i = 0; i < locked.cols(); ++i) if (std::abs(solver.eigenvalues()[i]) > 1.0e-13 * largest) order.push_back(i); // The rest are infinite, because of a singular mass matrix
        std::stable_sort(order.begin(), order.end(), [&solver](const Eigen::Index A, const Eigen::Index B) { return std::abs(solver.eigenvalues()[A]) > std::abs(solver.eigenvalues()[B]); });
        if (static_cast<Eigen::Index>(order.size()) > wanted) order.resize(wanted);

        Result result;
        const Eigen::Index number = order.size();
        result.Eigenvalues.resize(number);
        result.Eigenvectors.resize(n, number);
        result.Residuals.resize(number);
        for (Eigen::Index i = 0; i < number; ++i) {
            const ComplexType value = shift + 1.0 / solver.eigenvalues()[order[i]];
            const Eigen::VectorXcd y = locked * solver.eigenvectors().col(order[i]);
            // Both halves have the same direction. The largest one has less error
            Eigen::VectorXcd x = std::abs(value) > scale ? Eigen::VectorXcd(y.tail(n)) : Eigen::VectorXcd(y.head(n));
            x.normalize();
            const Eigen::VectorXcd residual = system.Multiply(0, x) + value * system.Multiply(1, x) + value * value * system.Multiply(2, x);
            result.Eigenvalues[i] = value;
            result.Eigenvectors.col(i) = x;
            result.Residuals[i] = residual.norm() / (norms[0] + std::abs(value) * norms[1] + std::norm(value) * norms[2]);
        }
        KRATOS_INFO_IF("QuadraticEigenvalueSolver", mEchoLevel > 0) << number << " eigenvalues. Largest residual: " << result.Residuals.maxCoeff() << std::endl;
        return result;

        KRATOS_CATCH("")
    }

private:
    int mNumber, mMaximumSize, mEchoLevel;
    ComplexType mShift;
    double mTolerance;
    bool mSearchRepeated;

    static void AddToBasis(const Eigen::MatrixXcd& rVectors, Eigen::MatrixXcd& rBasis)
    {
        for (Eigen::Index j = 0; j < rVectors.cols(); ++j) {
            Eigen::VectorXcd vector = rVectors.col(j).normalized();
            for (std::size_t i = 0; i < 2; ++i) vector -= rBasis * (rBasis.adjoint() * vector);
            const double norm = vector.norm();
            if (norm < 1.0e-10) continue;
            rBasis.conservativeResize(Eigen::NoChange, rBasis.cols() + 1);
            rBasis.col(rBasis.cols() - 1) = vector / norm;
        }
    }

    /// Vectors of the largest eigenvalues of the operator, orthogonal to the locked vectors
    template<class TOperator>
    Eigen::MatrixXcd Arnoldi(
        const TOperator& rOperator,
        const Eigen::MatrixXcd& rLocked,
        const Eigen::Index Number,
        const Eigen::Index MaximumSize,
        std::mt19937& rGenerator,
        Eigen::VectorXcd& rValues) const
    {
        const Eigen::Index size = rLocked.rows(), limit = std::min(MaximumSize, size - rLocked.cols());
        const auto project = [&rLocked](Eigen::VectorXcd& rVector) {
            if (rLocked.cols() > 0) for (std::size_t i = 0; i < 2; ++i) rVector -= rLocked * (rLocked.adjoint() * rVector);
        };
        std::normal_distribution<double> distribution;
        Eigen::VectorXcd vector(size);
        for (Eigen::Index i = 0; i < size; ++i) vector[i] = ComplexType(distribution(rGenerator), distribution(rGenerator));
        vector = rOperator(vector); // Without the components of the null space of the mass matrix
        project(vector);
        Eigen::MatrixXcd basis(size, std::min<Eigen::Index>(limit, 2 * Number + 20) + 1), hessenberg = Eigen::MatrixXcd::Zero(limit + 1, limit);
        basis.col(0) = vector.normalized();

        Eigen::ComplexEigenSolver<Eigen::MatrixXcd> solver;
        std::vector<Eigen::Index> order;
        Eigen::Index dimension = 0, next_check = std::min(limit, std::max<Eigen::Index>(Number + 5, 10));
        for (Eigen::Index j = 0; j < limit; ++j) {
            if (basis.cols() < j + 2) basis.conservativeResize(Eigen::NoChange, std::min(limit + 1, 2 * basis.cols()));
            vector = rOperator(basis.col(j));
            const double initial_norm = vector.norm();
            project(vector);
            for (std::size_t i = 0; i < 2; ++i) {
                const Eigen::VectorXcd products = basis.leftCols(j + 1).adjoint() * vector;
                vector -= basis.leftCols(j + 1) * products;
                hessenberg.col(j).head(j + 1) += products;
            }
            const double norm = vector.norm();
            dimension = j + 1;
            const bool is_invariant = norm <= 1.0e-13 * initial_norm;
            hessenberg(j + 1, j) = is_invariant ? 0.0 : norm;
            if (!is_invariant) basis.col(j + 1) = vector / norm;
            if (dimension < next_check && !is_invariant && dimension < limit) continue;

            next_check = std::min(limit, dimension + std::max<Eigen::Index>(5, dimension / 5));
            solver.compute(hessenberg.topLeftCorner(dimension, dimension));
            KRATOS_ERROR_IF_NOT(solver.info() == Eigen::Success) << "The eigenvalue problem of the Hessenberg matrix has not converged." << std::endl;
            order.resize(dimension);
            for (Eigen::Index i = 0; i < dimension; ++i) order[i] = i;
            std::stable_sort(order.begin(), order.end(), [&solver](const Eigen::Index A, const Eigen::Index B) { return std::abs(solver.eigenvalues()[A]) > std::abs(solver.eigenvalues()[B]); });
            // One more, because the order can still change
            const Eigen::Index checked = std::min(dimension, Number + 1);
            bool has_converged = dimension >= checked;
            for (Eigen::Index i = 0; i < checked && has_converged; ++i) {
                const double value = std::abs(solver.eigenvalues()[order[i]]);
                has_converged = std::abs(hessenberg(j + 1, j)) * std::abs(solver.eigenvectors()(dimension - 1, order[i])) <= (i < Number ? mTolerance : 1.0e-3) * value;
            }
            if ((has_converged && dimension > checked) || is_invariant || dimension == limit) {
                // All the convergent ones in the order
                Eigen::Index number = 0;
                for (; number < std::min(Number, dimension); ++number) {
                    const double value = std::abs(solver.eigenvalues()[order[number]]);
                    if (!is_invariant && dimension < size - rLocked.cols() && std::abs(hessenberg(j + 1, j)) * std::abs(solver.eigenvectors()(dimension - 1, order[number])) > 1.0e2 * mTolerance * value) break;
                }
                KRATOS_ERROR_IF(number < std::min(Number, dimension) && rLocked.cols() == 0) << "Only " << number << " of " << Number << " eigenvalues have converged with a space of " << dimension << " vectors. Increase \"maximum_space_size\"." << std::endl;
                rValues.resize(number);
                Eigen::MatrixXcd result(size, number);
                for (Eigen::Index i = 0; i < number; ++i) {
                    rValues[i] = solver.eigenvalues()[order[i]];
                    result.col(i) = basis.leftCols(dimension) * solver.eigenvectors().col(order[i]);
                }
                return result;
            }
        }
        return Eigen::MatrixXcd(size, 0);
    }
};

} // namespace Kratos
