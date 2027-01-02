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
#include <complex>
#include <memory>
#include <vector>

// External includes
#include <Eigen/Sparse>

// Project includes
#include "includes/define.h"
#include "includes/ublas_interface.h"

namespace Kratos
{

/**
 * @class ComplexMatrixCombination
 * @ingroup LinearSolversApplication
 * @brief Direct solution of (a_1 A_1 + a_2 A_2 + ...) x = b, where A_i are real sparse matrices and a_i are complex numbers
 * @details For example, a_i = (1, i w, -w^2) with the stiffness, the damping and the mass matrices. The matrices are copied once, in a common pattern, and the symbolic factorisation is done only the first time
 */
class ComplexMatrixCombination
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(ComplexMatrixCombination);

    using ComplexType = std::complex<double>;
    using ComplexVectorType = Eigen::VectorXcd;

    explicit ComplexMatrixCombination(
        const std::vector<const CompressedMatrix*>& rMatrices,
        const bool Transpose = false)
    {
        KRATOS_ERROR_IF(rMatrices.empty()) << "There are no matrices." << std::endl;
        mSize = rMatrices.front()->size1();
        std::vector<Eigen::Triplet<double>> triplets;
        // The last rows of ublas matrices do not have their index if they are empty and the matrix was not completed
        for (const auto p_matrix : rMatrices) {
            KRATOS_ERROR_IF(p_matrix->size1() != mSize || p_matrix->size2() != mSize) << "The matrices must be square and have the same size." << std::endl;
            const auto& r_rows = p_matrix->index1_data();
            const auto& r_columns = p_matrix->index2_data();
            for (std::size_t i = 0; i + 1 < p_matrix->filled1(); ++i) for (std::size_t k = r_rows[i]; k < r_rows[i + 1]; ++k) triplets.emplace_back(Transpose ? r_columns[k] : i, Transpose ? i : r_columns[k], 0.0);
        }
        RealMatrixType pattern(mSize, mSize);
        pattern.setFromTriplets(triplets.begin(), triplets.end());
        for (const auto p_matrix : rMatrices) {
            mMatrices.push_back(pattern);
            const auto& r_rows = p_matrix->index1_data();
            const auto& r_columns = p_matrix->index2_data();
            const auto& r_values = p_matrix->value_data();
            for (std::size_t i = 0; i + 1 < p_matrix->filled1(); ++i) for (std::size_t k = r_rows[i]; k < r_rows[i + 1]; ++k) mMatrices.back().coeffRef(Transpose ? r_columns[k] : i, Transpose ? i : r_columns[k]) += r_values[k];
        }
        mSum = pattern.cast<ComplexType>();
    }

    std::size_t Size() const { return mSize; }

    std::size_t NumberOfMatrices() const { return mMatrices.size(); }

    /// Returns false if the matrix is singular
    bool Factorize(const std::vector<ComplexType>& rCoefficients)
    {
        KRATOS_ERROR_IF(rCoefficients.size() != mMatrices.size()) << "There are " << mMatrices.size() << " matrices and " << rCoefficients.size() << " coefficients." << std::endl;
        ComplexType* p_values = mSum.valuePtr();
        for (Eigen::Index k = 0; k < mSum.nonZeros(); ++k) {
            p_values[k] = 0.0;
            for (std::size_t i = 0; i < mMatrices.size(); ++i) p_values[k] += rCoefficients[i] * mMatrices[i].valuePtr()[k];
        }
        if (!mpSolver) {
            mpSolver = std::make_unique<SolverType>();
            mpSolver->analyzePattern(mSum);
        }
        mpSolver->factorize(mSum);
        mIsFactorized = mpSolver->info() == Eigen::Success;
        return mIsFactorized;
    }

    ComplexVectorType Solve(const ComplexVectorType& rVector) const
    {
        KRATOS_ERROR_IF_NOT(mIsFactorized) << "The matrix is not factorised." << std::endl;
        ComplexVectorType result = mpSolver->solve(rVector);
        // One step of iterative refinement
        const ComplexVectorType residual = rVector - mSum * result;
        result += mpSolver->solve(residual);
        return result;
    }

    ComplexVectorType Multiply(const std::size_t Index, const ComplexVectorType& rVector) const
    {
        ComplexVectorType result(rVector.size());
        result.real() = mMatrices[Index] * rVector.real();
        result.imag() = mMatrices[Index] * rVector.imag();
        return result;
    }

    /// Largest sum of the absolute values of a column
    double CalculateNorm(const std::size_t Index) const
    {
        double result = 0.0;
        for (Eigen::Index j = 0; j < mMatrices[Index].outerSize(); ++j) {
            double sum = 0.0;
            for (RealMatrixType::InnerIterator it(mMatrices[Index], j); it; ++it) sum += std::abs(it.value());
            result = std::max(result, sum);
        }
        return result;
    }

private:
    using RealMatrixType = Eigen::SparseMatrix<double>;
    using ComplexMatrixType = Eigen::SparseMatrix<ComplexType>;
    using SolverType = Eigen::SparseLU<ComplexMatrixType, Eigen::COLAMDOrdering<int>>;

    std::size_t mSize = 0;
    std::vector<RealMatrixType> mMatrices;  /// With the same pattern
    ComplexMatrixType mSum;
    std::unique_ptr<SolverType> mpSolver;
    bool mIsFactorized = false;
};

} // namespace Kratos
