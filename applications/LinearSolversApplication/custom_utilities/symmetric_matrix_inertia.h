//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//

#pragma once

// System includes
#include <cmath>
#include <limits>
#include <tuple>

// External includes
#include <Eigen/SparseCholesky>

// Project includes
#include "linear_solvers_define.h"
#include "spaces/ublas_space.h"
#include "custom_utilities/ublas_wrapper.h"

namespace Kratos
{

/**
 * @brief Number of negative and zero eigenvalues of a symmetric sparse matrix, from the pivots of its factorisation L D L^T (Sylvester's law of inertia)
 * @details Only the lower triangle is used. There is no pivoting: the result is reliable if the smallest pivot is not very small in comparison with the largest one.
 * @param ZeroTolerance The pivots smaller than this value multiplied by the largest one are zero
 * @return Number of negative pivots, number of zero pivots, and the smallest absolute value of the pivots divided by the largest one
 */
inline std::tuple<std::size_t, std::size_t, double> CalculateSymmetricMatrixInertia(
    const CompressedMatrix& rMatrix,
    const double ZeroTolerance = 1.0e-14)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(rMatrix.size1() != rMatrix.size2() || rMatrix.size1() == 0) << "The matrix must be square" << std::endl;
    UblasWrapper<double> wrapper(rMatrix);
    Eigen::SimplicialLDLT<Kratos::EigenSparseMatrix<double>> solver;
    solver.compute(wrapper.matrix());
    KRATOS_ERROR_IF(solver.info() != Eigen::Success) << "The factorisation L D L^T has a zero pivot" << std::endl;
    const auto pivots = solver.vectorD();
    double smallest = std::numeric_limits<double>::max(), largest = 0.0;
    for (Eigen::Index i = 0; i < pivots.size(); ++i) {
        KRATOS_ERROR_IF_NOT(std::isfinite(pivots[i])) << "The factorisation L D L^T has failed" << std::endl;
        smallest = std::min(smallest, std::abs(pivots[i]));
        largest = std::max(largest, std::abs(pivots[i]));
    }
    std::size_t negative = 0, zero = 0;
    for (Eigen::Index i = 0; i < pivots.size(); ++i) {
        if (std::abs(pivots[i]) <= ZeroTolerance * largest) ++zero;
        else if (pivots[i] < 0.0) ++negative;
    }
    return {negative, zero, largest > 0.0 ? smallest / largest : 0.0};

    KRATOS_CATCH("")
}

} // namespace Kratos
