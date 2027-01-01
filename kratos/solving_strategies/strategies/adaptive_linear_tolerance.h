//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

#pragma once

// System includes
#include <algorithm>
#include <cmath>

// Project includes
#include "includes/kratos_parameters.h"

namespace Kratos
{

/**
 * @class AdaptiveLinearTolerance
 * @ingroup KratosCore
 * @brief Relative tolerance of the linear solver in each iteration of a Newton method (inexact Newton)
 * @details With the norms of the residual before the iterations k and k - 1, the tolerance is
 *
 *     eta_k = gamma (|R_k| / |R_(k-1)|)^alpha
 *
 * and not less than gamma eta_(k-1)^alpha if that number is larger than 0.1, which is the choice 2 of S.C. Eisenstat, H.F. Walker, Choosing the forcing terms in an inexact Newton method, SIAM J. Sci.
 * Comput. 17, 1996. Besides:
 *     - It is not less than "maximum_reduction" by the last one.
 *     - If the criterion gives its error, it is not less than half of what is needed to converge in the iteration, as in C.T. Kelley, Iterative Methods for Linear and Nonlinear Equations, 1995.
 *     - It is between the original tolerance of the linear solver and "maximum_tolerance".
 *
 * The criterion must compute the residual again after each iteration. Otherwise, the last residual is not known before the linear system is solved, and the one of the previous iteration is used.
 * Only for iterative solvers with SetTolerance. The original tolerance is restored in the end.
 */
template<class TSparseSpace, class TBuilderAndSolver>
class AdaptiveLinearTolerance
{
public:
    static Parameters GetDefaultParameters()
    {
        return Parameters(R"({
            "initial_tolerance" : 0.1,
            "maximum_tolerance" : 0.1,
            "gamma"             : 0.9,
            "alpha"             : 2.0,
            "maximum_reduction" : 0.0
        })");
    }

    void Activate(Parameters Settings)
    {
        Settings.ValidateAndAssignDefaults(GetDefaultParameters());
        mInitialTolerance = Settings["initial_tolerance"].GetDouble();
        mMaximumTolerance = Settings["maximum_tolerance"].GetDouble();
        mGamma = Settings["gamma"].GetDouble();
        mAlpha = Settings["alpha"].GetDouble();
        mMaximumReduction = Settings["maximum_reduction"].GetDouble();
        KRATOS_ERROR_IF(mGamma <= 0.0 || mGamma > 1.0 || mAlpha <= 1.0 || mAlpha > 2.0) << "\"gamma\" must be between 0 and 1, and \"alpha\" between 1 and 2." << std::endl;
        KRATOS_ERROR_IF(mMaximumTolerance <= 0.0 || mMaximumTolerance >= 1.0 || mInitialTolerance <= 0.0 || mInitialTolerance >= 1.0) << "The tolerances must be between 0 and 1." << std::endl;
        mIsActive = true;
    }

    /// Before the first iteration
    void Initialize(TBuilderAndSolver& rBuilderAndSolver)
    {
        if (!mIsActive) return;
        auto& r_solver = *rBuilderAndSolver.GetLinearSystemSolver();
        // It is already known if the last step ended with an error
        if (!mIsInStep) mOriginalTolerance = r_solver.GetTolerance();
        mIsInStep = true;
        mLastWasNew = false;
        mNumberOfIterations = 0;
        mTolerance = std::max(std::min(mInitialTolerance, mMaximumTolerance), mOriginalTolerance);
        r_solver.SetTolerance(mTolerance);
        mCurrentNorm = mPreviousNorm = -1.0;
    }

    /**
     * @brief Saves the norm of a residual
     * @param IsNew If it is the one after the iteration. Otherwise it is the one that has been used in the linear system
     */
    void AddResidual(
        const typename TSparseSpace::VectorType& rb,
        const bool IsNew)
    {
        if (!mIsActive) return;
        if (!IsNew && mLastWasNew) {
            // It is the one that was computed after the last iteration
            mLastWasNew = false;
            return;
        }
        mLastWasNew = IsNew;
        mPreviousNorm = mCurrentNorm;
        mCurrentNorm = TSparseSpace::TwoNorm(rb);
    }

    /// After each linear system
    void AddLinearIterations(TBuilderAndSolver& rBuilderAndSolver)
    {
        if (mIsActive) mNumberOfIterations += rBuilderAndSolver.GetLinearSystemSolver()->GetIterationsNumber();
    }

    /**
     * @brief Before the linear system of any other iteration
     * @param NormalizedError Error of the criterion divided by its tolerance, or a negative number
     */
    void Update(
        TBuilderAndSolver& rBuilderAndSolver,
        const double NormalizedError)
    {
        if (!mIsActive || mPreviousNorm <= 0.0) return;
        const double last = mTolerance;
        mTolerance = mGamma * std::pow(mCurrentNorm / mPreviousNorm, mAlpha);
        const double safeguard = mGamma * std::pow(last, mAlpha);
        if (safeguard > 0.1) mTolerance = std::max(mTolerance, safeguard);
        mTolerance = std::max(mTolerance, mMaximumReduction * last);
        if (NormalizedError > 0.0) mTolerance = std::max(mTolerance, 0.5 / NormalizedError);
        mTolerance = std::max(std::min(mTolerance, mMaximumTolerance), mOriginalTolerance);
        rBuilderAndSolver.GetLinearSystemSolver()->SetTolerance(mTolerance);
    }

    /// After the last iteration
    void Finalize(TBuilderAndSolver& rBuilderAndSolver)
    {
        if (!mIsActive) return;
        rBuilderAndSolver.GetLinearSystemSolver()->SetTolerance(mOriginalTolerance);
        mIsInStep = false;
    }

    /// Iterations of the linear solver in all the iterations of the step
    std::size_t GetNumberOfIterations() const
    {
        return mNumberOfIterations;
    }

private:
    bool mIsActive = false;
    bool mIsInStep = false;
    std::size_t mNumberOfIterations = 0;
    bool mLastWasNew = false;
    double mInitialTolerance = 0.1;
    double mMaximumTolerance = 0.1;
    double mGamma = 0.9;
    double mAlpha = 2.0;
    double mMaximumReduction = 0.0;
    double mOriginalTolerance = 0.0;
    double mTolerance = 0.0;
    double mCurrentNorm = -1.0;
    double mPreviousNorm = -1.0;
};

} // namespace Kratos
