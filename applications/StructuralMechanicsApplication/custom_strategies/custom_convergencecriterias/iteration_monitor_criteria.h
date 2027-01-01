//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//

#pragma once

// System includes
#include <cmath>

// Project includes
#include "includes/kratos_components.h"
#include "includes/model_part.h"
#include "solving_strategies/convergencecriterias/convergence_criteria.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"

namespace Kratos
{

/**
 * @class IterationMonitorCriteria
 * @ingroup StructuralMechanicsApplication
 * @brief Another criterion, with the events that stop the iterations before the maximum number
 * @details The events, in GetEvent(), are:
 *     - "local_integration": a material law has not converged. The laws return an approximation and say it with LOCAL_INTEGRATION_FAILED, instead of ending the program. A step with this is never accepted.
 *     - "invalid_residual": it is not a number.
 *     - "residual_growth": the error is larger than "maximum_growth" times the first one.
 *     - "stagnation": the error has not been reduced in the last "stagnation_iterations".
 *     - "forecast": after "normal_iterations", the line that fits the logarithm of the last errors says that more than "maximum_iterations" are needed. This should be the number of the strategy, and is
 *       usually larger than the normal one. So the steps with few iterations left are not lost, and the ones without hope end soon.
 * A value of 0 deactivates the events.
 */
template<class TSparseSpace, class TDenseSpace>
class IterationMonitorCriteria
    : public ConvergenceCriteria<TSparseSpace, TDenseSpace>
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(IterationMonitorCriteria);

    using BaseType = ConvergenceCriteria<TSparseSpace, TDenseSpace>;
    using TDataType = typename BaseType::TDataType;
    using DofsArrayType = typename BaseType::DofsArrayType;
    using TSystemMatrixType = typename BaseType::TSystemMatrixType;
    using TSystemVectorType = typename BaseType::TSystemVectorType;

    IterationMonitorCriteria(
        typename BaseType::Pointer pCriterion,
        Parameters ThisParameters)
        : BaseType(),
          mpCriterion(pCriterion)
    {
        ThisParameters.ValidateAndAssignDefaults(GetDefaultParameters());
        mNormalIterations = ThisParameters["normal_iterations"].GetInt();
        mMaximumIterations = ThisParameters["maximum_iterations"].GetInt();
        mFitIterations = std::max(ThisParameters["fit_iterations"].GetInt(), 2);
        mStagnationIterations = ThisParameters["stagnation_iterations"].GetInt();
        mMaximumGrowth = ThisParameters["maximum_growth"].GetDouble();
        mCheckLocalIntegration = ThisParameters["check_local_integration"].GetBool();
        this->mActualizeRHSIsNeeded = mpCriterion->GetActualizeRHSflag();
    }

    Parameters GetDefaultParameters() const override
    {
        return Parameters(R"({
            "normal_iterations"       : 0,
            "maximum_iterations"      : 0,
            "fit_iterations"          : 4,
            "stagnation_iterations"   : 0,
            "maximum_growth"          : 0.0,
            "check_local_integration" : true
        })");
    }

    void SetEchoLevel(int Level) override
    {
        BaseType::SetEchoLevel(Level);
        mpCriterion->SetEchoLevel(Level);
    }

    void Initialize(ModelPart& rModelPart) override
    {
        // The strategy computes a residual before the initialization of the step
        AllowLocalFailures(rModelPart);
        mpCriterion->Initialize(rModelPart);
        BaseType::Initialize(rModelPart);
    }

    void InitializeSolutionStep(
        ModelPart& rModelPart,
        DofsArrayType& rDofSet,
        const TSystemMatrixType& rA,
        const TSystemVectorType& rDx,
        const TSystemVectorType& rb) override
    {
        mHistory.clear();
        mEvent.clear();
        AllowLocalFailures(rModelPart);
        mpCriterion->InitializeSolutionStep(rModelPart, rDofSet, rA, rDx, rb);
    }

    void InitializeNonLinearIteration(
        ModelPart& rModelPart,
        DofsArrayType& rDofSet,
        const TSystemMatrixType& rA,
        const TSystemVectorType& rDx,
        const TSystemVectorType& rb) override
    {
        mpCriterion->InitializeNonLinearIteration(rModelPart, rDofSet, rA, rDx, rb);
    }

    void FinalizeNonLinearIteration(
        ModelPart& rModelPart,
        DofsArrayType& rDofSet,
        const TSystemMatrixType& rA,
        const TSystemVectorType& rDx,
        const TSystemVectorType& rb) override
    {
        mpCriterion->FinalizeNonLinearIteration(rModelPart, rDofSet, rA, rDx, rb);
    }

    void FinalizeSolutionStep(
        ModelPart& rModelPart,
        DofsArrayType& rDofSet,
        const TSystemMatrixType& rA,
        const TSystemVectorType& rDx,
        const TSystemVectorType& rb) override
    {
        mpCriterion->FinalizeSolutionStep(rModelPart, rDofSet, rA, rDx, rb);
    }

    bool PreCriteria(
        ModelPart& rModelPart,
        DofsArrayType& rDofSet,
        const TSystemMatrixType& rA,
        const TSystemVectorType& rDx,
        const TSystemVectorType& rb) override
    {
        return mpCriterion->PreCriteria(rModelPart, rDofSet, rA, rDx, rb);
    }

    bool PostCriteria(
        ModelPart& rModelPart,
        DofsArrayType& rDofSet,
        const TSystemMatrixType& rA,
        const TSystemVectorType& rDx,
        const TSystemVectorType& rb) override
    {
        const bool is_converged = mpCriterion->PostCriteria(rModelPart, rDofSet, rA, rDx, rb);
        if (!mEvent.empty()) return false;

        if (HasFailedIntegration(rModelPart)) {
            SetEvent("local_integration");
            return false;
        }
        const double error = mpCriterion->GetNormalizedError();
        mHasTolerance = error >= 0.0;
        mHistory.push_back(mHasTolerance ? error : TSparseSpace::TwoNorm(rb));
        // The largest number comes from a residual that is not a number
        if (!std::isfinite(mHistory.back()) || mHistory.back() == std::numeric_limits<double>::max()) {
            SetEvent("invalid_residual");
            return false;
        }
        if (is_converged) return true;

        const std::size_t number = mHistory.size();
        if (mMaximumGrowth > 0.0 && mHistory.back() > mMaximumGrowth * mHistory.front()) {
            SetEvent("residual_growth");
        } else if (mStagnationIterations > 0 && number > mStagnationIterations
            && *std::min_element(mHistory.end() - mStagnationIterations, mHistory.end()) >= *std::min_element(mHistory.begin(), mHistory.end() - mStagnationIterations)) {
            SetEvent("stagnation");
        } else if (mNormalIterations > 0 && number >= mNormalIterations && mHasTolerance && PredictIterations() > static_cast<double>(mMaximumIterations)) {
            SetEvent("forecast");
        }
        return false;
    }

    int Check(ModelPart& rModelPart) override
    {
        KRATOS_ERROR_IF(mNormalIterations > 0 && mMaximumIterations < mNormalIterations) << "\"maximum_iterations\" must not be less than \"normal_iterations\"." << std::endl;
        return mpCriterion->Check(rModelPart);
    }

    TDataType GetNormalizedError() const override
    {
        return mpCriterion->GetNormalizedError();
    }

    bool IterationsMustStop() const override
    {
        return !mEvent.empty() || mpCriterion->IterationsMustStop();
    }

    /// Empty if nothing has stopped the iterations
    const std::string& GetEvent() const
    {
        return mEvent;
    }

    /// Error divided by the tolerance in each iteration of the step
    const std::vector<double>& GetHistory() const
    {
        return mHistory;
    }

    /**
     * @brief Total number of iterations to converge, with the trend of the last ones
     * @return The largest double if the error does not fall or its tolerance is not known
     */
    double PredictIterations() const
    {
        const std::size_t number = mHistory.size();
        if (number == 0 || !mHasTolerance) return std::numeric_limits<double>::max();
        if (mHistory.back() <= 1.0) return static_cast<double>(number);
        const std::size_t n = std::min<std::size_t>(number, mFitIterations);
        if (n < 2) return std::numeric_limits<double>::max();
        const double x_mean = 0.5 * (n - 1);
        double y_mean = 0.0, xy = 0.0, xx = 0.0;
        for (std::size_t i = 0; i < n; ++i) y_mean += std::log(mHistory[number - n + i]) / n;
        for (std::size_t i = 0; i < n; ++i) {
            xy += (i - x_mean) * (std::log(mHistory[number - n + i]) - y_mean);
            xx += (i - x_mean) * (i - x_mean);
        }
        const double slope = xy / xx;
        if (slope >= 0.0) return std::numeric_limits<double>::max();
        // From the line, and not from the last value
        return number - 1 + std::max(0.0, x_mean - y_mean / slope - (n - 1)) + 1;
    }

    std::string Info() const override
    {
        return "IterationMonitorCriteria";
    }

private:
    typename BaseType::Pointer mpCriterion;
    std::size_t mNormalIterations = 0;
    std::size_t mMaximumIterations = 0;
    std::size_t mFitIterations = 4;
    std::size_t mStagnationIterations = 0;
    double mMaximumGrowth = 0.0;
    bool mCheckLocalIntegration = true;
    const Variable<bool>* mpFailedVariable = nullptr;
    std::vector<double> mHistory;
    bool mHasTolerance = false;
    std::string mEvent;

    void SetEvent(const std::string& rEvent)
    {
        mEvent = rEvent;
        KRATOS_INFO_IF("IterationMonitorCriteria", this->GetEchoLevel() > 0) << "The iterations stop with the event \"" << rEvent << "\"" << std::endl;
    }

    /// The variables are in the ConstitutiveLawsApplication, if it is used
    void AllowLocalFailures(ModelPart& rModelPart)
    {
        using ComponentsType = KratosComponents<Variable<bool>>;
        if (!mCheckLocalIntegration || !ComponentsType::Has("LOCAL_INTEGRATION_FAILED") || !ComponentsType::Has("LOCAL_INTEGRATION_FAILURE_ALLOWED")) return;
        mpFailedVariable = &ComponentsType::Get("LOCAL_INTEGRATION_FAILED");
        rModelPart.GetProcessInfo()[ComponentsType::Get("LOCAL_INTEGRATION_FAILURE_ALLOWED")] = true;
    }

    bool HasFailedIntegration(ModelPart& rModelPart) const
    {
        if (!mCheckLocalIntegration || mpFailedVariable == nullptr) return false;
        const auto& r_process_info = rModelPart.GetProcessInfo();
        const int number = block_for_each<MaxReduction<int>>(rModelPart.Elements(), std::vector<bool>(), [&](Element& rElement, std::vector<bool>& rValues) {
            if (!rElement.IsActive()) return 0;
            rValues.clear();
            rElement.CalculateOnIntegrationPoints(*mpFailedVariable, rValues, r_process_info);
            return std::find(rValues.begin(), rValues.end(), true) == rValues.end() ? 0 : 1;
        });
        return rModelPart.GetCommunicator().GetDataCommunicator().MaxAll(number) > 0;
    }
};

} // namespace Kratos
