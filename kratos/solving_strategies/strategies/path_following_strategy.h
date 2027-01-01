//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ \.
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//

#pragma once

// System includes
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

// Project includes
#include "includes/variables.h"
#include "linear_solvers/skyline_lu_factorization_solver.h"
#include "solving_strategies/path_constraints/path_constraint.h"
#include "solving_strategies/strategies/residualbased_newton_raphson_strategy.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"
#include "utilities/proportional_loads_utility.h"

namespace Kratos
{

/**
 * @class PathFollowingStrategy
 * @ingroup KratosCore
 * @brief Newton-Raphson strategy for static problems in which the load factor is an unknown, with an additional equation that controls the size of the step. For snap-back, snap-through and collapse
 * @details
 *
 *     R(u, lam) = f_int(u) - f_0 - lam f = 0,    c(u, lam) = 0
 *     du = du_R + d_lam du_f,    K du_R = -R,    K du_f = f         one factorisation and two solutions
 *
 * - The loads of "loads_sub_model_part_list" and "loads_variable_list" (pairs) are proportional to the load factor, and their values at the start of the first step are the ones of a factor of 1. The double variables that are fixed degrees of
 *   freedom are prescribed movements. The rest of the loads (f_0) do not change with the factor. PATH_LOAD_FACTOR of the ProcessInfo has the factor.
 * - "constraint" is c. See path_constraints.h
 * - When the constraint has several solutions, the one with the smallest residual is taken. If both are similar, as in an elastic step, it is the one that continues in the direction of the last step.
 * - Size of the steps. The one of the first step is "initial_step", or the one of a change of the load factor of "initial_load_factor". After a step with n iterations it is multiplied by sqrt("desired_iterations" / n), between 0.5 and
 *   "maximum_step_growth". If a step does not converge it is repeated with "step_reduction", "maximum_number_of_attempts" times. The limits are factors of the first one.
 * - Switch to dissipation control, if "switch_dissipation" is positive: when a step dissipates more than this energy, the next ones are controlled by the dissipation with this energy or more. If these steps do not converge, or the
 *   dissipation is smaller than a hundredth of it, the first constraint is used again.
 * - "detect_critical_points" counts the negative pivots of the matrix at the end of each step, which are its negative eigenvalues if it is symmetric. When the number changes, there was a limit point, if the sign of the product f . du_f
 *   also changed, or a bifurcation. It has the cost of one more factorisation for each step, with a skyline solver.
 *
 * Restart: the load factor, its last increment, the size of the step and the constraint are in the ProcessInfo, and the direction of the last step comes from the buffer of the nodes, if it has 3 steps or more. The processes must give the
 * reference values of the loads, as in the first step.
 *
 * Only for quasi-static schemes and shared memory.
 *
 * M.A. Crisfield, A fast incremental/iterative solution procedure that handles "snap-through", Comput. Struct. 13, 1981.
 * E. Lorentz, P. Badel, A new path-following constraint for strain-softening finite element simulations, Int. J. Numer. Methods Eng. 60, 2004.
 * C.V. Verhoosel, J.J.C. Remmers, M.A. Gutierrez, A dissipation-based arc-length method for robust simulation of brittle and ductile failure, Int. J. Numer. Methods Eng. 77, 2009.
 */
template<class TSparseSpace, class TDenseSpace, class TLinearSolver>
class PathFollowingStrategy
    : public ResidualBasedNewtonRaphsonStrategy<TSparseSpace, TDenseSpace, TLinearSolver>
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(PathFollowingStrategy);

    using BaseType = ResidualBasedNewtonRaphsonStrategy<TSparseSpace, TDenseSpace, TLinearSolver>;
    using TBuilderAndSolverType = typename BaseType::TBuilderAndSolverType;
    using TSchemeType = typename BaseType::TSchemeType;
    using TConvergenceCriteriaType = typename BaseType::TConvergenceCriteriaType;
    using TSystemMatrixType = typename BaseType::TSystemMatrixType;
    using TSystemVectorType = typename BaseType::TSystemVectorType;

    PathFollowingStrategy(
        ModelPart& rModelPart,
        typename TSchemeType::Pointer pScheme,
        typename TConvergenceCriteriaType::Pointer pConvergenceCriteria,
        typename TBuilderAndSolverType::Pointer pBuilderAndSolver,
        Parameters Settings
        ) : BaseType(rModelPart, pScheme, pConvergenceCriteria, pBuilderAndSolver, 30, false, false, false)
    {
        Settings = this->ValidateAndAssignParameters(Settings, this->GetDefaultParameters());
        this->AssignSettings(Settings);
    }

    ~PathFollowingStrategy() override = default;

    void AssignSettings(const Parameters Settings) override
    {
        BaseType::AssignSettings(Settings);
        this->SetMaxIterationNumber(Settings["max_iteration"].GetInt());
        this->SetCalculateReactionsFlag(Settings["compute_reactions"].GetBool());
        this->SetReformDofSetAtEachStepFlag(Settings["reform_dofs_at_each_step"].GetBool());
        this->SetMoveMeshFlag(Settings["move_mesh_flag"].GetBool());

        auto& r_model_part = this->GetModelPart();
        KRATOS_ERROR_IF(r_model_part.GetCommunicator().GetDataCommunicator().IsDistributed()) << "PathFollowingStrategy does not work with distributed memory" << std::endl;
        mpLoads = Kratos::make_shared<ProportionalLoadsUtility>(r_model_part, Settings["loads_sub_model_part_list"].GetStringArray(), Settings["loads_variable_list"].GetStringArray());
        KRATOS_ERROR_IF(mpLoads->Empty()) << "PathFollowingStrategy needs at least one load in \"loads_sub_model_part_list\" and \"loads_variable_list\"" << std::endl;
        mHasFollowerLoads = Settings["follower_loads"].GetBool();
        mConstraints.clear();
        mConstraints.push_back(PathConstraint::Create(r_model_part, Settings["constraint"]));
        mSwitchDissipation = Settings["switch_dissipation"].GetDouble();
        if (mSwitchDissipation > 0.0) mConstraints.push_back(PathConstraint::Create(r_model_part, Parameters(R"({"type" : "dissipation"})")));
        mInitialStep = Settings["initial_step"].GetDouble();
        mInitialLoadFactor = Settings["initial_load_factor"].GetDouble();
        KRATOS_ERROR_IF(mInitialStep < 0.0 || mInitialLoadFactor == 0.0) << "\"initial_step\" cannot be negative and \"initial_load_factor\" cannot be zero" << std::endl;
        KRATOS_ERROR_IF(mInitialStep == 0.0 && !mConstraints[0]->HasControlledValue()) << "The constraint \"" << mConstraints[0]->Info() << "\" needs \"initial_step\"" << std::endl;
        mMaximumStepFactor = Settings["maximum_step_factor"].GetDouble();
        mMinimumStepFactor = Settings["minimum_step_factor"].GetDouble();
        mMaximumStepGrowth = Settings["maximum_step_growth"].GetDouble();
        mStepReduction = Settings["step_reduction"].GetDouble();
        KRATOS_ERROR_IF(mStepReduction <= 0.0 || mStepReduction >= 1.0) << "\"step_reduction\" must be between 0 and 1" << std::endl;
        mDesiredIterations = Settings["desired_iterations"].GetInt();
        mMaximumNumberOfAttempts = Settings["maximum_number_of_attempts"].GetInt();
        mDetectCriticalPoints = Settings["detect_critical_points"].GetBool();
    }

    Parameters GetDefaultParameters() const override
    {
        Parameters default_parameters(R"({
            "name"                       : "path_following_strategy",
            "loads_sub_model_part_list"  : [],
            "loads_variable_list"        : [],
            "follower_loads"             : false,
            "constraint"                 : {"type" : "arc_length"},
            "switch_dissipation"         : 0.0,
            "initial_step"               : 0.0,
            "initial_load_factor"        : 0.1,
            "maximum_step_factor"        : 10.0,
            "minimum_step_factor"        : 1.0e-4,
            "maximum_step_growth"        : 2.0,
            "step_reduction"             : 0.25,
            "desired_iterations"         : 5,
            "maximum_number_of_attempts" : 6,
            "detect_critical_points"     : false
        })");
        // Not recursively, because the settings of the constraint depend on its type
        default_parameters.AddMissingParameters(BaseType::GetDefaultParameters());
        return default_parameters;
    }

    static std::string Name() { return "path_following_strategy"; }

    void InitializeSolutionStep() override
    {
        KRATOS_TRY

        auto& r_process_info = this->GetModelPart().GetProcessInfo();
        if (!mAreLoadsInitialized) {
            mpLoads->SaveReferenceValues();
            if (r_process_info[IS_RESTARTED] && r_process_info.Has(PATH_LOAD_FACTOR)) {
                mLoadFactor = r_process_info[PATH_LOAD_FACTOR];
                mLastLoadFactorIncrement = r_process_info[PATH_LOAD_FACTOR_INCREMENT];
                const Vector& r_steps = r_process_info[PATH_STEP_SIZES];
                KRATOS_ERROR_IF(r_steps.size() != 6) << "The data of the path in the restart are not right" << std::endl;
                mFirstStep = r_steps[0];
                mPrimaryStep = r_steps[1];
                mDissipationStep = r_steps[2];
                mActiveConstraint = std::min<std::size_t>(static_cast<std::size_t>(r_steps[3]), mConstraints.size() - 1);
                mNumberOfNegativePivots = static_cast<int>(r_steps[4]);
                mStiffnessSign = r_steps[5];
            }
            mAreLoadsInitialized = true;
        }

        // The processes gave the reference values to the loads
        mpLoads->ApplyLoads(mLoadFactor);
        mpLoads->ApplyMovements(mLoadFactor);

        const bool is_new_system = !this->GetBuilderAndSolver()->GetDofSetIsInitializedFlag() || this->GetReformDofSetAtEachStepFlag();
        BaseType::InitializeSolutionStep();
        if (is_new_system) mAreConstraintsInitialized = false;

        // The reference residual of the criteria is the one of the last increment of the loads, or the initial one, because without an increment there is equilibrium
        auto& r_criteria = *this->mpConvergenceCriteria;
        if (r_criteria.GetActualizeRHSflag()) {
            auto& r_b = this->GetSystemVector();
            const double load_factor = mLoadFactor + (mLastLoadFactorIncrement != 0.0 ? mLastLoadFactorIncrement : mInitialLoadFactor);
            mpLoads->ApplyLoads(load_factor);
            mpLoads->ApplyMovements(load_factor);
            TSparseSpace::SetToZero(r_b);
            this->GetBuilderAndSolver()->BuildRHS(this->GetScheme(), this->GetModelPart(), r_b);
            r_criteria.InitializeSolutionStep(this->GetModelPart(), this->GetBuilderAndSolver()->GetDofSet(), this->GetSystemMatrix(), this->GetSolutionVector(), r_b);
            TSparseSpace::SetToZero(r_b);
            mpLoads->ApplyLoads(mLoadFactor);
            mpLoads->ApplyMovements(mLoadFactor);
        }

        KRATOS_CATCH("")
    }

    /// The movements of the predictor of the scheme are not used: the step starts in the last solution
    void Predict() override
    {
        if (!this->GetInitializePerformedFlag()) this->Initialize();
    }

    bool SolveSolutionStep() override
    {
        KRATOS_TRY

        auto& r_process_info = this->GetModelPart().GetProcessInfo();
        InitializeStep();
        const double initial_load_factor = mLoadFactor;

        bool is_converged = false;
        for (std::size_t attempt = 0; attempt < mMaximumNumberOfAttempts; ++attempt) {
            if (attempt > 0) {
                SetIncrement(ZeroVector(mInitialSolution.size()));
                mIncrement = ZeroVector(mInitialSolution.size());
                SetLoadFactor(initial_load_factor);
                // The dissipation cannot increase if the next points are elastic
                if (mActiveConstraint == 1 && attempt >= mMaximumNumberOfAttempts / 2) mActiveConstraint = 0;
                else if (!ReduceStep()) break;
            }
            is_converged = Iterate(initial_load_factor);
            if (is_converged) break;
            KRATOS_INFO_IF("PathFollowingStrategy", this->GetEchoLevel() > 0) << "The step with the size " << GetActiveStep() << " (" << GetActiveConstraint().Info() << ") does not converge" << std::endl;
        }

        mLoadFactorIncrement = mLoadFactor - initial_load_factor;
        r_process_info[PATH_LOAD_FACTOR] = mLoadFactor;
        r_process_info[PATH_LOAD_FACTOR_INCREMENT] = mLoadFactorIncrement;

        if (is_converged && mDetectCriticalPoints) DetectCriticalPoints();

        if (this->GetCalculateReactionsFlag()) this->GetBuilderAndSolver()->CalculateReactions(this->GetScheme(), this->GetModelPart(), this->GetSystemMatrix(), this->GetSolutionVector(), this->GetSystemVector());
        KRATOS_INFO_IF("PathFollowingStrategy", this->GetEchoLevel() > 0) << "Load factor: " << mLoadFactor << ", control: " << GetActiveConstraint().Info() << ", size of the step: " << GetActiveStep() << ", iterations: " << r_process_info[NL_ITERATION_NUMBER] << std::endl;
        mIsConverged = is_converged;
        return is_converged;

        KRATOS_CATCH("")
    }

    void FinalizeSolutionStep() override
    {
        KRATOS_TRY

        auto& r_process_info = this->GetModelPart().GetProcessInfo();
        if (mIsConverged) {
            mLastIncrement = mIncrement;
            mLastLoadFactorIncrement = mLoadFactorIncrement;
            UpdateStep(r_process_info[NL_ITERATION_NUMBER]);
        }
        Vector steps(6);
        steps[0] = mFirstStep;
        steps[1] = mPrimaryStep;
        steps[2] = mDissipationStep;
        steps[3] = static_cast<double>(mActiveConstraint);
        steps[4] = mNumberOfNegativePivots;
        steps[5] = mStiffnessSign;
        r_process_info[PATH_STEP_SIZES] = steps;
        BaseType::FinalizeSolutionStep();

        KRATOS_CATCH("")
    }

    double GetLoadFactor() const { return mLoadFactor; }

    /// Name of the constraint of the last step
    std::string GetActiveConstraintName() const { return mConstraints[mActiveConstraint]->Info(); }

    /// Size of the next step
    double GetStepSize() const { return GetActiveStep(); }

    void SetStepSize(const double StepSize) { GetActiveStep() = StepSize; }

    /// Of the last step, if "detect_critical_points" is true. -1 if it has not been calculated
    int GetNumberOfNegativePivots() const { return mNumberOfNegativePivots; }

    /// "", "limit_point" or "bifurcation", in the last step
    const std::string& GetCriticalPoint() const { return mCriticalPoint; }

    std::string Info() const override { return "PathFollowingStrategy"; }

    void PrintInfo(std::ostream& rOStream) const override { rOStream << Info(); }

    void PrintData(std::ostream& rOStream) const override { rOStream << Info(); }

private:
    ProportionalLoadsUtility::Pointer mpLoads;
    std::vector<PathConstraint::Pointer> mConstraints; /// The one of the settings and the optional one of the dissipation
    std::size_t mActiveConstraint = 0;

    bool mHasFollowerLoads = false;
    bool mDetectCriticalPoints = false;
    bool mAreLoadsInitialized = false;
    bool mAreConstraintsInitialized = false;
    bool mIsConverged = false;
    bool mReusesFactorisation = true; /// If the linear solver can solve several systems with one factorisation

    double mInitialStep, mInitialLoadFactor, mMaximumStepFactor, mMinimumStepFactor, mMaximumStepGrowth, mStepReduction, mSwitchDissipation;
    std::size_t mDesiredIterations, mMaximumNumberOfAttempts;

    double mLoadFactor = 0.0;
    double mLoadFactorIncrement = 0.0;     /// Of this step
    double mLastLoadFactorIncrement = 0.0; /// Of the last one
    double mFirstStep = 0.0;               /// Size of the first step, for the limits
    double mPrimaryStep = 0.0;             /// Size of the steps of the first constraint
    double mDissipationStep = 0.0;
    double mStiffnessSign = 0.0;           /// Sign of f . du_f in the last step
    double mStiffnessProduct = 0.0;        /// f . du_f in the last iteration
    int mNumberOfNegativePivots = -1;
    std::string mCriticalPoint;

    Vector mReferenceForce;  /// f
    Vector mMovements;       /// The prescribed movements with a factor of 1
    Vector mInitialSolution; /// u_0
    Vector mIncrement;       /// du_n
    Vector mLastIncrement;   /// du of the last step

    PathConstraint& GetActiveConstraint() { return *mConstraints[mActiveConstraint]; }

    double& GetActiveStep() { return mActiveConstraint == 0 ? mPrimaryStep : mDissipationStep; }

    double GetActiveStep() const { return mActiveConstraint == 0 ? mPrimaryStep : mDissipationStep; }

    PathState GetState(const double InitialLoadFactor)
    {
        return PathState{this->GetModelPart(), this->GetBuilderAndSolver()->GetDofSet(), mReferenceForce, mInitialSolution, mIncrement, InitialLoadFactor, mLoadFactor - InitialLoadFactor, mpLoads->HasMovements(), [this](const Vector& rIncrement) { SetIncrement(rIncrement); }};
    }

    static double Dot(const Vector& rFirst, const Vector& rSecond)
    {
        return IndexPartition<std::size_t>(rFirst.size()).template for_each<SumReduction<double>>([&](const std::size_t i) { return rFirst[i] * rSecond[i]; });
    }

    /// The solution is u_0 + the increment
    void SetIncrement(const Vector& rIncrement)
    {
        block_for_each(this->GetBuilderAndSolver()->GetDofSet(), [&](Dof<double>& rDof) { rDof.GetSolutionStepValue() = mInitialSolution[rDof.EquationId()] + rIncrement[rDof.EquationId()]; });
        if (this->MoveMeshFlag()) this->MoveMesh();
    }

    void SetLoadFactor(const double LoadFactor)
    {
        mLoadFactor = LoadFactor;
        mpLoads->ApplyLoads(LoadFactor);
        // The prescribed movements are part of the increment
    }

    void InitializeStep()
    {
        auto& r_dof_set = this->GetBuilderAndSolver()->GetDofSet();
        const std::size_t size = this->GetBuilderAndSolver()->GetEquationSystemSize();
        KRATOS_ERROR_IF(size != r_dof_set.size()) << "PathFollowingStrategy needs a block builder and solver" << std::endl;

        mInitialSolution.resize(size, false);
        block_for_each(r_dof_set, [&](const Dof<double>& rDof) { mInitialSolution[rDof.EquationId()] = rDof.GetSolutionStepValue(); });
        mIncrement = ZeroVector(size);

        if (mLastIncrement.size() != size) {
            mLastIncrement = ZeroVector(size);
            const std::size_t buffer_size = this->GetModelPart().GetBufferSize();
            // The solution of this step is still the one of the last step
            if (mLastLoadFactorIncrement != 0.0 && buffer_size > 2) block_for_each(r_dof_set, [&](const Dof<double>& rDof) { mLastIncrement[rDof.EquationId()] = rDof.GetSolutionStepValue(1) - rDof.GetSolutionStepValue(2); });
        }

        mMovements.resize(0, false);
        if (mpLoads->HasMovements()) {
            mMovements = ZeroVector(size);
            mpLoads->AddMovements(mMovements);
        }
        CalculateReferenceForce();
    }

    /// The residual is linear with the factor of the loads
    void CalculateReferenceForce()
    {
        auto& r_model_part = this->GetModelPart();
        TSystemVectorType base(mInitialSolution.size());
        mReferenceForce.resize(mInitialSolution.size(), false);
        TSparseSpace::SetToZero(base);
        TSparseSpace::SetToZero(mReferenceForce);
        this->GetBuilderAndSolver()->BuildRHS(this->GetScheme(), r_model_part, base);
        mpLoads->ApplyLoads(mLoadFactor + 1.0);
        this->GetBuilderAndSolver()->BuildRHS(this->GetScheme(), r_model_part, mReferenceForce);
        mpLoads->ApplyLoads(mLoadFactor);
        // Without the error of the subtraction of the internal forces
        const double tolerance = 1.0e-14 * std::max(TSparseSpace::TwoNorm(base), TSparseSpace::TwoNorm(mReferenceForce));
        IndexPartition<std::size_t>(base.size()).for_each([&](const std::size_t i) {
            mReferenceForce[i] -= base[i];
            if (std::abs(mReferenceForce[i]) < tolerance) mReferenceForce[i] = 0.0;
        });
    }

    /// Solutions of A x = b, with one factorisation if the linear solver can
    void SolveSystems(TSystemMatrixType& rA, TSystemVectorType& rX1, TSystemVectorType& rB1, TSystemVectorType& rX2, TSystemVectorType& rB2)
    {
        auto p_builder = this->GetBuilderAndSolver();
        auto p_solver = p_builder->GetLinearSystemSolver();
        TSparseSpace::SetToZero(rX1);
        TSparseSpace::SetToZero(rX2);
        if (p_solver->AdditionalPhysicalDataIsNeeded()) p_solver->ProvideAdditionalData(rA, rX2, rB2, p_builder->GetDofSet(), this->GetModelPart());

        if (mReusesFactorisation) {
            // The solvers without PerformSolutionStep throw an error
            try {
                p_solver->InitializeSolutionStep(rA, rX2, rB2);
                p_solver->PerformSolutionStep(rA, rX2, rB2);
                if (TSparseSpace::TwoNorm(rB1) > 0.0) p_solver->PerformSolutionStep(rA, rX1, rB1);
                p_solver->FinalizeSolutionStep(rA, rX2, rB2);
                p_solver->Clear();
            } catch (const Exception&) {
                mReusesFactorisation = false;
                TSparseSpace::SetToZero(rX1);
                TSparseSpace::SetToZero(rX2);
            }
        }
        if (!mReusesFactorisation) {
            p_solver->Solve(rA, rX2, rB2);
            if (TSparseSpace::TwoNorm(rB1) > 0.0) p_solver->Solve(rA, rX1, rB1);
        }

        if (this->GetModelPart().NumberOfMasterSlaveConstraints() != 0) {
            auto& r_relation = p_builder->GetConstraintRelationMatrix();
            TSystemVectorType auxiliary(rX1);
            TSparseSpace::Mult(r_relation, auxiliary, rX1);
            auxiliary = rX2;
            TSparseSpace::Mult(r_relation, auxiliary, rX2);
        }
    }

    /// Norm of the residual in the free degrees of freedom, with a correction of the solution and the load factor
    double CalculateTrialResidual(const Vector& rIncrement, const double LoadFactor)
    {
        SetIncrement(rIncrement);
        mpLoads->ApplyLoads(LoadFactor);
        TSystemVectorType residual(rIncrement.size());
        TSparseSpace::SetToZero(residual);
        this->GetBuilderAndSolver()->BuildRHS(this->GetScheme(), this->GetModelPart(), residual);
        this->GetBuilderAndSolver()->ApplyRHSConstraints(this->GetScheme(), this->GetModelPart(), residual);
        SetIncrement(mIncrement);
        mpLoads->ApplyLoads(mLoadFactor);
        return TSparseSpace::TwoNorm(residual);
    }

    bool SelectCorrection(
        const std::vector<double>& rCandidates,
        const Vector& rResidualCorrection,
        const Vector& rSolutionDirection,
        const bool IsFirstIteration,
        double& rCorrection)
    {
        if (rCandidates.empty()) return false;
        rCorrection = rCandidates[0];
        if (rCandidates.size() == 1) return true;

        const auto get_increment = [&](const double Candidate) -> Vector { return mIncrement + rResidualCorrection + Candidate * rSolutionDirection; };
        // Without a previous direction, the first step increases the load
        const bool has_direction = mLastLoadFactorIncrement != 0.0 && Dot(mLastIncrement, mLastIncrement) > 0.0;
        if (IsFirstIteration && !has_direction) {
            const double sign = mLastLoadFactorIncrement != 0.0 ? mLastLoadFactorIncrement : mInitialLoadFactor;
            for (const double candidate : rCandidates) if (sign * candidate > sign * rCorrection) rCorrection = candidate;
            return true;
        }
        const auto get_projection = [&](const double Candidate) { return Dot(IsFirstIteration ? mLastIncrement : mIncrement, get_increment(Candidate)); };

        // The path before the peak is also a solution without residual, if it was elastic, so a step cannot be the opposite of the last one
        const auto is_return = [&](const double Candidate) {
            if (!has_direction) return false;
            const Vector increment = get_increment(Candidate);
            const double product = Dot(mLastIncrement, increment), squares = Dot(mLastIncrement, mLastIncrement) * Dot(increment, increment);
            return product < 0.0 && squares - product * product < 1.0e-4 * squares;
        };
        std::vector<double> residuals;
        for (const double candidate : rCandidates) residuals.push_back(is_return(candidate) ? std::numeric_limits<double>::max() : CalculateTrialResidual(get_increment(candidate), mLoadFactor + candidate));
        std::size_t best = 0;
        for (std::size_t i = 1; i < rCandidates.size(); ++i) {
            // In elastic steps both residuals are only round-off errors or similar, and the movement must continue
            const double scale = 1.0e-3 * std::sqrt(Dot(mReferenceForce, mReferenceForce)) * std::max(std::abs(rCandidates[i]), std::abs(rCandidates[best]));
            const bool are_similar = std::max(residuals[i], residuals[best]) < std::max(5.0 * std::min(residuals[i], residuals[best]), scale);
            if (are_similar ? get_projection(rCandidates[i]) > get_projection(rCandidates[best]) : residuals[i] < residuals[best]) best = i;
        }
        rCorrection = rCandidates[best];
        return true;
    }

    /// The Newton-Raphson iterations of one step
    bool Iterate(const double InitialLoadFactor)
    {
        auto& r_model_part = this->GetModelPart();
        auto& r_process_info = r_model_part.GetProcessInfo();
        auto p_scheme = this->GetScheme();
        auto p_builder = this->GetBuilderAndSolver();
        auto& r_criteria = *this->mpConvergenceCriteria;
        auto& r_dof_set = p_builder->GetDofSet();
        TSystemMatrixType& rA = this->GetSystemMatrix();
        TSystemVectorType& rDx = this->GetSolutionVector();
        TSystemVectorType& rb = this->GetSystemVector();
        const std::size_t size = mInitialSolution.size();
        TSystemVectorType force(size), correction_residual(size), correction_force(size);

        if (!mAreConstraintsInitialized) {
            const auto state = GetState(InitialLoadFactor);
            for (std::size_t i = 0; i < mConstraints.size(); ++i) mConstraints[i]->Initialize(state);
            mAreConstraintsInitialized = true;
        }

        // The matrix of the end of the last step can be the one of the unloading. A very small part of the last increment gives the one of the loading, in the points that continue it
        if (mLastLoadFactorIncrement != 0.0 && Dot(mLastIncrement, mLastIncrement) > 0.0) {
            noalias(mIncrement) = 1.0e-6 * mLastIncrement;
            SetLoadFactor(InitialLoadFactor + 1.0e-6 * mLastLoadFactorIncrement);
            SetIncrement(mIncrement);
        }

        for (std::size_t iteration = 1; iteration <= this->mMaxIterationNumber; ++iteration) {
            r_process_info[NL_ITERATION_NUMBER] = static_cast<int>(iteration);
            p_scheme->InitializeNonLinIteration(r_model_part, rA, rDx, rb);
            r_criteria.InitializeNonLinearIteration(r_model_part, r_dof_set, rA, rDx, rb);
            bool is_converged = r_criteria.PreCriteria(r_model_part, r_dof_set, rA, rDx, rb);

            // The two systems
            if (mHasFollowerLoads && iteration > 1) CalculateReferenceForce();
            TSparseSpace::SetToZero(rA);
            TSparseSpace::SetToZero(rb);
            p_builder->Build(p_scheme, r_model_part, rA, rb);
            force = mReferenceForce;
            if (mMovements.size() != 0) TSparseSpace::Mult(rA, mMovements, correction_force);
            if (mMovements.size() != 0) noalias(force) -= correction_force;
            p_builder->ApplyRHSConstraints(p_scheme, r_model_part, force);
            p_builder->ApplyConstraints(p_scheme, r_model_part, rA, rb);
            p_builder->ApplyDirichletConditions(p_scheme, r_model_part, rA, rDx, rb);
            block_for_each(r_dof_set, [&](const Dof<double>& rDof) { if (rDof.IsFixed()) force[rDof.EquationId()] = 0.0; });
            SolveSystems(rA, correction_residual, rb, correction_force, force);
            mStiffnessProduct = Dot(force, correction_force);
            if (mMovements.size() != 0) noalias(correction_force) += mMovements;

            // The load factor
            const auto state = GetState(InitialLoadFactor);
            auto& r_constraint = GetActiveConstraint();
            if (iteration == 1 && mActiveConstraint == 0 && mPrimaryStep == 0.0) InitializeStepSize(InitialLoadFactor, correction_force);
            r_constraint.SetStepSize(GetActiveStep());
            const auto candidates = iteration == 1 ? r_constraint.InitialDirection(state, correction_residual, correction_force) : r_constraint.CalculateLoadFactorCorrections(state, correction_residual, correction_force);
            double load_factor_correction;
            if (!SelectCorrection(candidates, correction_residual, correction_force, iteration == 1, load_factor_correction) || !std::isfinite(load_factor_correction)) {
                KRATOS_INFO_IF("PathFollowingStrategy", this->GetEchoLevel() > 0) << "The constraint " << r_constraint.Info() << " does not have a solution" << std::endl;
                return false;
            }

            // Update
            noalias(rDx) = correction_residual + load_factor_correction * correction_force;
            noalias(mIncrement) += rDx;
            SetLoadFactor(mLoadFactor + load_factor_correction);
            SetIncrement(mIncrement);
            p_scheme->FinalizeNonLinIteration(r_model_part, rA, rDx, rb);
            r_criteria.FinalizeNonLinearIteration(r_model_part, r_dof_set, rA, rDx, rb);
            if (!std::isfinite(TSparseSpace::TwoNorm(rDx))) return false;

            if (is_converged) {
                if (r_criteria.GetActualizeRHSflag()) {
                    TSparseSpace::SetToZero(rb);
                    p_builder->BuildRHS(p_scheme, r_model_part, rb);
                }
                is_converged = r_criteria.PostCriteria(r_model_part, r_dof_set, rA, rDx, rb);
            }
            if (is_converged) return true;
            if (r_criteria.IterationsMustStop()) return false;
        }
        return false;
    }

    /// The value of the constraint for a change of the load factor of mInitialLoadFactor
    void InitializeStepSize(const double InitialLoadFactor, const Vector& rSolutionDirection)
    {
        mPrimaryStep = mInitialStep;
        if (mPrimaryStep == 0.0) {
            auto state = GetState(InitialLoadFactor);
            const Vector increment = mInitialLoadFactor * rSolutionDirection;
            const PathState trial{state.rModelPart, state.rDofSet, state.rReferenceForce, state.rInitialSolution, increment, InitialLoadFactor, mInitialLoadFactor, state.HasMovements, state.SetIncrement};
            auto& r_constraint = *mConstraints[0];
            r_constraint.SetStepSize(0.0);
            // This also prepares the constraint
            r_constraint.InitialDirection(state, ZeroVector(increment.size()), increment);
            SetIncrement(increment);
            mPrimaryStep = r_constraint.CalculateControlledValue(trial);
            SetIncrement(mIncrement);
            KRATOS_ERROR_IF(!(std::abs(mPrimaryStep) > 0.0)) << "The loads do not change the value of the constraint " << r_constraint.Info() << ". Give \"initial_step\"" << std::endl;
        }
        mFirstStep = std::abs(mPrimaryStep);
    }

    bool ReduceStep()
    {
        double& r_step = GetActiveStep();
        r_step *= mStepReduction;
        return std::abs(r_step) >= mMinimumStepFactor * (mActiveConstraint == 0 ? mFirstStep : mSwitchDissipation);
    }

    void UpdateStep(const int NumberOfIterations)
    {
        const double factor = std::min(mMaximumStepGrowth, std::max(0.5, std::sqrt(static_cast<double>(mDesiredIterations) / NumberOfIterations)));
        double& r_step = GetActiveStep();
        const double reference = mActiveConstraint == 0 ? mFirstStep : mSwitchDissipation;
        r_step = std::copysign(std::max(mMinimumStepFactor * reference, std::min(mMaximumStepFactor * reference, std::abs(factor * r_step))), r_step);

        if (mConstraints.size() == 1) return;
        const double dissipation = mConstraints[1]->CalculateControlledValue(GetState(mLoadFactor - mLoadFactorIncrement));
        if (mActiveConstraint == 0 && dissipation >= mSwitchDissipation) {
            mActiveConstraint = 1;
            mDissipationStep = std::min(dissipation, mMaximumStepFactor * mSwitchDissipation);
        } else if (mActiveConstraint == 1 && dissipation < 0.01 * mSwitchDissipation) {
            mActiveConstraint = 0;
        }
    }

    void DetectCriticalPoints()
    {
        // The matrix of the last iteration
        LUSkylineFactorization<TSparseSpace, TDenseSpace> factorization;
        factorization.copyFromCSRMatrix(this->GetSystemMatrix());
        factorization.factorize();
        int negative_pivots = static_cast<int>(std::count_if(factorization.entriesD, factorization.entriesD + factorization.size, [](const double Pivot) { return Pivot < 0.0; }));
        // The builder keeps the diagonal of the fixed degrees of freedom, and it is their pivot
        const auto& r_A = this->GetSystemMatrix();
        for (const auto& r_dof : this->GetBuilderAndSolver()->GetDofSet()) if (r_dof.IsFixed() && r_A(r_dof.EquationId(), r_dof.EquationId()) < 0.0) --negative_pivots;
        const double sign = mStiffnessProduct < 0.0 ? -1.0 : 1.0;
        mCriticalPoint.clear();
        // The model starts without negative pivots
        if (negative_pivots != std::max(mNumberOfNegativePivots, 0)) {
            mCriticalPoint = (mStiffnessSign != 0.0 && sign != mStiffnessSign) ? "limit_point" : "bifurcation";
            KRATOS_INFO("PathFollowingStrategy") << "Critical point (" << mCriticalPoint << ") before the load factor " << mLoadFactor << ". Negative pivots: " << std::max(mNumberOfNegativePivots, 0) << " before and " << negative_pivots << " now" << std::endl;
        }
        mNumberOfNegativePivots = negative_pivots;
        mStiffnessSign = sign;
    }

}; // Class PathFollowingStrategy

} // namespace Kratos
