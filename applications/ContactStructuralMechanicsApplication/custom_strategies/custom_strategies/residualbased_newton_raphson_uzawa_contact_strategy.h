// KRATOS    ______            __             __  _____ __                  __                   __
//          / ____/___  ____  / /_____ ______/ /_/ ___// /________  _______/ /___  ___________ _/ /
//         / /   / __ \/ __ \/ __/ __ `/ ___/ __/\__ \/ __/ ___/ / / / ___/ __/ / / / ___/ __ `/ / 
//        / /___/ /_/ / / / / /_/ /_/ / /__/ /_ ___/ / /_/ /  / /_/ / /__/ /_/ /_/ / /  / /_/ / /  
//        \____/\____/_/ /_/\__/\__,_/\___/\__//____/\__/_/   \__,_/\___/\__/\__,_/_/   \__,_/_/  MECHANICS
//
//  License:         BSD License
//                   license: ContactStructuralMechanicsApplication/license.txt
//

#pragma once

// System includes
#include <cmath>
#include <limits>

// External includes

// Project includes
#include "contact_structural_mechanics_application_variables.h"
#include "custom_strategies/custom_strategies/residualbased_newton_raphson_contact_strategy.h"
#include "custom_utilities/active_set_utilities.h"
#include "custom_utilities/uzawa_utilities.h"

namespace Kratos {

///@name Kratos Classes
///@{

/**
 * @class ResidualBasedNewtonRaphsonUzawaContactStrategy
 * @ingroup ContactStructuralMechanicsApplication
 * @brief Uzawa augmented Lagrangian outer loop around the contact Newton-Raphson strategy
 * @details It is meant to be used with the penalty mortar conditions. The problem is solved with a constant
 * multiplier (UZAWA_NORMAL_MULTIPLIER and, with friction, UZAWA_TANGENT_MULTIPLIER, which are stored in the nodes and are not DoFs), and the multiplier is updated once
 * each solve converges, until both the multiplier and the penetration converge. The multiplier is a historical variable, so
 * the first iteration of a step starts with the converged multiplier of the previous one
 */
template<class TSparseSpace,
         class TDenseSpace, // = DenseSpace<double>,
         class TLinearSolver //= LinearSolver<TSparseSpace,TDenseSpace>
         >
class ResidualBasedNewtonRaphsonUzawaContactStrategy :
    public ResidualBasedNewtonRaphsonContactStrategy< TSparseSpace, TDenseSpace, TLinearSolver >
{
public:
    ///@name Type Definitions
    ///@{

    /// Pointer definition of ResidualBasedNewtonRaphsonUzawaContactStrategy
    KRATOS_CLASS_POINTER_DEFINITION( ResidualBasedNewtonRaphsonUzawaContactStrategy );

    /// The base type
    using BaseType = ResidualBasedNewtonRaphsonContactStrategy<TSparseSpace, TDenseSpace, TLinearSolver>;

    /// The base type for the implicit solving strategy
    using StrategyBaseType = ImplicitSolvingStrategy<TSparseSpace, TDenseSpace, TLinearSolver>;

    /// The convergence criteria type
    using TConvergenceCriteriaType = typename BaseType::TConvergenceCriteriaType;

    /// The type of the builder and solver
    using TBuilderAndSolverType = typename BaseType::TBuilderAndSolverType;

    /// The scheme type
    using TSchemeType = typename BaseType::TSchemeType;

    /// Type for the list of processes
    using ProcessesListType = typename BaseType::ProcessesListType;

    /// Index type definition
    using IndexType = std::size_t;

    ///@}
    ///@name Life Cycle
    ///@{

    /**
     * @brief Default constructor
     * @param rModelPart The model part of the problem
     * @param pScheme The integration scheme
     * @param pNewConvergenceCriteria The convergence criteria employed in the inner problem
     * @param pNewBuilderAndSolver The builder and solver
     * @param MaxIterations The maximum number of iterations of the inner problem
     * @param CalculateReactions The flag for the reaction calculation
     * @param ReformDofSetAtEachStep The flag that allows to compute the modification of the DOF
     * @param MoveMeshFlag The flag that allows to move the mesh
     * @param ThisParameters The configuration parameters of the base strategy
     * @param UzawaParameters The configuration parameters of the outer loop
     * @param pMyProcesses The processes to be executed if the time step is split
     * @param pPostProcesses The post processes to be executed if the time step is split
     */
    ResidualBasedNewtonRaphsonUzawaContactStrategy(
        ModelPart& rModelPart,
        typename TSchemeType::Pointer pScheme,
        typename TConvergenceCriteriaType::Pointer pNewConvergenceCriteria,
        typename TBuilderAndSolverType::Pointer pNewBuilderAndSolver,
        IndexType MaxIterations,
        bool CalculateReactions,
        bool ReformDofSetAtEachStep,
        bool MoveMeshFlag,
        Parameters ThisParameters,
        Parameters UzawaParameters,
        ProcessesListType pMyProcesses = nullptr,
        ProcessesListType pPostProcesses = nullptr
        )
        : BaseType(rModelPart, pScheme, pNewConvergenceCriteria, pNewBuilderAndSolver, MaxIterations, CalculateReactions, ReformDofSetAtEachStep, MoveMeshFlag, ThisParameters, pMyProcesses, pPostProcesses)
    {
        KRATOS_TRY

        UzawaParameters.ValidateAndAssignDefaults(GetDefaultUzawaParameters());

        mInexactInnerSolve = UzawaParameters["inexact_inner_solve"].GetBool();
        mAdaptivePenalty = UzawaParameters["adaptive_penalty"].GetBool();
        mPenaltyGrowthFactor = UzawaParameters["penalty_growth_factor"].GetDouble();
        mMaxPenaltyFactor = UzawaParameters["max_penalty_factor"].GetDouble();
        const std::string acceleration = UzawaParameters["acceleration"].GetString();
        KRATOS_ERROR_IF(acceleration != "none" && acceleration != "nesterov") << "\"acceleration\": \"" << acceleration << "\" is not available. The options are \"none\" and \"nesterov\"" << std::endl;
        mNesterovAcceleration = acceleration == "nesterov";

        mMaxOuterIterations = UzawaParameters["max_outer_iterations"].GetInt();
        mMultiplierRelativeTolerance = UzawaParameters["multiplier_relative_tolerance"].GetDouble();
        mPenetrationRelativeTolerance = UzawaParameters["penetration_relative_tolerance"].GetDouble();
        mUzawaEchoLevel = UzawaParameters["echo_level"].GetInt();

        KRATOS_ERROR_IF(mMaxOuterIterations < 1) << "\"max_outer_iterations\" must be at least 1" << std::endl;
        KRATOS_ERROR_IF(mPenaltyGrowthFactor <= 1.0) << "\"penalty_growth_factor\" must be larger than 1" << std::endl;
        KRATOS_ERROR_IF(mMaxPenaltyFactor < 1.0) << "\"max_penalty_factor\" must be at least 1" << std::endl;

        KRATOS_CATCH("")
    }

    /// Copy constructor
    ResidualBasedNewtonRaphsonUzawaContactStrategy(const ResidualBasedNewtonRaphsonUzawaContactStrategy& rOther) = delete;

    /// Destructor.
    ~ResidualBasedNewtonRaphsonUzawaContactStrategy() override = default;

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief Solves the current step, splitting it if the outer loop does not converge and the adaptative strategy is considered
     * @return True if a solution has been found, false otherwise.
     */
    bool SolveSolutionStep() override
    {
        KRATOS_TRY

        bool is_converged = SolveUzawaLoop();

        if (!is_converged && BaseType::mThisParameters["adaptative_strategy"].GetBool()) {
            is_converged = BaseType::AdaptativeStep();
        }

        return is_converged;

        KRATOS_CATCH("ResidualBasedNewtonRaphsonUzawaContactStrategy::SolveSolutionStep");
    }

    /**
     * @brief The default parameters of the outer loop
     * @return The default parameters
     */
    static Parameters GetDefaultUzawaParameters()
    {
        return Parameters(R"(
        {
            "active"                         : false,
            "max_outer_iterations"           : 25,
            "multiplier_relative_tolerance"  : 1.0e-4,
            "penetration_relative_tolerance" : 1.0e-3,
            "inexact_inner_solve"            : false,
            "adaptive_penalty"               : false,
            "penalty_growth_factor"          : 10.0,
            "max_penalty_factor"             : 1.0e3,
            "acceleration"                   : "none",
            "echo_level"                     : 1
        })" );
    }

    ///@}
    ///@name Access
    ///@{

    /**
     * @brief The number of outer iterations of the last solve (of the last substep if the time step has been split)
     */
    IndexType GetNumberOfOuterIterations() const
    {
        return mNumberOfOuterIterations;
    }

    /**
     * @brief The final penalty of the last solve, relative to the initial one (different from one only with "adaptive_penalty")
     */
    double GetPenaltyFactor() const
    {
        return mPenaltyFactor;
    }

    /**
     * @brief The number of Newton iterations (one linear solve each) accumulated in all the outer iterations of the last solve
     */
    IndexType GetNumberOfInnerIterations() const
    {
        return mNumberOfInnerIterations;
    }

    ///@}

protected:
    ///@name Protected Operations
    ///@{

    /**
     * @brief The outer loop must be also considered in the substeps
     */
    bool SolveSplitSolutionStep() override
    {
        return SolveUzawaLoop();
    }

    ///@}

private:
    ///@name Static Member Variables
    ///@{

    static constexpr double InitialInnerToleranceFactor = 1.0e2; /// The factor of the inner tolerance in the first outer iteration, if "inexact_inner_solve"
    static constexpr IndexType MaximumIncreases = 4;             /// The number of increases of the change of the multiplier after which the update is relaxed (only frictional)
    static constexpr IndexType MaximumSlowIterations = 4;        /// The number of outer iterations with a slow convergence of the friction after which TANGENT_FACTOR is increased (only 3D)
    static constexpr double TangentFactorGrowth = 3.0;           /// The factor that multiplies TANGENT_FACTOR if the friction converges slowly or oscillates

    ///@}
    ///@name Member Variables
    ///@{

    int mMaxOuterIterations = 0;                /// The maximum number of outer iterations
    double mMultiplierRelativeTolerance = 0.0;  /// The tolerance of the relative change of the multiplier
    double mPenetrationRelativeTolerance = 0.0; /// The tolerance of the penetration, relative to the size of the slave conditions
    bool mNesterovAcceleration = false;         /// If the multiplier is extrapolated between outer iterations
    bool mInexactInnerSolve = false;            /// If the tolerance of the inner problem is larger in the first outer iterations
    bool mAdaptivePenalty = false;              /// If the penalty is increased when the penetration decreases slowly
    double mPenaltyGrowthFactor = 0.0;          /// The factor applied to the penalty each time that it is increased
    double mMaxPenaltyFactor = 0.0;             /// The maximum penalty, relative to the initial one
    int mUzawaEchoLevel = 0;                    /// The echo level of the outer loop
    IndexType mNumberOfOuterIterations = 0;     /// The outer iterations of the last solve
    IndexType mNumberOfInnerIterations = 0;     /// The Newton iterations of the last solve
    double mPenaltyFactor = 1.0;                /// The final penalty of the last solve, relative to the initial one

    ///@}
    ///@name Private Operations
    ///@{

    /**
     * @brief The outer loop
     * @return True if both the inner problem and the outer loop converge
     */
    bool SolveUzawaLoop()
    {
        KRATOS_TRY

        ModelPart& r_model_part = StrategyBaseType::GetModelPart();
        ProcessInfo& r_process_info = r_model_part.GetProcessInfo();

        KRATOS_ERROR_IF_NOT(r_model_part.HasNodalSolutionStepVariable(UZAWA_NORMAL_MULTIPLIER)) << "UZAWA_NORMAL_MULTIPLIER is not in the nodal database" << std::endl;
        KRATOS_ERROR_IF(r_model_part.IsNot(INTERACTION)) << "The Uzawa outer loop is not compatible with the simplified semi-smooth Newton" << std::endl;
        KRATOS_ERROR_IF(r_process_info.Has(ADAPT_PENALTY) && r_process_info[ADAPT_PENALTY]) << "The Uzawa outer loop is not compatible with \"adapt_penalty\", the penalty must be constant during the inner problem" << std::endl;

        // NOTE: INNER_LOOP_ITERATION is not the outer iteration, as it is used to reduce the time step ("inner_loop_adaptive")
        r_process_info[INNER_LOOP_ITERATION] = 1;

        const bool is_frictional = r_model_part.HasNodalSolutionStepVariable(UZAWA_TANGENT_MULTIPLIER);

        mNumberOfOuterIterations = 0;
        mNumberOfInnerIterations = 0;

        mPenaltyFactor = 1.0;

        // Out of the loop the convergence criteria must work as usual and the penalty must be the initial one, whatever the reason to leave it
        struct LoopGuard {
            ProcessInfo& mrProcessInfo;
            UzawaUtilities::PenaltyScaler PenaltyScaler;
            const double InitialTangentFactor;
            ~LoopGuard() {
                mrProcessInfo[TANGENT_FACTOR] = InitialTangentFactor;
                mrProcessInfo[UZAWA_OUTER_ITERATION] = 0;
                mrProcessInfo[UZAWA_INNER_TOLERANCE_FACTOR] = 1.0;
                mrProcessInfo[ACTIVE_SET_IS_FROZEN] = false;
            }
        } loop_guard{r_process_info, UzawaUtilities::PenaltyScaler(r_model_part), r_process_info[TANGENT_FACTOR]};

        UzawaUtilities::UpdateMeasures measures;
        double t = 1.0;                                                     // Nesterov sequence
        double previous_change = std::numeric_limits<double>::max();        // Dual residual of the previous outer iteration
        IndexType number_increases = 0;                                     // The number of times that the dual residual has increased
        IndexType number_slow_iterations = 0;                               // The number of outer iterations with a slow convergence of the friction
        double previous_penetration = std::numeric_limits<double>::max();   // Maximum penetration of the previous outer iteration
        double penetration_tolerance = 0.0;
        double inner_tolerance_factor = mInexactInnerSolve ? InitialInnerToleranceFactor : 1.0; // Relative to the tolerance of the inner problem
        while (mNumberOfOuterIterations < static_cast<IndexType>(mMaxOuterIterations)) {
            ++mNumberOfOuterIterations;
            r_process_info[UZAWA_OUTER_ITERATION] = mNumberOfOuterIterations;
            r_process_info[UZAWA_INNER_TOLERANCE_FACTOR] = inner_tolerance_factor;

            const bool inner_is_converged = BaseType::BaseSolveSolutionStep();
            mNumberOfInnerIterations += r_process_info[NL_ITERATION_NUMBER];

            if (!inner_is_converged) {
                // The weighted gap of a not converged solution must not be used to update the multiplier
                KRATOS_WARNING("UzawaContactStrategy") << "NOT CONVERGED: The inner problem of the outer iteration " << mNumberOfOuterIterations << " did not converge. STEP: " << r_process_info[STEP] << "\tTIME: " << r_process_info[TIME] << std::endl;
                return false;
            }

            UzawaUtilities::TangentUpdateMeasures tangent_measures;
            if (is_frictional) tangent_measures = UzawaUtilities::UpdateTangentMultiplier(r_model_part); // Uses the normal multiplier of the last solution
            measures = UzawaUtilities::UpdateNormalMultiplier(r_model_part);
            if (is_frictional) { // The normal and tangent multipliers are considered together, as well as the penetration and the slip of the nodes that stick
                measures.MultiplierChange = std::hypot(measures.MultiplierChange, tangent_measures.MultiplierChange);
                measures.MultiplierRelativeChange = measures.MultiplierChange > 0.0 ? measures.MultiplierChange/std::max(measures.MultiplierNorm, std::numeric_limits<double>::min()) : 0.0;
                measures.MaximumPenetration = std::max(measures.MaximumPenetration, tangent_measures.MaximumStickSlip);
            }
            penetration_tolerance = mPenetrationRelativeTolerance * UzawaUtilities::CalculateMeanSlaveSize(r_model_part);

            KRATOS_INFO_IF("UzawaContactStrategy", mUzawaEchoLevel > 0) << "OUTER ITERATION: " << mNumberOfOuterIterations << "\tNEWTON ITERATIONS: " << r_process_info[NL_ITERATION_NUMBER] << "\tMULTIPLIER CHANGE: " << measures.MultiplierRelativeChange << " (" << mMultiplierRelativeTolerance << ")\tMAX PENETRATION: " << measures.MaximumPenetration << " (" << penetration_tolerance << ")" << std::endl;
            KRATOS_INFO_IF("UzawaContactStrategy", mUzawaEchoLevel > 1 && is_frictional) << "\tMAX SLIP OF THE STICK NODES: " << tangent_measures.MaximumStickSlip << "\tSLIP NODES: " << tangent_measures.NumberOfSlipNodes << std::endl;
            KRATOS_INFO_IF("UzawaContactStrategy", mUzawaEchoLevel > 1) << "\tMEAN PENETRATION: " << measures.MeanPenetration << "\tMAX PRESSURE: " << measures.MaximumPressure << "\tACTIVE NODES: " << measures.NumberOfActiveNodes << std::endl;

            // The solution is only valid if the inner problem has been solved with its actual tolerance and active set
            // The nodes kept in contact with a small tension (see ActiveSetUtilities::ComputePenaltyFrictionalActiveSet) are only accepted in the intermediate solutions
            const bool has_tension = is_frictional && ActiveSetUtilities::NumberOfPenaltyFrictionalNodesInTension(r_model_part) > 0;
            const bool outer_is_converged = !has_tension && measures.MultiplierRelativeChange <= mMultiplierRelativeTolerance && measures.MaximumPenetration <= penetration_tolerance;
            if (outer_is_converged && inner_tolerance_factor <= 1.0 && !r_process_info[ACTIVE_SET_IS_FROZEN]) {
                return true;
            }
            inner_tolerance_factor = outer_is_converged ? 1.0 : std::max(1.0, 0.1 * inner_tolerance_factor);

            // The penalty is increased if the penetration does not decrease fast enough. The multiplier is already a pressure, so it doesn't change
            if (mAdaptivePenalty && measures.MaximumPenetration > 0.25 * previous_penetration && mPenaltyFactor < mMaxPenaltyFactor) {
                mPenaltyFactor = std::min(mPenaltyGrowthFactor * mPenaltyFactor, mMaxPenaltyFactor);
                loop_guard.PenaltyScaler.Scale(mPenaltyFactor);
                t = 1.0; // The sequence of multipliers of the previous penalty converges with other rate
                previous_change = std::numeric_limits<double>::max();
                KRATOS_INFO_IF("UzawaContactStrategy", mUzawaEchoLevel > 0) << "\tPENALTY INCREASED. FACTOR: " << mPenaltyFactor << std::endl;
            }
            previous_penetration = measures.MaximumPenetration;

            // The last multiplier is not modified, as it is not going to be used
            if ((mNesterovAcceleration || is_frictional) && mNumberOfOuterIterations < static_cast<IndexType>(mMaxOuterIterations)) {
                const bool is_increasing = measures.MultiplierChange > previous_change;
                if (is_increasing) {
                    t = 1.0; // Restart
                    ++number_increases;
                }

                // The friction is updated with the tangent penalty, so with a small TANGENT_FACTOR it converges slowly, and with large friction coefficients it oscillates. The multiplier is already a traction, so it doesn't change
                bool is_tangent_factor_increased = false;
                if (is_frictional) {
                    if (measures.MultiplierChange > 0.7 * previous_change && tangent_measures.MultiplierChange > 0.5 * measures.MultiplierChange) ++number_slow_iterations;
                    const bool is_slow = r_process_info[DOMAIN_SIZE] == 3 && number_slow_iterations > MaximumSlowIterations; // NOTE: In 2D the tangent matrix is approximated, so the inner problem is harder to solve with a large factor, and the loop is faster
                    const double tangent_factor = r_process_info[TANGENT_FACTOR];
                    if ((is_slow || number_increases > MaximumIncreases + 1) && tangent_factor > 0.0 && tangent_factor < 1.0) {
                        r_process_info[TANGENT_FACTOR] = std::min(TangentFactorGrowth * tangent_factor, 1.0);
                        is_tangent_factor_increased = true;
                        number_increases = std::min(number_increases, MaximumIncreases + 1);
                        number_slow_iterations = 0;
                        t = 1.0;
                        KRATOS_INFO_IF("UzawaContactStrategy", mUzawaEchoLevel > 0) << "\tTANGENT FACTOR INCREASED: " << r_process_info[TANGENT_FACTOR] << std::endl;
                    }
                }

                double momentum = 0.0;
                if (is_frictional && is_increasing && number_increases > MaximumIncreases) { // The slip nodes can oscillate around the solution if the friction coefficient is large, so only half of the increment is considered
                    momentum = -0.5;
                } else if (mNesterovAcceleration) {
                    const double next_t = 0.5 * (1.0 + std::sqrt(1.0 + 4.0 * t * t));
                    momentum = (t - 1.0)/next_t;
                    t = next_t;
                }
                UzawaUtilities::ExtrapolateNormalMultiplier(r_model_part, momentum);
                previous_change = is_tangent_factor_increased ? std::numeric_limits<double>::max() : measures.MultiplierChange; // The sequence of multipliers of the previous factor converges with other rate
            }
        }

        KRATOS_WARNING("UzawaContactStrategy") << "NOT CONVERGED: " << mNumberOfOuterIterations << " outer iterations reached. STEP: " << r_process_info[STEP] << "\tTIME: " << r_process_info[TIME] << "\tMULTIPLIER CHANGE: " << measures.MultiplierRelativeChange << " (" << mMultiplierRelativeTolerance << ")\tMAX PENETRATION: " << measures.MaximumPenetration << " (" << penetration_tolerance << ")" << std::endl;

        return false;

        KRATOS_CATCH("ResidualBasedNewtonRaphsonUzawaContactStrategy::SolveUzawaLoop");
    }

    ///@}

}; /* Class ResidualBasedNewtonRaphsonUzawaContactStrategy */

///@}

} // namespace Kratos
