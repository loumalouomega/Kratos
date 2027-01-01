// KRATOS    ______            __             __  _____ __                  __                   __
//          / ____/___  ____  / /_____ ______/ /_/ ___// /________  _______/ /___  ___________ _/ /
//         / /   / __ \/ __ \/ __/ __ `/ ___/ __/\__ \/ __/ ___/ / / / ___/ __/ / / / ___/ __ `/ /
//        / /___/ /_/ / / / / /_/ /_/ / /__/ /_ ___/ / /_/ /  / /_/ / /__/ /_/ /_/ / /  / /_/ / /
//        \____/\____/_/ /_/\__/\__,_/\___/\__//____/\__/_/   \__,_/\___/\__/\__,_/_/   \__,_/_/  MECHANICS
//
//  License:         BSD License
//                   license: ContactStructuralMechanicsApplication/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

#pragma once

// System includes

// External includes

// Project includes
#include "includes/kratos_parameters.h"
#include "includes/define.h"
#include "includes/model_part.h"
#include "includes/variables.h"
#include "solving_strategies/strategies/implicit_solving_strategy.h"
#include "solving_strategies/strategies/line_search_strategy.h"
#include "utilities/variable_utils.h"
#include "utilities/entities_utilities.h"

/* Convergence criterias */
#include "solving_strategies/convergencecriterias/convergence_criteria.h"

/* Default builder and solver */
#include "solving_strategies/builder_and_solvers/residualbased_block_builder_and_solver.h"

namespace Kratos
{

///@name Kratos Globals
///@{

///@}
///@name Type Definitions
///@{

///@}
///@name  Enum's
///@{

///@}
///@name  Functions
///@{

///@}
///@name Kratos Classes
///@{

/**
 * @class LineSearchContactStrategy
 * @ingroup ContactStructuralMechanicsApplication
 * @brief A strategy for solving contact problems derived from the line search strategy, which always takes the full Newton step.
 * @details This class is a specialization of the `LineSearchStrategy` class for contact problems. The step is not reduced: when the contact state changes the residual can increase temporarily, and reducing the step stalls the solution.
 * @tparam TSparseSpace The sparse linear algebra space.
 * @tparam TDenseSpace The dense linear algebra space.
 * @tparam TLinearSolver The linear solver used to solve the linear system.
 * @author Vicente Mataix Ferrandiz
 */
template<class TSparseSpace,
         class TDenseSpace, // = DenseSpace<double>,
         class TLinearSolver //= LinearSolver<TSparseSpace,TDenseSpace>
         >
class LineSearchContactStrategy :
    public LineSearchStrategy< TSparseSpace, TDenseSpace, TLinearSolver >
{
public:
    /// Pointer definition of LineSearchContactStrategy
    KRATOS_CLASS_POINTER_DEFINITION( LineSearchContactStrategy );

    /// The base convergence criteria class definition
    using TConvergenceCriteriaType = ConvergenceCriteria<TSparseSpace, TDenseSpace>;

    /// The solving strategy type
    using SolvingStrategyType = SolvingStrategy<TSparseSpace, TDenseSpace>;

    /// The base type for the strategy
    using StrategyBaseType = ImplicitSolvingStrategy<TSparseSpace, TDenseSpace, TLinearSolver>;

    /// The base type for the Newton-Raphson strategy
    using NRBaseType = ResidualBasedNewtonRaphsonStrategy<TSparseSpace, TDenseSpace, TLinearSolver>;

    /// The base type for the line search strategy
    using BaseType = LineSearchStrategy<TSparseSpace, TDenseSpace, TLinearSolver>;

    /// The current class type
    using ClassType = LineSearchContactStrategy<TSparseSpace, TDenseSpace, TLinearSolver>;

    /// The type of the builder and solver
    using TBuilderAndSolverType = typename BaseType::TBuilderAndSolverType;

    /// The data type
    using TDataType = typename BaseType::TDataType;

    /// The sparse space used
    using SparseSpaceType = TSparseSpace;

    /// The scheme type
    using TSchemeType = typename BaseType::TSchemeType;

    /// The array type for degrees of freedom
    using DofsArrayType = typename BaseType::DofsArrayType;

    /// The sparse matrix type
    using TSystemMatrixType = typename BaseType::TSystemMatrixType;

    /// The dense vector type
    using TSystemVectorType = typename BaseType::TSystemVectorType;

    /// The local system vector type
    using LocalSystemVectorType = typename BaseType::LocalSystemVectorType;

    /// The local system matrix type
    using LocalSystemMatrixType = typename BaseType::LocalSystemMatrixType;

    /// Pointer type for the system matrix
    using TSystemMatrixPointerType = typename BaseType::TSystemMatrixPointerType;

    /// Pointer type for the system vector
    using TSystemVectorPointerType = typename BaseType::TSystemVectorPointerType;

    /// Array type for nodes
    using NodesArrayType = typename ModelPart::NodesContainerType;

    /// Array type for conditions
    using ConditionsArrayType = typename ModelPart::ConditionsContainerType;

    /// Index type definition
    using IndexType = std::size_t;

    /**
     * @brief Default constructor
     */
    explicit LineSearchContactStrategy()
    {
    }

    /**
     * @brief Default constructor. (with parameters)
     * @param rModelPart The model part of the problem
     * @param ThisParameters The configuration parameters
     */
    explicit LineSearchContactStrategy(ModelPart& rModelPart, Parameters ThisParameters)
        : BaseType(rModelPart, BaseType::GetDefaultParameters())
    {
        // Validate and assign defaults
        ThisParameters = this->ValidateAndAssignParameters(ThisParameters, this->GetDefaultParameters());
        this->AssignSettings(ThisParameters);
    }

    /**
     * Default constructor
     * @param rModelPart: The model part of the problem
     * @param pScheme: The integration scheme
     * @param pNewLinearSolver: The linear solver employed
     * @param pNewConvergenceCriteria: The convergence criteria employed
     * @param MaxIterationNumber: The maximum number of iterations
     * @param CalculateReactions: The flag for the reaction calculation
     * @param ReformDofSetAtEachStep: The flag that allows to compute the modification of the DOF
     * @param MoveMeshFlag: The flag that allows to move the mesh
     */
    LineSearchContactStrategy(
        ModelPart& rModelPart,
        typename TSchemeType::Pointer pScheme,
        typename TLinearSolver::Pointer pNewLinearSolver,
        typename TConvergenceCriteriaType::Pointer pNewConvergenceCriteria,
        IndexType MaxIterations = 30,
        bool CalculateReactions = false,
        bool ReformDofSetAtEachStep = false,
        bool MoveMeshFlag = false,
        Parameters ThisParameters =  Parameters(R"({})")
    )
        : BaseType(rModelPart, pScheme, pNewLinearSolver, pNewConvergenceCriteria, MaxIterations, CalculateReactions, ReformDofSetAtEachStep, MoveMeshFlag)
    {
        KRATOS_TRY;

        Parameters default_parameters = this->GetDefaultParameters();

        ThisParameters.ValidateAndAssignDefaults(default_parameters);

        KRATOS_CATCH("");
    }

    /**
     * Default constructor
     * @param rModelPart: The model part of the problem
     * @param pScheme: The integration scheme
     * @param pNewLinearSolver: The linear solver employed
     * @param pNewConvergenceCriteria: The convergence criteria employed
     * @param MaxIterationNumber: The maximum number of iterations
     * @param CalculateReactions: The flag for the reaction calculation
     * @param ReformDofSetAtEachStep: The flag that allows to compute the modification of the DOF
     * @param MoveMeshFlag: The flag that allows to move the mesh
     */

    LineSearchContactStrategy(
        ModelPart& rModelPart,
        typename TSchemeType::Pointer pScheme,
        typename TLinearSolver::Pointer pNewLinearSolver,
        typename TConvergenceCriteriaType::Pointer pNewConvergenceCriteria,
        typename TBuilderAndSolverType::Pointer pNewBuilderAndSolver,
        IndexType MaxIterations = 30,
        bool CalculateReactions = false,
        bool ReformDofSetAtEachStep = false,
        bool MoveMeshFlag = false,
        Parameters ThisParameters =  Parameters(R"({})")
    )
        : BaseType(rModelPart, pScheme, pNewLinearSolver, pNewConvergenceCriteria, pNewBuilderAndSolver, MaxIterations, CalculateReactions, ReformDofSetAtEachStep, MoveMeshFlag )
    {
        KRATOS_TRY;

        Parameters default_parameters = this->GetDefaultParameters();

        ThisParameters.ValidateAndAssignDefaults(default_parameters);

        KRATOS_CATCH("");
    }

    /**
     * Destructor.
     */

    ~LineSearchContactStrategy() override
    = default;

    ///@}
    ///@name Operators
    ///@{

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief Create method
     * @param rModelPart The model part of the problem
     * @param ThisParameters The configuration parameters
     */
    typename SolvingStrategyType::Pointer Create(
        ModelPart& rModelPart,
        Parameters ThisParameters
        ) const override
    {
        return Kratos::make_shared<ClassType>(rModelPart, ThisParameters);
    }

    /**
     * @brief Operation to predict the solution
     * @details The frictional conditions save the mortar operators of the last converged configuration, this must be done before the prediction moves the mesh. Otherwise the slip is computed from the predicted configuration
     */
    void Predict() override
    {
        KRATOS_TRY

        ModelPart& r_model_part = StrategyBaseType::GetModelPart();
        if (r_model_part.Is(SLIP)) {
            BaseType::Initialize();
            EntitiesUtilities::InitializeSolutionStepEntities<Condition>(r_model_part.GetSubModelPart("ComputingContact"));
        }

        BaseType::Predict();

        KRATOS_CATCH("LineSearchContactStrategy::Predict")
    }

    /**
     * @brief This method returns the defaulr parameters in order to avoid code duplication
     * @return Returns the default parameters
     */
    Parameters GetDefaultParameters() const override
    {
        Parameters default_parameters = Parameters(R"(
        {
            "name" : "line_search_contact_strategy"
        })" );

        // Getting base class default parameters
        const Parameters base_default_parameters = BaseType::GetDefaultParameters();
        default_parameters.RecursivelyAddMissingParameters(base_default_parameters);
        return default_parameters;
    }

    /**
     * @brief Returns the name of the class as used in the settings (snake_case format)
     * @return The name of the class
     */
    static std::string Name()
    {
        return "line_search_contact_strategy";
    }

    ///@}
    ///@name Access
    ///@{

    ///@}
    ///@name Inquiry
    ///@{

    ///@}
    ///@name Input and output
    ///@{

    /// Turn back information as a string.
    std::string Info() const override
    {
        return "LineSearchContactStrategy";
    }

    /// Print information about this object.
    void PrintInfo(std::ostream& rOStream) const override
    {
        rOStream << Info();
    }

    /// Print object's data.
    void PrintData(std::ostream& rOStream) const override
    {
        rOStream << Info();
    }

    ///@}
    ///@name Friends
    ///@{

protected:

    ///@name Protected static Member Variables
    ///@{

    ///@}
    ///@name Protected member Variables
    ///@{

    ///@}
    ///@name Protected Operators
    ///@{

    ///@}
    ///@name Protected Operations
    ///@{

    /**
     * Performs all the required operations that should be done (for each step)
     * before solving the solution step.
     * A member variable should be used as a flag to make sure this function is called only once per step.
     */
    void InitializeSolutionStep() override
    {
        BaseType::InitializeSolutionStep();

        // TODO: Add something if necessary
    }

    /**
     * @brief Here the database is updated
     * @details The full Newton step is always taken. Reducing the step (one factor for the displacement and other for the LM) makes the convergence worse, because the residual can increase temporarily when the contact state changes.
     * @param A The LHS matrix
     * @param Dx The increment of the solution
     * @param b The RHS vector
     * @param MoveMesh The flag that allows to move the mesh
     */
    void UpdateDatabase(
        TSystemMatrixType& A,
        TSystemVectorType& Dx,
        TSystemVectorType& b,
        const bool MoveMesh
    ) override
    {
        NRBaseType::UpdateDatabase(A, Dx, b, MoveMesh);
    }

    /**
     * @brief This method assigns settings to member variables
     * @param ThisParameters Parameters that are assigned to the member variables
     */
    void AssignSettings(const Parameters ThisParameters) override
    {
        BaseType::AssignSettings(ThisParameters);
    }

    ///@}
    ///@name Protected  Access
    ///@{

    ///@}
    ///@name Protected Inquiry
    ///@{

    ///@}
    ///@name Protected LifeCycle
    ///@{
    ///@{

    /**
     * Copy constructor.
     */

    LineSearchContactStrategy(const LineSearchContactStrategy& Other)
    {
    };

private:

    ///@name Static Member Variables
    ///@{

    ///@}
    ///@name Member Variables
    ///@{

    ///@}
    ///@name Private Operators
    ///@{

    ///@}
    ///@name Private Operations
    ///@{

    ///@}
    ///@name Private  Access
    ///@{
    ///@}

    ///@}
    ///@name Serialization
    ///@{

    ///@name Private Inquiry
    ///@{
    ///@}
    ///@name Un accessible methods
    ///@{
    ///@}

}; /* Class LineSearchContactStrategy */
///@}
///@name Type Definitions
///@{
///@}
///@name Input and output
///@{
///@}
}  // namespace Kratos
