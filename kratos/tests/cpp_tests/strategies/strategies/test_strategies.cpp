//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:		 BSD License
//					 Kratos default license: kratos/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//                   Alejandro Cornejo
//

// System includes
#include <limits>

/* External includes */

/* Project includes */
#include "testing/testing.h"

/* Utility includes */
#include "includes/define.h"
#include "containers/model.h"
#include "includes/model_part.h"
#include "spaces/default_spaces.h"

/* Element include */
#include "tests/test_utilities/test_element.h"
#include "tests/test_utilities/test_constitutive_law.h"

// Linear solvers
#include "linear_solvers/reorderer.h"
#include "linear_solvers/direct_solver.h"
#include "linear_solvers/linear_solver.h"
#include "linear_solvers/skyline_lu_factorization_solver.h"

// The most basic scheme (static)
#include "solving_strategies/schemes/residualbased_incrementalupdate_static_scheme.h"

// The most extended criteria (residual criteria)
#include "solving_strategies/convergencecriterias/residual_criteria.h"
#include "solving_strategies/convergencecriterias/displacement_criteria.h"

// The most builder and solver (the block builder and solver)
#include "solving_strategies/builder_and_solvers/residualbased_block_builder_and_solver.h"

// The strategies to test
#include "solving_strategies/strategies/residualbased_linear_strategy.h"
#include "solving_strategies/strategies/residualbased_newton_raphson_strategy.h"
#include "solving_strategies/strategies/line_search_strategy.h"
#include "solving_strategies/strategies/arc_length_strategy.h"

namespace Kratos
{
    namespace Testing
    {
        /// Tests
        // NOTE: The strategies test many things simulataneously
        // TODO: Create test for the other components
        typedef Node NodeType;
        typedef Geometry<NodeType> GeometryType;
        typedef TDefaultSparseSpace<double> SparseSpaceType;
        typedef TDefaultDenseSpace<double> LocalSpaceType;

        // The direct solver
        typedef Reorderer<SparseSpaceType,  LocalSpaceType > ReordererType;
        typedef DirectSolver<SparseSpaceType,  LocalSpaceType, ReordererType > DirectSolverType;
        typedef LinearSolver<SparseSpaceType,LocalSpaceType> LinearSolverType;
        typedef SkylineLUFactorizationSolver<SparseSpaceType,  LocalSpaceType, ReordererType > SkylineLUFactorizationSolverType;

        // The convergence criteria type
        typedef ConvergenceCriteria< SparseSpaceType, LocalSpaceType > ConvergenceCriteriaType;
        typedef ResidualCriteria< SparseSpaceType, LocalSpaceType > ResidualCriteriaType;

        // The builder ans solver type
        typedef BuilderAndSolver< SparseSpaceType, LocalSpaceType, LinearSolverType > BuilderAndSolverType;
        typedef ResidualBasedBlockBuilderAndSolver< SparseSpaceType, LocalSpaceType, LinearSolverType > ResidualBasedBlockBuilderAndSolverType;

        // The time scheme
        typedef Scheme< SparseSpaceType, LocalSpaceType >  SchemeType;
        typedef ResidualBasedIncrementalUpdateStaticScheme< SparseSpaceType, LocalSpaceType> ResidualBasedIncrementalUpdateStaticSchemeType;

        // The strategies
        typedef ImplicitSolvingStrategy<SparseSpaceType, LocalSpaceType, LinearSolverType> SolvingStrategyType;
        typedef ResidualBasedLinearStrategy< SparseSpaceType, LocalSpaceType, LinearSolverType > ResidualBasedLinearStrategyType;
        typedef ResidualBasedNewtonRaphsonStrategy< SparseSpaceType, LocalSpaceType, LinearSolverType > ResidualBasedNewtonRaphsonStrategyType;
        typedef ArcLengthStrategy< SparseSpaceType, LocalSpaceType, LinearSolverType > ArcLengthStrategyType;
        typedef LineSearchStrategy< SparseSpaceType, LocalSpaceType, LinearSolverType >LineSearchStrategyType;

        // Dof arrays
        typedef ModelPart::DofsArrayType DofsArrayType;
        typedef TestElement::ResidualType ResidualType;

        static inline DofsArrayType BasicTestStrategyDisplacement(
            ModelPart& ModelPart,
            const ResidualType ThisResidualType
            )
        {
            ModelPart.SetBufferSize(3);

            ModelPart.AddNodalSolutionStepVariable(DISPLACEMENT);
            ModelPart.AddNodalSolutionStepVariable(REACTION);
            ModelPart.AddNodalSolutionStepVariable(VELOCITY);
            ModelPart.AddNodalSolutionStepVariable(ACCELERATION);

            Properties::Pointer p_prop = ModelPart.CreateNewProperties(0);
            TestConstitutiveLaw r_clone_cl = TestConstitutiveLaw();
            p_prop->SetValue(CONSTITUTIVE_LAW, r_clone_cl.Clone());

            NodeType::Pointer pnode = ModelPart.CreateNewNode(1, 0.0, 0.0, 0.0);
            std::vector<NodeType::Pointer> geom(1);
            geom[0] = pnode;
            GeometryType::Pointer pgeom = Kratos::make_shared<GeometryType>(PointerVector<NodeType>{geom});
            Element::Pointer pelem = Kratos::make_intrusive<TestElement>(1, pgeom, p_prop, ThisResidualType);
            ModelPart.AddElement(pelem);

            pnode->AddDof(DISPLACEMENT_X, REACTION_X);
            pnode->AddDof(DISPLACEMENT_Y, REACTION_Y);
            pnode->AddDof(DISPLACEMENT_Z, REACTION_Z);

            std::vector< Dof<double>::Pointer > DoF;
            DoF.reserve(3);
            DoF.push_back(pnode->pGetDof(DISPLACEMENT_X));
            DoF.push_back(pnode->pGetDof(DISPLACEMENT_Y));
            DoF.push_back(pnode->pGetDof(DISPLACEMENT_Z));

            // Set initial solution
            (pnode->FastGetSolutionStepValue(DISPLACEMENT)).clear();
            (pnode->FastGetSolutionStepValue(DISPLACEMENT, 1)).clear();
            (pnode->FastGetSolutionStepValue(DISPLACEMENT, 2)).clear();

            DofsArrayType Doftemp;
            Doftemp.reserve(DoF.size());
            for (auto it= DoF.begin(); it!= DoF.end(); it++)
                Doftemp.push_back( *it );

            Doftemp.Sort();

            return Doftemp;
        }

        /**
         * Checks if the Linear strategy performs correctly the resolution of the system
         */

        KRATOS_TEST_CASE_IN_SUITE(DisplacementLinearStrategy, KratosCoreFastSuite)
        {
            Model current_model;

            constexpr double tolerance = 1e-6;

            ModelPart& model_part = current_model.CreateModelPart("Main");

            SchemeType::Pointer pscheme = SchemeType::Pointer( new ResidualBasedIncrementalUpdateStaticSchemeType() );
            LinearSolverType::Pointer psolver = LinearSolverType::Pointer( new SkylineLUFactorizationSolverType() );
            BuilderAndSolverType::Pointer pbuildandsolve = BuilderAndSolverType::Pointer( new ResidualBasedBlockBuilderAndSolverType(psolver) );

            SolvingStrategyType::Pointer pstrategy = SolvingStrategyType::Pointer( new ResidualBasedLinearStrategyType(model_part, pscheme, pbuildandsolve, true));

            DofsArrayType Doftemp = BasicTestStrategyDisplacement(model_part, ResidualType::LINEAR);

            NodeType::Pointer pnode = model_part.pGetNode(1);

            double time = 0.0;
            const double delta_time = 1.0e-4;
            const unsigned int number_iterations = 1;
            for (unsigned int iter = 0; iter < number_iterations; ++iter) {
                time += delta_time;

                model_part.CloneTimeStep(time);

                pstrategy->SetEchoLevel(0);
                pstrategy->Solve();

                for (auto it= Doftemp.begin(); it!= Doftemp.end(); it++) {
                    KRATOS_EXPECT_LE(std::abs(it->GetSolutionStepValue() - 1.0), tolerance);
                    KRATOS_EXPECT_LE(std::abs(it->GetSolutionStepReactionValue()), tolerance);
                }
            }
        }

        /**
         * Checks if the Newton Rapshon strategy performs correctly the resolution of the system
         */

        KRATOS_TEST_CASE_IN_SUITE(DisplacementNRStrategy, KratosCoreFastSuite)
        {
            Model current_model;

            constexpr double tolerance = 1e-6;

            ModelPart& model_part = current_model.CreateModelPart("Main");

            SchemeType::Pointer pscheme = SchemeType::Pointer( new ResidualBasedIncrementalUpdateStaticSchemeType() );
            LinearSolverType::Pointer psolver = LinearSolverType::Pointer( new SkylineLUFactorizationSolverType() );
            ConvergenceCriteriaType::Pointer pcriteria = ConvergenceCriteriaType::Pointer( new ResidualCriteriaType(1.0e-4, 1.0e-9) );
            BuilderAndSolverType::Pointer pbuildandsolve = BuilderAndSolverType::Pointer( new ResidualBasedBlockBuilderAndSolverType(psolver) );

            SolvingStrategyType::Pointer pstrategy = SolvingStrategyType::Pointer( new ResidualBasedNewtonRaphsonStrategyType(model_part, pscheme, pcriteria, pbuildandsolve, 10, true));

            DofsArrayType Doftemp = BasicTestStrategyDisplacement(model_part, ResidualType::NON_LINEAR);

            NodeType::Pointer pnode = model_part.pGetNode(1);

            double time = 0.0;
            const double delta_time = 1.0e-4;
            const unsigned int number_iterations = 1;
            for (unsigned int iter = 0; iter < number_iterations; ++iter) {
                time += delta_time;

                model_part.CloneTimeStep(time);

                array_1d<double, 3> init_vector;
                init_vector[0] = 0.5;
                init_vector[1] = 0.5;
                init_vector[2] = 0.5;
                pnode->FastGetSolutionStepValue(DISPLACEMENT) = init_vector;

                pcriteria->SetEchoLevel(0);
                pstrategy->SetEchoLevel(0);
                pstrategy->Solve();

                for (auto it= Doftemp.begin(); it!= Doftemp.end(); it++) {
                    KRATOS_EXPECT_LE(std::abs(it->GetSolutionStepValue() - 1.0), tolerance);
                    KRATOS_EXPECT_LE(std::abs(it->GetSolutionStepReactionValue()), tolerance);
                }
            }
        }


        /**
         * Checks if the Nonconvereged solutions of the Newton Rapshon strategy performs correctly
         */
        KRATOS_TEST_CASE_IN_SUITE(NonconvergedSolutionsNRStrategy, KratosCoreFastSuite)
        {
            Model current_model;

            constexpr double tolerance_residual_criteria = 1e-15;  // with this tolerance, I expect the strategy to reach the maximum number of iterations, i.e. 10


            ModelPart& model_part = current_model.CreateModelPart("Main");

            SchemeType::Pointer pscheme = SchemeType::Pointer( new ResidualBasedIncrementalUpdateStaticSchemeType() );
            LinearSolverType::Pointer psolver = LinearSolverType::Pointer( new SkylineLUFactorizationSolverType() );
            ConvergenceCriteriaType::Pointer pcriteria = ConvergenceCriteriaType::Pointer( new ResidualCriteriaType(tolerance_residual_criteria, tolerance_residual_criteria) );
            BuilderAndSolverType::Pointer pbuildandsolve = BuilderAndSolverType::Pointer( new ResidualBasedBlockBuilderAndSolverType(psolver) );

            ResidualBasedNewtonRaphsonStrategyType::Pointer pstrategy = ResidualBasedNewtonRaphsonStrategyType::Pointer( new ResidualBasedNewtonRaphsonStrategyType(model_part, pscheme, pcriteria, pbuildandsolve, 10, true));

            DofsArrayType Doftemp = BasicTestStrategyDisplacement(model_part, ResidualType::NON_LINEAR);

            NodeType::Pointer pnode = model_part.pGetNode(1);

            double time = 0.0;
            const double delta_time = 1.0e-4;
            const unsigned int number_iterations = 1;

            pstrategy-> SetUpNonconvergedSolutionsFlag(true);

            for (unsigned int iter = 0; iter < number_iterations; ++iter) {
                time += delta_time;

                model_part.CloneTimeStep(time);

                array_1d<double, 3> init_vector;
                init_vector[0] = 0.5;
                init_vector[1] = 0.5;
                init_vector[2] = 0.5;
                pnode->FastGetSolutionStepValue(DISPLACEMENT) = init_vector;

                pcriteria->SetEchoLevel(0);
                pstrategy->SetEchoLevel(0);
                pstrategy->Solve();

                auto [NonconveregedSolutionsMatrix,Dofs]= pstrategy->GetNonconvergedSolutions();

                unsigned int expected_rows = Dofs.size();
                unsigned int expected_cols = model_part.GetProcessInfo()[NL_ITERATION_NUMBER] + 1; //+1 because zeroth is included

                KRATOS_CHECK_EQUAL(NonconveregedSolutionsMatrix.size1(), expected_rows);
                KRATOS_CHECK_EQUAL(NonconveregedSolutionsMatrix.size2(), expected_cols);


            }
        }


        KRATOS_TEST_CASE_IN_SUITE(LineSearchStrategy, KratosCoreFastSuite)
        {
            Model current_model;

            constexpr double tolerance = 1e-6;

            ModelPart& model_part = current_model.CreateModelPart("Main");

            SchemeType::Pointer pscheme = SchemeType::Pointer( new ResidualBasedIncrementalUpdateStaticSchemeType() );
            LinearSolverType::Pointer psolver = LinearSolverType::Pointer( new SkylineLUFactorizationSolverType() );
            ConvergenceCriteriaType::Pointer pcriteria = ConvergenceCriteriaType::Pointer( new ResidualCriteriaType(1.0e-4, 1.0e-9) );
            BuilderAndSolverType::Pointer pbuildandsolve = BuilderAndSolverType::Pointer( new ResidualBasedBlockBuilderAndSolverType(psolver) );
            Parameters settings(R"({
                "max_iteration"              : 10,
                "compute_reactions"        : true,
                "max_line_search_iterations" : 5,
                "first_alpha_value"          : 0.5,
                "second_alpha_value"         : 1.0,
                "min_alpha"                  : 0.1,
                "max_alpha"                  : 2.0,
                "line_search_tolerance"      : 0.5
            })");

            SolvingStrategyType::Pointer pstrategy = SolvingStrategyType::Pointer( new LineSearchStrategyType(model_part, pscheme, pcriteria, pbuildandsolve, settings));

            DofsArrayType Doftemp = BasicTestStrategyDisplacement(model_part, ResidualType::NON_LINEAR);

            NodeType::Pointer pnode = model_part.pGetNode(1);

            double time = 0.0;
            const double delta_time = 1.0e-4;
            const unsigned int number_iterations = 1;
            for (unsigned int iter = 0; iter < number_iterations; ++iter) {
                time += delta_time;

                model_part.CloneTimeStep(time);

                array_1d<double, 3> init_vector;
                init_vector[0] = 0.5;
                init_vector[1] = 0.5;
                init_vector[2] = 0.5;
                pnode->FastGetSolutionStepValue(DISPLACEMENT) = init_vector;

                pcriteria->SetEchoLevel(0);
                pstrategy->SetEchoLevel(0);
                pstrategy->Solve();

                for (auto it= Doftemp.begin(); it!= Doftemp.end(); it++) {
                    KRATOS_EXPECT_LE(std::abs(it->GetSolutionStepValue() - 1.0), tolerance);
                    KRATOS_EXPECT_LE(std::abs(it->GetSolutionStepReactionValue()), tolerance);
                }
            }
        }

        /**
         * Checks if the Newton Rapshon strategy performs correctly the resolution of the system
         */

        KRATOS_TEST_CASE_IN_SUITE(DisplacementArcLengthStrategy, KratosCoreFastSuite)
        {
            Model current_model;

            constexpr double tolerance = 1e-6;

            ModelPart& model_part = current_model.CreateModelPart("Main");

            SchemeType::Pointer pscheme = SchemeType::Pointer( new ResidualBasedIncrementalUpdateStaticSchemeType() );
            LinearSolverType::Pointer psolver = LinearSolverType::Pointer( new SkylineLUFactorizationSolverType() );
            ConvergenceCriteriaType::Pointer pcriteria = ConvergenceCriteriaType::Pointer( new ResidualCriteriaType(1.0e-4, 1.0e-9) );
            BuilderAndSolverType::Pointer pbuildandsolve = BuilderAndSolverType::Pointer( new ResidualBasedBlockBuilderAndSolverType(psolver) );
            Parameters settings(R"({

                "max_iteration"            : 30,
                "compute_reactions"        : true,
                "reform_dofs_at_each_step" : true,
                "move_mesh_flag"           : true,
                "desired_iterations"       : 4,
                "max_radius_factor"        : 10.0,
                "min_radius_factor"        : 0.1,
                "loads_sub_model_part_list": [],
                "loads_variable_list"      : []
            })");

            SolvingStrategyType::Pointer pstrategy = SolvingStrategyType::Pointer( new ArcLengthStrategyType(model_part, pscheme, pcriteria, pbuildandsolve, settings));

            DofsArrayType Doftemp = BasicTestStrategyDisplacement(model_part, ResidualType::NON_LINEAR);

            NodeType::Pointer pnode = model_part.pGetNode(1);

            double time = 0.0;
            const double delta_time = 1.0e-4;
            const unsigned int number_iterations = 1;
            for (unsigned int iter = 0; iter < number_iterations; ++iter) {
                time += delta_time;

                model_part.CloneTimeStep(time);

                array_1d<double, 3> init_vector;
                init_vector[0] = 0.5;
                init_vector[1] = 0.5;
                init_vector[2] = 0.5;
                pnode->FastGetSolutionStepValue(DISPLACEMENT) = init_vector;

                pcriteria->SetEchoLevel(0);
                pstrategy->SetEchoLevel(0);
                pstrategy->Solve();

                for (auto it= Doftemp.begin(); it!= Doftemp.end(); it++) {
                    KRATOS_EXPECT_LE(std::abs(it->GetSolutionStepValue() - 1.25), tolerance);
                }
            }
        }

        /**
         * @brief Element with one DoF and the internal force u^3 - 3 u^2 + 2 u, as a shallow truss
         * @details The load has a maximum at u = 1 - 1/sqrt(3) and a minimum at u = 1 + 1/sqrt(3)
         */
        class SnapThroughTestElement
            : public Element
        {
        public:
            SnapThroughTestElement(IndexType NewId, GeometryType::Pointer pGeometry) : Element(NewId, pGeometry) {}

            static double InternalForce(const double U)
            {
                return U * (U - 1.0) * (U - 2.0);
            }

            void EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rCurrentProcessInfo) const override
            {
                rResult.assign(1, GetGeometry()[0].GetDof(DISPLACEMENT_X).EquationId());
            }

            void GetDofList(DofsVectorType& rElementalDofList, const ProcessInfo& rCurrentProcessInfo) const override
            {
                rElementalDofList.assign(1, GetGeometry()[0].pGetDof(DISPLACEMENT_X));
            }

            void CalculateLocalSystem(MatrixType& rLeftHandSideMatrix, VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) override
            {
                CalculateLeftHandSide(rLeftHandSideMatrix, rCurrentProcessInfo);
                CalculateRightHandSide(rRightHandSideVector, rCurrentProcessInfo);
            }

            void CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo) override
            {
                const double u = GetGeometry()[0].FastGetSolutionStepValue(DISPLACEMENT_X);
                rLeftHandSideMatrix.resize(1, 1, false);
                rLeftHandSideMatrix(0, 0) = 3.0 * u * u - 6.0 * u + 2.0;
            }

            void CalculateRightHandSide(VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) override
            {
                const auto& r_node = GetGeometry()[0];
                rRightHandSideVector.resize(1, false);
                rRightHandSideVector[0] = r_node.FastGetSolutionStepValue(PRESSURE) - InternalForce(r_node.FastGetSolutionStepValue(DISPLACEMENT_X));
            }
        };

        void TestArcLengthStrategyLimitPoints(ConvergenceCriteriaType::Pointer pCriteria, const bool ReformDofsAtEachStep)
        {
            Model current_model;
            ModelPart& r_model_part = current_model.CreateModelPart("Main", 2);
            r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
            r_model_part.AddNodalSolutionStepVariable(REACTION);
            r_model_part.AddNodalSolutionStepVariable(PRESSURE); // The load

            auto p_node = r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
            p_node->AddDof(DISPLACEMENT_X, REACTION_X);
            auto p_geometry = Kratos::make_shared<GeometryType>(PointerVector<NodeType>{std::vector<NodeType::Pointer>{p_node}});
            r_model_part.AddElement(Kratos::make_intrusive<SnapThroughTestElement>(1, p_geometry));
            r_model_part.CreateSubModelPart("Load").AddNode(p_node);

            // The initial stiffness is 2, so the first increment of displacement is 0.06
            p_node->FastGetSolutionStepValue(PRESSURE) = 0.12;

            Parameters settings(R"({
                "max_iteration"            : 10,
                "compute_reactions"        : false,
                "reform_dofs_at_each_step" : false,
                "move_mesh_flag"           : false,
                "desired_iterations"       : 4,
                "max_radius_factor"        : 1.0,
                "min_radius_factor"        : 1.0,
                "loads_sub_model_part_list": ["Load"],
                "loads_variable_list"      : ["PRESSURE"]
            })");

            settings["reform_dofs_at_each_step"].SetBool(ReformDofsAtEachStep);

            auto p_solver = Kratos::make_shared<SkylineLUFactorizationSolverType>();
            auto p_scheme = Kratos::make_shared<ResidualBasedIncrementalUpdateStaticSchemeType>();
            auto p_builder_and_solver = Kratos::make_shared<ResidualBasedBlockBuilderAndSolverType>(p_solver);
            ArcLengthStrategyType strategy(r_model_part, p_scheme, pCriteria, p_builder_and_solver, settings);
            pCriteria->SetEchoLevel(0);
            strategy.SetEchoLevel(0);
            strategy.Initialize();

            // The radius is constant, so the displacement advances 0.06 in each step
            const std::size_t number_of_steps = 40;
            for (std::size_t step = 1; step <= number_of_steps; ++step) {
                r_model_part.CloneTimeStep(static_cast<double>(step));
                strategy.InitializeSolutionStep();
                strategy.Predict();
                KRATOS_EXPECT_TRUE(strategy.SolveSolutionStep());
                strategy.FinalizeSolutionStep();

                const double expected_displacement = 0.06 * step;
                KRATOS_EXPECT_NEAR(p_node->FastGetSolutionStepValue(DISPLACEMENT_X), expected_displacement, 1.0e-8);
                KRATOS_EXPECT_NEAR(p_node->FastGetSolutionStepValue(PRESSURE), SnapThroughTestElement::InternalForce(expected_displacement), 1.0e-8);
            }
        }

        /**
         * Checks that the arc-length strategy follows the path through the limit points
         */
        KRATOS_TEST_CASE_IN_SUITE(ArcLengthStrategyLimitPoints, KratosCoreFastSuite)
        {
            for (const bool reform_dofs_at_each_step : {false, true}) {
                TestArcLengthStrategyLimitPoints(Kratos::make_shared<DisplacementCriteria<SparseSpaceType, LocalSpaceType>>(1.0e-10, 1.0e-10), reform_dofs_at_each_step);
                TestArcLengthStrategyLimitPoints(Kratos::make_shared<ResidualCriteriaType>(1.0e-10, 1.0e-10), reform_dofs_at_each_step);
            }
        }

        /**
         * @brief The same element with a load that grows with the displacement, as a pressure on a surface that is stretched
         */
        class FollowerLoadTestElement
            : public SnapThroughTestElement
        {
        public:
            using SnapThroughTestElement::SnapThroughTestElement;

            static double LoadedArea(const double U)
            {
                return (1.0 + U) * (1.0 + U);
            }

            void CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo) override
            {
                const auto& r_node = GetGeometry()[0];
                SnapThroughTestElement::CalculateLeftHandSide(rLeftHandSideMatrix, rCurrentProcessInfo);
                rLeftHandSideMatrix(0, 0) -= 2.0 * (1.0 + r_node.FastGetSolutionStepValue(DISPLACEMENT_X)) * r_node.FastGetSolutionStepValue(PRESSURE);
            }

            void CalculateRightHandSide(VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) override
            {
                const auto& r_node = GetGeometry()[0];
                const double u = r_node.FastGetSolutionStepValue(DISPLACEMENT_X);
                rRightHandSideVector.resize(1, false);
                // The last term is a constant load that the strategy does not scale
                rRightHandSideVector[0] = LoadedArea(u) * r_node.FastGetSolutionStepValue(PRESSURE) - InternalForce(u) + r_node.GetValue(PRESSURE);
            }
        };

        /**
         * Checks that the arc-length strategy uses the load of the deformed configuration. The load can be set again in each step, as the processes do
         */
        KRATOS_TEST_CASE_IN_SUITE(ArcLengthStrategyFollowerLoad, KratosCoreFastSuite)
        {
            for (const bool set_load_at_each_step : {false, true}) {
                for (const double constant_load : {0.0, 0.01}) {
                    Model current_model;
                    ModelPart& r_model_part = current_model.CreateModelPart("Main", 2);
                    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
                    r_model_part.AddNodalSolutionStepVariable(REACTION);
                    r_model_part.AddNodalSolutionStepVariable(PRESSURE);

                    auto p_node = r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
                    p_node->AddDof(DISPLACEMENT_X, REACTION_X);
                    auto p_geometry = Kratos::make_shared<GeometryType>(PointerVector<NodeType>{std::vector<NodeType::Pointer>{p_node}});
                    r_model_part.AddElement(Kratos::make_intrusive<FollowerLoadTestElement>(1, p_geometry));
                    r_model_part.CreateSubModelPart("Load").AddNode(p_node);
                    p_node->SetValue(PRESSURE, constant_load);

                    const double reference_load = 0.12;
                    p_node->FastGetSolutionStepValue(PRESSURE) = reference_load;

                    Parameters settings(R"({
                        "max_iteration"            : 10,
                        "compute_reactions"        : false,
                        "reform_dofs_at_each_step" : false,
                        "move_mesh_flag"           : false,
                        "desired_iterations"       : 4,
                        "max_radius_factor"        : 1.0,
                        "min_radius_factor"        : 1.0,
                        "loads_sub_model_part_list": ["Load"],
                        "loads_variable_list"      : ["PRESSURE"]
                    })");

                    auto p_criteria = Kratos::make_shared<ResidualCriteriaType>(1.0e-10, 1.0e-10);
                    auto p_scheme = Kratos::make_shared<ResidualBasedIncrementalUpdateStaticSchemeType>();
                    auto p_builder_and_solver = Kratos::make_shared<ResidualBasedBlockBuilderAndSolverType>(Kratos::make_shared<SkylineLUFactorizationSolverType>());
                    ArcLengthStrategyType strategy(r_model_part, p_scheme, p_criteria, p_builder_and_solver, settings);
                    p_criteria->SetEchoLevel(0);
                    strategy.SetEchoLevel(0);
                    strategy.Initialize();

                    // The loaded area grows up to 11.6 times
                    const std::size_t number_of_steps = 40;
                    double old_displacement = 0.0;
                    for (std::size_t step = 1; step <= number_of_steps; ++step) {
                        r_model_part.CloneTimeStep(static_cast<double>(step));
                        if (set_load_at_each_step) {
                            p_node->FastGetSolutionStepValue(PRESSURE) = reference_load;
                        }
                        strategy.InitializeSolutionStep();
                        strategy.Predict();
                        KRATOS_EXPECT_TRUE(strategy.SolveSolutionStep());
                        strategy.FinalizeSolutionStep();
                        KRATOS_EXPECT_LE(r_model_part.GetProcessInfo()[NL_ITERATION_NUMBER], 3);

                        const double u = p_node->FastGetSolutionStepValue(DISPLACEMENT_X);
                        KRATOS_EXPECT_GT(u, old_displacement);
                        KRATOS_EXPECT_NEAR(p_node->FastGetSolutionStepValue(PRESSURE), (SnapThroughTestElement::InternalForce(u) - constant_load) / FollowerLoadTestElement::LoadedArea(u), 1.0e-8);
                        old_displacement = u;
                    }
                    KRATOS_EXPECT_GT(old_displacement, 2.0);
                }
            }
        }

    } // namespace Testing
}  // namespace Kratos.

