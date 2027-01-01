//  KRATOS  _____     _ _ _
//         |_   _| __(_) (_)_ __   ___  ___
//           | || '__| | | | '_ \ / _ \/ __|
//           | || |  | | | | | | | (_) \__
//           |_||_|  |_|_|_|_| |_|\___/|___/ APPLICATION
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

// Project includes
#include "containers/model.h"
#include "mpi/includes/mpi_data_communicator.h"
#include "mpi/utilities/model_part_communicator_utilities.h"
#include "mpi/utilities/parallel_fill_communicator.h"
#include "testing/testing.h"
#include "trilinos_space_experimental.h"
#include "custom_utilities/trilinos_mvqn_recursive_convergence_accelerator.hpp"
#include "custom_utilities/trilinos_partitioned_fsi_utilities.h"
#include "../FSIApplication/custom_utilities/aitken_convergence_accelerator.hpp"
#include "tests/cpp_tests/trilinos_fast_suite.h"

namespace Kratos::Testing
{

using TrilinosSparseSpaceType = TrilinosSpaceExperimental<Tpetra::FECrsMatrix<>, Tpetra::FEMultiVector<>>;
using TrilinosLocalSpaceType = UblasSpace<double, Matrix, Vector>;
using CommunicatorType = TrilinosSparseSpaceType::CommunicatorType;
using FSIUtilitiesType = TrilinosPartitionedFSIUtilities<TrilinosSparseSpaceType, array_1d<double, 3>, 2>;

namespace
{

/// Creates a model part in which each rank owns two nodes, and has as ghost the first one of the next rank
ModelPart& CreateInterfaceModelPart(Model& rModel, const DataCommunicator& rComm)
{
    ModelPart& r_model_part = rModel.CreateModelPart("Interface");
    r_model_part.AddNodalSolutionStepVariable(PARTITION_INDEX);
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.AddNodalSolutionStepVariable(VELOCITY);
    ModelPartCommunicatorUtilities::SetMPICommunicator(r_model_part, rComm);

    const int rank = rComm.Rank();
    const int size = rComm.Size();
    const int num_nodes = size > 1 ? 3 : 2;
    for (int i = 0; i < num_nodes; ++i) {
        const int id = (2 * rank + i) % (2 * size) + 1;
        auto p_node = r_model_part.CreateNewNode(id, id, 0.0, 0.0);
        p_node->FastGetSolutionStepValue(PARTITION_INDEX) = (id - 1) / 2;
        p_node->FastGetSolutionStepValue(DISPLACEMENT_X) = id;
        p_node->FastGetSolutionStepValue(DISPLACEMENT_Y) = -2.0 * id;
    }
    ParallelFillCommunicator(r_model_part, rComm).Execute();

    return r_model_part;
}

/**
 * @brief Looks for the vector of ones, which is the solution of the fixed point problem with residual r_i = a_i * (1 - x_i)
 * @return The number of iterations that are needed
 */
std::size_t SolveFixedPointProblem(
    ConvergenceAccelerator<TrilinosSparseSpaceType, TrilinosLocalSpaceType>& rAccelerator,
    TrilinosSparseSpaceType::VectorType& rX,
    const std::vector<double>& rCoefficients
    )
{
    auto p_residual = TrilinosSparseSpaceType::CreateVectorCopy(rX);
    TrilinosSparseSpaceType::SetToZero(rX);

    const std::size_t max_iterations = 20;
    const std::size_t local_size = rX.getLocalLength();
    rAccelerator.InitializeSolutionStep();
    for (std::size_t iteration = 1; iteration <= max_iterations; ++iteration) {
        rAccelerator.InitializeNonLinearIteration();
        for (std::size_t i = 0; i < local_size; ++i) {
            const double value = rCoefficients[i % rCoefficients.size()] * (1.0 - rX.getData(0)[i]);
            TrilinosSparseSpaceType::SetLocalVecNoAssemble(*p_residual, i, value);
        }
        if (TrilinosSparseSpaceType::TwoNorm(*p_residual) < 1.0e-10) {
            rAccelerator.FinalizeSolutionStep();
            return iteration;
        }
        rAccelerator.UpdateSolution(*p_residual, rX);
        rAccelerator.FinalizeNonLinearIteration();
    }
    return max_iterations + 1;
}

} // namespace

KRATOS_TEST_CASE_IN_SUITE(TrilinosExperimentalPartitionedFSIUtilities, KratosTrilinosApplicationMPITestSuite)
{
    const auto& r_comm = Testing::GetDefaultDataCommunicator();
    Model model;
    ModelPart& r_model_part = CreateInterfaceModelPart(model, r_comm);

    CommunicatorType trilinos_comm(MPIDataCommunicator::GetMPICommunicator(r_comm));
    FSIUtilitiesType fsi_utilities(trilinos_comm);

    auto p_vector = fsi_utilities.SetUpInterfaceVector(r_model_part);
    KRATOS_EXPECT_EQ(TrilinosSparseSpaceType::Size(*p_vector), static_cast<std::size_t>(4 * r_comm.Size()));
    KRATOS_EXPECT_NEAR(TrilinosSparseSpaceType::TwoNorm(*p_vector), 0.0, 1.0e-12);

    // From the nodes to the vector, and back to the nodes (included the ghost ones)
    fsi_utilities.InitializeInterfaceVector(r_model_part, DISPLACEMENT, *p_vector);
    double squared_norm = 0.0;
    for (int id = 1; id <= 2 * r_comm.Size(); ++id) {
        squared_norm += 5.0 * id * id;
    }
    KRATOS_EXPECT_NEAR(TrilinosSparseSpaceType::TwoNorm(*p_vector), std::sqrt(squared_norm), 1.0e-10);

    TrilinosSparseSpaceType::InplaceMult(*p_vector, 2.0);
    fsi_utilities.UpdateInterfaceValues(r_model_part, VELOCITY, *p_vector);
    for (const auto& r_node : r_model_part.Nodes()) {
        KRATOS_EXPECT_NEAR(r_node.FastGetSolutionStepValue(VELOCITY_X), 2.0 * r_node.Id(), 1.0e-12);
        KRATOS_EXPECT_NEAR(r_node.FastGetSolutionStepValue(VELOCITY_Y), -4.0 * r_node.Id(), 1.0e-12);
    }
}

KRATOS_TEST_CASE_IN_SUITE(TrilinosExperimentalAitkenConvergenceAccelerator, KratosTrilinosApplicationMPITestSuite)
{
    const auto& r_comm = Testing::GetDefaultDataCommunicator();
    Model model;
    ModelPart& r_model_part = CreateInterfaceModelPart(model, r_comm);

    CommunicatorType trilinos_comm(MPIDataCommunicator::GetMPICommunicator(r_comm));
    auto p_x = FSIUtilitiesType(trilinos_comm).SetUpInterfaceVector(r_model_part);

    // The relaxation is exact after the first iteration, as all the coefficients are the same
    AitkenConvergenceAccelerator<TrilinosSparseSpaceType, TrilinosLocalSpaceType> accelerator(0.5);
    accelerator.Initialize();
    KRATOS_EXPECT_EQ(SolveFixedPointProblem(accelerator, *p_x, {0.3}), 3);
    KRATOS_EXPECT_NEAR(TrilinosSparseSpaceType::TwoNorm(*p_x), std::sqrt(4.0 * r_comm.Size()), 1.0e-9);
}

KRATOS_TEST_CASE_IN_SUITE(TrilinosExperimentalMVQNRecursiveConvergenceAccelerator, KratosTrilinosApplicationMPITestSuite)
{
    const auto& r_comm = Testing::GetDefaultDataCommunicator();
    Model model;
    ModelPart& r_model_part = CreateInterfaceModelPart(model, r_comm);

    CommunicatorType trilinos_comm(MPIDataCommunicator::GetMPICommunicator(r_comm));
    auto p_x = FSIUtilitiesType(trilinos_comm).SetUpInterfaceVector(r_model_part);

    // The quasi-Newton method needs as many observations as different coefficients, in addition to the first and last iterations
    TrilinosMVQNRecursiveJacobianConvergenceAccelerator<TrilinosSparseSpaceType, TrilinosLocalSpaceType> accelerator(
        r_model_part, trilinos_comm, Parameters(R"({"solver_type" : "MVQN_recursive", "w_0" : 0.825})"));
    accelerator.Initialize();
    KRATOS_EXPECT_LE(SolveFixedPointProblem(accelerator, *p_x, {0.3, 2.0}), 5);
    KRATOS_EXPECT_NEAR(TrilinosSparseSpaceType::TwoNorm(*p_x), std::sqrt(4.0 * r_comm.Size()), 1.0e-9);

    // The Jacobian of the previous step is exact, hence the second step needs only an additional iteration
    KRATOS_EXPECT_LE(SolveFixedPointProblem(accelerator, *p_x, {0.3, 2.0}), 4);
    KRATOS_EXPECT_NEAR(TrilinosSparseSpaceType::TwoNorm(*p_x), std::sqrt(4.0 * r_comm.Size()), 1.0e-9);
}

} // namespace Kratos::Testing
