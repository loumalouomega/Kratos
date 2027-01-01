// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//  Main authors:    Kratos Team
//

// System includes
#include <cmath>
#include <numeric>

// Project includes
#include "containers/model.h"
#include "structural_mechanics_fast_suite.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos::Testing
{
namespace FollowerLoadTestUtilities
{
// Point, line or surface, in a deformed configuration
Condition::Pointer CreateLoadedCondition(
    ModelPart& rModelPart,
    const std::string& rConditionName,
    const std::size_t NumberOfNodes,
    const double Thickness,
    const bool Move = true
    )
{
    rModelPart.AddNodalSolutionStepVariable(DISPLACEMENT);

    auto p_properties = rModelPart.CreateNewProperties(0);
    p_properties->SetValue(THICKNESS, Thickness);

    const std::vector<std::vector<double>> line_positions{{1.0, 0.2, 0.0}, {1.8, 0.7, 0.0}, {1.45, 0.4, 0.0}};
    const std::vector<std::vector<double>> triangle_positions{{0.0, 0.0, 0.0}, {1.0, 0.1, 0.1}, {0.1, 0.9, 0.2}, {0.5, 0.0, 0.1}, {0.6, 0.5, 0.1}, {0.0, 0.5, 0.1}};
    const std::vector<std::vector<double>> quadrilateral_positions{{0.0, 0.0, 0.0}, {1.0, 0.1, 0.1}, {1.1, 1.0, 0.0}, {0.1, 0.9, 0.2}};
    const bool is_surface = rConditionName.find("Surface") != std::string::npos;
    const auto& r_positions = !is_surface ? line_positions : (NumberOfNodes == 4 ? quadrilateral_positions : triangle_positions);
    const bool is_3d = rConditionName.find("Condition3D") != std::string::npos;
    std::vector<ModelPart::IndexType> ids(NumberOfNodes);
    std::iota(ids.begin(), ids.end(), 1);
    for (const auto id : ids) {
        auto p_node = rModelPart.CreateNewNode(id, r_positions[id - 1][0], r_positions[id - 1][1], r_positions[id - 1][2]);
        if (Move) {
            p_node->Coordinates()[0] += 0.05 * std::sin(1.0 * id);
            p_node->Coordinates()[1] += 0.05 * std::cos(2.0 * id);
            p_node->Coordinates()[2] += is_3d ? 0.05 * std::sin(3.0 * id) : 0.0;
        }
    }

    auto p_condition = rModelPart.CreateNewCondition(rConditionName, 1, ids, p_properties);
    const array_1d<double, 3> load{3.0, -2.0, is_3d ? 1.0 : 0.0};
    if (NumberOfNodes == 1) {
        p_condition->SetValue(POINT_LOAD, load);
    } else {
        p_condition->SetValue(is_surface ? SURFACE_LOAD : LINE_LOAD, load);
        if (is_surface || !is_3d) { // The line loads in 3D have no pressure
            p_condition->SetValue(PRESSURE, 7.0);
        }
    }
    return p_condition;
}

// The derivative of minus the load with respect to the current position of the nodes
Matrix CalculateNumericalStiffness(
    Condition& rCondition,
    const ProcessInfo& rProcessInfo
    )
{
    const double perturbation = 1.0e-6;
    const std::size_t dimension = rCondition.GetGeometry().WorkingSpaceDimension();
    const std::size_t size = dimension * rCondition.GetGeometry().size();
    Matrix stiffness(size, size);
    for (std::size_t j = 0; j < size; ++j) {
        double& r_coordinate = rCondition.GetGeometry()[j / dimension].Coordinates()[j % dimension];
        Vector rhs_plus, rhs_minus;
        r_coordinate += perturbation;
        rCondition.CalculateRightHandSide(rhs_plus, rProcessInfo);
        r_coordinate -= 2.0 * perturbation;
        rCondition.CalculateRightHandSide(rhs_minus, rProcessInfo);
        r_coordinate += perturbation;
        noalias(column(stiffness, j)) = (rhs_minus - rhs_plus) / (2.0 * perturbation);
    }
    return stiffness;
}
} // namespace FollowerLoadTestUtilities

// The adjoint conditions give the transpose of the complete stiffness of the load
KRATOS_TEST_CASE_IN_SUITE(AdjointFollowerLoadConditionsStiffnessMatrix, KratosStructuralMechanicsFastSuite)
{
    const std::vector<std::pair<std::string, std::size_t>> conditions{
        {"LineLoadCondition2D2N", 2}, {"LineLoadCondition2D3N", 3},
        {"AxisymPointLoadCondition2D1N", 1}, {"AxisymLineLoadCondition2D2N", 2}, {"AxisymLineLoadCondition2D3N", 3},
        {"LineLoadCondition3D2N", 2}, {"SurfaceLoadCondition3D3N", 3}, {"SurfaceLoadCondition3D4N", 4}, {"SurfaceLoadCondition3D6N", 6}};
    for (const auto& [name, number_of_nodes] : conditions) {
        Model current_model;
        auto& r_primal_part = current_model.CreateModelPart("Primal", 2);
        auto& r_adjoint_part = current_model.CreateModelPart("Adjoint", 2);
        const auto& r_process_info = r_primal_part.GetProcessInfo();
        auto p_primal = FollowerLoadTestUtilities::CreateLoadedCondition(r_primal_part, name, number_of_nodes, 1.0);
        auto p_adjoint = FollowerLoadTestUtilities::CreateLoadedCondition(r_adjoint_part, "AdjointSemiAnalytic" + name, number_of_nodes, 1.0);

        // The adjoint condition keeps the data in its primal condition too
        const Matrix reference = FollowerLoadTestUtilities::CalculateNumericalStiffness(*p_primal, r_process_info);
        Matrix lhs;
        p_adjoint->CalculateLeftHandSide(lhs, r_process_info);
        KRATOS_EXPECT_EQ(lhs.size1(), reference.size1());
        KRATOS_EXPECT_EQ(lhs.size2(), reference.size2());
        KRATOS_EXPECT_GT(norm_frobenius(reference), 1.0);
        KRATOS_EXPECT_LT(norm_frobenius(trans(lhs) - reference), 1.0e-7 * norm_frobenius(reference));
    }
}

// If the mesh is not moved the matrix is the one of the primal problem, transposed
KRATOS_TEST_CASE_IN_SUITE(AdjointFollowerLoadConditionsStiffnessMatrixWithoutMovement, KratosStructuralMechanicsFastSuite)
{
    const std::vector<std::pair<std::string, std::size_t>> conditions{{"LineLoadCondition2D2N", 2}, {"SurfaceLoadCondition3D4N", 4}};
    for (const auto& [name, number_of_nodes] : conditions) {
        Model current_model;
        auto& r_primal_part = current_model.CreateModelPart("Primal", 2);
        auto& r_adjoint_part = current_model.CreateModelPart("Adjoint", 2);
        const auto& r_process_info = r_primal_part.GetProcessInfo();
        auto p_primal = FollowerLoadTestUtilities::CreateLoadedCondition(r_primal_part, name, number_of_nodes, 1.0, false);
        auto p_adjoint = FollowerLoadTestUtilities::CreateLoadedCondition(r_adjoint_part, "AdjointSemiAnalytic" + name, number_of_nodes, 1.0, false);

        Matrix primal_lhs, adjoint_lhs;
        Vector rhs;
        p_primal->CalculateLocalSystem(primal_lhs, rhs, r_process_info);
        p_adjoint->CalculateLeftHandSide(adjoint_lhs, r_process_info);
        KRATOS_EXPECT_EQ(adjoint_lhs.size1(), primal_lhs.size1());
        KRATOS_EXPECT_GT(norm_frobenius(primal_lhs), 0.1);
        KRATOS_EXPECT_MATRIX_NEAR(adjoint_lhs, trans(primal_lhs), 1.0e-12);
    }
}

// The nodes of the shells and beams have rotations. All the contributions of the condition must include them
KRATOS_TEST_CASE_IN_SUITE(AdjointLineLoadConditionsWithRotations, KratosStructuralMechanicsFastSuite)
{
    const std::vector<std::pair<std::string, bool>> cases{
        {"LineLoadCondition3D2N", true}, {"LineLoadCondition3D2N", false}, {"SmallDisplacementLineLoadCondition3D2N", true}, {"LineLoadCondition2D2N", true}};
    for (const auto& [name, move] : cases) {
        Model current_model;
        auto& r_primal_part = current_model.CreateModelPart("Primal", 2);
        auto& r_adjoint_part = current_model.CreateModelPart("Adjoint", 2);
        r_adjoint_part.AddNodalSolutionStepVariable(ADJOINT_DISPLACEMENT);
        r_adjoint_part.AddNodalSolutionStepVariable(ROTATION);
        r_adjoint_part.AddNodalSolutionStepVariable(ADJOINT_ROTATION);
        auto& r_process_info = r_adjoint_part.GetProcessInfo();
        r_process_info[PERTURBATION_SIZE] = 1.0e-5;
        auto p_primal = FollowerLoadTestUtilities::CreateLoadedCondition(r_primal_part, name, 2, 1.0, move);
        auto p_adjoint = FollowerLoadTestUtilities::CreateLoadedCondition(r_adjoint_part, "AdjointSemiAnalytic" + name, 2, 1.0, move);

        // The dofs of both problems, as the adjoint model part shares the nodes of the primal one
        const bool is_3d = name.find("Condition3D") != std::string::npos;
        const std::vector<const Variable<double>*> adjoint_variables = is_3d ?
            std::vector<const Variable<double>*>{&ADJOINT_DISPLACEMENT_X, &ADJOINT_DISPLACEMENT_Y, &ADJOINT_DISPLACEMENT_Z, &ADJOINT_ROTATION_X, &ADJOINT_ROTATION_Y, &ADJOINT_ROTATION_Z} :
            std::vector<const Variable<double>*>{&ADJOINT_DISPLACEMENT_X, &ADJOINT_DISPLACEMENT_Y, &ADJOINT_ROTATION_Z};
        const std::size_t block_size = adjoint_variables.size();
        const std::size_t dimension = is_3d ? 3 : 2;
        const std::size_t size = 2 * block_size;
        std::size_t equation_id = 0;
        for (auto& r_node : r_adjoint_part.Nodes()) {
            r_node.AddDof(ROTATION_X);
            for (const auto p_variable : adjoint_variables) {
                r_node.AddDof(*p_variable);
                r_node.pGetDof(*p_variable)->SetEquationId(equation_id);
                r_node.FastGetSolutionStepValue(*p_variable) = 1.0 + equation_id;
                ++equation_id;
            }
        }

        Condition::EquationIdVectorType ids;
        Condition::DofsVectorType dofs;
        Vector values;
        p_adjoint->EquationIdVector(ids, r_process_info);
        p_adjoint->GetDofList(dofs, r_process_info);
        p_adjoint->GetValuesVector(values);
        KRATOS_EXPECT_EQ(ids.size(), size);
        KRATOS_EXPECT_EQ(dofs.size(), size);
        KRATOS_EXPECT_EQ(values.size(), size);
        for (std::size_t i = 0; i < ids.size(); ++i) {
            KRATOS_EXPECT_EQ(ids[i], i);
            KRATOS_EXPECT_EQ(dofs[i]->EquationId(), i);
            KRATOS_EXPECT_NEAR(values[i], 1.0 + i, 1.0e-12);
        }

        // The pseudo loads
        Matrix sensitivity;
        p_adjoint->CalculateSensitivityMatrix(LINE_LOAD, sensitivity, r_process_info);
        KRATOS_EXPECT_EQ(sensitivity.size2(), size);
        p_adjoint->CalculateSensitivityMatrix(SHAPE_SENSITIVITY, sensitivity, r_process_info);
        KRATOS_EXPECT_EQ(sensitivity.size2(), size);

        // The small displacement condition has no matrix
        Matrix lhs;
        p_adjoint->CalculateLeftHandSide(lhs, r_process_info);
        if (name.find("SmallDisplacement") != std::string::npos) {
            KRATOS_EXPECT_EQ(lhs.size1(), 0);
            continue;
        }
        KRATOS_EXPECT_EQ(lhs.size1(), size);
        KRATOS_EXPECT_EQ(lhs.size2(), size);
        const Matrix displacement_reference = FollowerLoadTestUtilities::CalculateNumericalStiffness(*p_primal, r_process_info);
        Matrix reference = ZeroMatrix(size, size);
        if (move) { // Without movement the load of the line has no stiffness
            for (std::size_t i = 0; i < 2 * dimension; ++i) {
                for (std::size_t j = 0; j < 2 * dimension; ++j) {
                    reference(i / dimension * block_size + i % dimension, j / dimension * block_size + j % dimension) = displacement_reference(j, i);
                }
            }
        }
        KRATOS_EXPECT_MATRIX_NEAR(lhs, reference, 1.0e-6);
    }
}

// The thickness is not used by the pressure forces, so it must not appear in their stiffness
KRATOS_TEST_CASE_IN_SUITE(LineLoadCondition2D2NPressureStiffnessMatrix, KratosStructuralMechanicsFastSuite)
{
    Model current_model;
    auto& r_model_part = current_model.CreateModelPart("Main", 2);
    const auto& r_process_info = r_model_part.GetProcessInfo();
    auto p_condition = FollowerLoadTestUtilities::CreateLoadedCondition(r_model_part, "LineLoadCondition2D2N", 2, 2.0);
    p_condition->SetValue(LINE_LOAD, ZeroVector(3));

    const Matrix reference = FollowerLoadTestUtilities::CalculateNumericalStiffness(*p_condition, r_process_info);
    Matrix lhs;
    Vector rhs;
    p_condition->CalculateLocalSystem(lhs, rhs, r_process_info);
    KRATOS_EXPECT_LT(norm_frobenius(lhs - reference), 1.0e-7 * norm_frobenius(reference));
}

// If the nodes have rotations the stiffness of the pressure must be in the rows and columns of the displacements
KRATOS_TEST_CASE_IN_SUITE(LineLoadCondition2DPressureStiffnessMatrixWithRotations, KratosStructuralMechanicsFastSuite)
{
    for (const std::size_t number_of_nodes : {2, 3}) {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("Main", 2);
        r_model_part.AddNodalSolutionStepVariable(ROTATION);
        const auto& r_process_info = r_model_part.GetProcessInfo();
        auto p_condition = FollowerLoadTestUtilities::CreateLoadedCondition(r_model_part, "LineLoadCondition2D" + std::to_string(number_of_nodes) + "N", number_of_nodes, 1.0);
        p_condition->SetValue(LINE_LOAD, ZeroVector(3));
        const Matrix displacement_reference = FollowerLoadTestUtilities::CalculateNumericalStiffness(*p_condition, r_process_info);

        for (auto& r_node : r_model_part.Nodes()) {
            r_node.AddDof(ROTATION_X);
        }
        const std::size_t block_size = number_of_nodes == 2 ? 3 : 2; // Only the lines of two nodes have rotations
        Matrix reference = ZeroMatrix(block_size * number_of_nodes, block_size * number_of_nodes);
        for (std::size_t i = 0; i < 2 * number_of_nodes; ++i) {
            for (std::size_t j = 0; j < 2 * number_of_nodes; ++j) {
                reference(i / 2 * block_size + i % 2, j / 2 * block_size + j % 2) = displacement_reference(i, j);
            }
        }

        Matrix lhs;
        Vector rhs;
        p_condition->CalculateLocalSystem(lhs, rhs, r_process_info);
        KRATOS_EXPECT_GT(norm_frobenius(reference), 1.0);
        KRATOS_EXPECT_EQ(lhs.size1(), reference.size1());
        KRATOS_EXPECT_MATRIX_NEAR(lhs, reference, 1.0e-6);
    }
}

// The stiffness of the pressure is the derivative of the pressure forces
KRATOS_TEST_CASE_IN_SUITE(SurfaceLoadCondition3DPressureStiffnessMatrix, KratosStructuralMechanicsFastSuite)
{
    const std::vector<std::pair<std::string, std::size_t>> conditions{
        {"SurfaceLoadCondition3D3N", 3}, {"SurfaceLoadCondition3D4N", 4}, {"SurfaceLoadCondition3D6N", 6}};
    for (const auto& [name, number_of_nodes] : conditions) {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("Main", 2);
        const auto& r_process_info = r_model_part.GetProcessInfo();
        auto p_condition = FollowerLoadTestUtilities::CreateLoadedCondition(r_model_part, name, number_of_nodes, 1.0);
        p_condition->SetValue(SURFACE_LOAD, ZeroVector(3));

        const Matrix reference = FollowerLoadTestUtilities::CalculateNumericalStiffness(*p_condition, r_process_info);
        Matrix lhs;
        Vector rhs;
        p_condition->CalculateLocalSystem(lhs, rhs, r_process_info);
        KRATOS_EXPECT_EQ(lhs.size1(), reference.size1());
        KRATOS_EXPECT_LT(norm_frobenius(lhs - reference), 1.0e-7 * norm_frobenius(reference));
    }
}

// The axisymmetric elements do not use the thickness, so the axisymmetric loads must not depend on it
KRATOS_TEST_CASE_IN_SUITE(AxisymLoadConditionsThickness, KratosStructuralMechanicsFastSuite)
{
    const std::vector<std::pair<std::string, std::size_t>> conditions{
        {"AxisymPointLoadCondition2D1N", 1}, {"AxisymLineLoadCondition2D2N", 2}, {"AxisymLineLoadCondition2D3N", 3}};
    for (const auto& [name, number_of_nodes] : conditions) {
        std::vector<Vector> rhs(2);
        for (std::size_t i = 0; i < 2; ++i) {
            Model current_model;
            auto& r_model_part = current_model.CreateModelPart("Main", 2);
            auto p_condition = FollowerLoadTestUtilities::CreateLoadedCondition(r_model_part, name, number_of_nodes, 1.0 + i);
            p_condition->CalculateRightHandSide(rhs[i], r_model_part.GetProcessInfo());
        }
        KRATOS_EXPECT_GT(norm_2(rhs[0]), 1.0);
        KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(rhs[1], rhs[0], 1.0e-12);
    }
}

} // namespace Kratos::Testing
