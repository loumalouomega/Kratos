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
// Line of 2 or 3 nodes, or one point, in a deformed configuration
Condition::Pointer CreateLoadedCondition(
    ModelPart& rModelPart,
    const std::string& rConditionName,
    const std::size_t NumberOfNodes,
    const double Thickness
    )
{
    rModelPart.AddNodalSolutionStepVariable(DISPLACEMENT);

    auto p_properties = rModelPart.CreateNewProperties(0);
    p_properties->SetValue(THICKNESS, Thickness);

    const std::vector<std::vector<double>> positions{{1.0, 0.2}, {1.8, 0.7}, {1.45, 0.4}};
    std::vector<ModelPart::IndexType> ids(NumberOfNodes);
    std::iota(ids.begin(), ids.end(), 1);
    for (const auto id : ids) {
        auto p_node = rModelPart.CreateNewNode(id, positions[id - 1][0], positions[id - 1][1], 0.0);
        p_node->Coordinates()[0] += 0.05 * std::sin(1.0 * id);
        p_node->Coordinates()[1] += 0.05 * std::cos(2.0 * id);
    }

    auto p_condition = rModelPart.CreateNewCondition(rConditionName, 1, ids, p_properties);
    const array_1d<double, 3> load{3.0, -2.0, 0.0};
    if (NumberOfNodes == 1) {
        p_condition->SetValue(POINT_LOAD, load);
    } else {
        p_condition->SetValue(LINE_LOAD, load);
        p_condition->SetValue(PRESSURE, 7.0);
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
    const std::size_t size = 2 * rCondition.GetGeometry().size();
    Matrix stiffness(size, size);
    for (std::size_t j = 0; j < size; ++j) {
        double& r_coordinate = rCondition.GetGeometry()[j / 2].Coordinates()[j % 2];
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
        {"AxisymPointLoadCondition2D1N", 1}, {"AxisymLineLoadCondition2D2N", 2}, {"AxisymLineLoadCondition2D3N", 3}};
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
        KRATOS_EXPECT_GT(norm_frobenius(reference), 1.0);
        KRATOS_EXPECT_LT(norm_frobenius(trans(lhs) - reference), 1.0e-7 * norm_frobenius(reference));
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
