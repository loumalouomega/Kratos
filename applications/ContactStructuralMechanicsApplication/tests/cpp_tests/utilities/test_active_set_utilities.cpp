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

// System includes

// External includes

// Project includes
#include "containers/model.h"

// Application includes
#include "contact_structural_mechanics_application_variables.h"
#include "custom_utilities/active_set_utilities.h"
#include "tests/cpp_tests/contact_structural_mechanics_fast_suite.h"

namespace Kratos::Testing
{
/**
* Checks the correct work of the acttive set utilities
* Test ComputePenaltyFrictionlessActiveSet
*/
KRATOS_TEST_CASE_IN_SUITE(ComputePenaltyFrictionlessActiveSet, KratosContactStructuralMechanicsFastSuite)
{
    Model this_model;
    ModelPart& r_model_part = this_model.CreateModelPart("Main", 3);
    ModelPart& r_contact_model_part = r_model_part.CreateSubModelPart("Contact");

    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.AddNodalSolutionStepVariable(WEIGHTED_GAP);

    auto& r_process_info = r_model_part.GetProcessInfo();
    r_process_info[STEP] = 1;
    r_process_info[NL_ITERATION_NUMBER] = 1;
    r_process_info[DELTA_TIME] = 1.0;
    r_process_info[INITIAL_PENALTY] = 1.0e3;

    // First we create the nodes
    auto p_node1 = r_contact_model_part.CreateNewNode(1, 0.0 , 0.0 , 0.0);
    auto p_node2 = r_contact_model_part.CreateNewNode(2, 1.0 , 0.0 , 0.0);
    auto p_node3 = r_contact_model_part.CreateNewNode(3, 2.0 , 0.0 , 0.0);

    // Set flags
    for (auto& r_node : r_model_part.Nodes()) {
        r_node.Set(SLAVE);
        r_node.Set(ACTIVE);
    }

    // Set values
    p_node1->FastGetSolutionStepValue(WEIGHTED_GAP) = -1.0e-3;
    p_node2->FastGetSolutionStepValue(WEIGHTED_GAP) = 0.0;
    p_node3->FastGetSolutionStepValue(WEIGHTED_GAP) = 1.0e-3;

    // Call utilities
    const auto is_converged = ActiveSetUtilities::ComputePenaltyFrictionlessActiveSet(r_model_part);

    // Check flags
    KRATOS_EXPECT_EQ(is_converged, 2);
    KRATOS_EXPECT_TRUE(p_node1->Is(ACTIVE));
    KRATOS_EXPECT_TRUE(p_node2->IsNot(ACTIVE));
    KRATOS_EXPECT_TRUE(p_node3->IsNot(ACTIVE));
}

/**
* Checks the correct work of the active set utilities
* Test ComputePenaltyFrictionlessActiveSet with the stored multiplier of the Uzawa outer loop
*/
KRATOS_TEST_CASE_IN_SUITE(ComputePenaltyFrictionlessActiveSetUzawa, KratosContactStructuralMechanicsFastSuite)
{
    Model this_model;
    ModelPart& r_model_part = this_model.CreateModelPart("Main", 3);
    ModelPart& r_contact_model_part = r_model_part.CreateSubModelPart("Contact");

    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.AddNodalSolutionStepVariable(WEIGHTED_GAP);
    r_model_part.AddNodalSolutionStepVariable(UZAWA_NORMAL_MULTIPLIER);

    auto& r_process_info = r_model_part.GetProcessInfo();
    r_process_info[STEP] = 1;
    r_process_info[NL_ITERATION_NUMBER] = 1;
    r_process_info[DELTA_TIME] = 1.0;
    r_process_info[INITIAL_PENALTY] = 1.0e3;

    // First we create the nodes
    auto p_node1 = r_contact_model_part.CreateNewNode(1, 0.0 , 0.0 , 0.0);
    auto p_node2 = r_contact_model_part.CreateNewNode(2, 1.0 , 0.0 , 0.0);
    auto p_node3 = r_contact_model_part.CreateNewNode(3, 2.0 , 0.0 , 0.0);

    // Set flags
    for (auto& r_node : r_model_part.Nodes()) {
        r_node.Set(SLAVE);
        r_node.Set(ACTIVE, false);
        r_node.FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER) = -2.0;
    }

    // Set values
    p_node1->FastGetSolutionStepValue(WEIGHTED_GAP) = 0.0;
    p_node2->FastGetSolutionStepValue(WEIGHTED_GAP) = 1.0e-3; // Open, but the multiplier is still in compression
    p_node3->FastGetSolutionStepValue(WEIGHTED_GAP) = 3.0e-3; // Open enough to release the contact

    // Call utilities
    const auto is_converged = ActiveSetUtilities::ComputePenaltyFrictionlessActiveSet(r_model_part);

    // Check flags
    KRATOS_EXPECT_EQ(is_converged, 2);
    KRATOS_EXPECT_TRUE(p_node1->Is(ACTIVE));
    KRATOS_EXPECT_TRUE(p_node2->Is(ACTIVE));
    KRATOS_EXPECT_TRUE(p_node3->IsNot(ACTIVE));
    KRATOS_EXPECT_NEAR(p_node1->GetValue(AUGMENTED_NORMAL_CONTACT_PRESSURE), -2.0, 1.0e-12);
    KRATOS_EXPECT_NEAR(p_node2->GetValue(AUGMENTED_NORMAL_CONTACT_PRESSURE), -1.0, 1.0e-12);
    KRATOS_EXPECT_NEAR(p_node3->GetValue(AUGMENTED_NORMAL_CONTACT_PRESSURE), 1.0, 1.0e-12);
}

/**
* Checks the correct work of the acttive set utilities
* Test ComputePenaltyFrictionalActiveSet
*/
KRATOS_TEST_CASE_IN_SUITE(ComputePenaltyFrictionalActiveSet, KratosContactStructuralMechanicsFastSuite)
{
    Model this_model;
    ModelPart& r_model_part = this_model.CreateModelPart("Main", 3);
    ModelPart& r_contact_model_part = r_model_part.CreateSubModelPart("Contact");

    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.AddNodalSolutionStepVariable(WEIGHTED_GAP);
    r_model_part.AddNodalSolutionStepVariable(WEIGHTED_SLIP);

    auto& r_process_info = r_model_part.GetProcessInfo();
    r_process_info[STEP] = 1;
    r_process_info[NL_ITERATION_NUMBER] = 1;
    r_process_info[DELTA_TIME] = 1.0;
    r_process_info[INITIAL_PENALTY] = 1.0e3;
    r_process_info[TANGENT_FACTOR] = 1.0;

    // First we create the nodes
    auto p_node1 = r_contact_model_part.CreateNewNode(1, 0.0 , 0.0 , 0.0);
    auto p_node2 = r_contact_model_part.CreateNewNode(2, 1.0 , 0.0 , 0.0);
    auto p_node3 = r_contact_model_part.CreateNewNode(3, 2.0 , 0.0 , 0.0);

    // Set flags
    for (auto& r_node : r_model_part.Nodes()) {
        r_node.Set(SLAVE);
        r_node.Set(ACTIVE);
        r_node.Set(SLIP);
        r_node.SetValue(FRICTION_COEFFICIENT, 1.0);
    }

    // Set values
    p_node1->FastGetSolutionStepValue(WEIGHTED_GAP) = -1.0e-3;
    p_node1->FastGetSolutionStepValue(WEIGHTED_SLIP_X) = -1.0e-3;
    p_node2->FastGetSolutionStepValue(WEIGHTED_GAP) = 0.0;
    p_node2->FastGetSolutionStepValue(WEIGHTED_SLIP_X) = 0.0;
    p_node3->FastGetSolutionStepValue(WEIGHTED_GAP) = 1.0e-3;
    p_node3->FastGetSolutionStepValue(WEIGHTED_SLIP_X) = 1.0e-3;

    // Call utilities
    auto is_converged = ActiveSetUtilities::ComputePenaltyFrictionalActiveSet(r_model_part);

    // Check flags
    KRATOS_EXPECT_EQ(is_converged[0], 2);
    KRATOS_EXPECT_EQ(is_converged[1], 1);
    KRATOS_EXPECT_TRUE(p_node1->Is(ACTIVE));
    KRATOS_EXPECT_TRUE(p_node1->IsNot(SLIP));
    KRATOS_EXPECT_TRUE(p_node2->IsNot(ACTIVE));
    KRATOS_EXPECT_TRUE(p_node2->IsNot(SLIP));
    KRATOS_EXPECT_TRUE(p_node3->IsNot(ACTIVE));
    KRATOS_EXPECT_TRUE(p_node3->IsNot(SLIP));

    // Set flags
    for (auto& r_node : r_model_part.Nodes()) {
        r_node.Set(ACTIVE);
        r_node.Set(SLIP);
    }

    // Call utilities (pure slip)
    is_converged = ActiveSetUtilities::ComputePenaltyFrictionalActiveSet(r_model_part, true);

    // Check flags
    KRATOS_EXPECT_EQ(is_converged[0], 2);
    KRATOS_EXPECT_EQ(is_converged[1], 0);
    KRATOS_EXPECT_TRUE(p_node1->Is(ACTIVE));
    KRATOS_EXPECT_TRUE(p_node1->Is(SLIP));
    KRATOS_EXPECT_TRUE(p_node2->IsNot(ACTIVE));
    KRATOS_EXPECT_TRUE(!p_node2->IsDefined(SLIP));
    KRATOS_EXPECT_TRUE(p_node3->IsNot(ACTIVE));
    KRATOS_EXPECT_TRUE(!p_node3->IsDefined(SLIP));
}

/**
* Checks the correct work of the acttive set utilities
* Test ComputeALMFrictionlessActiveSet
*/
KRATOS_TEST_CASE_IN_SUITE(ComputeALMFrictionlessActiveSet, KratosContactStructuralMechanicsFastSuite)
{
    Model this_model;
    ModelPart& r_model_part = this_model.CreateModelPart("Main", 3);
    ModelPart& r_contact_model_part = r_model_part.CreateSubModelPart("Contact");

    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.AddNodalSolutionStepVariable(WEIGHTED_GAP);
    r_model_part.AddNodalSolutionStepVariable(LAGRANGE_MULTIPLIER_CONTACT_PRESSURE);

    auto& r_process_info = r_model_part.GetProcessInfo();
    r_process_info[STEP] = 1;
    r_process_info[NL_ITERATION_NUMBER] = 1;
    r_process_info[DELTA_TIME] = 1.0;
    r_process_info[INITIAL_PENALTY] = 1.0e3;
    r_process_info[SCALE_FACTOR] = 1.0;

    // First we create the nodes
    auto p_node1 = r_contact_model_part.CreateNewNode(1, 0.0 , 0.0 , 0.0);
    auto p_node2 = r_contact_model_part.CreateNewNode(2, 1.0 , 0.0 , 0.0);
    auto p_node3 = r_contact_model_part.CreateNewNode(3, 2.0 , 0.0 , 0.0);

    // Set flags
    for (auto& r_node : r_model_part.Nodes()) {
        r_node.Set(SLAVE);
        r_node.Set(ACTIVE);
    }

    // Set values
    p_node1->FastGetSolutionStepValue(WEIGHTED_GAP) = -1.0e-3;
    p_node1->FastGetSolutionStepValue(LAGRANGE_MULTIPLIER_CONTACT_PRESSURE) = -1.0e3;
    p_node2->FastGetSolutionStepValue(WEIGHTED_GAP) = 0.0;
    p_node2->FastGetSolutionStepValue(LAGRANGE_MULTIPLIER_CONTACT_PRESSURE) = 0.0;
    p_node3->FastGetSolutionStepValue(WEIGHTED_GAP) = 1.0e-3;
    p_node3->FastGetSolutionStepValue(LAGRANGE_MULTIPLIER_CONTACT_PRESSURE) = -1.0e3;

    // Call utilities
    const auto is_converged = ActiveSetUtilities::ComputeALMFrictionlessActiveSet(r_model_part);

    // Check flags
    KRATOS_EXPECT_EQ(is_converged, 1);
    KRATOS_EXPECT_TRUE(p_node1->Is(ACTIVE));
    KRATOS_EXPECT_TRUE(p_node2->IsNot(ACTIVE));
    KRATOS_EXPECT_TRUE(p_node3->Is(ACTIVE));
}

/**
* Checks the correct work of the acttive set utilities
* Test ComputeALMFrictionlessComponentsActiveSet
*/
KRATOS_TEST_CASE_IN_SUITE(ComputeALMFrictionlessComponentsActiveSet, KratosContactStructuralMechanicsFastSuite)
{
    Model this_model;
    ModelPart& r_model_part = this_model.CreateModelPart("Main", 3);
    ModelPart& r_contact_model_part = r_model_part.CreateSubModelPart("Contact");

    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.AddNodalSolutionStepVariable(WEIGHTED_GAP);
    r_model_part.AddNodalSolutionStepVariable(VECTOR_LAGRANGE_MULTIPLIER);
    r_model_part.AddNodalSolutionStepVariable(NORMAL);

    auto& r_process_info = r_model_part.GetProcessInfo();
    r_process_info[STEP] = 1;
    r_process_info[NL_ITERATION_NUMBER] = 1;
    r_process_info[DELTA_TIME] = 1.0;
    r_process_info[INITIAL_PENALTY] = 1.0e3;
    r_process_info[SCALE_FACTOR] = 1.0;

    // First we create the nodes
    auto p_node1 = r_contact_model_part.CreateNewNode(1, 0.0 , 0.0 , 0.0);
    auto p_node2 = r_contact_model_part.CreateNewNode(2, 1.0 , 0.0 , 0.0);
    auto p_node3 = r_contact_model_part.CreateNewNode(3, 2.0 , 0.0 , 0.0);

    // Set flags
    for (auto& r_node : r_model_part.Nodes()) {
        r_node.Set(SLAVE);
        r_node.Set(ACTIVE);
    }

    // Set values
    p_node1->FastGetSolutionStepValue(WEIGHTED_GAP) = -1.0e-3;
    p_node1->FastGetSolutionStepValue(NORMAL_Y) = 1.0;
    p_node1->FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER_Y) = -1.0e3;
    p_node2->FastGetSolutionStepValue(WEIGHTED_GAP) = 0.0;
    p_node2->FastGetSolutionStepValue(NORMAL_Y) = 1.0;
    p_node2->FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER_Y) = 0.0;
    p_node3->FastGetSolutionStepValue(WEIGHTED_GAP) = 1.0e-3;
    p_node3->FastGetSolutionStepValue(NORMAL_Y) = 1.0;
    p_node3->FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER_Y) = -1.0e3;

    // Call utilities
    const auto is_converged = ActiveSetUtilities::ComputeALMFrictionlessComponentsActiveSet(r_model_part);

    // Check flags
    KRATOS_EXPECT_EQ(is_converged, 1);
    KRATOS_EXPECT_TRUE(p_node1->Is(ACTIVE));
    KRATOS_EXPECT_TRUE(p_node2->IsNot(ACTIVE));
    KRATOS_EXPECT_TRUE(p_node3->Is(ACTIVE));
}

/**
* Checks the correct work of the acttive set utilities
* Test ComputeALMFrictionalActiveSet
*/
KRATOS_TEST_CASE_IN_SUITE(ComputeALMFrictionalActiveSet, KratosContactStructuralMechanicsFastSuite)
{
    Model this_model;
    ModelPart& r_model_part = this_model.CreateModelPart("Main", 3);
    ModelPart& r_contact_model_part = r_model_part.CreateSubModelPart("Contact");

    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.AddNodalSolutionStepVariable(WEIGHTED_GAP);
    r_model_part.AddNodalSolutionStepVariable(WEIGHTED_SLIP);
    r_model_part.AddNodalSolutionStepVariable(VECTOR_LAGRANGE_MULTIPLIER);
    r_model_part.AddNodalSolutionStepVariable(NORMAL);

    auto& r_process_info = r_model_part.GetProcessInfo();
    r_process_info[STEP] = 1;
    r_process_info[NL_ITERATION_NUMBER] = 1;
    r_process_info[DELTA_TIME] = 1.0;
    r_process_info[INITIAL_PENALTY] = 1.0e3;
    r_process_info[SCALE_FACTOR] = 1.0;
    r_process_info[TANGENT_FACTOR] = 1.0;

    // First we create the nodes
    auto p_node1 = r_contact_model_part.CreateNewNode(1, 0.0 , 0.0 , 0.0);
    auto p_node2 = r_contact_model_part.CreateNewNode(2, 1.0 , 0.0 , 0.0);
    auto p_node3 = r_contact_model_part.CreateNewNode(3, 2.0 , 0.0 , 0.0);

    // Set flags
    for (auto& r_node : r_model_part.Nodes()) {
        r_node.Set(SLAVE);
        r_node.Set(ACTIVE);
        r_node.Set(SLIP);
        r_node.SetValue(FRICTION_COEFFICIENT, 1.0);
    }

    // Set values
    p_node1->FastGetSolutionStepValue(WEIGHTED_GAP) = -1.0e-3;

    p_node1->FastGetSolutionStepValue(WEIGHTED_SLIP_X) = -1.0e-3;
    p_node1->FastGetSolutionStepValue(NORMAL_Y) = 1.0;
    p_node1->FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER_Y) = -1.0e3;
    p_node2->FastGetSolutionStepValue(WEIGHTED_GAP) = 0.0;
    p_node2->FastGetSolutionStepValue(WEIGHTED_SLIP_X) = 0.0;
    p_node2->FastGetSolutionStepValue(NORMAL_Y) = 1.0;
    p_node2->FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER_Y) = 0.0;
    p_node3->FastGetSolutionStepValue(WEIGHTED_GAP) = 1.0e-3;
    p_node3->FastGetSolutionStepValue(WEIGHTED_SLIP_X) = 1.0e-3;
    p_node3->FastGetSolutionStepValue(NORMAL_Y) = 1.0;
    p_node3->FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER_Y) = -1.0e3;

    // Call utilities
    auto is_converged = ActiveSetUtilities::ComputeALMFrictionalActiveSet(r_model_part);

    // Check flags
    KRATOS_EXPECT_EQ(is_converged[0], 1);
    KRATOS_EXPECT_EQ(is_converged[1], 2);
    KRATOS_EXPECT_TRUE(p_node1->Is(ACTIVE));
    KRATOS_EXPECT_TRUE(p_node1->IsNot(SLIP));
    KRATOS_EXPECT_TRUE(p_node2->IsNot(ACTIVE));
    KRATOS_EXPECT_TRUE(p_node2->IsNot(SLIP));
    KRATOS_EXPECT_TRUE(p_node3->Is(ACTIVE));
    KRATOS_EXPECT_TRUE(p_node3->IsNot(SLIP));

    // Set flags
    for (auto& r_node : r_model_part.Nodes()) {
        r_node.Set(ACTIVE);
        r_node.Set(SLIP);
    }

    // Call utilities (pure slip)
    is_converged = ActiveSetUtilities::ComputeALMFrictionalActiveSet(r_model_part, true);

    // Check flags
    KRATOS_EXPECT_EQ(is_converged[0], 1);
    KRATOS_EXPECT_EQ(is_converged[1], 0);
    KRATOS_EXPECT_TRUE(p_node1->Is(ACTIVE));
    KRATOS_EXPECT_TRUE(p_node1->Is(SLIP));
    KRATOS_EXPECT_TRUE(p_node2->IsNot(ACTIVE));
    KRATOS_EXPECT_TRUE(!p_node2->IsDefined(SLIP));
    KRATOS_EXPECT_TRUE(p_node3->Is(ACTIVE));
    KRATOS_EXPECT_TRUE(p_node3->Is(SLIP));
}

/**
* Checks the correct work of the active set utilities
* Test CheckFrictionDirection
*/
KRATOS_TEST_CASE_IN_SUITE(CheckFrictionDirection, KratosContactStructuralMechanicsFastSuite)
{
    Model this_model;
    ModelPart& r_model_part = this_model.CreateModelPart("Main", 2);
    ModelPart& r_contact_model_part = r_model_part.CreateSubModelPart("Contact");

    r_model_part.AddNodalSolutionStepVariable(NODAL_H);
    r_model_part.AddNodalSolutionStepVariable(WEIGHTED_SLIP);
    r_model_part.AddNodalSolutionStepVariable(VECTOR_LAGRANGE_MULTIPLIER);
    r_model_part.AddNodalSolutionStepVariable(NORMAL);

    // All the nodes have the friction in the direction of the slip, except the first one
    for (std::size_t i = 1; i <= 7; ++i) {
        auto p_node = r_contact_model_part.CreateNewNode(i, static_cast<double>(i), 0.0, 0.0);
        p_node->Set(SLAVE);
        p_node->Set(ACTIVE);
        p_node->Set(SLIP);
        p_node->SetValue(FRICTION_COEFFICIENT, 0.1);
        p_node->SetValue(NODAL_AREA, 2.0);
        p_node->FastGetSolutionStepValue(NODAL_H) = 1.0;
        p_node->FastGetSolutionStepValue(NORMAL_Y) = 1.0;
        p_node->FastGetSolutionStepValue(WEIGHTED_SLIP_X) = 1.0e-3;
        p_node->FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER_X) = i == 1 ? 1.0 : -1.0;
        p_node->FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER_Y) = -10.0;
    }

    // These nodes are not considered: negligible slip, stick, inactive, and without friction
    r_model_part.GetNode(4).FastGetSolutionStepValue(WEIGHTED_SLIP_X) = 1.0e-5;
    r_model_part.GetNode(5).Set(SLIP, false);
    r_model_part.GetNode(6).Set(ACTIVE, false);
    r_model_part.GetNode(7).SetValue(FRICTION_COEFFICIENT, 0.0);

    const auto check_multipliers = [&](const double ExpectedMultiplier) {
        for (auto& r_node : r_model_part.Nodes()) {
            const array_1d<double, 3>& r_lagrange_multiplier = r_node.FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER);
            const double expected = r_node.Id() == 1 ? 1.0 : (r_node.Id() < 4 ? ExpectedMultiplier : -1.0);
            KRATOS_EXPECT_DOUBLE_EQ(r_lagrange_multiplier[0], expected);
            KRATOS_EXPECT_DOUBLE_EQ(r_lagrange_multiplier[1], -10.0);
        }
    };

    // Without correction only counts the nodes
    auto number_of_nodes = ActiveSetUtilities::CheckFrictionDirection(r_model_part);
    KRATOS_EXPECT_EQ(number_of_nodes[0], 0);
    KRATOS_EXPECT_EQ(number_of_nodes[1], 2);
    check_multipliers(-1.0);

    // The tangent component is reversed
    std::unordered_set<std::size_t> corrected_nodes;
    number_of_nodes = ActiveSetUtilities::CheckFrictionDirection(r_model_part, &corrected_nodes);
    KRATOS_EXPECT_EQ(number_of_nodes[0], 2);
    KRATOS_EXPECT_EQ(number_of_nodes[1], 0);
    KRATOS_EXPECT_EQ(corrected_nodes.size(), 2);
    check_multipliers(1.0);

    // The same node is not corrected twice
    r_model_part.GetNode(3).FastGetSolutionStepValue(WEIGHTED_SLIP_X) = -1.0e-3;
    number_of_nodes = ActiveSetUtilities::CheckFrictionDirection(r_model_part, &corrected_nodes);
    KRATOS_EXPECT_EQ(number_of_nodes[0], 0);
    KRATOS_EXPECT_EQ(number_of_nodes[1], 1);
    check_multipliers(1.0);
}
}  // namespace Kratos::Testing.
