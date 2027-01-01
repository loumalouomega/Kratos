// KRATOS    ______            __             __  _____ __                  __                   __
//          / ____/___  ____  / /_____ ______/ /_/ ___// /________  _______/ /___  ___________ _/ /
//         / /   / __ \/ __ \/ __/ __ `/ ___/ __/\__ \/ __/ ___/ / / / ___/ __/ / / / ___/ __ `/ / 
//        / /___/ /_/ / / / / /_/ /_/ / /__/ /_ ___/ / /_/ /  / /_/ / /__/ /_/ /_/ / /  / /_/ / /  
//        \____/\____/_/ /_/\__/\__,_/\___/\__//____/\__/_/   \__,_/\___/\__/\__,_/_/   \__,_/_/  MECHANICS
//
//  License:         BSD License
//                   license: ContactStructuralMechanicsApplication/license.txt
//

// System includes

// External includes

// Project includes
#include "containers/model.h"
#include "geometries/line_2d_2.h"

// Application includes
#include "contact_structural_mechanics_application_variables.h"
#include "custom_conditions/paired_condition.h"
#include "custom_utilities/uzawa_utilities.h"
#include "tests/cpp_tests/contact_structural_mechanics_fast_suite.h"

namespace Kratos::Testing
{

/**
* Checks the update of the stored multiplier, and the measures that are used to check the convergence
*/
KRATOS_TEST_CASE_IN_SUITE(UzawaUpdateNormalMultiplier, KratosContactStructuralMechanicsFastSuite)
{
    Model model;
    ModelPart& r_model_part = model.CreateModelPart("Main", 2);
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.AddNodalSolutionStepVariable(NORMAL);
    r_model_part.AddNodalSolutionStepVariable(WEIGHTED_GAP);
    r_model_part.AddNodalSolutionStepVariable(UZAWA_NORMAL_MULTIPLIER);
    ModelPart& r_contact_model_part = r_model_part.CreateSubModelPart("Contact");
    ModelPart& r_computing_model_part = r_model_part.CreateSubModelPart("ComputingContact");

    ProcessInfo& r_process_info = r_model_part.GetProcessInfo();
    r_process_info[STEP] = 1;
    r_process_info[INITIAL_PENALTY] = 1.0e3;
    r_process_info[DISTANCE_THRESHOLD] = 1.0;

    auto p_properties = r_model_part.CreateNewProperties(0);

    // The pair. The length is 2 (neglecting the slope), so the nodal area of both slave nodes is 1
    auto p_slave_1 = r_contact_model_part.CreateNewNode(1, 0.0, -2.0e-3, 0.0);
    auto p_slave_2 = r_contact_model_part.CreateNewNode(2, 2.0, 1.0e-3, 0.0);
    auto p_master_1 = r_contact_model_part.CreateNewNode(3, 2.0, 0.0, 0.0);
    auto p_master_2 = r_contact_model_part.CreateNewNode(4, 0.0, 0.0, 0.0);
    // Slave node without any pair
    auto p_slave_3 = r_contact_model_part.CreateNewNode(5, 5.0, 0.0, 0.0);

    auto p_slave_condition = r_contact_model_part.CreateNewCondition("LineCondition2D2N", 1, {{1, 2}}, p_properties);
    p_slave_condition->Set(SLAVE, true);
    auto p_master_condition = r_contact_model_part.CreateNewCondition("LineCondition2D2N", 2, {{3, 4}}, p_properties);
    p_master_condition->Set(SLAVE, false);

    for (auto& r_node : r_model_part.Nodes()) {
        r_node.Set(SLAVE, true);
        r_node.FastGetSolutionStepValue(NORMAL_Y) = -1.0;
        r_node.SetValue(NODAL_AREA, 123.0); // Garbage, to check that it is recomputed
    }
    p_master_1->Set(SLAVE, false);
    p_master_2->Set(SLAVE, false);

    const auto& r_reference_condition = dynamic_cast<const PairedCondition&>(KratosComponents<Condition>::Get("PenaltyFrictionlessMortarContactCondition2D2N"));
    Condition::Pointer p_condition = r_reference_condition.Create(3, p_slave_condition->pGetGeometry(), p_properties, p_master_condition->pGetGeometry());
    array_1d<double, 3> local_coordinates = ZeroVector(3);
    p_condition->SetValue(NORMAL, p_slave_condition->GetGeometry().UnitNormal(local_coordinates));
    p_condition->Set(ACTIVE, true);
    p_condition->Initialize(r_process_info);
    p_condition->InitializeSolutionStep(r_process_info);
    r_computing_model_part.AddCondition(p_condition);

    // Node 1 penetrates, node 2 is open enough to be released
    p_slave_1->FastGetSolutionStepValue(WEIGHTED_GAP) = -2.0e-3;
    p_slave_1->FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER) = -1.0;
    p_slave_1->SetValue(INITIAL_PENALTY, 2.0e3); // The nodal penalty has preference
    p_slave_2->FastGetSolutionStepValue(WEIGHTED_GAP) = 1.0e-3;
    p_slave_2->FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER) = -0.5;
    p_slave_3->FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER) = -0.5;
    p_master_1->FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER) = -0.5;

    const auto measures = UzawaUtilities::UpdateNormalMultiplier(r_model_part);

    const double tolerance = 1.0e-4; // The slope of the slave is 1.5e-3
    KRATOS_EXPECT_NEAR(p_slave_1->GetValue(NODAL_AREA), 0.5 * std::sqrt(4.0 + 9.0e-6), 1.0e-9);
    KRATOS_EXPECT_NEAR(p_slave_1->FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER), -5.0, tolerance);
    KRATOS_EXPECT_NEAR(p_slave_2->FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER), 0.0, tolerance);
    KRATOS_EXPECT_NEAR(p_slave_3->FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER), 0.0, tolerance);
    KRATOS_EXPECT_NEAR(p_master_1->FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER), 0.0, tolerance);

    // Increments: -4, 0.5, 0.5, 0.5
    KRATOS_EXPECT_NEAR(measures.MultiplierRelativeChange, std::sqrt(16.75)/5.0, tolerance);
    KRATOS_EXPECT_NEAR(measures.MaximumPenetration, 2.0e-3, 1.0e-8);
    KRATOS_EXPECT_NEAR(measures.MeanPenetration, 2.0e-3, 1.0e-8);
    KRATOS_EXPECT_NEAR(measures.MaximumPressure, 5.0, tolerance);
    KRATOS_EXPECT_EQ(measures.NumberOfActiveNodes, 1);

    KRATOS_EXPECT_NEAR(measures.MultiplierChange, std::sqrt(16.75), tolerance);

    // The extrapolation, the first one only saves the multiplier
    UzawaUtilities::ExtrapolateNormalMultiplier(r_model_part, 0.0);
    KRATOS_EXPECT_NEAR(p_slave_1->FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER), -5.0, tolerance);
    p_slave_1->FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER) = -6.0;
    UzawaUtilities::ExtrapolateNormalMultiplier(r_model_part, 0.5);
    KRATOS_EXPECT_NEAR(p_slave_1->FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER), -6.5, tolerance);
    p_slave_1->FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER) = -1.0; // From -6, the extrapolated value is positive
    UzawaUtilities::ExtrapolateNormalMultiplier(r_model_part, 0.5);
    KRATOS_EXPECT_NEAR(p_slave_1->FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER), 0.0, tolerance);
    p_slave_1->FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER) = -3.0; // From -1, with a negative momentum only a part of the increment is considered
    UzawaUtilities::ExtrapolateNormalMultiplier(r_model_part, -0.5);
    KRATOS_EXPECT_NEAR(p_slave_1->FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER), -2.0, tolerance);

    KRATOS_EXPECT_NEAR(UzawaUtilities::CalculateMeanSlaveSize(r_model_part), 2.0, tolerance);

    // Only one pair in the node, so there is nothing to compensate
    KRATOS_EXPECT_NEAR(p_condition->GetValue(UZAWA_PAIR_GAP_OFFSET)[0], 0.0, 1.0e-8);

    // Without any contact the outer loop must converge at once
    p_slave_1->Y() = 1.0e-2;
    p_slave_1->FastGetSolutionStepValue(WEIGHTED_GAP) = 1.0e-2;
    UzawaUtilities::UpdateNormalMultiplier(r_model_part);
    const auto measures_open = UzawaUtilities::UpdateNormalMultiplier(r_model_part);
    KRATOS_EXPECT_EQ(measures_open.MultiplierRelativeChange, 0.0);
    KRATOS_EXPECT_EQ(measures_open.MaximumPenetration, 0.0);
    KRATOS_EXPECT_EQ(measures_open.NumberOfActiveNodes, 0);
}

/**
* Checks the offsets of a slave node which is shared by two pairs with different gaps
*/
KRATOS_TEST_CASE_IN_SUITE(UzawaPairGapOffset, KratosContactStructuralMechanicsFastSuite)
{
    Model model;
    ModelPart& r_model_part = model.CreateModelPart("Main", 2);
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.AddNodalSolutionStepVariable(NORMAL);
    r_model_part.AddNodalSolutionStepVariable(WEIGHTED_GAP);
    r_model_part.AddNodalSolutionStepVariable(UZAWA_NORMAL_MULTIPLIER);
    ModelPart& r_contact_model_part = r_model_part.CreateSubModelPart("Contact");
    ModelPart& r_computing_model_part = r_model_part.CreateSubModelPart("ComputingContact");

    ProcessInfo& r_process_info = r_model_part.GetProcessInfo();
    r_process_info[STEP] = 1;
    r_process_info[INITIAL_PENALTY] = 1.0e3;
    r_process_info[DISTANCE_THRESHOLD] = 1.0;

    auto p_properties = r_model_part.CreateNewProperties(0);

    // One slave line on two master lines of different length, one penetrated and the other one open
    r_contact_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_contact_model_part.CreateNewNode(2, 2.0, 0.0, 0.0);
    r_contact_model_part.CreateNewNode(3, 1.5, 3.0e-3, 0.0);
    r_contact_model_part.CreateNewNode(4, 0.0, 3.0e-3, 0.0);
    r_contact_model_part.CreateNewNode(5, 2.0, -1.0e-3, 0.0);
    r_contact_model_part.CreateNewNode(6, 1.5, -1.0e-3, 0.0);
    auto p_slave_condition = r_contact_model_part.CreateNewCondition("LineCondition2D2N", 1, {{1, 2}}, p_properties);
    std::vector<Condition::Pointer> master_conditions;
    master_conditions.push_back(r_contact_model_part.CreateNewCondition("LineCondition2D2N", 2, {{3, 4}}, p_properties));
    master_conditions.push_back(r_contact_model_part.CreateNewCondition("LineCondition2D2N", 3, {{5, 6}}, p_properties));
    auto& r_slave_geometry = p_slave_condition->GetGeometry();
    for (auto& r_node : r_slave_geometry) {
        r_node.Set(SLAVE, true);
        r_node.FastGetSolutionStepValue(NORMAL_Y) = -1.0;
        r_node.FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER) = -10.0;
    }

    const auto& r_reference_condition = dynamic_cast<const PairedCondition&>(KratosComponents<Condition>::Get("PenaltyFrictionlessMortarContactCondition2D2N"));
    array_1d<double, 3> local_coordinates = ZeroVector(3);
    for (std::size_t i = 0; i < 2; ++i) {
        Condition::Pointer p_condition = r_reference_condition.Create(4 + i, p_slave_condition->pGetGeometry(), p_properties, master_conditions[i]->pGetGeometry());
        p_condition->SetValue(NORMAL, r_slave_geometry.UnitNormal(local_coordinates));
        p_condition->Set(ACTIVE, true);
        p_condition->Initialize(r_process_info);
        p_condition->InitializeSolutionStep(r_process_info);
        p_condition->AddExplicitContribution(r_process_info); // The nodal WEIGHTED_GAP
        r_computing_model_part.AddCondition(p_condition);
    }

    // The gaps and areas of the pairs
    std::vector<Vector> area(2), gap(2);
    for (std::size_t i = 0; i < 2; ++i) {
        r_computing_model_part.GetCondition(4 + i).Calculate(PAIR_NODAL_AREA, area[i], r_process_info);
        r_computing_model_part.GetCondition(4 + i).Calculate(PAIR_WEIGHTED_GAP, gap[i], r_process_info);
    }

    UzawaUtilities::UpdateNormalMultiplier(r_model_part);

    const double tolerance = 1.0e-10;
    for (std::size_t i_node = 0; i_node < 2; ++i_node) {
        const double weighted_gap = r_slave_geometry[i_node].FastGetSolutionStepValue(WEIGHTED_GAP);
        KRATOS_EXPECT_NEAR(gap[0][i_node] + gap[1][i_node], weighted_gap, tolerance);

        const double total_area = area[0][i_node] + area[1][i_node];
        const double multiplier = -10.0 + 1.0e3 * (area[0][i_node] * gap[0][i_node] + area[1][i_node] * gap[1][i_node])/total_area;
        KRATOS_EXPECT_NEAR(r_slave_geometry[i_node].FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER), multiplier, tolerance);

        const double offset_1 = r_computing_model_part.GetCondition(4).GetValue(UZAWA_PAIR_GAP_OFFSET)[i_node];
        const double offset_2 = r_computing_model_part.GetCondition(5).GetValue(UZAWA_PAIR_GAP_OFFSET)[i_node];
        KRATOS_EXPECT_GT(std::abs(offset_1), 1.0e-5);
        KRATOS_EXPECT_NEAR(offset_1 + offset_2, 0.0, tolerance);
        KRATOS_EXPECT_NEAR(gap[0][i_node] - offset_1, area[0][i_node]/total_area * weighted_gap, tolerance);
    }

    // The second node is open, but the mean of the gaps of its pairs is negative. Once that the multiplier is zero the node must remain open
    for (std::size_t i_node = 3; i_node <= 4; ++i_node) r_contact_model_part.GetNode(i_node).Y() = 1.0e-3;
    for (std::size_t i_node = 5; i_node <= 6; ++i_node) r_contact_model_part.GetNode(i_node).Y() = -1.5e-3;
    double mean_gap = 0.0;
    for (auto& r_node : r_slave_geometry) r_node.FastGetSolutionStepValue(WEIGHTED_GAP) = 0.0;
    for (std::size_t i = 0; i < 2; ++i) {
        auto& r_condition = r_computing_model_part.GetCondition(4 + i);
        r_condition.Calculate(PAIR_NODAL_AREA, area[i], r_process_info);
        r_condition.Calculate(PAIR_WEIGHTED_GAP, gap[i], r_process_info);
        for (std::size_t i_node = 0; i_node < 2; ++i_node) r_slave_geometry[i_node].FastGetSolutionStepValue(WEIGHTED_GAP) += gap[i][i_node];
        mean_gap += area[i][1] * gap[i][1];
        r_condition.SetValue(UZAWA_PAIR_GAP_OFFSET, ZeroVector(2));
    }
    auto& r_open_node = r_slave_geometry[1];
    KRATOS_EXPECT_GT(r_open_node.FastGetSolutionStepValue(WEIGHTED_GAP), 1.0e-5);
    KRATOS_EXPECT_LT(mean_gap, -1.0e-5);
    r_open_node.FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER) = 0.0;
    UzawaUtilities::UpdateNormalMultiplier(r_model_part);
    KRATOS_EXPECT_LT(r_open_node.FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER), 0.0); // Without offsets
    for (std::size_t i = 0; i < 4; ++i) {
        UzawaUtilities::UpdateNormalMultiplier(r_model_part);
        KRATOS_EXPECT_EQ(r_open_node.FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER), 0.0);
    }

    // The pairs do not overlap any more, but there is a residual gap in the nodes
    for (std::size_t i_node = 3; i_node <= 6; ++i_node) r_contact_model_part.GetNode(i_node).X() += 10.0;
    for (auto& r_node : r_slave_geometry) r_node.FastGetSolutionStepValue(WEIGHTED_GAP) = -1.0e-20;
    UzawaUtilities::UpdateNormalMultiplier(r_model_part);
    for (std::size_t i_node = 0; i_node < 2; ++i_node) {
        KRATOS_EXPECT_EQ(r_slave_geometry[i_node].GetValue(NODAL_AREA), 0.0);
        KRATOS_EXPECT_EQ(r_slave_geometry[i_node].FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER), 0.0);
        for (std::size_t i = 0; i < 2; ++i) KRATOS_EXPECT_EQ(r_computing_model_part.GetCondition(4 + i).GetValue(UZAWA_PAIR_GAP_OFFSET)[i_node], 0.0);
    }
}

/**
* Checks the update of the tangent multiplier of nodes that stick and slip, and the slip offsets of the pairs
*/
KRATOS_TEST_CASE_IN_SUITE(UzawaUpdateTangentMultiplier, KratosContactStructuralMechanicsFastSuite)
{
    Model model;
    ModelPart& r_model_part = model.CreateModelPart("Main", 2);
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.AddNodalSolutionStepVariable(NORMAL);
    r_model_part.AddNodalSolutionStepVariable(WEIGHTED_GAP);
    r_model_part.AddNodalSolutionStepVariable(WEIGHTED_SLIP);
    r_model_part.AddNodalSolutionStepVariable(UZAWA_NORMAL_MULTIPLIER);
    r_model_part.AddNodalSolutionStepVariable(UZAWA_TANGENT_MULTIPLIER);
    ModelPart& r_contact_model_part = r_model_part.CreateSubModelPart("Contact");
    ModelPart& r_computing_model_part = r_model_part.CreateSubModelPart("ComputingContact");

    ProcessInfo& r_process_info = r_model_part.GetProcessInfo();
    r_process_info[STEP] = 1;
    r_process_info[DELTA_TIME] = 1.0;
    r_process_info[INITIAL_PENALTY] = 1.0e3;
    r_process_info[TANGENT_FACTOR] = 0.5;
    r_process_info[DISTANCE_THRESHOLD] = 1.0;

    auto p_properties = r_model_part.CreateNewProperties(0);

    // One slave line on two master lines of different length
    r_contact_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_contact_model_part.CreateNewNode(2, 2.0, 0.0, 0.0);
    r_contact_model_part.CreateNewNode(3, 1.5, 0.0, 0.0);
    r_contact_model_part.CreateNewNode(4, -1.0, 0.0, 0.0);
    r_contact_model_part.CreateNewNode(5, 3.0, 0.0, 0.0);
    r_contact_model_part.CreateNewNode(6, 1.5, 0.0, 0.0);
    auto p_slave_condition = r_contact_model_part.CreateNewCondition("LineCondition2D2N", 1, {{1, 2}}, p_properties);
    std::vector<Condition::Pointer> master_conditions;
    master_conditions.push_back(r_contact_model_part.CreateNewCondition("LineCondition2D2N", 2, {{3, 4}}, p_properties));
    master_conditions.push_back(r_contact_model_part.CreateNewCondition("LineCondition2D2N", 3, {{5, 6}}, p_properties));
    auto& r_slave_geometry = p_slave_condition->GetGeometry();
    for (auto& r_node : r_slave_geometry) {
        r_node.Set(SLAVE, true);
        r_node.FastGetSolutionStepValue(NORMAL_Y) = -1.0;
        r_node.FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER) = -10.0;
        r_node.FastGetSolutionStepValue(UZAWA_TANGENT_MULTIPLIER_X) = 1.0;
        r_node.FastGetSolutionStepValue(UZAWA_TANGENT_MULTIPLIER_Y) = 5.0; // The normal component must be removed
    }
    r_slave_geometry[0].SetValue(FRICTION_COEFFICIENT, 0.9); // Stick
    r_slave_geometry[1].SetValue(FRICTION_COEFFICIENT, 0.1); // Slip

    const auto& r_reference_condition = dynamic_cast<const PairedCondition&>(KratosComponents<Condition>::Get("PenaltyFrictionalMortarContactCondition2D2N"));
    array_1d<double, 3> local_coordinates = ZeroVector(3);
    for (std::size_t i = 0; i < 2; ++i) {
        Condition::Pointer p_condition = r_reference_condition.Create(4 + i, p_slave_condition->pGetGeometry(), p_properties, master_conditions[i]->pGetGeometry());
        p_condition->SetValue(NORMAL, r_slave_geometry.UnitNormal(local_coordinates));
        p_condition->Set(ACTIVE, true);
        p_condition->Initialize(r_process_info);
        p_condition->InitializeSolutionStep(r_process_info);
        r_computing_model_part.AddCondition(p_condition);
    }

    // The slave slides to the left
    const double motion = 4.0e-3;
    for (auto& r_node : r_slave_geometry) r_node.X() -= motion;
    for (auto& r_condition : r_computing_model_part.Conditions()) r_condition.AddExplicitContribution(r_process_info); // The nodal WEIGHTED_GAP and WEIGHTED_SLIP

    std::vector<Vector> area(2);
    std::vector<Matrix> slip(2);
    for (std::size_t i = 0; i < 2; ++i) {
        r_computing_model_part.GetCondition(4 + i).Calculate(PAIR_NODAL_AREA, area[i], r_process_info);
        r_computing_model_part.GetCondition(4 + i).Calculate(PAIR_WEIGHTED_SLIP, slip[i], r_process_info);
    }

    const auto measures = UzawaUtilities::UpdateTangentMultiplier(r_model_part);

    const double tolerance = 1.0e-10;
    const double tangent_penalty = 0.5e3;
    for (std::size_t i_node = 0; i_node < 2; ++i_node) {
        const Node& r_node = r_slave_geometry[i_node];
        const double weighted_slip = r_node.GetValue(WEIGHTED_SLIP_X);
        const double total_area = area[0][i_node] + area[1][i_node];
        KRATOS_EXPECT_NEAR(slip[0](i_node, 0) + slip[1](i_node, 0), weighted_slip, tolerance);
        KRATOS_EXPECT_NEAR(weighted_slip, motion * total_area, 1.0e-5); // The areas of both steps are not exactly the same
        KRATOS_EXPECT_NEAR(weighted_slip, r_node.FastGetSolutionStepValue(WEIGHTED_SLIP_X), 1.0e-10); // The side is straight, so both definitions are equal

        // The offsets
        const double offset_1 = r_computing_model_part.GetCondition(4).GetValue(UZAWA_PAIR_SLIP_OFFSET)(i_node, 0);
        const double offset_2 = r_computing_model_part.GetCondition(5).GetValue(UZAWA_PAIR_SLIP_OFFSET)(i_node, 0);
        KRATOS_EXPECT_NEAR(offset_1 + offset_2, 0.0, tolerance);
        KRATOS_EXPECT_NEAR(slip[0](i_node, 0) - offset_1, area[0][i_node]/total_area * weighted_slip, tolerance);

        KRATOS_EXPECT_NEAR(r_node.FastGetSolutionStepValue(UZAWA_TANGENT_MULTIPLIER_Y), 0.0, tolerance);
    }

    // The node that sticks
    const double total_area = area[0][0] + area[1][0];
    const double multiplier = 1.0 + tangent_penalty * (area[0][0] * slip[0](0, 0) + area[1][0] * slip[1](0, 0))/total_area;
    KRATOS_EXPECT_NEAR(r_slave_geometry[0].FastGetSolutionStepValue(UZAWA_TANGENT_MULTIPLIER_X), multiplier, tolerance);
    KRATOS_EXPECT_TRUE(r_slave_geometry[0].IsNot(SLIP));

    // The node that slips, all the pairs are in the Coulomb limit
    KRATOS_EXPECT_NEAR(r_slave_geometry[1].FastGetSolutionStepValue(UZAWA_TANGENT_MULTIPLIER_X), 1.0, tolerance);
    KRATOS_EXPECT_TRUE(r_slave_geometry[1].Is(SLIP));

    KRATOS_EXPECT_EQ(measures.NumberOfSlipNodes, 1);
    KRATOS_EXPECT_NEAR(measures.MaximumStickSlip, motion, 1.0e-5);
    KRATOS_EXPECT_NEAR(measures.MultiplierChange, std::sqrt(std::pow(multiplier - 1.0, 2) + 2.0 * 25.0), 1.0e-8);
}

/**
* Checks that the penalty is scaled, and that it is recovered
*/
KRATOS_TEST_CASE_IN_SUITE(UzawaPenaltyScaler, KratosContactStructuralMechanicsFastSuite)
{
    Model model;
    ModelPart& r_model_part = model.CreateModelPart("Main", 2);
    ModelPart& r_contact_model_part = r_model_part.CreateSubModelPart("Contact");
    auto p_node_1 = r_contact_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto p_node_2 = r_contact_model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_model_part.GetProcessInfo()[INITIAL_PENALTY] = 0.3;
    p_node_1->SetValue(INITIAL_PENALTY, 0.7);

    {
        UzawaUtilities::PenaltyScaler penalty_scaler(r_model_part);
        for (const double factor : {10.0, 30.0}) { // Not accumulated
            penalty_scaler.Scale(factor);
            KRATOS_EXPECT_DOUBLE_EQ(r_model_part.GetProcessInfo()[INITIAL_PENALTY], factor * 0.3);
            KRATOS_EXPECT_DOUBLE_EQ(p_node_1->GetValue(INITIAL_PENALTY), factor * 0.7);
            KRATOS_EXPECT_FALSE(p_node_2->Has(INITIAL_PENALTY));
        }
    }
    KRATOS_EXPECT_EQ(r_model_part.GetProcessInfo()[INITIAL_PENALTY], 0.3);
    KRATOS_EXPECT_EQ(p_node_1->GetValue(INITIAL_PENALTY), 0.7);
    KRATOS_EXPECT_FALSE(p_node_2->Has(INITIAL_PENALTY));
}

} // namespace Kratos::Testing
