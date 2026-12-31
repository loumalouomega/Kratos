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

    // The pair. The length is 2, so the nodal area of both slave nodes is 1
    auto p_slave_1 = r_contact_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto p_slave_2 = r_contact_model_part.CreateNewNode(2, 2.0, 0.0, 0.0);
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

    const double tolerance = 1.0e-12;
    KRATOS_EXPECT_NEAR(p_slave_1->GetValue(NODAL_AREA), 1.0, 1.0e-6);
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

    KRATOS_EXPECT_NEAR(UzawaUtilities::CalculateMeanSlaveSize(r_model_part), 2.0, tolerance);

    // Without any contact the outer loop must converge at once
    p_slave_1->FastGetSolutionStepValue(WEIGHTED_GAP) = 1.0;
    UzawaUtilities::UpdateNormalMultiplier(r_model_part);
    const auto measures_open = UzawaUtilities::UpdateNormalMultiplier(r_model_part);
    KRATOS_EXPECT_EQ(measures_open.MultiplierRelativeChange, 0.0);
    KRATOS_EXPECT_EQ(measures_open.MaximumPenetration, 0.0);
    KRATOS_EXPECT_EQ(measures_open.NumberOfActiveNodes, 0);
}

} // namespace Kratos::Testing
