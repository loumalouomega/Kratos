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
#include "geometries/line_2d_2.h"

// Application includes
#include "contact_structural_mechanics_application_variables.h"
#include "custom_conditions/paired_condition.h"
#include "tests/cpp_tests/contact_structural_mechanics_fast_suite.h"

namespace Kratos::Testing
{

/// Slave cylindrical surface (radius 2, height 1) inside of a master one, separated by a gap. Both are rigidly slid after the first step
void CheckAxisymmetricWeightedGapAndSlip(
    const std::string& rConditionName,
    const bool IsFrictional
    )
{
    const double radius = 2.0;
    const double gap = 1.0e-3;
    const double slip = 1.0e-2;

    Model current_model;
    ModelPart& r_model_part = current_model.CreateModelPart("Main", 2);
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.AddNodalSolutionStepVariable(NORMAL);
    r_model_part.AddNodalSolutionStepVariable(WEIGHTED_GAP);
    r_model_part.AddNodalSolutionStepVariable(WEIGHTED_SLIP);
    r_model_part.AddNodalSolutionStepVariable(VECTOR_LAGRANGE_MULTIPLIER);

    auto& r_process_info = r_model_part.GetProcessInfo();
    r_process_info[DELTA_TIME] = 1.0;

    // The master is longer, so the slave is always completely projected
    auto p_slave = Kratos::make_shared<Line2D2<Node>>(r_model_part.CreateNewNode(1, radius, 1.0, 0.0), r_model_part.CreateNewNode(2, radius, 0.0, 0.0));
    auto p_master = Kratos::make_shared<Line2D2<Node>>(r_model_part.CreateNewNode(3, radius + gap, -1.0, 0.0), r_model_part.CreateNewNode(4, radius + gap, 2.0, 0.0));

    array_1d<double, 3> normal = ZeroVector(3);
    normal[0] = 1.0;
    for (auto& r_node : r_model_part.Nodes()) {
        r_node.FastGetSolutionStepValue(NORMAL) = r_node.Id() < 3 ? normal : array_1d<double, 3>(-normal);
    }

    const auto& r_reference_condition = dynamic_cast<const PairedCondition&>(KratosComponents<Condition>::Get(rConditionName));
    auto p_condition = r_reference_condition.Create(1, p_slave, r_model_part.CreateNewProperties(0), p_master);
    auto p_paired_condition = dynamic_cast<PairedCondition*>(p_condition.get());
    p_condition->SetValue(NORMAL, normal);
    p_paired_condition->SetPairedNormal(-normal);
    p_condition->Initialize(r_process_info);
    p_condition->InitializeSolutionStep(r_process_info);

    // Slide the slave along the axis of revolution
    for (IndexType i = 1; i < 3; ++i) {
        r_model_part.GetNode(i).Y() += slip;
    }
    p_condition->AddExplicitContribution(r_process_info);

    // The sum over the nodes is the integral over the surface of revolution
    const double area = 2.0 * Globals::Pi * radius;
    double weighted_gap = 0.0, weighted_slip = 0.0;
    for (IndexType i = 1; i < 3; ++i) {
        weighted_gap += r_model_part.GetNode(i).FastGetSolutionStepValue(WEIGHTED_GAP);
        weighted_slip += r_model_part.GetNode(i).FastGetSolutionStepValue(WEIGHTED_SLIP_Y);
    }
    KRATOS_EXPECT_NEAR(weighted_gap, gap * area, 1.0e-10);
    if (IsFrictional) {
        KRATOS_EXPECT_NEAR(std::abs(weighted_slip), slip * area, 1.0e-10);
    }
}

/**
* Checks that all the axisymmetric conditions integrate the weighted gap and slip over the surface of revolution
*/
KRATOS_TEST_CASE_IN_SUITE(AxisymmetricMortarContactConditionsWeightedGapAndSlip, KratosContactStructuralMechanicsFastSuite)
{
    for (const std::string variation : {"", "NV"}) {
        CheckAxisymmetricWeightedGapAndSlip("ALM" + variation + "FrictionlessAxisymMortarContactCondition2D2N", false);
        CheckAxisymmetricWeightedGapAndSlip("ALM" + variation + "FrictionlessComponentsAxisymMortarContactCondition2D2N", false);
        CheckAxisymmetricWeightedGapAndSlip("ALM" + variation + "FrictionalAxisymMortarContactCondition2D2N", true);
        CheckAxisymmetricWeightedGapAndSlip("Penalty" + variation + "FrictionlessAxisymMortarContactCondition2D2N", false);
        CheckAxisymmetricWeightedGapAndSlip("Penalty" + variation + "FrictionalAxisymMortarContactCondition2D2N", true);
    }
}

}  // namespace Kratos::Testing
