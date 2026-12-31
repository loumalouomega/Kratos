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
#include "spaces/ublas_space.h"
#include "geometries/coupling_geometry.h"
#include "geometries/line_2d_2.h"
#include "tests/cpp_tests/contact_structural_mechanics_fast_suite.h"
#include "contact_structural_mechanics_application_variables.h"
#include "custom_frictional_laws/tresca_frictional_law.h"
#include "custom_utilities/active_set_utilities.h"

namespace Kratos::Testing
{
namespace
{

constexpr double Penalty = 100.0;
constexpr double ScaleFactor = 5.0;

/// Creates three slave nodes. The node 2 belongs to two paired conditions, the others to one
ModelPart& CreateContactModelPart(
    Model& rModel,
    FrictionalLaw::Pointer pLaw
    )
{
    ModelPart& r_model_part = rModel.CreateModelPart("Main", 3);
    ModelPart& r_contact_model_part = r_model_part.CreateSubModelPart("Contact");
    ModelPart& r_computing_model_part = r_model_part.CreateSubModelPart("ComputingContact");

    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.AddNodalSolutionStepVariable(NORMAL);
    r_model_part.AddNodalSolutionStepVariable(WEIGHTED_GAP);
    r_model_part.AddNodalSolutionStepVariable(WEIGHTED_SLIP);
    r_model_part.AddNodalSolutionStepVariable(VECTOR_LAGRANGE_MULTIPLIER);

    auto& r_process_info = r_model_part.GetProcessInfo();
    r_process_info[STEP] = 1;
    r_process_info[NL_ITERATION_NUMBER] = 1;
    r_process_info[INITIAL_PENALTY] = Penalty;
    r_process_info[SCALE_FACTOR] = ScaleFactor;
    r_process_info[TANGENT_FACTOR] = 1.0;

    PointerVector<Node> nodes;
    for (std::size_t i = 0; i < 3; ++i) {
        auto p_node = r_contact_model_part.CreateNewNode(i + 1, static_cast<double>(i), 0.0, 0.0);
        p_node->Set(SLAVE);
        p_node->Set(ACTIVE);
        p_node->Set(SLIP, false);
        p_node->SetValue(FRICTIONAL_LAW, pLaw);
        p_node->FastGetSolutionStepValue(NORMAL_Y) = 1.0;
        nodes.push_back(p_node);
    }

    auto p_properties = r_model_part.CreateNewProperties(1);
    for (std::size_t i = 0; i < 2; ++i) {
        auto p_line = Kratos::make_shared<Line2D2<Node>>(nodes(i), nodes(i + 1));
        auto p_condition = Kratos::make_intrusive<Condition>(i + 1, Kratos::make_shared<CouplingGeometry<Node>>(p_line, p_line), p_properties);
        r_computing_model_part.AddCondition(p_condition);
    }

    return r_model_part;
}

} // namespace

/**
* With a constant threshold, the penalty active set must consider that the nodal values are the sum of the contributions of the conditions
*/
KRATOS_TEST_CASE_IN_SUITE(PenaltyActiveSetTrescaContributions, KratosContactStructuralMechanicsFastSuite)
{
    Model current_model;
    ModelPart& r_model_part = CreateContactModelPart(current_model, Kratos::make_shared<TrescaFrictionalLaw>());

    // The tangential pressures accumulated in the nodes are 1.5, with a threshold of 1 for each condition
    for (auto& r_node : r_model_part.Nodes()) {
        r_node.SetValue(TRESCA_FRICTION_THRESHOLD, 1.0);
        r_node.FastGetSolutionStepValue(WEIGHTED_GAP) = -1.0;
        r_node.FastGetSolutionStepValue(WEIGHTED_SLIP_X) = 1.5/Penalty;
    }

    ActiveSetUtilities::ComputePenaltyFrictionalActiveSet(r_model_part);

    KRATOS_EXPECT_TRUE(r_model_part.GetNode(1).Is(SLIP));
    KRATOS_EXPECT_TRUE(r_model_part.GetNode(2).IsNot(SLIP)); // The threshold is 2
    KRATOS_EXPECT_TRUE(r_model_part.GetNode(3).Is(SLIP));
    KRATOS_EXPECT_NEAR(r_model_part.GetNode(1).GetValue(AUGMENTED_TANGENT_CONTACT_PRESSURE)[0], -1.0, 1.0e-12);

    // An isolated condition does not contribute
    r_model_part.GetCondition(2).Set(ISOLATED, true);
    ActiveSetUtilities::ComputePenaltyFrictionalActiveSet(r_model_part);
    KRATOS_EXPECT_TRUE(r_model_part.GetNode(2).Is(SLIP));
}

/**
* In the ALM formulation the threshold is compared with the augmented pressure, which is the traction, not with the Lagrange multiplier
*/
KRATOS_TEST_CASE_IN_SUITE(ALMActiveSetTrescaScaleFactor, KratosContactStructuralMechanicsFastSuite)
{
    Model current_model;
    ModelPart& r_model_part = CreateContactModelPart(current_model, Kratos::make_shared<TrescaFrictionalLaw>());

    const array_1d<double, 3> tangent_multiplier{0.9, 1.1, 1.1};
    for (auto& r_node : r_model_part.Nodes()) {
        r_node.SetValue(TRESCA_FRICTION_THRESHOLD, ScaleFactor);
        r_node.FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER_X) = tangent_multiplier[r_node.Id() - 1];
        r_node.FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER_Y) = -3.0;
    }

    ActiveSetUtilities::ComputeALMFrictionalActiveSet(r_model_part);

    KRATOS_EXPECT_TRUE(r_model_part.GetNode(1).IsNot(SLIP));
    KRATOS_EXPECT_TRUE(r_model_part.GetNode(2).Is(SLIP));
    KRATOS_EXPECT_TRUE(r_model_part.GetNode(3).Is(SLIP));
    KRATOS_EXPECT_NEAR(r_model_part.GetNode(2).GetValue(AUGMENTED_TANGENT_CONTACT_PRESSURE)[0], ScaleFactor, 1.0e-12);

    // Without threshold everything slips
    for (auto& r_node : r_model_part.Nodes()) r_node.SetValue(TRESCA_FRICTION_THRESHOLD, 0.0);
    ActiveSetUtilities::ComputeALMFrictionalActiveSet(r_model_part);
    KRATOS_EXPECT_TRUE(r_model_part.GetNode(1).Is(SLIP));
}

} // namespace Kratos::Testing
