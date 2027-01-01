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

// Application includes
#include "contact_structural_mechanics_application_variables.h"
#include "custom_utilities/active_set_anti_cycling.h"
#include "tests/cpp_tests/contact_structural_mechanics_fast_suite.h"

namespace Kratos::Testing
{

/**
* Checks the detection of a repeated active set, and that the set is kept and recovered
*/
KRATOS_TEST_CASE_IN_SUITE(ActiveSetAntiCycling, KratosContactStructuralMechanicsFastSuite)
{
    Model model;
    ModelPart& r_model_part = model.CreateModelPart("Main", 2);
    r_model_part.AddNodalSolutionStepVariable(LAGRANGE_MULTIPLIER_CONTACT_PRESSURE);
    ModelPart& r_contact_model_part = r_model_part.CreateSubModelPart("Contact");
    std::vector<Node::Pointer> nodes;
    for (std::size_t i = 0; i < 3; ++i) {
        nodes.push_back(r_contact_model_part.CreateNewNode(i + 1, static_cast<double>(i), 0.0, 0.0));
        nodes[i]->Set(SLAVE, true);
        nodes[i]->Set(ACTIVE, false);
    }

    // The set imposed in each iteration, as if it was computed from the solution
    const auto impose_active_set = [&nodes](const std::vector<bool>& rActive) {
        return [&nodes, rActive]() {
            std::size_t changes = 0;
            for (std::size_t i = 0; i < nodes.size(); ++i) {
                if (nodes[i]->Is(ACTIVE) != rActive[i]) {
                    nodes[i]->Set(ACTIVE, rActive[i]);
                    if (rActive[i]) nodes[i]->FastGetSolutionStepValue(LAGRANGE_MULTIPLIER_CONTACT_PRESSURE) = -1.0;
                    ++changes;
                }
            }
            return changes;
        };
    };
    const std::vector<bool> set_a{true, false, false}, set_b{true, true, false}, set_c{true, true, true};

    ActiveSetAntiCycling anti_cycling;
    const auto compute = [&](const int Iteration, const int Window, const std::vector<bool>& rActive) {
        r_model_part.GetProcessInfo()[NL_ITERATION_NUMBER] = Iteration;
        return anti_cycling.Compute(r_model_part, Window, impose_active_set(rActive));
    };

    // Disabled
    for (int i = 1; i < 10; ++i) {
        KRATOS_EXPECT_EQ(compute(i, 0, i%2 == 0 ? set_a : set_b) > 0, true);
        KRATOS_EXPECT_FALSE(anti_cycling.IsFrozen());
    }

    // A set that is repeated in consecutive iterations is not cycling
    compute(1, 3, set_a);
    KRATOS_EXPECT_EQ(compute(2, 3, set_a), 0);
    KRATOS_EXPECT_FALSE(anti_cycling.IsFrozen());

    // Cycle A - B - A
    KRATOS_EXPECT_EQ(compute(1, 3, set_c), 2);
    KRATOS_EXPECT_EQ(compute(2, 3, set_a), 2);
    KRATOS_EXPECT_EQ(compute(3, 3, set_b), 1);
    KRATOS_EXPECT_FALSE(anti_cycling.IsFrozen());
    KRATOS_EXPECT_EQ(compute(4, 3, set_a), 1);
    KRATOS_EXPECT_TRUE(anti_cycling.IsFrozen());

    // The set is kept, but the changes are not hidden
    nodes[1]->FastGetSolutionStepValue(LAGRANGE_MULTIPLIER_CONTACT_PRESSURE) = -0.25;
    KRATOS_EXPECT_EQ(compute(5, 3, set_b), 1);
    KRATOS_EXPECT_TRUE(nodes[0]->Is(ACTIVE));
    KRATOS_EXPECT_FALSE(nodes[1]->Is(ACTIVE));
    KRATOS_EXPECT_EQ(nodes[1]->FastGetSolutionStepValue(LAGRANGE_MULTIPLIER_CONTACT_PRESSURE), -0.25);

    // Without changes the set is the right one
    KRATOS_EXPECT_EQ(compute(6, 3, set_a), 0);

    // It is released after three iterations with changes
    compute(7, 3, set_b);
    compute(8, 3, set_b);
    KRATOS_EXPECT_FALSE(anti_cycling.IsFrozen());
    KRATOS_EXPECT_EQ(compute(9, 3, set_b), 1);
    KRATOS_EXPECT_TRUE(nodes[1]->Is(ACTIVE));

    // In the Uzawa outer loop the frozen set is enough, but it is notified
    ProcessInfo& r_process_info = r_model_part.GetProcessInfo();
    KRATOS_EXPECT_FALSE(r_process_info[ACTIVE_SET_IS_FROZEN]);
    compute(10, 3, set_a);
    KRATOS_EXPECT_TRUE(anti_cycling.IsFrozen());
    r_process_info[UZAWA_OUTER_ITERATION] = 1;
    KRATOS_EXPECT_EQ(compute(11, 3, set_b), 0);
    KRATOS_EXPECT_TRUE(r_process_info[ACTIVE_SET_IS_FROZEN]);
    KRATOS_EXPECT_EQ(compute(12, 3, set_a), 0); // The right one
    KRATOS_EXPECT_FALSE(r_process_info[ACTIVE_SET_IS_FROZEN]);
    r_process_info[UZAWA_OUTER_ITERATION] = 0;

    // A new step starts without history
    compute(1, 3, set_b);
    compute(2, 3, set_a);
    compute(3, 3, set_b);
    KRATOS_EXPECT_TRUE(anti_cycling.IsFrozen());
    compute(1, 3, set_a);
    KRATOS_EXPECT_FALSE(anti_cycling.IsFrozen());
    KRATOS_EXPECT_FALSE(nodes[1]->Is(ACTIVE));
}

} // namespace Kratos::Testing
