//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

// System includes

// External includes

// Project includes
#include "containers/model.h"
#include "geometries/line_2d_2.h"
#include "includes/mortar_classes.h"
#include "testing/testing.h"

namespace Kratos::Testing
{

/**
 * Checks that u1old and u2old are the offsets from X1 and X2 to the positions of the previous step, so that
 * u1 - u1old and u2 - u2old are the displacement increments of the current step
 */
KRATOS_TEST_CASE_IN_SUITE(DerivativeDataFrictionalPreviousStepOffset, KratosCoreFastSuite)
{
    constexpr double tolerance = 1.0e-14;

    Model this_model;
    ModelPart& r_model_part = this_model.CreateModelPart("Main", 3);
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.AddNodalSolutionStepVariable(NORMAL);

    Line2D2<Node> slave(r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0), r_model_part.CreateNewNode(2, 1.0, 0.0, 0.0));
    Line2D2<Node> master(r_model_part.CreateNewNode(3, 1.0, 0.0, 0.0), r_model_part.CreateNewNode(4, 0.0, 0.0, 0.0));

    // The displacement increments differ from step to step
    for (auto& r_node : r_model_part.Nodes()) {
        const double id = r_node.Id();
        r_node.FastGetSolutionStepValue(DISPLACEMENT_X, 2) = 0.01 * id;
        r_node.FastGetSolutionStepValue(DISPLACEMENT_X, 1) = 0.03 * id;
        r_node.FastGetSolutionStepValue(DISPLACEMENT_X, 0) = 0.07 * id;
        r_node.FastGetSolutionStepValue(DISPLACEMENT_Y, 1) = -0.02 * id;
        r_node.FastGetSolutionStepValue(DISPLACEMENT_Y, 0) = 0.05;
    }

    ProcessInfo& r_process_info = r_model_part.GetProcessInfo();
    for (const int step : {1, 2, 5}) {
        r_process_info[STEP] = step;

        DerivativeDataFrictional<2, 2> derivative_data;
        derivative_data.Initialize(slave, r_process_info);
        derivative_data.UpdateMasterPair(master, r_process_info);

        for (std::size_t i = 0; i < 2; ++i) {
            const auto& r_slave_displacement = slave[i].FastGetSolutionStepValue(DISPLACEMENT);
            const auto& r_slave_previous_displacement = slave[i].FastGetSolutionStepValue(DISPLACEMENT, 1);
            const auto& r_master_displacement = master[i].FastGetSolutionStepValue(DISPLACEMENT);
            const auto& r_master_previous_displacement = master[i].FastGetSolutionStepValue(DISPLACEMENT, 1);
            for (std::size_t j = 0; j < 2; ++j) {
                KRATOS_EXPECT_NEAR(derivative_data.X1(i, j) + derivative_data.u1old(i, j), slave[i].GetInitialPosition()[j] + r_slave_previous_displacement[j], tolerance);
                KRATOS_EXPECT_NEAR(derivative_data.X2(i, j) + derivative_data.u2old(i, j), master[i].GetInitialPosition()[j] + r_master_previous_displacement[j], tolerance);
                KRATOS_EXPECT_NEAR(derivative_data.u1(i, j) - derivative_data.u1old(i, j), r_slave_displacement[j] - r_slave_previous_displacement[j], tolerance);
                KRATOS_EXPECT_NEAR(derivative_data.u2(i, j) - derivative_data.u2old(i, j), r_master_displacement[j] - r_master_previous_displacement[j], tolerance);
            }
        }
    }
}

} // namespace Kratos::Testing
