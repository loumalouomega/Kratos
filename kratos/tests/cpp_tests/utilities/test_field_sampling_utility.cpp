//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//

// Project includes
#include "containers/model.h"
#include "testing/testing.h"
#include "utilities/field_sampling_utility.h"

namespace Kratos::Testing
{

KRATOS_TEST_CASE_IN_SUITE(FieldSamplingUtilityPrism, KratosCoreFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("Main");
    r_model_part.AddNodalSolutionStepVariable(TEMPERATURE);
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    const std::vector<std::array<double, 3>> coordinates{{0,0,0}, {2,0,0}, {0,1,0}, {0,0,3}, {2,0,3}, {0,1,3}};
    std::vector<ModelPart::IndexType> ids;
    for (const auto& r_x : coordinates) {
        ids.push_back(ids.size() + 1);
        auto p_node = r_model_part.CreateNewNode(ids.back(), r_x[0], r_x[1], r_x[2]);
        p_node->FastGetSolutionStepValue(TEMPERATURE) = 1.0 + 2.0 * r_x[0] + 3.0 * r_x[1] * r_x[2];
        p_node->FastGetSolutionStepValue(DISPLACEMENT)[1] = r_x[2];
        // The results are in the configuration without deformation
        p_node->X() += 1.0;
    }
    r_model_part.CreateNewElement("Element3D6N", 1, ids, r_model_part.CreateNewProperties(1));

    const FieldSamplingUtility utility(r_model_part, 4);
    const auto& r_points = utility.GetPoints();
    const auto& r_weights = utility.GetWeights();
    const Matrix values = utility.CalculateValues(TEMPERATURE);
    const Matrix gradients = utility.CalculateGradients(TEMPERATURE);
    const Matrix vector_gradients = utility.CalculateGradients(DISPLACEMENT);
    KRATOS_EXPECT_EQ(values.size1(), r_weights.size());

    // Integral of x^4 and volume
    double volume = 0.0, integral = 0.0;
    for (std::size_t i = 0; i < r_weights.size(); ++i) {
        volume += r_weights[i];
        integral += r_weights[i] * std::pow(r_points(i, 0), 4);
        KRATOS_EXPECT_NEAR(values(i, 0), 1.0 + 2.0 * r_points(i, 0) + 3.0 * r_points(i, 1) * r_points(i, 2), 1.0e-12);
        KRATOS_EXPECT_NEAR(gradients(i, 0), 2.0, 1.0e-12);
        KRATOS_EXPECT_NEAR(gradients(i, 1), 3.0 * r_points(i, 2), 1.0e-12);
        KRATOS_EXPECT_NEAR(gradients(i, 2), 3.0 * r_points(i, 1), 1.0e-12);
        for (std::size_t j = 0; j < 9; ++j) KRATOS_EXPECT_NEAR(vector_gradients(i, j), j == 5 ? 1.0 : 0.0, 1.0e-12);
    }
    KRATOS_EXPECT_NEAR(volume, 3.0, 1.0e-12);
    KRATOS_EXPECT_NEAR(integral, 3.0 * 32.0 / 30.0, 1.0e-12);
}

} // namespace Kratos::Testing
