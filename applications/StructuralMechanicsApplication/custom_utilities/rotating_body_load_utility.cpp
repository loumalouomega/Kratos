//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//

// Project includes
#include "includes/data_communicator.h"
#include "utilities/math_utils.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"
#include "custom_conditions/rotating_body_load_condition.h"
#include "custom_utilities/rotating_body_load_utility.h"

namespace Kratos::RotatingBodyLoadUtility
{

void SetVolumeAcceleration(
    ModelPart& rModelPart,
    const array_1d<double, 3>& rAngularVelocity,
    const array_1d<double, 3>& rAngularAcceleration,
    const array_1d<double, 3>& rCenter,
    const array_1d<double, 3>& rConstantAcceleration)
{
    const double square = inner_prod(rAngularVelocity, rAngularVelocity);
    block_for_each(rModelPart.Nodes(), [&](Node& rNode) {
        const array_1d<double, 3> position = rNode.GetInitialPosition() - rCenter;
        noalias(rNode.FastGetSolutionStepValue(VOLUME_ACCELERATION)) = rConstantAcceleration + square * position - inner_prod(rAngularVelocity, position) * rAngularVelocity
            - MathUtils<double>::CrossProduct(rAngularAcceleration, position);
    });
}

/***********************************************************************************/
/***********************************************************************************/

ModelPart& CreateConditions(
    ModelPart& rModelPart,
    const std::string& rSubModelPartName)
{
    KRATOS_TRY

    const auto& r_communicator = rModelPart.GetCommunicator().GetDataCommunicator();
    const std::size_t last_id = r_communicator.MaxAll(block_for_each<MaxReduction<std::size_t>>(rModelPart.GetRootModelPart().Conditions(), [](const Condition& rCondition) { return rCondition.Id(); }));
    const int number_of_elements = rModelPart.NumberOfElements();
    std::size_t id = (rModelPart.GetRootModelPart().GetCommunicator().GlobalNumberOfConditions() > 0 ? last_id : 0) + r_communicator.ScanSum(number_of_elements) - number_of_elements;

    auto& r_sub_model_part = rModelPart.CreateSubModelPart(rSubModelPartName);
    r_sub_model_part.AddNodes(rModelPart.NodesBegin(), rModelPart.NodesEnd());
    for (auto& r_element : rModelPart.Elements()) {
        auto p_condition = Kratos::make_intrusive<RotatingBodyLoadCondition>(++id, r_element.pGetGeometry(), r_element.pGetProperties());
        r_sub_model_part.AddCondition(p_condition);
    }
    return r_sub_model_part;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void SetRotation(
    ModelPart& rConditionsModelPart,
    const array_1d<double, 3>& rAngularVelocity,
    const array_1d<double, 3>& rAngularAcceleration,
    const array_1d<double, 3>& rCenter)
{
    block_for_each(rConditionsModelPart.Conditions(), [&](Condition& rCondition) {
        rCondition.SetValue(ANGULAR_VELOCITY, rAngularVelocity);
        rCondition.SetValue(ANGULAR_ACCELERATION, rAngularAcceleration);
        rCondition.SetValue(ROTATION_CENTER, rCenter);
    });
}

} // namespace Kratos::RotatingBodyLoadUtility
