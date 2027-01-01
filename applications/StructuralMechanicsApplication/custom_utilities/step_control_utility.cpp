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
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"
#include "custom_utilities/step_control_utility.h"

namespace Kratos::StepControlUtility
{

template<class TDataType>
double CalculateMaximumNodalIncrement(
    const ModelPart& rModelPart,
    const Variable<TDataType>& rVariable)
{
    KRATOS_TRY

    KRATOS_ERROR_IF_NOT(rModelPart.HasNodalSolutionStepVariable(rVariable)) << rVariable.Name() << " is not a historical variable of \"" << rModelPart.FullName() << "\"." << std::endl;
    KRATOS_ERROR_IF(rModelPart.GetBufferSize() < 2) << "The increment of " << rVariable.Name() << " needs a buffer of two steps." << std::endl;
    const double maximum = block_for_each<MaxReduction<double>>(rModelPart.Nodes(), [&](const Node& rNode) {
        if constexpr (std::is_same_v<TDataType, double>) {
            return std::abs(rNode.FastGetSolutionStepValue(rVariable) - rNode.FastGetSolutionStepValue(rVariable, 1));
        } else {
            return norm_2(rNode.FastGetSolutionStepValue(rVariable) - rNode.FastGetSolutionStepValue(rVariable, 1));
        }
    });
    return std::max(0.0, rModelPart.GetCommunicator().GetDataCommunicator().MaxAll(maximum));

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

double CalculateMaximumOnIntegrationPoints(
    ModelPart& rModelPart,
    const Variable<double>& rVariable)
{
    KRATOS_TRY

    const auto& r_process_info = rModelPart.GetProcessInfo();
    const double maximum = block_for_each<MaxReduction<double>>(rModelPart.Elements(), std::vector<double>(), [&](Element& rElement, std::vector<double>& rValues) {
        double value = 0.0;
        if (!rElement.IsActive()) return value;
        rValues.clear();
        rElement.CalculateOnIntegrationPoints(rVariable, rValues, r_process_info);
        for (const double v : rValues) value = std::max(value, std::abs(v));
        return value;
    });
    return std::max(0.0, rModelPart.GetCommunicator().GetDataCommunicator().MaxAll(maximum));

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template double KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) CalculateMaximumNodalIncrement<double>(const ModelPart&, const Variable<double>&);
template double KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) CalculateMaximumNodalIncrement<array_1d<double, 3>>(const ModelPart&, const Variable<array_1d<double, 3>>&);

} // namespace Kratos::StepControlUtility
