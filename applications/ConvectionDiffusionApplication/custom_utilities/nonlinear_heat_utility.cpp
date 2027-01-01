// KRATOS ___ ___  _  ___   __   ___ ___ ___ ___
//       / __/ _ \| \| \ \ / /__|   \_ _| __| __|
//      | (_| (_) | .` |\ V /___| |) | || _|| _|
//       \___\___/|_|\_| \_/    |___/___|_| |_|  APPLICATION
//
//  License: BSD License
//                   Kratos default license: kratos/license.txt
//

// Project includes
#include "includes/convection_diffusion_settings.h"
#include "utilities/atomic_utilities.h"
#include "utilities/parallel_utilities.h"
#include "utilities/variable_utils.h"

// Application includes
#include "custom_utilities/nonlinear_diffusion_law.h"
#include "custom_utilities/nonlinear_heat_utility.h"

namespace Kratos
{

double NonlinearHeatUtility::CalculateStoredAmount(ModelPart& rModelPart)
{
    const auto& r_process_info = rModelPart.GetProcessInfo();
    const double amount = block_for_each<SumReduction<double>>(rModelPart.GetCommunicator().LocalMesh().Elements(), [&](Element& rElement) {
        if (!rElement.IsActive()) return 0.0;
        double value = 0.0;
        rElement.Calculate(ENTHALPY, value, r_process_info);
        return value;
    });
    return rModelPart.GetCommunicator().GetDataCommunicator().SumAll(amount);
}

double NonlinearHeatUtility::CalculateOutwardFlux(ModelPart& rModelPart)
{
    const auto& r_process_info = rModelPart.GetProcessInfo();
    const double flux = block_for_each<SumReduction<double>>(rModelPart.GetCommunicator().LocalMesh().Conditions(), Vector(), [&](Condition& rCondition, Vector& rTls) {
        if (!rCondition.IsActive()) return 0.0;
        rCondition.CalculateRightHandSide(rTls, r_process_info);
        return -sum(rTls);
    });
    return rModelPart.GetCommunicator().GetDataCommunicator().SumAll(flux);
}

void NonlinearHeatUtility::CalculateNodalHumidity(ModelPart& rModelPart)
{
    KRATOS_TRY

    const auto& r_unknown = rModelPart.GetProcessInfo()[CONVECTION_DIFFUSION_SETTINGS]->GetUnknownVariable();
    KRATOS_ERROR_IF_NOT(rModelPart.HasNodalSolutionStepVariable(RELATIVE_HUMIDITY)) << "RELATIVE_HUMIDITY is not a variable of " << rModelPart.FullName() << std::endl;
    const bool has_temperature = rModelPart.HasNodalSolutionStepVariable(TEMPERATURE);

    VariableUtils().SetHistoricalVariableToZero(RELATIVE_HUMIDITY, rModelPart.Nodes());
    VariableUtils().SetNonHistoricalVariableToZero(NODAL_AREA, rModelPart.Nodes());
    block_for_each(rModelPart.Elements(), [&](Element& rElement) {
        const auto& r_properties = rElement.GetProperties();
        if (!rElement.IsActive() || !NonlinearDiffusionLaw::HasSorptionCurve(r_unknown, r_properties)) return;
        for (auto& r_node : rElement.GetGeometry()) {
            const double temperature = has_temperature ? r_node.FastGetSolutionStepValue(TEMPERATURE) : NonlinearDiffusionLaw::GetReferenceTemperature(r_properties);
            const double humidity = NonlinearDiffusionLaw::CalculateHumidity(r_node.FastGetSolutionStepValue(r_unknown), temperature, r_unknown, r_properties).Value;
            AtomicAdd(r_node.FastGetSolutionStepValue(RELATIVE_HUMIDITY), humidity);
            AtomicAdd(r_node.GetValue(NODAL_AREA), 1.0);
        }
    });
    rModelPart.GetCommunicator().AssembleCurrentData(RELATIVE_HUMIDITY);
    rModelPart.GetCommunicator().AssembleNonHistoricalData(NODAL_AREA);
    block_for_each(rModelPart.Nodes(), [](Node& rNode) {
        const double number = rNode.GetValue(NODAL_AREA);
        // The nodes without a material with water are neither dry nor wet for the laws
        rNode.FastGetSolutionStepValue(RELATIVE_HUMIDITY) = number > 0.0 ? rNode.FastGetSolutionStepValue(RELATIVE_HUMIDITY) / number : 1.0;
    });

    KRATOS_CATCH("")
}

} // namespace Kratos
