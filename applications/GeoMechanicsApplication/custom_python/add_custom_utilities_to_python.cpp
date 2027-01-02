// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//  Main authors:    Ignasi de Pouplana,
//                   Vahid Galavi
//

// External includes

// Project includes
#include "custom_python/add_custom_utilities_to_python.h"

#include "custom_utilities/excavation_utilities.h"
#include "custom_utilities/liquefaction_utility.h"
#include "custom_utilities/node_utilities.h"
#include "custom_utilities/process_utilities.h"
#include "custom_utilities/thermal_coupling_utilities.h"
#include "custom_workflows/custom_workflow_factory.h"
#include "custom_workflows/dgeoflow.h"
#include "custom_workflows/dgeosettlement.hpp"

namespace Kratos::Python
{

void AddCustomUtilitiesToPython(const pybind11::module& rModule)
{
    pybind11::class_<NodeUtilities>(rModule, "NodeUtilities")
        .def("AssignUpdatedVectorVariableToNodes", &NodeUtilities::AssignUpdatedVectorVariableToNodes);

    pybind11::class_<CustomWorkflowFactory>(rModule, "CustomWorkflowFactory")
        .def_static("CreateKratosGeoSettlement", &CustomWorkflowFactory::CreateKratosGeoSettlement,
                    pybind11::return_value_policy::take_ownership)
        .def_static("CreateKratosGeoFlow", &CustomWorkflowFactory::CreateKratosGeoFlow,
                    pybind11::return_value_policy::take_ownership);

    pybind11::class_<KratosGeoSettlement>(rModule, "KratosGeoSettlement").def("RunStage", &KratosGeoSettlement::RunStage);

    pybind11::class_<KratosExecute>(rModule, "KratosExecute").def("ExecuteFlowAnalysis", &KratosExecute::ExecuteFlowAnalysis);
    pybind11::class_<KratosExecute::CriticalHeadInfo>(rModule, "KratosExecuteCriticalHeadInfo")
        .def(pybind11::init<double, double, double>());
    pybind11::class_<KratosExecute::CallBackFunctions>(rModule, "KratosExecuteCallBackFunctions")
        .def(pybind11::init<std::function<void(const char*)>, std::function<void(double)>,
                            std::function<void(const char*)>, std::function<bool()>>());

    pybind11::class_<ProcessUtilities>(rModule, "ProcessUtilities")
        .def_static("AddProcessesSubModelPartListToSolverSettings",
                    &ProcessUtilities::AddProcessesSubModelPartListToSolverSettings,
                    pybind11::arg("project_parameters"), pybind11::arg("solver_settings"));

    pybind11::class_<LiquefactionUtility>(rModule, "LiquefactionUtility")
        .def(pybind11::init<ModelPart&, const std::string&, std::size_t, double>(), pybind11::arg("model_part"),
             pybind11::arg("method") = "vertical_stress", pybind11::arg("vertical_axis") = 1, pybind11::arg("minimum_stress") = 0.0)
        .def("SetReference", &LiquefactionUtility::SetReference)
        .def("Update", [](LiquefactionUtility& rUtility, double Limit) {
            const auto summary = rUtility.Update(Limit);
            return pybind11::make_tuple(summary.Maximum, summary.ElementId, summary.LiquefiedSize);
        }, pybind11::arg("limit") = 0.8);

    pybind11::class_<ExcavationUtilities>(rModule, "ExcavationUtilities")
        .def_static("CalculateWallForces", [](ModelPart& rExcavatedModelPart) {
            const auto result = ExcavationUtilities::CalculateWallForces(rExcavatedModelPart);
            return pybind11::make_tuple(result.NodeIds, result.Forces, result.Normals, result.Area);
        }, pybind11::arg("excavated_model_part"));

    pybind11::class_<ThermalCouplingUtilities>(rModule, "ThermalCouplingUtilities")
        .def_static("CreateThermalModelPart", &ThermalCouplingUtilities::CreateThermalModelPart)
        .def_static("CreateMechanicalModelPart", &ThermalCouplingUtilities::CreateMechanicalModelPart)
        .def_static("CreateCoupledModelPart", &ThermalCouplingUtilities::CreateCoupledModelPart)
        .def_static("SynchroniseActivity", &ThermalCouplingUtilities::SynchroniseActivity);
}

} // Namespace Kratos::Python.
