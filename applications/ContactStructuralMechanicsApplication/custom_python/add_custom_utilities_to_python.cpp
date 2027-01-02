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
#include "includes/define_python.h"
#include "custom_python/add_custom_utilities_to_python.h"

#include "spaces/ublas_space.h"
#include "linear_solvers/linear_solver.h"

/* Utilities */
#include "custom_python/process_factory_utility.h"
#include "custom_utilities/contact_utilities.h"
#include "custom_utilities/contact_interface_utility.h"
#include "custom_utilities/active_set_utilities.h"
#include "custom_utilities/frictional_law_utilities.h"
#include "custom_utilities/interface_preprocess.h"
#include "custom_utilities/self_contact_utilities.h"

namespace Kratos::Python
{
namespace py = pybind11;

void  AddCustomUtilitiesToPython(pybind11::module& m)
{
    // Process Factory utility
    py::class_<ProcessFactoryUtility, typename ProcessFactoryUtility::Pointer>(m, "ProcessFactoryUtility")
    .def(py::init<>())
    .def(py::init<py::list&>())
    .def(py::init<py::object&>())
    .def("AddProcess",&ProcessFactoryUtility::AddProcess)
    .def("AddProcesses",&ProcessFactoryUtility::AddProcesses)
    .def("ExecuteMethod",&ProcessFactoryUtility::ExecuteMethod)
    .def("ExecuteInitialize",&ProcessFactoryUtility::ExecuteInitialize)
    .def("ExecuteBeforeSolutionLoop",&ProcessFactoryUtility::ExecuteBeforeSolutionLoop)
    .def("ExecuteInitializeSolutionStep",&ProcessFactoryUtility::ExecuteInitializeSolutionStep)
    .def("ExecuteFinalizeSolutionStep",&ProcessFactoryUtility::ExecuteFinalizeSolutionStep)
    .def("ExecuteBeforeOutputStep",&ProcessFactoryUtility::ExecuteBeforeOutputStep)
    .def("ExecuteAfterOutputStep",&ProcessFactoryUtility::ExecuteAfterOutputStep)
    .def("ExecuteFinalize",&ProcessFactoryUtility::ExecuteFinalize)
    .def("IsOutputStep",&ProcessFactoryUtility::IsOutputStep)
    .def("PrintOutput",&ProcessFactoryUtility::PrintOutput)
    .def("Clear",&ProcessFactoryUtility::Clear)
    ;

    // Contact utilities
    py::class_<ContactUtilities, typename ContactUtilities::Pointer>(m, "ContactUtilities")
    .def(py::init<>())
    .def("CalculateRelativeSizeMesh",&ContactUtilities::CalculateRelativeSizeMesh)
    .def("CalculateMaxNodalH",&ContactUtilities::CalculateMaxNodalH)
    .def("CalculateMeanNodalH",&ContactUtilities::CalculateMeanNodalH)
    .def("CalculateMinimalNodalH",&ContactUtilities::CalculateMinimalNodalH)
    .def("CheckActivity",&ContactUtilities::CheckActivity)
    .def("CleanContactModelParts",&ContactUtilities::CleanContactModelParts)
    .def("ComputeExplicitContributionConditions",&ContactUtilities::ComputeExplicitContributionConditions)
    .def("ActivateConditionWithActiveNodes",&ContactUtilities::ActivateConditionWithActiveNodes)
    ;

    // Frictional law utilities
    auto frictional_law_utilities = m.def_submodule("FrictionalLawUtilities");
    frictional_law_utilities.def("FinalizeSolutionStep", &FrictionalLawUtilities::FinalizeSolutionStep);

    // Active set utilities
    auto active_set_utilities = m.def_submodule("ActiveSetUtilities");
    active_set_utilities.def("ComputePenaltyFrictionlessActiveSet",&ActiveSetUtilities::ComputePenaltyFrictionlessActiveSet);
    active_set_utilities.def("ComputePenaltyFrictionalActiveSet",[](ModelPart& rModelPart, const bool PureSlip, const std::size_t EchoLevel) {
        // The number of changes of the active and of the slip sets
        const auto changes = ActiveSetUtilities::ComputePenaltyFrictionalActiveSet(rModelPart, PureSlip, EchoLevel);
        return std::make_pair(changes[0], changes[1]);
    }, py::arg("model_part"), py::arg("pure_slip") = false, py::arg("echo_level") = 0);
    active_set_utilities.def("ComputeALMFrictionlessActiveSet",&ActiveSetUtilities::ComputeALMFrictionlessActiveSet);
    active_set_utilities.def("ComputeALMFrictionalActiveSet",[](ModelPart& rModelPart, const bool PureSlip, const std::size_t EchoLevel) {
        // The number of changes of the active and of the slip sets
        const auto changes = ActiveSetUtilities::ComputeALMFrictionalActiveSet(rModelPart, PureSlip, EchoLevel);
        return std::make_pair(changes[0], changes[1]);
    }, py::arg("model_part"), py::arg("pure_slip") = false, py::arg("echo_level") = 0);

    // Self-contact utilities
    auto self_contact_utilities = m.def_submodule("SelfContactUtilities");
    self_contact_utilities.def("ComputeSelfContactPairing",&SelfContactUtilities::ComputeSelfContactPairing);
    self_contact_utilities.def("FullAssignmentOfPairs",&SelfContactUtilities::FullAssignmentOfPairs);
    self_contact_utilities.def("NotPredefinedMasterSlave",&SelfContactUtilities::NotPredefinedMasterSlave);

    // Wear, heat of the friction and thermal contact
    py::class_<ContactInterfaceUtility, ContactInterfaceUtility::Pointer>(m, "ContactInterfaceUtility")
    .def(py::init<ModelPart&, ModelPart&, const double>(), py::arg("slave_model_part"), py::arg("master_model_part"), py::arg("search_distance") = 0.0)
    .def("UpdatePairs", &ContactInterfaceUtility::UpdatePairs)
    .def("GetNumberOfPairs", &ContactInterfaceUtility::GetNumberOfPairs)
    .def("UpdatePressure", &ContactInterfaceUtility::UpdatePressure)
    .def("CreateThermalConditions", &ContactInterfaceUtility::CreateThermalConditions)
    .def("CreateNitscheConditions", &ContactInterfaceUtility::CreateNitscheConditions)
    .def("UpdateNitscheResults", &ContactInterfaceUtility::UpdateNitscheResults)
    .def("AddWear", &ContactInterfaceUtility::AddWear, py::arg("slave_coefficient"), py::arg("master_coefficient"), py::arg("factors") = std::vector<std::pair<double, double>>(), py::arg("cycles") = 1.0, py::arg("maximum_increment") = 0.0)
    .def("MoveNodesByWear", &ContactInterfaceUtility::MoveNodesByWear)
    .def("CalculateFrictionHeat", &ContactInterfaceUtility::CalculateFrictionHeat)
    ;

    // Interface preprocess
    py::class_<InterfacePreprocessCondition, typename InterfacePreprocessCondition::Pointer>(m, "InterfacePreprocessCondition")
    .def(py::init<ModelPart&>())
    .def("GenerateInterfacePart",&InterfacePreprocessCondition::GenerateInterfacePart)
    ;
}

}  // namespace Kratos::Python.

