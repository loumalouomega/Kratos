// KRATOS ___                _   _ _         _   _             __                       _
//       / __\___  _ __  ___| |_(_) |_ _   _| |_(_)_   _____  / /  __ ___      _____   /_\  _ __  _ __
//      / /  / _ \| '_ \/ __| __| | __| | | | __| \ \ / / _ \/ /  / _` \ \ /\ / / __| //_\\| '_ \| '_  |
//     / /__| (_) | | | \__ \ |_| | |_| |_| | |_| |\ V /  __/ /__| (_| |\ V  V /\__ \/  _  \ |_) | |_) |
//     \____/\___/|_| |_|___/\__|_|\__|\__,_|\__|_| \_/ \___\____/\__,_| \_/\_/ |___/\_/ \_/ .__/| .__/
//                                                                                         |_|   |_|
//
//  License:         BSD License
//                   license: structural_mechanics_application/license.txt
//
//  Main authors:    Alejandro Cornejo
//

// System includes

// External includes

// Project includes
#include "custom_python/add_custom_utilities_to_python.h"

// Utilities
#include "custom_utilities/material_point_driver.h"
#include "custom_utilities/material_stability_utility.h"


namespace Kratos::Python {

    void  AddCustomUtilitiesToPython(pybind11::module& m)
    {
        namespace py = pybind11;

        py::class_<MaterialStabilityUtility, MaterialStabilityUtility::Pointer>(m, "MaterialStabilityUtility")
            .def(py::init<ModelPart&>())
            .def("Initialize", &MaterialStabilityUtility::Initialize)
            .def("Update", &MaterialStabilityUtility::Update)
            .def_static("CalculateLocalization", [](const Matrix& rTangent, const Matrix& rReference) {
                const auto result = MaterialStabilityUtility::CalculateLocalization(rTangent, rReference);
                return std::make_tuple(result.Value, result.Direction);
            }, py::arg("tangent"), py::arg("reference"))
            .def_static("CalculateStressPathIndicator", &MaterialStabilityUtility::CalculateStressPathIndicator, py::arg("old_stress"), py::arg("new_stress"))
            ;

        py::class_<MaterialPointDriver, MaterialPointDriver::Pointer>(m, "MaterialPointDriver")
            .def(py::init<const ConstitutiveLaw&, Properties::Pointer>())
            .def(py::init<const ConstitutiveLaw&, Properties::Pointer, Parameters>())
            .def("Clone", &MaterialPointDriver::Clone)
            .def("RestartedCopy", &MaterialPointDriver::RestartedCopy)
            .def("Check", &MaterialPointDriver::Check)
            .def("SetTime", &MaterialPointDriver::SetTime)
            .def("SetTemperature", &MaterialPointDriver::SetTemperature)
            .def("SetInitialState", &MaterialPointDriver::SetInitialState)
            .def("CalculateStress", &MaterialPointDriver::CalculateStress)
            .def("CalculateTangent", &MaterialPointDriver::CalculateTangent)
            .def("CalculateNumericalTangent", &MaterialPointDriver::CalculateNumericalTangent, py::arg("strain"), py::arg("perturbation") = 0.0)
            .def("CalculateTangentError", &MaterialPointDriver::CalculateTangentError, py::arg("strain"), py::arg("perturbation") = 0.0)
            .def("SolveStep", &MaterialPointDriver::SolveStep)
            .def("FinalizeStep", &MaterialPointDriver::FinalizeStep)
            .def("GetConstitutiveLaw", &MaterialPointDriver::pGetConstitutiveLaw)
            .def("GetStrain", &MaterialPointDriver::GetStrain, py::return_value_policy::copy)
            .def("GetStress", &MaterialPointDriver::GetStress, py::return_value_policy::copy)
            .def("GetProcessInfo", &MaterialPointDriver::GetProcessInfo, py::return_value_policy::reference_internal)
            .def("GetConstitutiveLawParameters", &MaterialPointDriver::GetConstitutiveLawParameters, py::return_value_policy::reference_internal)
            .def("GetNumberOfIterations", &MaterialPointDriver::GetNumberOfIterations)
            .def_static("GetDefaultParameters", &MaterialPointDriver::GetDefaultParameters)
            ;
    }

}  // namespace Kratos::Python..

