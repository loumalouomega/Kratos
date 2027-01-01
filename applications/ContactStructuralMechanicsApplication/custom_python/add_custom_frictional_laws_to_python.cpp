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
#include "custom_python/add_custom_frictional_laws_to_python.h"

/* Utilities */
#include "custom_frictional_laws/frictional_law.h"
#include "custom_frictional_laws/frictional_law_with_derivative.h"
#include "custom_frictional_laws/tresca_frictional_law.h"
#include "custom_frictional_laws/coulomb_frictional_law.h"
#include "custom_frictional_laws/general_frictional_law.h"
#include "contact_structural_mechanics_application_variables.h"

namespace Kratos::Python
{
namespace py = pybind11;

/**
 * @brief Registers frictional laws in the given module.
 * @param m the module to register the laws in
 * @param rEndName the name to append to the law names
 */
template< std::size_t TDim, std::size_t TNumNodes, bool TNormalVariation, std::size_t TNumNodesMaster>
void RegisterFrictionalLaws(py::module& m, const std::string& rEndName)
{
    // Base class
    using FrictionalLawWithDerivativeType = FrictionalLawWithDerivative<TDim, TNumNodes, TNormalVariation, TNumNodesMaster>;
    std::string name = "FrictionalLaw" + rEndName;
    py::class_<FrictionalLawWithDerivativeType, typename FrictionalLawWithDerivativeType::Pointer, FrictionalLaw>(m, name.c_str())
    .def(py::init<>())
    ;

    // Tresca frictional law
    using TrescaFrictionalLawType = TrescaFrictionalLaw<TDim, TNumNodes, TNormalVariation, TNumNodesMaster>;
    name = "TrescaFrictionalLaw" + rEndName;
    py::class_<TrescaFrictionalLawType, typename TrescaFrictionalLawType::Pointer, FrictionalLawWithDerivativeType>(m, name.c_str())
    .def(py::init<>())
    ;

    // Coulomb frictional law
    using CoulombFrictionalLawType = CoulombFrictionalLaw<TDim, TNumNodes, TNormalVariation, TNumNodesMaster>;
    name = "CoulombFrictionalLaw" + rEndName;
    py::class_<CoulombFrictionalLawType, typename CoulombFrictionalLawType::Pointer, FrictionalLawWithDerivativeType>(m, name.c_str())
    .def(py::init<>())
    ;
}

void  AddCustomFrictionalLawsToPython(pybind11::module& m)
{
    // State and threshold
    py::class_<FrictionalState>(m, "FrictionalState")
    .def(py::init<>())
    .def_readwrite("Pressure", &FrictionalState::Pressure)
    .def_readwrite("SlipVelocity", &FrictionalState::SlipVelocity)
    .def_readwrite("Temperature", &FrictionalState::Temperature)
    .def_readwrite("PressureSlipIntegral", &FrictionalState::PressureSlipIntegral)
    ;
    py::class_<FrictionalThreshold>(m, "FrictionalThreshold")
    .def_readonly("Value", &FrictionalThreshold::Value)
    .def_readonly("PressureDerivative", &FrictionalThreshold::PressureDerivative)
    .def_readonly("VelocityDerivative", &FrictionalThreshold::VelocityDerivative)
    ;

    // Base class
    py::class_<FrictionalLaw, typename FrictionalLaw::Pointer>(m, "FrictionalLaw")
    .def(py::init<>())
    .def("GetFrictionCoefficient",&FrictionalLaw::GetFrictionCoefficient)
    .def("GetThresholdValue",&FrictionalLaw::GetThresholdValue)
    .def("CalculateThreshold",&FrictionalLaw::CalculateThreshold)
    .def("InitialFrictionCoefficient",&FrictionalLaw::InitialFrictionCoefficient)
    // The law is a pointer variable, which has not a generic interface in Python
    .def("AssignToProperties",[](FrictionalLaw::Pointer pLaw, Properties& rProperties) { rProperties.SetValue(FRICTIONAL_LAW, pLaw); })
    .def("AssignToNodes",[](FrictionalLaw::Pointer pLaw, ModelPart::NodesContainerType& rNodes) { for (auto& r_node : rNodes) r_node.SetValue(FRICTIONAL_LAW, pLaw); })
    .def_static("IsInProperties",[](const Properties& rProperties) { return rProperties.Has(FRICTIONAL_LAW); })
    ;

    // Law with settings
    py::class_<GeneralFrictionalLaw, typename GeneralFrictionalLaw::Pointer, FrictionalLaw>(m, "GeneralFrictionalLaw")
    .def(py::init<Parameters>())
    ;

    // Register derived classes
    RegisterFrictionalLaws<2, 2, false, 2>(m, "2D2N");
    RegisterFrictionalLaws<3, 3, false, 3>(m, "3D3N");
    RegisterFrictionalLaws<3, 4, false, 4>(m, "3D4N");
    RegisterFrictionalLaws<3, 3, false, 4>(m, "3D3N4N");
    RegisterFrictionalLaws<3, 4, false, 3>(m, "3D4N3N");
    RegisterFrictionalLaws<2, 2, true, 2>(m, "2D2NNV");
    RegisterFrictionalLaws<3, 3, true, 3>(m, "3D3NNV");
    RegisterFrictionalLaws<3, 4, true, 4>(m, "3D4NNV");
    RegisterFrictionalLaws<3, 3, true, 4>(m, "3D3N4NNV");
    RegisterFrictionalLaws<3, 4, true, 3>(m, "3D4N3NNV");
}

}  // namespace Kratos::Python.
