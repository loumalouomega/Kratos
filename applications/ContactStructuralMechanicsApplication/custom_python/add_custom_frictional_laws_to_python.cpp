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

/* Frictional laws */
#include "custom_frictional_laws/frictional_law.h"
#include "custom_frictional_laws/tresca_frictional_law.h"
#include "custom_frictional_laws/coulomb_frictional_law.h"
#include "custom_frictional_laws/capped_coulomb_frictional_law.h"
#include "custom_frictional_laws/smooth_capped_coulomb_frictional_law.h"
#include "custom_frictional_laws/power_law_frictional_law.h"
#include "custom_frictional_laws/wanheim_bay_frictional_law.h"
#include "custom_frictional_laws/static_dynamic_coulomb_frictional_law.h"
#include "custom_frictional_laws/slip_weakening_frictional_law.h"
#include "custom_frictional_laws/stribeck_frictional_law.h"
#include "custom_frictional_laws/rate_and_state_frictional_law.h"
#include "custom_frictional_laws/wear_coulomb_frictional_law.h"
#include "custom_frictional_laws/thermal_coulomb_frictional_law.h"
#include "custom_frictional_laws/orthotropic_coulomb_frictional_law.h"
#include "custom_frictional_laws/dahl_frictional_law.h"
#include "custom_frictional_laws/lugre_frictional_law.h"
#include "custom_frictional_laws/tabulated_coulomb_frictional_law.h"

namespace Kratos::Python
{
namespace py = pybind11;

void  AddCustomFrictionalLawsToPython(pybind11::module& m)
{
    using FrictionalLawVariableType = Variable<FrictionalLaw::Pointer>;

    // Base class
    py::class_<FrictionalLaw, typename FrictionalLaw::Pointer>(m, "FrictionalLaw")
    .def(py::init<>())
    .def("Clone", &FrictionalLaw::Clone, "Creates a copy of the law.")
    .def("Check", &FrictionalLaw::Check, py::arg("properties"), py::arg("process_info"), "Checks the parameters of the law.")
    .def("IsFrictionless", [](const FrictionalLaw& rLaw, const Properties& rProperties, const ProcessInfo& rCurrentProcessInfo) {
        const Node auxiliary_node(1, 0.0, 0.0, 0.0); // Without data, so only the properties and the process info are considered
        return rLaw.IsFrictionless(auxiliary_node, &rProperties, rCurrentProcessInfo);
    }, py::arg("properties"), py::arg("process_info"), "Tells if the threshold is always zero with the given parameters.")
    .def("GetParameterVariables", &FrictionalLaw::GetParameterVariables, py::return_value_policy::reference, "Returns the variables of the parameters of the law.")
    .def("GetFrictionCoefficient",&FrictionalLaw::GetFrictionCoefficient)
    .def("GetThresholdValue",&FrictionalLaw::GetThresholdValue)
    .def("Info", &FrictionalLaw::Info, "Returns the name of the law.")
    .def("__str__", PrintObject<FrictionalLaw>)
    ;

    // Derived classes
    py::class_<TrescaFrictionalLaw, typename TrescaFrictionalLaw::Pointer, FrictionalLaw>(m, "TrescaFrictionalLaw")
    .def(py::init<>())
    ;
    py::class_<CoulombFrictionalLaw, typename CoulombFrictionalLaw::Pointer, FrictionalLaw>(m, "CoulombFrictionalLaw")
    .def(py::init<>())
    ;
    py::class_<CappedCoulombFrictionalLaw, typename CappedCoulombFrictionalLaw::Pointer, FrictionalLaw>(m, "CappedCoulombFrictionalLaw")
    .def(py::init<>())
    ;
    py::class_<SmoothCappedCoulombFrictionalLaw, typename SmoothCappedCoulombFrictionalLaw::Pointer, FrictionalLaw>(m, "SmoothCappedCoulombFrictionalLaw")
    .def(py::init<>())
    ;
    py::class_<PowerLawFrictionalLaw, typename PowerLawFrictionalLaw::Pointer, FrictionalLaw>(m, "PowerLawFrictionalLaw")
    .def(py::init<>())
    ;
    py::class_<WanheimBayFrictionalLaw, typename WanheimBayFrictionalLaw::Pointer, FrictionalLaw>(m, "WanheimBayFrictionalLaw")
    .def(py::init<>())
    ;
    py::class_<StaticDynamicCoulombFrictionalLaw, typename StaticDynamicCoulombFrictionalLaw::Pointer, FrictionalLaw>(m, "StaticDynamicCoulombFrictionalLaw")
    .def(py::init<>())
    ;
    py::class_<SlipWeakeningFrictionalLaw, typename SlipWeakeningFrictionalLaw::Pointer, FrictionalLaw>(m, "SlipWeakeningFrictionalLaw")
    .def(py::init<>())
    ;
    py::class_<StribeckFrictionalLaw, typename StribeckFrictionalLaw::Pointer, FrictionalLaw>(m, "StribeckFrictionalLaw")
    .def(py::init<>())
    ;
    py::class_<RateAndStateFrictionalLaw, typename RateAndStateFrictionalLaw::Pointer, FrictionalLaw>(m, "RateAndStateFrictionalLaw")
    .def(py::init<>())
    ;
    py::class_<WearCoulombFrictionalLaw, typename WearCoulombFrictionalLaw::Pointer, FrictionalLaw>(m, "WearCoulombFrictionalLaw")
    .def(py::init<>())
    ;
    py::class_<ThermalCoulombFrictionalLaw, typename ThermalCoulombFrictionalLaw::Pointer, FrictionalLaw>(m, "ThermalCoulombFrictionalLaw")
    .def(py::init<>())
    ;
    py::class_<OrthotropicCoulombFrictionalLaw, typename OrthotropicCoulombFrictionalLaw::Pointer, FrictionalLaw>(m, "OrthotropicCoulombFrictionalLaw")
    .def(py::init<>())
    ;
    py::class_<DahlFrictionalLaw, typename DahlFrictionalLaw::Pointer, FrictionalLaw>(m, "DahlFrictionalLaw")
    .def(py::init<>())
    ;
    py::class_<LuGreFrictionalLaw, typename LuGreFrictionalLaw::Pointer, DahlFrictionalLaw>(m, "LuGreFrictionalLaw")
    .def(py::init<>())
    ;
    py::class_<TabulatedCoulombFrictionalLaw, typename TabulatedCoulombFrictionalLaw::Pointer, FrictionalLaw>(m, "TabulatedCoulombFrictionalLaw")
    .def(py::init<>())
    .def(py::init<Parameters>(), py::arg("table_settings"))
    ;

    // The laws used to depend on the geometry, the old names are kept as aliases
    for (const std::string geometry_name : {"2D2N", "3D3N", "3D4N", "3D3N4N", "3D4N3N"}) {
        for (const std::string normal_variation_name : {"", "NV"}) {
            for (const std::string law_name : {"FrictionalLaw", "TrescaFrictionalLaw", "CoulombFrictionalLaw"}) {
                m.attr((law_name + geometry_name + normal_variation_name).c_str()) = m.attr(law_name.c_str());
            }
        }
    }

    // Registered laws
    m.def("HasFrictionalLaw", [](const std::string& rName) {
        return KratosComponents<FrictionalLaw>::Has(rName);
    }, py::arg("name"), "Tells if there is a frictional law registered with the given name.");
    m.def("CreateFrictionalLaw", [](const std::string& rName) {
        KRATOS_ERROR_IF_NOT(KratosComponents<FrictionalLaw>::Has(rName)) << "The frictional law \"" << rName << "\" is not registered. Registered laws:" << KratosComponents<FrictionalLaw>() << std::endl;
        return KratosComponents<FrictionalLaw>::Get(rName).Clone();
    }, py::arg("name"), "Creates a new instance of the frictional law registered with the given name.");

    // Variable, and its access from the properties
    py::class_<FrictionalLawVariableType, VariableData>(m, "FrictionalLawVariable")
    .def("__str__", PrintObject<FrictionalLawVariableType>)
    ;

    auto properties = py::reinterpret_borrow<py::class_<Properties, Properties::Pointer, Properties::BaseType>>(py::type::of<Properties>());
    const auto set_law = [](Properties& rProperties, const FrictionalLawVariableType& rVariable, const FrictionalLaw::Pointer& pLaw) { rProperties.SetValue(rVariable, pLaw); };
    const auto get_law = [](const Properties& rProperties, const FrictionalLawVariableType& rVariable) { return rProperties.GetValue(rVariable); };
    properties
    .def("__setitem__", set_law)
    .def("__getitem__", get_law)
    .def("SetValue", set_law)
    .def("GetValue", get_law)
    .def("Has", [](const Properties& rProperties, const FrictionalLawVariableType& rVariable) { return rProperties.Has(rVariable); })
    ;
}

}  // namespace Kratos::Python.
