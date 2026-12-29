//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    SandboxApplication contributors
//

// System includes

// External includes

// Project includes
#include "includes/define_python.h"
#include "sandbox_application.h"
#include "sandbox_application_variables.h"
#include "custom_python/add_custom_strategies_to_python.h"
#include "custom_python/add_custom_utilities_to_python.h"

namespace Kratos::Python {

PYBIND11_MODULE(KratosSandboxApplication, m)
{
    namespace py = pybind11;

    py::class_<KratosSandboxApplication,
        KratosSandboxApplication::Pointer,
        KratosApplication>(m, "KratosSandboxApplication")
        .def(py::init<>())
        ;

    AddCustomStrategiesToPython(m);
    AddCustomUtilitiesToPython(m);

    // Registering variables in Python
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SANDBOX_KERNEL_ID)
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SANDBOX_KERNEL_KEY)
}

} // namespace Kratos::Python
