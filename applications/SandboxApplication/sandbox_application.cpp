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
#include "sandbox_application.h"
#include "sandbox_application_variables.h"

namespace Kratos {

KratosSandboxApplication::KratosSandboxApplication()
    : KratosApplication("SandboxApplication")
{
}

void KratosSandboxApplication::Register()
{
    KRATOS_INFO("") << "Initializing KratosSandboxApplication..." << std::endl;

    KRATOS_REGISTER_VARIABLE(SANDBOX_KERNEL_ID)
    KRATOS_REGISTER_VARIABLE(SANDBOX_KERNEL_KEY)
}

}  // namespace Kratos.
