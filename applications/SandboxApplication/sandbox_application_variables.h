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

#pragma once

// System includes
#include <string>

// External includes

// Project includes
#include "includes/define.h"
#include "containers/variable.h"

namespace Kratos
{

KRATOS_DEFINE_APPLICATION_VARIABLE(SANDBOX_APPLICATION, int, SANDBOX_KERNEL_ID)
KRATOS_DEFINE_APPLICATION_VARIABLE(SANDBOX_APPLICATION, std::string, SANDBOX_KERNEL_KEY)

} // namespace Kratos
