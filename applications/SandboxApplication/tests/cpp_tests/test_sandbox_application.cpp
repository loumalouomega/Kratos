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

// Project includes
#include "includes/kratos_components.h"
#include "sandbox_application_variables.h"
#include "sandbox_fast_suite.h"

namespace Kratos::Testing {

KRATOS_TEST_CASE_IN_SUITE(SandboxApplication_VariablesRegistered, KratosSandboxFastSuite)
{
    KRATOS_EXPECT_TRUE(KratosComponents<VariableData>::Has("SANDBOX_KERNEL_ID"));
    KRATOS_EXPECT_TRUE(KratosComponents<VariableData>::Has("SANDBOX_KERNEL_KEY"));
}

} // namespace Kratos::Testing
