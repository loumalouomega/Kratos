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

// External includes
#include <gmock/gmock.h>
#include <gtest/gtest.h>

// Project includes
#include "sandbox_fast_suite.h"

namespace Kratos::Testing {

KratosSandboxFastSuite::KratosSandboxFastSuite()
    : KratosCoreFastSuite()
{
    mpSandboxApp = std::make_shared<KratosSandboxApplication>();
    this->ImportApplicationIntoKernel(mpSandboxApp);
}

} // namespace Kratos::Testing
