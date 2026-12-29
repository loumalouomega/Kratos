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

// Project includes
#include "sandbox_application.h"
#include "testing/testing.h"

namespace Kratos::Testing {

class KratosSandboxFastSuite : public KratosCoreFastSuite {
public:
    KratosSandboxFastSuite();

private:
    KratosSandboxApplication::Pointer mpSandboxApp;
};

} // namespace Kratos::Testing
