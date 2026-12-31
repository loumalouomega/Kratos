// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    PoromechanicsApplication developers
//

#pragma once

#include "poromechanics_application.h"
#include "structural_mechanics_application.h"
#include "testing/testing.h"

namespace Kratos::Testing {

class KratosPoromechanicsFastSuite : public KratosCoreFastSuite {
public:
  KratosPoromechanicsFastSuite();

private:
  KratosStructuralMechanicsApplication::Pointer mpStructuralMechanicsApp;
  KratosPoromechanicsApplication::Pointer mpPoromechanicsApp;
};

} // namespace Kratos::Testing
