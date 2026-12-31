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

// System includes

// External includes

// Project includes
#include "includes/stream_serializer.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/structural_elements_constitutive_laws/thickness_integrated_composite_constitutive_law.h"
#include "tests/cpp_tests/constitutive_laws_fast_suite.h"

namespace Kratos::Testing
{

KRATOS_TEST_CASE_IN_SUITE(ThicknessIntegratedCompositeConstitutiveLawMissingLayers, KratosConstitutiveLawsFastSuite)
{
    // Two layers, but no subproperties
    ThicknessIntegratedCompositeConstitutiveLaw law({-0.25, 0.25}, {0.0, 90.0}, {0.5, 0.5});
    Properties properties;
    Geometry<Node> geometry;
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        law.InitializeMaterial(properties, geometry, Vector(0)),
        "The number of subproperties (0) is lower than the number of layers (2)");
}

KRATOS_TEST_CASE_IN_SUITE(ThicknessIntegratedCompositeConstitutiveLawSerialization, KratosConstitutiveLawsFastSuite)
{
    // The serializer checks that the names in save and load are the same
    ThicknessIntegratedCompositeConstitutiveLaw law({-0.25, 0.25}, {0.0, 90.0}, {0.5, 0.5});
    ThicknessIntegratedCompositeConstitutiveLaw loaded_law;
    StreamSerializer serializer(Serializer::SERIALIZER_TRACE_ERROR);
    serializer.save("Law", law);
    serializer.load("Law", loaded_law);

    // The number of layers is kept
    Properties properties;
    Geometry<Node> geometry;
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        loaded_law.InitializeMaterial(properties, geometry, Vector(0)),
        "The number of subproperties (0) is lower than the number of layers (2)");
}

} // namespace Kratos::Testing
