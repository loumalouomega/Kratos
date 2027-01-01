//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//

#pragma once

// Project includes
#include "containers/array_1d.h"
#include "includes/model_part.h"

namespace Kratos
{

/**
 * @namespace RotatingBodyLoadUtility
 * @ingroup StructuralMechanicsApplication
 * @brief Inertia forces in a frame that rotates
 */
namespace RotatingBodyLoadUtility
{
    /// VOLUME_ACCELERATION in all the nodes: a constant part, the centrifugal one and the one of the angular acceleration, in the initial position
    void KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) SetVolumeAcceleration(
        ModelPart& rModelPart,
        const array_1d<double, 3>& rAngularVelocity,
        const array_1d<double, 3>& rAngularAcceleration,
        const array_1d<double, 3>& rCenter,
        const array_1d<double, 3>& rConstantAcceleration);

    /// Creates a RotatingBodyLoadCondition for each element, with the same geometry and properties, in a new sub model part
    ModelPart& KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) CreateConditions(
        ModelPart& rModelPart,
        const std::string& rSubModelPartName);

    /// Sets the values of the conditions of a model part
    void KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) SetRotation(
        ModelPart& rConditionsModelPart,
        const array_1d<double, 3>& rAngularVelocity,
        const array_1d<double, 3>& rAngularAcceleration,
        const array_1d<double, 3>& rCenter);

} // namespace RotatingBodyLoadUtility

} // namespace Kratos
