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
#include "includes/model_part.h"

namespace Kratos
{

/**
 * @namespace StepControlUtility
 * @ingroup StructuralMechanicsApplication
 * @brief Largest values of a step, to choose the size of the next one
 */
namespace StepControlUtility
{
    /// Largest change of a nodal variable in the step. For vectors, the norm of the change
    template<class TDataType>
    double KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) CalculateMaximumNodalIncrement(
        const ModelPart& rModelPart,
        const Variable<TDataType>& rVariable);

    /// Largest absolute value in the integration points. It is calculated with the current state, so the step can be finalized or not
    double KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) CalculateMaximumOnIntegrationPoints(
        ModelPart& rModelPart,
        const Variable<double>& rVariable);

} // namespace StepControlUtility

} // namespace Kratos
