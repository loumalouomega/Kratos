// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//

#pragma once

// System includes
#include <vector>

// Project includes
#include "includes/model_part.h"

namespace Kratos
{

/**
 * @namespace ElementResultsUtilities
 * @ingroup StructuralMechanicsApplication
 * @brief Integrals of the results of the elements
 */
namespace ElementResultsUtilities
{
    /**
     * @brief Volume of each integration point, without deformation
     * @details It is INTEGRATION_WEIGHT if the element gives it. If not, it is computed with the geometry, and with CROSS_AREA in the lines
     * and THICKNESS in the surfaces if they are in the properties
     */
    std::vector<double> KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) CalculateWeights(
        Element& rElement,
        const ProcessInfo& rProcessInfo);

    /// Integral of a variable over the active elements of a model part, in all the processes. It is zero in the elements that do not give the variable
    double KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) CalculateIntegral(
        ModelPart& rModelPart,
        const Variable<double>& rVariable);

} // namespace ElementResultsUtilities

} // namespace Kratos
