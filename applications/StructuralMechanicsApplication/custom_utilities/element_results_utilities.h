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
#include <array>
#include <string>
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

    /**
     * @brief Values of a variable in the integration points of the active elements of a model part
     * @details The values are in the order of the elements, the points and the components (the rows of the matrices first), see GetResultsLayout
     * @tparam TDataType double, array_1d<double, 3>, Vector or Matrix
     */
    template<class TDataType>
    Vector KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) GetResults(
        ModelPart& rModelPart,
        const Variable<TDataType>& rVariable);

    /// Element, integration point and component of each value of GetResults
    template<class TDataType>
    std::vector<std::array<std::size_t, 3>> KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) GetResultsLayout(
        ModelPart& rModelPart,
        const Variable<TDataType>& rVariable);

    /// Components xx, yy, zz, xy, yz, xz of a tensor
    using SymmetricTensorType = std::array<double, 6>;

    /**
     * @brief Cauchy stress of each integration point, always with the component of the thickness
     * @details The elements of plane strain do not give that component. It is OUT_OF_PLANE_STRESS if the constitutive law gives it. Without plastic strain
     * it is the one of an isotropic elastic material, and with plastic strain there is an error
     */
    void KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) CalculateStresses(
        Element& rElement,
        std::vector<SymmetricTensorType>& rStresses,
        const ProcessInfo& rProcessInfo);

} // namespace ElementResultsUtilities

} // namespace Kratos
