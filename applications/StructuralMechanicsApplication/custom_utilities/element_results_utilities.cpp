// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//

// System includes
#include <cmath>

// Project includes
#include "includes/variables.h"
#include "utilities/geometry_utilities.h"
#include "utilities/math_utils.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"

// Application includes
#include "custom_utilities/element_results_utilities.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

namespace ElementResultsUtilities
{

std::vector<double> CalculateWeights(
    Element& rElement,
    const ProcessInfo& rProcessInfo)
{
    std::vector<double> weights;
    rElement.CalculateOnIntegrationPoints(INTEGRATION_WEIGHT, weights, rProcessInfo);
    double sum = 0.0;
    for (const double weight : weights) sum += std::abs(weight);
    if (sum > 0.0) return weights;

    const auto& r_geometry = rElement.GetGeometry();
    const auto& r_integration_points = r_geometry.IntegrationPoints(rElement.GetIntegrationMethod());
    const Properties& r_properties = rElement.GetProperties();
    double section = 1.0;
    if (r_geometry.LocalSpaceDimension() == 1 && r_properties.Has(CROSS_AREA)) section = r_properties[CROSS_AREA];
    else if (r_geometry.LocalSpaceDimension() == 2 && r_properties.Has(THICKNESS)) section = r_properties[THICKNESS];
    weights.resize(r_integration_points.size());
    Matrix jacobian;
    for (std::size_t i = 0; i < weights.size(); ++i) {
        GeometryUtils::JacobianOnInitialConfiguration(r_geometry, r_integration_points[i], jacobian);
        weights[i] = section * r_integration_points[i].Weight() * std::abs(MathUtils<double>::GeneralizedDet(jacobian));
    }
    return weights;
}

/***********************************************************************************/
/***********************************************************************************/

double CalculateIntegral(
    ModelPart& rModelPart,
    const Variable<double>& rVariable)
{
    KRATOS_TRY

    const ProcessInfo& r_process_info = rModelPart.GetProcessInfo();
    const double integral = block_for_each<SumReduction<double>>(rModelPart.GetCommunicator().LocalMesh().Elements(), std::vector<double>(), [&](Element& rElement, std::vector<double>& rValues) {
        if (!rElement.IsActive()) return 0.0;
        rValues.clear();
        rElement.CalculateOnIntegrationPoints(rVariable, rValues, r_process_info);
        if (rValues.empty()) return 0.0;
        const auto weights = CalculateWeights(rElement, r_process_info);
        KRATOS_ERROR_IF(weights.size() != rValues.size()) << "The element " << rElement.Id() << " gives " << rValues.size() << " values of " << rVariable.Name()
            << " but it has " << weights.size() << " integration points." << std::endl;
        double element_integral = 0.0;
        for (std::size_t i = 0; i < weights.size(); ++i) element_integral += weights[i] * rValues[i];
        return element_integral;
    });
    return rModelPart.GetCommunicator().GetDataCommunicator().SumAll(integral);

    KRATOS_CATCH("")
}

} // namespace ElementResultsUtilities

} // namespace Kratos
