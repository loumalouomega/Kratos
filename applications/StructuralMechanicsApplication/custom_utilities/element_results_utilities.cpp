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
#include "includes/constitutive_law.h"
#include "includes/kratos_components.h"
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

/***********************************************************************************/
/***********************************************************************************/

namespace
{
    std::size_t GetResultSize(const double&) { return 1; }
    std::size_t GetResultSize(const array_1d<double, 3>&) { return 3; }
    std::size_t GetResultSize(const Vector& rValue) { return rValue.size(); }
    std::size_t GetResultSize(const Matrix& rValue) { return rValue.size1() * rValue.size2(); }

    double GetResultComponent(const double& rValue, const std::size_t) { return rValue; }
    double GetResultComponent(const array_1d<double, 3>& rValue, const std::size_t Index) { return rValue[Index]; }
    double GetResultComponent(const Vector& rValue, const std::size_t Index) { return rValue[Index]; }
    double GetResultComponent(const Matrix& rValue, const std::size_t Index) { return rValue(Index / rValue.size2(), Index % rValue.size2()); }

    template<class TDataType>
    std::vector<std::vector<TDataType>> GetPointResults(
        ModelPart& rModelPart,
        const Variable<TDataType>& rVariable)
    {
        const ProcessInfo& r_process_info = rModelPart.GetProcessInfo();
        std::vector<std::vector<TDataType>> results(rModelPart.NumberOfElements());
        const auto it_begin = rModelPart.ElementsBegin();
        IndexPartition<std::size_t>(results.size()).for_each([&](const std::size_t i) {
            auto& r_element = *(it_begin + i);
            if (r_element.IsActive()) r_element.CalculateOnIntegrationPoints(rVariable, results[i], r_process_info);
        });
        return results;
    }
}

template<class TDataType>
Vector GetResults(
    ModelPart& rModelPart,
    const Variable<TDataType>& rVariable)
{
    KRATOS_TRY

    const auto results = GetPointResults(rModelPart, rVariable);
    std::size_t size = 0;
    for (const auto& r_points : results) for (const auto& r_value : r_points) size += GetResultSize(r_value);
    Vector values(size);
    std::size_t position = 0;
    for (const auto& r_points : results) {
        for (const auto& r_value : r_points) {
            for (std::size_t i = 0; i < GetResultSize(r_value); ++i) values[position++] = GetResultComponent(r_value, i);
        }
    }
    return values;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<class TDataType>
std::vector<std::array<std::size_t, 3>> GetResultsLayout(
    ModelPart& rModelPart,
    const Variable<TDataType>& rVariable)
{
    KRATOS_TRY

    const auto results = GetPointResults(rModelPart, rVariable);
    std::vector<std::array<std::size_t, 3>> layout;
    auto it_element = rModelPart.ElementsBegin();
    for (const auto& r_points : results) {
        const std::size_t id = (it_element++)->Id();
        for (std::size_t point = 0; point < r_points.size(); ++point) {
            for (std::size_t i = 0; i < GetResultSize(r_points[point]); ++i) layout.push_back({id, point, i});
        }
    }
    return layout;

    KRATOS_CATCH("")
}

template Vector KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) GetResults<double>(ModelPart&, const Variable<double>&);
template Vector KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) GetResults<array_1d<double, 3>>(ModelPart&, const Variable<array_1d<double, 3>>&);
template Vector KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) GetResults<Vector>(ModelPart&, const Variable<Vector>&);
template Vector KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) GetResults<Matrix>(ModelPart&, const Variable<Matrix>&);
template std::vector<std::array<std::size_t, 3>> KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) GetResultsLayout<double>(ModelPart&, const Variable<double>&);
template std::vector<std::array<std::size_t, 3>> KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) GetResultsLayout<array_1d<double, 3>>(ModelPart&, const Variable<array_1d<double, 3>>&);
template std::vector<std::array<std::size_t, 3>> KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) GetResultsLayout<Vector>(ModelPart&, const Variable<Vector>&);
template std::vector<std::array<std::size_t, 3>> KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) GetResultsLayout<Matrix>(ModelPart&, const Variable<Matrix>&);

/***********************************************************************************/
/***********************************************************************************/

void CalculateStresses(
    Element& rElement,
    std::vector<SymmetricTensorType>& rStresses,
    const ProcessInfo& rProcessInfo)
{
    KRATOS_TRY

    std::vector<Vector> stresses;
    rElement.CalculateOnIntegrationPoints(CAUCHY_STRESS_VECTOR, stresses, rProcessInfo);
    rStresses.assign(stresses.size(), SymmetricTensorType{});
    std::vector<ConstitutiveLaw::Pointer> laws;
    for (std::size_t i = 0; i < stresses.size(); ++i) {
        const Vector& r_stress = stresses[i];
        SymmetricTensorType& r_result = rStresses[i];
        if (r_stress.size() == 6 || r_stress.size() == 4) {
            std::copy(r_stress.begin(), r_stress.end(), r_result.begin());
        } else if (r_stress.size() == 3) {
            r_result[0] = r_stress[0];
            r_result[1] = r_stress[1];
            r_result[3] = r_stress[2];
            if (laws.empty()) rElement.CalculateOnIntegrationPoints(CONSTITUTIVE_LAW, laws, rProcessInfo);
            KRATOS_ERROR_IF(laws.size() != stresses.size() || !laws[i]) << "The element " << rElement.Id() << " does not give its constitutive laws." << std::endl;
            ConstitutiveLaw::Features features;
            laws[i]->GetLawFeatures(features);
            if (features.mOptions.Is(ConstitutiveLaw::PLANE_STRESS_LAW)) continue;
            // The variables of other applications
            if (KratosComponents<Variable<double>>::Has("OUT_OF_PLANE_STRESS")) {
                const auto& r_variable = KratosComponents<Variable<double>>::Get("OUT_OF_PLANE_STRESS");
                if (laws[i]->Has(r_variable)) {
                    r_result[2] = laws[i]->GetValue(r_variable, r_result[2]);
                    continue;
                }
            }
            if (KratosComponents<Variable<Vector>>::Has("PLASTIC_STRAIN_VECTOR")) {
                KRATOS_ERROR_IF(laws[i]->Has(KratosComponents<Variable<Vector>>::Get("PLASTIC_STRAIN_VECTOR"))) << "The law of the element " << rElement.Id()
                    << " does not give the stress of the thickness, OUT_OF_PLANE_STRESS. Use a three-dimensional law in PlaneStrainReduction2DLaw." << std::endl;
            }
            KRATOS_ERROR_IF_NOT(rElement.GetProperties().Has(POISSON_RATIO)) << "POISSON_RATIO is needed for the stress of the thickness of the element " << rElement.Id() << "." << std::endl;
            r_result[2] = rElement.GetProperties()[POISSON_RATIO] * (r_stress[0] + r_stress[1]);
        } else {
            KRATOS_ERROR << "The stress of the element " << rElement.Id() << " has " << r_stress.size() << " components. Only solid elements." << std::endl;
        }
    }

    KRATOS_CATCH("")
}

} // namespace ElementResultsUtilities

} // namespace Kratos
