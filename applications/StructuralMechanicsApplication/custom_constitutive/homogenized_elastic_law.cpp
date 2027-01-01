//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//



// System includes
#include <algorithm>

// Project includes
#include "includes/checks.h"
#include "includes/mat_variables.h"
#include "utilities/math_utils.h"

// Application includes
#include "custom_constitutive/homogenized_elastic_law.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

template<std::size_t TStrainSize>
void HomogenizedElasticLaw<TStrainSize>::GetLawFeatures(Features& rFeatures)
{
    rFeatures.mOptions.Set(INFINITESIMAL_STRAINS);
    rFeatures.mOptions.Set(ANISOTROPIC);
    rFeatures.mStrainMeasures.push_back(StrainMeasure_Infinitesimal);
    rFeatures.mStrainSize = TStrainSize;
    rFeatures.mSpaceDimension = WorkingSpaceDimension();
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
void HomogenizedElasticLaw<TStrainSize>::CalculateProperties(
    ConstitutiveLaw::Parameters& rValues,
    Matrix& rStiffness,
    Vector& rFreeStrain) const
{
    const auto& r_properties = rValues.GetMaterialProperties();
    const auto& r_geometry = rValues.GetElementGeometry();
    const bool has_temperatures = r_properties.Has(HOMOGENIZATION_TEMPERATURES);
    const bool has_expansion = r_properties.Has(THERMAL_EXPANSION_VECTORS);

    double temperature = 0.0;
    if (has_temperatures || has_expansion) {
        if (rValues.IsSetShapeFunctionsValues()) {
            const auto& r_functions = rValues.GetShapeFunctionsValues();
            for (std::size_t i = 0; i < r_geometry.size(); ++i) temperature += r_functions[i] * r_geometry[i].FastGetSolutionStepValue(TEMPERATURE);
        } else {
            for (const auto& r_node : r_geometry) temperature += r_node.FastGetSolutionStepValue(TEMPERATURE) / r_geometry.size();
        }
    }

    // Matrices of the tables, and weight of the second one
    std::size_t first = 0, second = 0;
    double weight = 0.0;
    if (has_temperatures) {
        const auto& r_temperatures = r_properties[HOMOGENIZATION_TEMPERATURES];
        second = std::upper_bound(r_temperatures.begin(), r_temperatures.end(), temperature) - r_temperatures.begin();
        first = second > 0 ? second - 1 : 0;
        second = std::min<std::size_t>(second, r_temperatures.size() - 1);
        if (second > first) weight = (temperature - r_temperatures[first]) / (r_temperatures[second] - r_temperatures[first]);
    }
    const auto get_matrix = [&](const std::size_t Index) { return subrange(r_properties[ELASTICITY_TENSOR], Index * TStrainSize, (Index + 1) * TStrainSize, 0, TStrainSize); };
    rStiffness = (1.0 - weight) * get_matrix(first);
    if (weight > 0.0) noalias(rStiffness) += weight * get_matrix(second);

    rFreeStrain = ZeroVector(TStrainSize);
    if (has_expansion) {
        const Matrix& r_expansions = r_properties[THERMAL_EXPANSION_VECTORS];
        const double increment = temperature - (r_properties.Has(REFERENCE_TEMPERATURE) ? r_properties[REFERENCE_TEMPERATURE] : 0.0);
        // The expansion of the plates does not have components of shear
        for (std::size_t i = 0; i < r_expansions.size2(); ++i) rFreeStrain[i] = increment * ((1.0 - weight) * r_expansions(first, i) + weight * r_expansions(second, i));
    }

    if constexpr (TStrainSize == 8) {
        if (r_properties.Has(THICKNESS)) {
            double edge = 0.0;
            const std::size_t number_of_corners = r_geometry.size();
            for (std::size_t i = 0; i < number_of_corners; ++i) edge = std::max(edge, norm_2(r_geometry[(i + 1) % number_of_corners].GetInitialPosition() - r_geometry[i].GetInitialPosition()));
            const double square = std::pow(r_properties[THICKNESS], 2);
            subrange(rStiffness, 6, 8, 6, 8) *= square / (square + 0.1 * edge * edge);
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
void HomogenizedElasticLaw<TStrainSize>::CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    KRATOS_TRY

    const auto& r_options = rValues.GetOptions();
    auto& r_strain = rValues.GetStrainVector();
    if constexpr (TStrainSize < 8) {
        if (r_options.IsNot(USE_ELEMENT_PROVIDED_STRAIN) && rValues.IsSetDeformationGradientF()) {
            const Matrix& r_gradient = rValues.GetDeformationGradientF();
            const Matrix strain = 0.5 * (r_gradient + trans(r_gradient)) - IdentityMatrix(r_gradient.size1());
            r_strain = MathUtils<double>::StrainTensorToVector(strain, TStrainSize);
        }
    }
    const bool needs_stress = r_options.Is(COMPUTE_STRESS), needs_matrix = r_options.Is(COMPUTE_CONSTITUTIVE_TENSOR);
    if (!needs_stress && !needs_matrix) return;

    Matrix stiffness;
    Vector free_strain;
    CalculateProperties(rValues, stiffness, free_strain);
    if (needs_stress) {
        Vector elastic_strain = r_strain - free_strain;
        AddInitialStrainVectorContribution(elastic_strain);
        auto& r_stress = rValues.GetStressVector();
        r_stress = prod(stiffness, elastic_strain);
        AddInitialStressVectorContribution(r_stress);
    }
    if (needs_matrix) rValues.GetConstitutiveMatrix() = stiffness;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
double& HomogenizedElasticLaw<TStrainSize>::CalculateValue(
    ConstitutiveLaw::Parameters& rValues,
    const Variable<double>& rVariable,
    double& rValue)
{
    rValue = 0.0;
    if (rVariable == STRAIN_ENERGY) {
        Matrix stiffness;
        Vector free_strain;
        CalculateProperties(rValues, stiffness, free_strain);
        Vector elastic_strain = rValues.GetStrainVector() - free_strain;
        AddInitialStrainVectorContribution(elastic_strain);
        rValue = 0.5 * inner_prod(elastic_strain, prod(stiffness, elastic_strain));
    }
    return rValue;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
Vector& HomogenizedElasticLaw<TStrainSize>::CalculateValue(
    ConstitutiveLaw::Parameters& rValues,
    const Variable<Vector>& rVariable,
    Vector& rValue)
{
    if (rVariable == STRAIN || rVariable == GREEN_LAGRANGE_STRAIN_VECTOR || rVariable == ALMANSI_STRAIN_VECTOR) {
        rValue = rValues.GetStrainVector();
    } else if (rVariable == STRESSES || rVariable == CAUCHY_STRESS_VECTOR || rVariable == KIRCHHOFF_STRESS_VECTOR || rVariable == PK2_STRESS_VECTOR) {
        const Flags options = rValues.GetOptions();
        rValues.GetOptions().Set(COMPUTE_STRESS, true);
        rValues.GetOptions().Set(COMPUTE_CONSTITUTIVE_TENSOR, false);
        CalculateMaterialResponseCauchy(rValues);
        rValue = rValues.GetStressVector();
        rValues.SetOptions(options);
    }
    return rValue;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
Matrix& HomogenizedElasticLaw<TStrainSize>::CalculateValue(
    ConstitutiveLaw::Parameters& rValues,
    const Variable<Matrix>& rVariable,
    Matrix& rValue)
{
    if (rVariable == CONSTITUTIVE_MATRIX || rVariable == CONSTITUTIVE_MATRIX_PK2 || rVariable == CONSTITUTIVE_MATRIX_KIRCHHOFF) {
        Vector free_strain;
        CalculateProperties(rValues, rValue, free_strain);
        return rValue;
    }
    if constexpr (TStrainSize == 8) {
        rValue = ZeroMatrix(3, 3);
        if (rVariable == SHELL_FORCE || rVariable == SHELL_MOMENT || rVariable == SHELL_SHEAR) {
            Vector stress;
            CalculateValue(rValues, CAUCHY_STRESS_VECTOR, stress);
            if (rVariable == SHELL_SHEAR) {
                rValue(0, 0) = stress[6];
                rValue(1, 1) = stress[7];
            } else {
                const std::size_t begin = rVariable == SHELL_FORCE ? 0 : 3;
                rValue(0, 0) = stress[begin];
                rValue(1, 1) = stress[begin + 1];
                rValue(0, 1) = rValue(1, 0) = stress[begin + 2];
            }
        }
    }
    return rValue;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
int HomogenizedElasticLaw<TStrainSize>::Check(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    std::size_t number_of_temperatures = 1;
    if (rMaterialProperties.Has(HOMOGENIZATION_TEMPERATURES)) {
        const auto& r_temperatures = rMaterialProperties[HOMOGENIZATION_TEMPERATURES];
        number_of_temperatures = r_temperatures.size();
        KRATOS_ERROR_IF(number_of_temperatures == 0 || std::adjacent_find(r_temperatures.begin(), r_temperatures.end(), std::greater_equal<double>()) != r_temperatures.end())
            << "HOMOGENIZATION_TEMPERATURES must be in increasing order in the properties " << rMaterialProperties.Id() << std::endl;
    }
    KRATOS_ERROR_IF_NOT(rMaterialProperties.Has(ELASTICITY_TENSOR)) << "ELASTICITY_TENSOR is not defined in the properties " << rMaterialProperties.Id() << std::endl;
    const Matrix& r_stiffness = rMaterialProperties[ELASTICITY_TENSOR];
    KRATOS_ERROR_IF(r_stiffness.size1() != TStrainSize * number_of_temperatures || r_stiffness.size2() != TStrainSize) << "ELASTICITY_TENSOR must have " << TStrainSize * number_of_temperatures << " rows and "
        << TStrainSize << " columns in the properties " << rMaterialProperties.Id() << ", not " << r_stiffness.size1() << " and " << r_stiffness.size2() << std::endl;
    const bool has_expansion = rMaterialProperties.Has(THERMAL_EXPANSION_VECTORS);
    if (has_expansion) {
        const Matrix& r_expansions = rMaterialProperties[THERMAL_EXPANSION_VECTORS];
        const std::size_t number_of_columns = TStrainSize == 8 ? 6 : TStrainSize;
        KRATOS_ERROR_IF(r_expansions.size1() != number_of_temperatures || r_expansions.size2() != number_of_columns) << "THERMAL_EXPANSION_VECTORS must have " << number_of_temperatures << " rows and "
            << number_of_columns << " columns in the properties " << rMaterialProperties.Id() << std::endl;
    }
    if (has_expansion || rMaterialProperties.Has(HOMOGENIZATION_TEMPERATURES)) for (const auto& r_node : rElementGeometry) KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(TEMPERATURE, r_node)
    return 0;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template class HomogenizedElasticLaw<3>;
template class HomogenizedElasticLaw<6>;
template class HomogenizedElasticLaw<8>;

} // namespace Kratos
