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

// Application includes
#include "custom_constitutive/warping_beam_elastic_constitutive_law.h"
#include "custom_utilities/constitutive_law_utilities.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

void WarpingBeamElasticConstitutiveLaw::GetLawFeatures(Features& rFeatures)
{
    rFeatures.mOptions.Set(INFINITESIMAL_STRAINS);
    rFeatures.mStrainMeasures.push_back(StrainMeasure_Infinitesimal);
    rFeatures.mStrainSize = 8;
    rFeatures.mSpaceDimension = 3;
}

/***********************************************************************************/
/***********************************************************************************/

void WarpingBeamElasticConstitutiveLaw::CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    KRATOS_TRY

    const auto& r_options = rValues.GetOptions();
    const auto& r_properties = rValues.GetMaterialProperties();
    const auto get_value = [&r_properties](const Variable<double>& rVariable) { return r_properties.Has(rVariable) ? r_properties[rVariable] : 0.0; };
    const double E = r_properties[YOUNG_MODULUS];
    const double G = ConstitutiveLawUtilities<3>::CalculateShearModulus(r_properties);
    const double area = r_properties[CROSS_AREA], I22_value = r_properties[I22], I33_value = r_properties[I33];

    BoundedMatrix<double, 8, 8> stiffness = ZeroMatrix(8, 8);
    stiffness(0, 0) = E * area;
    stiffness(1, 1) = G * r_properties[IT];
    stiffness(2, 2) = E * I22_value;
    stiffness(3, 3) = E * I33_value;
    stiffness(4, 4) = G * get_value(AREA_EFFECTIVE_Y);
    stiffness(5, 5) = G * get_value(AREA_EFFECTIVE_Z);
    stiffness(6, 6) = E * r_properties[WARPING_CONSTANT];
    // Integrals of y^2 + z^2 multiplied by 1, z and -y
    stiffness(0, 7) = E * (I22_value + I33_value);
    stiffness(2, 7) = E * I22_value * (get_value(WAGNER_COEFFICIENT_Y) + 2.0 * get_value(SHEAR_CENTER_Z));
    stiffness(3, 7) = -E * I33_value * (get_value(WAGNER_COEFFICIENT_Z) + 2.0 * get_value(SHEAR_CENTER_Y));
    for (const std::size_t i : {0, 2, 3}) {
        stiffness(7, i) = stiffness(i, 7);
        stiffness(7, 7) += stiffness(i, 7) * stiffness(i, 7) / stiffness(i, i);
    }

    if (r_options.Is(ConstitutiveLaw::COMPUTE_STRESS)) {
        Vector strain_vector(rValues.GetStrainVector());
        AddInitialStrainVectorContribution(strain_vector);
        Vector& r_stress_vector = rValues.GetStressVector();
        if (r_stress_vector.size() != 8) r_stress_vector.resize(8, false);
        noalias(r_stress_vector) = prod(stiffness, strain_vector);
        AddInitialStressVectorContribution(r_stress_vector);
    }
    if (r_options.Is(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR)) rValues.GetConstitutiveMatrix() = stiffness;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

int WarpingBeamElasticConstitutiveLaw::Check(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo) const
{
    for (const auto* p_variable : {&YOUNG_MODULUS, &CROSS_AREA, &I22, &I33, &IT, &WARPING_CONSTANT}) {
        KRATOS_ERROR_IF_NOT(rMaterialProperties.Has(*p_variable)) << "The properties " << rMaterialProperties.Id() << " of a beam with warping need " << p_variable->Name() << "." << std::endl;
        KRATOS_ERROR_IF_NOT(rMaterialProperties[*p_variable] > 0.0) << p_variable->Name() << " of the properties " << rMaterialProperties.Id() << " must be positive." << std::endl;
    }
    KRATOS_ERROR_IF_NOT(rMaterialProperties.Has(POISSON_RATIO)) << "The properties " << rMaterialProperties.Id() << " of a beam with warping need POISSON_RATIO." << std::endl;
    return 0;
}

} // namespace Kratos
