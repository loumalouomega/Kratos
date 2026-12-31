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
//  Main authors:    Vicente Mataix Ferrandiz
//

// System includes
#include <cmath>

// External includes

// Project includes

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_utilities/advanced_constitutive_law_utilities.h"
#include "custom_constitutive/finite_strains/hyperelasticity/generic_hyper_elastic_law_3d.h"
#include "custom_constitutive/finite_strains/hyperelasticity/generic_hyper_elastic_potentials.h"
#include "custom_constitutive/finite_strains/hyperelasticity/generic_hyper_elastic_spectral_law_3d.h"
#include "custom_constitutive/thermal/finite_strains/hyperelasticity/generic_thermal_hyper_elastic_law_3d.h"

namespace Kratos
{

namespace
{

/// Gives the potentials the material properties at the integration point, considering the accessors
class PropertiesAtPoint
{
public:
    explicit PropertiesAtPoint(ConstitutiveLaw::Parameters& rValues)
        : mrValues(rValues)
    {
    }

    double operator[](const Variable<double>& rVariable) const
    {
        return mrValues.GetMaterialProperties().GetValue(rVariable, mrValues.GetElementGeometry(), mrValues.GetShapeFunctionsValues(), mrValues.GetProcessInfo());
    }

    /// The vectors are given by reference, as the potentials do not copy them. Check forbids their accessors
    const Vector& operator[](const Variable<Vector>& rVariable) const
    {
        return mrValues.GetMaterialProperties()[rVariable];
    }

private:
    ConstitutiveLaw::Parameters& mrValues;
};

/// The integral of a table, which is exact because the table is linear between its points
double IntegrateTable(
    const Properties::TableType& rTable,
    const double Begin,
    const double End
    )
{
    const double lower = std::min(Begin, End);
    const double upper = std::max(Begin, End);
    double integral = 0.0;
    double previous_x = lower;
    double previous_y = rTable.GetValue(lower);
    const auto add_interval = [&](const double X, const double Y) {
        integral += 0.5 * (previous_y + Y) * (X - previous_x);
        previous_x = X;
        previous_y = Y;
    };
    for (const auto& r_row : rTable.Data()) {
        if (r_row.first > lower && r_row.first < upper) {
            add_interval(r_row.first, r_row.second[0]);
        }
    }
    add_interval(upper, rTable.GetValue(upper));
    return Begin <= End ? integral : -integral;
}

} // namespace

/***********************************************************************************/
/***********************************************************************************/

template<class TBaseLaw>
ConstitutiveLaw::Pointer GenericThermalHyperElasticLaw3D<TBaseLaw>::Clone() const
{
    return Kratos::make_shared<GenericThermalHyperElasticLaw3D<TBaseLaw>>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TBaseLaw>
void GenericThermalHyperElasticLaw3D<TBaseLaw>::InitializeMaterial(
    const Properties& rMaterialProperties,
    const ConstitutiveLaw::GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues
    )
{
    if (rElementGeometry.Has(REFERENCE_TEMPERATURE)) {
        mReferenceTemperature = rElementGeometry.GetValue(REFERENCE_TEMPERATURE);
    } else if (rMaterialProperties.Has(REFERENCE_TEMPERATURE)) {
        mReferenceTemperature = rMaterialProperties[REFERENCE_TEMPERATURE];
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<class TBaseLaw>
int GenericThermalHyperElasticLaw3D<TBaseLaw>::Check(
    const Properties& rMaterialProperties,
    const ConstitutiveLaw::GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    KRATOS_ERROR_IF_NOT(rElementGeometry[0].SolutionStepsDataHas(TEMPERATURE)) << "The TEMPERATURE variable is not available at the nodes" << std::endl;
    KRATOS_ERROR_IF_NOT(rElementGeometry.Has(REFERENCE_TEMPERATURE) || rMaterialProperties.Has(REFERENCE_TEMPERATURE)) << "REFERENCE_TEMPERATURE is not defined in the material properties nor in the geometry" << std::endl;

    // The coefficient must be integrated, so only a table can be used if it depends on the temperature
    const bool has_table = rMaterialProperties.HasTable(TEMPERATURE, THERMAL_EXPANSION_COEFFICIENT);
    KRATOS_ERROR_IF_NOT(has_table || rMaterialProperties.Has(THERMAL_EXPANSION_COEFFICIENT)) << "THERMAL_EXPANSION_COEFFICIENT is not defined, neither its table for TEMPERATURE" << std::endl;
    KRATOS_ERROR_IF(!has_table && rMaterialProperties.HasAccessor(THERMAL_EXPANSION_COEFFICIENT)) << "The accessor of THERMAL_EXPANSION_COEFFICIENT requires a table for TEMPERATURE" << std::endl;

    for (const auto* p_variable : {&OGDEN_MU, &OGDEN_ALPHA}) {
        KRATOS_ERROR_IF(rMaterialProperties.HasAccessor(*p_variable)) << p_variable->Name() << " cannot depend on the temperature" << std::endl;
    }

    return BaseType::Check(rMaterialProperties, rElementGeometry, rCurrentProcessInfo);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TBaseLaw>
double GenericThermalHyperElasticLaw3D<TBaseLaw>::CalculateStrainEnergy(
    const KinematicVariables& rKinematics,
    ConstitutiveLaw::Parameters& rValues
    ) const
{
    const double logarithmic_thermal_stretch = CalculateLogarithmicThermalStretch(rValues);
    KinematicVariables elastic_kinematics;
    CalculateElasticKinematics(rKinematics, logarithmic_thermal_stretch, elastic_kinematics);

    return std::exp(3.0 * logarithmic_thermal_stretch) * BaseType::CalculateStrainEnergy(elastic_kinematics, rValues);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TBaseLaw>
typename GenericThermalHyperElasticLaw3D<TBaseLaw>::PotentialType::ParametersType GenericThermalHyperElasticLaw3D<TBaseLaw>::GetPotentialParameters(ConstitutiveLaw::Parameters& rValues) const
{
    return PotentialType::GetParameters(PropertiesAtPoint(rValues));
}

/***********************************************************************************/
/***********************************************************************************/

template<class TBaseLaw>
void GenericThermalHyperElasticLaw3D<TBaseLaw>::CalculatePK2Response(
    const KinematicVariables& rKinematics,
    ConstitutiveLaw::Parameters& rValues,
    const bool ComputeStress,
    const bool ComputeConstitutiveMatrix,
    VoigtVectorType& rStress,
    VoigtMatrixType& rConstitutiveMatrix
    ) const
{
    const double logarithmic_thermal_stretch = CalculateLogarithmicThermalStretch(rValues);
    KinematicVariables elastic_kinematics;
    CalculateElasticKinematics(rKinematics, logarithmic_thermal_stretch, elastic_kinematics);

    BaseType::CalculatePK2Response(elastic_kinematics, rValues, ComputeStress, ComputeConstitutiveMatrix, rStress, rConstitutiveMatrix);

    const double thermal_stretch = std::exp(logarithmic_thermal_stretch);
    if (ComputeStress) {
        rStress *= thermal_stretch;
    }
    if (ComputeConstitutiveMatrix) {
        rConstitutiveMatrix /= thermal_stretch;
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<class TBaseLaw>
double GenericThermalHyperElasticLaw3D<TBaseLaw>::CalculateLogarithmicThermalStretch(ConstitutiveLaw::Parameters& rValues) const
{
    const auto& r_material_properties = rValues.GetMaterialProperties();
    const double temperature = AdvancedConstitutiveLawUtilities<6>::CalculateInGaussPoint(TEMPERATURE, rValues);
    if (r_material_properties.HasTable(TEMPERATURE, THERMAL_EXPANSION_COEFFICIENT)) {
        return IntegrateTable(r_material_properties.GetTable(TEMPERATURE, THERMAL_EXPANSION_COEFFICIENT), mReferenceTemperature, temperature);
    }
    return r_material_properties[THERMAL_EXPANSION_COEFFICIENT] * (temperature - mReferenceTemperature);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TBaseLaw>
void GenericThermalHyperElasticLaw3D<TBaseLaw>::CalculateElasticKinematics(
    const KinematicVariables& rKinematics,
    const double LogarithmicThermalStretch,
    KinematicVariables& rElasticKinematics
    )
{
    // With expm1 there are no cancellation errors when the thermal strain is small
    const double thermal_strain = 0.5 * std::expm1(2.0 * LogarithmicThermalStretch);
    noalias(rElasticKinematics.Strain) = rKinematics.Strain;
    for (std::size_t i = 0; i < 3; ++i) {
        rElasticKinematics.Strain[i] -= thermal_strain;
    }
    rElasticKinematics.Strain *= std::exp(-2.0 * LogarithmicThermalStretch);
    Utilities::CalculateKinematicsFromStrain(rElasticKinematics);
}

/***********************************************************************************/
/***********************************************************************************/

#define KRATOS_INSTANTIATE_LAW(TPotentialName, TBaseLaw) template class GenericThermalHyperElasticLaw3D<TBaseLaw<TPotentialName##Potential>>;
KRATOS_FOR_EACH_GENERIC_HYPERELASTIC_POTENTIAL(KRATOS_INSTANTIATE_LAW)
#undef KRATOS_INSTANTIATE_LAW

} // namespace Kratos
