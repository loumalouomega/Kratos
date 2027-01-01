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
//  Main authors:    Alejandro Cornejo & Lucia Barbu
//  Collaborator:    Vicente Mataix Ferrandiz
//

// System includes

// Project includes
#include "viscous_generalized_kelvin.h"
#include "constitutive_laws_application_variables.h"

namespace Kratos
{
/******************************CONSTRUCTOR******************************************/
/***********************************************************************************/

template <class TElasticBehaviourLaw>
ViscousGeneralizedKelvin<TElasticBehaviourLaw>::ViscousGeneralizedKelvin()
    : BaseType()
{
}

/******************************COPY CONSTRUCTOR*************************************/
/***********************************************************************************/

template <class TElasticBehaviourLaw>
ViscousGeneralizedKelvin<TElasticBehaviourLaw>::ViscousGeneralizedKelvin(const ViscousGeneralizedKelvin& rOther)
    : BaseType(rOther),
      mPrevStressVector(rOther.mPrevStressVector),
      mPrevInelasticStrainVector(rOther.mPrevInelasticStrainVector)
{
}

/********************************CLONE**********************************************/
/***********************************************************************************/

template <class TElasticBehaviourLaw>
ConstitutiveLaw::Pointer ViscousGeneralizedKelvin<TElasticBehaviourLaw>::Clone() const
{
    return Kratos::make_shared<ViscousGeneralizedKelvin>(*this);
}

/*******************************DESTRUCTOR******************************************/
/***********************************************************************************/

template <class TElasticBehaviourLaw>
ViscousGeneralizedKelvin<TElasticBehaviourLaw>::~ViscousGeneralizedKelvin()
{
};

/***********************************************************************************/
/***********************************************************************************/

template <class TElasticBehaviourLaw>
void ViscousGeneralizedKelvin<TElasticBehaviourLaw>::CalculateMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues)
{
    this->ComputeViscoElasticity(rValues);
}

/***********************************************************************************/
/***********************************************************************************/

template <class TElasticBehaviourLaw>
void ViscousGeneralizedKelvin<TElasticBehaviourLaw>::CalculateMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues)
{
    this->ComputeViscoElasticity(rValues);
}

/***********************************************************************************/
/***********************************************************************************/

template <class TElasticBehaviourLaw>
void ViscousGeneralizedKelvin<TElasticBehaviourLaw>::CalculateMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues)
{
    this->ComputeViscoElasticity(rValues);
}

/***********************************************************************************/
/***********************************************************************************/

template <class TElasticBehaviourLaw>
void ViscousGeneralizedKelvin<TElasticBehaviourLaw>::CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    // TODO: This requires to be properly defined to be able to set the StressMeasure
    this->ComputeViscoElasticity(rValues);
}

/***********************************************************************************/
/***********************************************************************************/

template <class TElasticBehaviourLaw>
void ViscousGeneralizedKelvin<TElasticBehaviourLaw>::FinalizeSolutionStep(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues,
    const ProcessInfo& rCurrentProcessInfo)
{
    // Deprecated
}

/***********************************************************************************/
/***********************************************************************************/

template <class TElasticBehaviourLaw>
double ViscousGeneralizedKelvin<TElasticBehaviourLaw>::CalculateInelasticStrain(
    ConstitutiveLaw::Parameters& rValues,
    const Matrix& rElasticMatrix,
    Vector& rInelasticStrain) const
{
    const double ratio = 2.0 * rValues.GetProcessInfo()[DELTA_TIME] / rValues.GetMaterialProperties()[DELAY_TIME];
    const double decay = std::exp(-ratio);
    const double mean_decay = ratio > 0.0 ? -std::expm1(-ratio) / ratio : 1.0;

    Matrix inverse_elastic_matrix;
    double determinant = 0.0;
    MathUtils<double>::InvertMatrix(rElasticMatrix, inverse_elastic_matrix, determinant);
    const Vector previous_strain = mPrevInelasticStrainVector + prod(inverse_elastic_matrix, mPrevStressVector);
    noalias(rInelasticStrain) = decay * mPrevInelasticStrainVector + 0.5 * (1.0 - mean_decay) * rValues.GetStrainVector() + 0.5 * (mean_decay - decay) * previous_strain;
    return 0.5 * (1.0 - mean_decay);
}

/***********************************************************************************/
/***********************************************************************************/

template <class TElasticBehaviourLaw>
void ViscousGeneralizedKelvin<TElasticBehaviourLaw>::ComputeViscoElasticity(ConstitutiveLaw::Parameters& rValues)
{
    const Flags& r_flags = rValues.GetOptions();

    // We compute the strain in case not provided
    Vector& r_strain_vector = rValues.GetStrainVector();
    if (r_flags.IsNot( ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN)) {
        this->CalculateValue(rValues, STRAIN, r_strain_vector);
    }

    const bool compute_stress = r_flags.Is(ConstitutiveLaw::COMPUTE_STRESS);
    const bool compute_tangent = r_flags.Is(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR);
    if (compute_stress || compute_tangent) {
        Matrix elastic_matrix;
        this->CalculateValue(rValues, CONSTITUTIVE_MATRIX, elastic_matrix);
        Vector inelastic_strain(VoigtSize);
        const double inelastic_part = CalculateInelasticStrain(rValues, elastic_matrix, inelastic_strain);

        if (compute_stress) noalias(rValues.GetStressVector()) = prod(elastic_matrix, r_strain_vector - inelastic_strain);
        if (compute_tangent) noalias(rValues.GetConstitutiveMatrix()) = (1.0 - inelastic_part) * elastic_matrix;
    }
}

/***********************************************************************************/
/***********************************************************************************/

template <class TElasticBehaviourLaw>
void ViscousGeneralizedKelvin<TElasticBehaviourLaw>::FinalizeMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues)
{
    this->FinalizeMaterialResponseCauchy(rValues);
}

/***********************************************************************************/
/***********************************************************************************/

template <class TElasticBehaviourLaw>
void ViscousGeneralizedKelvin<TElasticBehaviourLaw>::FinalizeMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues)
{
    this->FinalizeMaterialResponseCauchy(rValues);
}

/***********************************************************************************/
/***********************************************************************************/

template <class TElasticBehaviourLaw>
void ViscousGeneralizedKelvin<TElasticBehaviourLaw>::FinalizeMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues)
{
    this->FinalizeMaterialResponseCauchy(rValues);
}

/***********************************************************************************/
/***********************************************************************************/

template <class TElasticBehaviourLaw>
void ViscousGeneralizedKelvin<TElasticBehaviourLaw>::FinalizeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    const Flags& r_flags = rValues.GetOptions();

    // We compute the strain in case not provided
    Vector& r_strain_vector = rValues.GetStrainVector();
    if (r_flags.IsNot( ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN)) {
        this->CalculateValue(rValues, STRAIN, r_strain_vector);
    }

    Matrix elastic_matrix;
    this->CalculateValue(rValues, CONSTITUTIVE_MATRIX, elastic_matrix);
    Vector inelastic_strain(VoigtSize);
    CalculateInelasticStrain(rValues, elastic_matrix, inelastic_strain);

    noalias(mPrevStressVector) = prod(elastic_matrix, r_strain_vector - inelastic_strain);
    noalias(mPrevInelasticStrainVector) = inelastic_strain;
}

/***********************************************************************************/
/***********************************************************************************/

template <class TElasticBehaviourLaw>
Vector& ViscousGeneralizedKelvin<TElasticBehaviourLaw>::CalculateValue(
    ConstitutiveLaw::Parameters& rParameterValues,
    const Variable<Vector>& rThisVariable,
    Vector& rValue
    )
{
    return BaseType::CalculateValue(rParameterValues, rThisVariable, rValue);
}

/***********************************************************************************/
/***********************************************************************************/

template <class TElasticBehaviourLaw>
Matrix& ViscousGeneralizedKelvin<TElasticBehaviourLaw>::CalculateValue(
    ConstitutiveLaw::Parameters& rParameterValues,
    const Variable<Matrix>& rThisVariable,
    Matrix& rValue
    )
{
    if (rThisVariable == INTEGRATED_STRESS_TENSOR) {
        rValue = MathUtils<double>::StressVectorToTensor(this->GetPreviousStressVector());
    } else {
        rValue = BaseType::CalculateValue(rParameterValues, rThisVariable, rValue);
    }

    return rValue;
}

/***********************************************************************************/
/***********************************************************************************/

template <class TElasticBehaviourLaw>
int ViscousGeneralizedKelvin<TElasticBehaviourLaw>::Check(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    const int check_base = BaseType::Check(rMaterialProperties, rElementGeometry, rCurrentProcessInfo);

    KRATOS_ERROR_IF_NOT(VoigtSize == this->GetStrainSize()) << "You are combining not compatible constitutive laws" << std::endl;

    return check_base;
}

/***********************************************************************************/
/***********************************************************************************/

template class ViscousGeneralizedKelvin<ElasticIsotropic3D>;

} // namespace Kratos
