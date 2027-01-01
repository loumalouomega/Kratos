// KRATOS ___                _   _ _         _   _             __                       _
//       / __\___  _ __  ___| |_(_) |_ _   _| |_(_)_   _____  / /  __ ___      _____   /_\  _ __  _ __
//      / /  / _ \| '_ \/ __| __| | __| | | | __| \ \ / / _ \/ /  / _` \ \ /\ / / __| //_\\| '_ \| '_  |
//     / /__| (_) | | | \__ \ |_| | |_| |_| | |_| |\ V /  __/ /__| (_| |\ V  V /\__ \/  _  \ |_) | |_) |
//     \____/\___/|_| |_|___/\__|_|\__|\__,_|\__|_| \_/ \___\____/\__,_| \_/\_/ |___/\_/ \_/ .__/| .__/
//                                                                                         |_|   |_|
//
//  License:         BSD License
//                   license: ConstitutiveLawsApplication/license.txt
//

#pragma once
// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/wrappers/dimension_reduction_law.h"

namespace Kratos
{

template<std::size_t TVoigtSize>
ConstitutiveLaw::Pointer DimensionReductionLaw<TVoigtSize>::Clone() const
{
    return Kratos::make_shared<DimensionReductionLaw>(*this);
}

template<std::size_t TVoigtSize>
ConstitutiveLaw::Pointer DimensionReductionLaw<TVoigtSize>::Create(Kratos::Parameters NewParameters) const
{
    return Create(NewParameters, Properties());
}

template<std::size_t TVoigtSize>
ConstitutiveLaw::Pointer DimensionReductionLaw<TVoigtSize>::Create(
    Kratos::Parameters NewParameters,
    const Properties& rProperties) const
{
    return Kratos::make_shared<DimensionReductionLaw>(this->CreateBaseLaw(NewParameters, rProperties));
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
void DimensionReductionLaw<TVoigtSize>::GetLawFeatures(ConstitutiveLaw::Features& rFeatures)
{
    if (this->mpBaseLaw) this->mpBaseLaw->GetLawFeatures(rFeatures);
    rFeatures.mOptions.Set(ConstitutiveLaw::THREE_DIMENSIONAL_LAW, false);
    rFeatures.mOptions.Set(TVoigtSize == 4 ? ConstitutiveLaw::AXISYMMETRIC_LAW : ConstitutiveLaw::PLANE_STRAIN_LAW);
    rFeatures.mStrainSize = this->GetStrainSize();
    rFeatures.mSpaceDimension = this->WorkingSpaceDimension();
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
template<class TFunction>
void DimensionReductionLaw<TVoigtSize>::ExecuteIn3D(
    Parameters& rValues,
    const TFunction& rFunction)
{
    KRATOS_TRY

    Data3D data;
    auto values_3d = this->CreateParameters3D(rValues, data);
    const bool use_element_strain = rValues.GetOptions().Is(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN);
    if (use_element_strain) {
        const Vector& r_strain = rValues.GetStrainVector();
        for (std::size_t i = 0; i < TVoigtSize; ++i) data.Strain[this->GetIndex3D(i)] = r_strain[i];
    }

    this->UpdateInitialState();
    rFunction(values_3d, data);

    if (!use_element_strain) this->ReduceVector(data.Strain, rValues.GetStrainVector());

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
void DimensionReductionLaw<TVoigtSize>::CalculateResponse(
    Parameters& rValues,
    const ConstitutiveLaw::StressMeasure Measure)
{
    ExecuteIn3D(rValues, [&](Parameters& rValues3D, Data3D& rData) {
        this->BaseLaw().CalculateMaterialResponse(rValues3D, Measure);
        if (rValues.GetOptions().Is(ConstitutiveLaw::COMPUTE_STRESS)) this->ReduceVector(rData.Stress, rValues.GetStressVector());
        if (rValues.GetOptions().Is(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR)) this->ReduceMatrix(rData.Tangent, rValues.GetConstitutiveMatrix());
    });
}

template<std::size_t TVoigtSize>
void DimensionReductionLaw<TVoigtSize>::InitializeResponse(
    Parameters& rValues,
    const ConstitutiveLaw::StressMeasure Measure)
{
    ExecuteIn3D(rValues, [&](Parameters& rValues3D, Data3D&) { this->BaseLaw().InitializeMaterialResponse(rValues3D, Measure); });
}

template<std::size_t TVoigtSize>
void DimensionReductionLaw<TVoigtSize>::FinalizeResponse(
    Parameters& rValues,
    const ConstitutiveLaw::StressMeasure Measure)
{
    ExecuteIn3D(rValues, [&](Parameters& rValues3D, Data3D& rData) {
        // The stress is the one before the update of the history, as in the elements
        Flags& r_options = rValues3D.GetOptions();
        const bool compute_tangent = r_options.Is(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR);
        r_options.Set(ConstitutiveLaw::COMPUTE_STRESS, true);
        r_options.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, false);
        const Vector strain = rData.Strain;
        this->BaseLaw().CalculateMaterialResponse(rValues3D, Measure);
        mOutOfPlaneStress = rData.Stress[2];

        if (this->BaseLaw().RequiresFinalizeMaterialResponse()) {
            noalias(rData.Strain) = strain;
            r_options.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, compute_tangent);
            this->BaseLaw().FinalizeMaterialResponse(rValues3D, Measure);
        }
    });
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
bool DimensionReductionLaw<TVoigtSize>::Has(const Variable<double>& rVariable)
{
    return rVariable == OUT_OF_PLANE_STRESS || BaseType::Has(rVariable);
}

template<std::size_t TVoigtSize>
double& DimensionReductionLaw<TVoigtSize>::GetValue(const Variable<double>& rVariable, double& rValue)
{
    if (rVariable == OUT_OF_PLANE_STRESS) {
        rValue = mOutOfPlaneStress;
        return rValue;
    }
    return BaseType::GetValue(rVariable, rValue);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
double& DimensionReductionLaw<TVoigtSize>::CalculateValue(Parameters& rValues, const Variable<double>& rVariable, double& rValue)
{
    ExecuteIn3D(rValues, [&](Parameters& rValues3D, Data3D&) { this->BaseLaw().CalculateValue(rValues3D, rVariable, rValue); });
    return rValue;
}

template<std::size_t TVoigtSize>
Vector& DimensionReductionLaw<TVoigtSize>::CalculateValue(Parameters& rValues, const Variable<Vector>& rVariable, Vector& rValue)
{
    ExecuteIn3D(rValues, [&](Parameters& rValues3D, Data3D&) { this->BaseLaw().CalculateValue(rValues3D, rVariable, rValue); });
    return rValue;
}

template<std::size_t TVoigtSize>
Matrix& DimensionReductionLaw<TVoigtSize>::CalculateValue(Parameters& rValues, const Variable<Matrix>& rVariable, Matrix& rValue)
{
    ExecuteIn3D(rValues, [&](Parameters& rValues3D, Data3D&) { this->BaseLaw().CalculateValue(rValues3D, rVariable, rValue); });
    return rValue;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
void DimensionReductionLaw<TVoigtSize>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType)
    rSerializer.save("OutOfPlaneStress", mOutOfPlaneStress);
}

template<std::size_t TVoigtSize>
void DimensionReductionLaw<TVoigtSize>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType)
    rSerializer.load("OutOfPlaneStress", mOutOfPlaneStress);
}

/***********************************************************************************/
/***********************************************************************************/

template class DimensionReductionLaw<3>;
template class DimensionReductionLaw<4>;

} // namespace Kratos
