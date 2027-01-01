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

// System includes
#include <cmath>

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/wrappers/viscous_stabilisation_law.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

template<std::size_t TVoigtSize>
ConstitutiveLaw::Pointer ViscousStabilisationLaw<TVoigtSize>::Clone() const
{
    return Kratos::make_shared<ViscousStabilisationLaw>(*this);
}

template<std::size_t TVoigtSize>
ConstitutiveLaw::Pointer ViscousStabilisationLaw<TVoigtSize>::Create(Kratos::Parameters NewParameters) const
{
    return this->Create(NewParameters, Properties());
}

template<std::size_t TVoigtSize>
ConstitutiveLaw::Pointer ViscousStabilisationLaw<TVoigtSize>::Create(
    Kratos::Parameters NewParameters,
    const Properties& rProperties) const
{
    return Kratos::make_shared<ViscousStabilisationLaw>(this->CreateBaseLaw(NewParameters, rProperties, TVoigtSize));
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
void ViscousStabilisationLaw<TVoigtSize>::ResetMaterial(
    const Properties& rMaterialProperties,
    const ConstitutiveLaw::GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues)
{
    BaseType::ResetMaterial(rMaterialProperties, rElementGeometry, rShapeFunctionsValues);
    mStrain.fill(0.0);
    mStress.fill(0.0);
    mViscousStress.fill(0.0);
    mStoredEnergy = mDissipation = mWork = 0.0;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
std::array<double, 2> ViscousStabilisationLaw<TVoigtSize>::CalculateCoefficients(Parameters& rValues)
{
    const Properties& r_properties = rValues.GetMaterialProperties();
    const ProcessInfo& r_process_info = rValues.GetProcessInfo();
    const double stiffness = r_properties[VISCOUS_STABILISATION_STIFFNESS];
    const double ratio = (r_process_info.Has(DELTA_TIME) ? r_process_info[DELTA_TIME] : 0.0) / r_properties[VISCOUS_STABILISATION_TIME];
    // Without time the branch is elastic
    return {std::exp(-ratio), ratio > 0.0 ? -stiffness * std::expm1(-ratio) / ratio : stiffness};
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
void ViscousStabilisationLaw<TVoigtSize>::InitializeResponse(Parameters& rValues, const StressMeasure Measure)
{
    // The initial state is the one of the base law
    if (this->HasInitialState()) this->BaseLaw().SetInitialState(this->pGetInitialState());
    this->BaseLaw().InitializeMaterialResponse(rValues, Measure);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
void ViscousStabilisationLaw<TVoigtSize>::CalculateResponse(Parameters& rValues, const StressMeasure Measure)
{
    KRATOS_TRY

    if (this->HasInitialState()) this->BaseLaw().SetInitialState(this->pGetInitialState());
    this->BaseLaw().CalculateMaterialResponse(rValues, Measure);

    const auto [decay, modulus] = CalculateCoefficients(rValues);
    if (modulus == 0.0) return;

    // The truss elements do not set the flag of the stress
    if (rValues.IsSetStressVector() && (TVoigtSize == 1 || rValues.GetOptions().Is(ConstitutiveLaw::COMPUTE_STRESS))) {
        const Vector& r_strain = rValues.GetStrainVector();
        Vector& r_stress = rValues.GetStressVector();
        for (std::size_t i = 0; i < TVoigtSize; ++i) {
            r_stress[i] += decay * mViscousStress[i] + (i < NumberOfNormalComponents ? 1.0 : 0.5) * modulus * (r_strain[i] - mStrain[i]);
        }
    }
    if (rValues.GetOptions().Is(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR)) {
        Matrix& r_matrix = rValues.GetConstitutiveMatrix();
        for (std::size_t i = 0; i < TVoigtSize; ++i) r_matrix(i, i) += (i < NumberOfNormalComponents ? 1.0 : 0.5) * modulus;
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
void ViscousStabilisationLaw<TVoigtSize>::FinalizeResponse(Parameters& rValues, const StressMeasure Measure)
{
    KRATOS_TRY

    // The stress at the end of the step, before the base law changes its history
    Vector stress(TVoigtSize);
    Parameters values(rValues);
    values.SetStressVector(stress);
    values.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    values.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, false);
    CalculateResponse(values, Measure);

    this->BaseLaw().FinalizeMaterialResponse(rValues, Measure);

    const auto [decay, modulus] = CalculateCoefficients(rValues);
    const double stiffness = rValues.GetMaterialProperties()[VISCOUS_STABILISATION_STIFFNESS];
    const double relaxation_time = rValues.GetMaterialProperties()[VISCOUS_STABILISATION_TIME];
    const ProcessInfo& r_process_info = rValues.GetProcessInfo();
    const double delta_time = r_process_info.Has(DELTA_TIME) ? r_process_info[DELTA_TIME] : 0.0;
    const Vector& r_strain = values.GetStrainVector();

    // The viscous stress in the step is s(t) = limit + (s_n - limit) exp(-t / tau). The dissipation rate is s : s / (k tau)
    double dissipation = 0.0, squared_stress = 0.0;
    for (std::size_t i = 0; i < TVoigtSize; ++i) {
        const bool is_normal = i < NumberOfNormalComponents;
        const double increment = r_strain[i] - mStrain[i];
        const double previous = mViscousStress[i];
        mViscousStress[i] = decay * previous + (is_normal ? 1.0 : 0.5) * modulus * increment;
        if (delta_time > 0.0 && stiffness > 0.0) {
            const double limit = (is_normal ? 1.0 : 0.5) * stiffness * relaxation_time * increment / delta_time;
            const double difference = previous - limit;
            const double integral = limit * limit * delta_time + 2.0 * limit * difference * relaxation_time * (1.0 - decay)
                + 0.5 * difference * difference * relaxation_time * (1.0 - decay * decay);
            dissipation += (is_normal ? 1.0 : 2.0) * integral / (stiffness * relaxation_time);
        }
        squared_stress += (is_normal ? 1.0 : 2.0) * mViscousStress[i] * mViscousStress[i];
        mWork += 0.5 * (mStress[i] + stress[i]) * increment;
        mStress[i] = stress[i];
        mStrain[i] = r_strain[i];
    }
    mDissipation += dissipation;
    mStoredEnergy = stiffness > 0.0 ? 0.5 * squared_stress / stiffness : 0.0;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
bool ViscousStabilisationLaw<TVoigtSize>::Has(const Variable<double>& rVariable)
{
    return rVariable == VISCOUS_STABILISATION_ENERGY || rVariable == VISCOUS_STABILISATION_DISSIPATION || rVariable == STRESS_WORK || BaseType::Has(rVariable);
}

template<std::size_t TVoigtSize>
double& ViscousStabilisationLaw<TVoigtSize>::GetValue(const Variable<double>& rVariable, double& rValue)
{
    if (rVariable == VISCOUS_STABILISATION_ENERGY) rValue = mStoredEnergy;
    else if (rVariable == VISCOUS_STABILISATION_DISSIPATION) rValue = mDissipation;
    else if (rVariable == STRESS_WORK) rValue = mWork;
    else BaseType::GetValue(rVariable, rValue);
    return rValue;
}

template<std::size_t TVoigtSize>
double& ViscousStabilisationLaw<TVoigtSize>::CalculateValue(Parameters& rValues, const Variable<double>& rVariable, double& rValue)
{
    if (rVariable == VISCOUS_STABILISATION_ENERGY || rVariable == VISCOUS_STABILISATION_DISSIPATION || rVariable == STRESS_WORK) return GetValue(rVariable, rValue);
    this->BaseLaw().CalculateValue(rValues, rVariable, rValue);
    if (rVariable == TANGENT_MODULUS) rValue += CalculateCoefficients(rValues)[1];
    return rValue;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
int ViscousStabilisationLaw<TVoigtSize>::Check(
    const Properties& rMaterialProperties,
    const ConstitutiveLaw::GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo) const
{
    const int check = BaseType::Check(rMaterialProperties, rElementGeometry, rCurrentProcessInfo);
    KRATOS_ERROR_IF_NOT(rMaterialProperties.Has(VISCOUS_STABILISATION_STIFFNESS)) << "VISCOUS_STABILISATION_STIFFNESS is not defined." << std::endl;
    KRATOS_ERROR_IF(rMaterialProperties[VISCOUS_STABILISATION_STIFFNESS] < 0.0) << "VISCOUS_STABILISATION_STIFFNESS is negative." << std::endl;
    KRATOS_ERROR_IF_NOT(rMaterialProperties.Has(VISCOUS_STABILISATION_TIME)) << "VISCOUS_STABILISATION_TIME is not defined." << std::endl;
    KRATOS_ERROR_IF_NOT(rMaterialProperties[VISCOUS_STABILISATION_TIME] > 0.0) << "VISCOUS_STABILISATION_TIME must be positive." << std::endl;
    return check;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
void ViscousStabilisationLaw<TVoigtSize>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType)
    Vector history(3 * TVoigtSize);
    for (std::size_t i = 0; i < TVoigtSize; ++i) {
        history[i] = mStrain[i];
        history[TVoigtSize + i] = mStress[i];
        history[2 * TVoigtSize + i] = mViscousStress[i];
    }
    rSerializer.save("History", history);
    rSerializer.save("StoredEnergy", mStoredEnergy);
    rSerializer.save("Dissipation", mDissipation);
    rSerializer.save("Work", mWork);
}

template<std::size_t TVoigtSize>
void ViscousStabilisationLaw<TVoigtSize>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType)
    Vector history;
    rSerializer.load("History", history);
    for (std::size_t i = 0; i < TVoigtSize; ++i) {
        mStrain[i] = history[i];
        mStress[i] = history[TVoigtSize + i];
        mViscousStress[i] = history[2 * TVoigtSize + i];
    }
    rSerializer.load("StoredEnergy", mStoredEnergy);
    rSerializer.load("Dissipation", mDissipation);
    rSerializer.load("Work", mWork);
}

/***********************************************************************************/
/***********************************************************************************/

template class ViscousStabilisationLaw<1>;
template class ViscousStabilisationLaw<3>;
template class ViscousStabilisationLaw<4>;
template class ViscousStabilisationLaw<6>;

} // namespace Kratos
