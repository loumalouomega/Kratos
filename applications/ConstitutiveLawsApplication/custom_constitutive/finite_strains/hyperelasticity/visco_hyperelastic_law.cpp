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

// Project includes
#include "includes/checks.h"
#include "includes/mat_variables.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/finite_strains/hyperelasticity/visco_hyperelastic_law.h"
#include "custom_constitutive/wrappers/wrapper_3d_law.h"

namespace Kratos
{

template<LawHypothesis THypothesis>
ViscoHyperelasticLaw<THypothesis>::ViscoHyperelasticLaw(ConstitutiveLaw::Pointer pElasticLaw)
    : mpElasticLaw(pElasticLaw)
{
    KRATOS_ERROR_IF_NOT(dynamic_cast<const BaseType*>(pElasticLaw.get())) << "The base law must be a hyperelastic law that gives its volumetric and isochoric parts, as HyperElasticMooneyRivlin3DLaw,"
        << " with the same dimension and assumption as the viscous one." << std::endl;
    KRATOS_ERROR_IF(dynamic_cast<const ViscoHyperelasticLaw*>(pElasticLaw.get())) << "The base law cannot be viscous." << std::endl;
}

template<LawHypothesis THypothesis>
ViscoHyperelasticLaw<THypothesis>::ViscoHyperelasticLaw(const ViscoHyperelasticLaw& rOther)
    : BaseType(rOther),
      mpElasticLaw(rOther.mpElasticLaw ? rOther.mpElasticLaw->Clone() : nullptr),
      mBranchStresses(rOther.mBranchStresses),
      mElasticStress(rOther.mElasticStress),
      mMaximumEnergy(rOther.mMaximumEnergy),
      mDamage(rOther.mDamage),
      mInverseShift(rOther.mInverseShift),
      mBranchFactors(rOther.mBranchFactors),
      mBranchDecays(rOther.mBranchDecays),
      mCurrentInverseShift(rOther.mCurrentInverseShift),
      mElasticFactor(rOther.mElasticFactor),
      mHistory(rOther.mHistory)
{
}

template<LawHypothesis THypothesis>
ConstitutiveLaw::Pointer ViscoHyperelasticLaw<THypothesis>::Clone() const
{
    return Kratos::make_shared<ViscoHyperelasticLaw>(*this);
}

template<LawHypothesis THypothesis>
ConstitutiveLaw::Pointer ViscoHyperelasticLaw<THypothesis>::Create(Kratos::Parameters NewParameters) const
{
    return Create(NewParameters, Properties());
}

template<LawHypothesis THypothesis>
ConstitutiveLaw::Pointer ViscoHyperelasticLaw<THypothesis>::Create(
    Kratos::Parameters NewParameters,
    const Properties& rProperties) const
{
    if (!NewParameters.Has("base_law")) return Clone();
    return Kratos::make_shared<ViscoHyperelasticLaw>(Wrapper3DLaw<BaseType::VoigtSize>::CreateLawFromSettings(NewParameters, rProperties, BaseType::VoigtSize));
}

/***********************************************************************************/
/***********************************************************************************/

template<LawHypothesis THypothesis>
void ViscoHyperelasticLaw<THypothesis>::ResetMaterial(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues)
{
    if (mpElasticLaw) mpElasticLaw->ResetMaterial(rMaterialProperties, rElementGeometry, rShapeFunctionsValues);
    const std::size_t number_of_branches = rMaterialProperties.Has(VISCO_HYPERELASTIC_RATIOS) ? rMaterialProperties[VISCO_HYPERELASTIC_RATIOS].size() : 0;
    mBranchStresses.assign(number_of_branches, VoigtVector{});
    mElasticStress.fill(0.0);
    mMaximumEnergy = mDamage = mInverseShift = 0.0;
}

/***********************************************************************************/
/***********************************************************************************/

template<LawHypothesis THypothesis>
void ViscoHyperelasticLaw<THypothesis>::PrepareResponse(ConstitutiveLaw::Parameters& rValues)
{
    const Properties& r_properties = rValues.GetMaterialProperties();
    const std::size_t number_of_branches = mBranchStresses.size();
    mBranchFactors.resize(number_of_branches);
    mBranchDecays.resize(number_of_branches);
    mElasticFactor = 1.0;
    mHistory.fill(0.0);
    mCurrentInverseShift = 1.0;
    if (number_of_branches == 0) return;

    double time_increment = this->mStepTime.GetDeltaTime(rValues.GetProcessInfo());
    if (r_properties.Has(WLF_C1)) {
        const auto& r_geometry = rValues.GetElementGeometry();
        const Vector& r_N = rValues.GetShapeFunctionsValues();
        double temperature = 0.0;
        for (std::size_t i = 0; i < r_geometry.size(); ++i) temperature += r_N[i] * r_geometry[i].FastGetSolutionStepValue(TEMPERATURE);
        const double difference = temperature - r_properties[REFERENCE_TEMPERATURE];
        const double denominator = r_properties[WLF_C2] + difference;
        KRATOS_ERROR_IF_NOT(denominator > 0.0) << "The temperature " << temperature << " is too low for the WLF equation of the viscoelastic law, which is not valid below the glass transition." << std::endl;
        mCurrentInverseShift = std::pow(10.0, r_properties[WLF_C1] * difference / denominator);
        time_increment *= 0.5 * (mCurrentInverseShift + (mInverseShift > 0.0 ? mInverseShift : mCurrentInverseShift));
    }

    const Vector& r_ratios = r_properties[VISCO_HYPERELASTIC_RATIOS];
    const Vector& r_times = r_properties[VISCO_HYPERELASTIC_TIMES];
    for (std::size_t i = 0; i < number_of_branches; ++i) {
        const double x = time_increment / r_times[i];
        mBranchDecays[i] = std::exp(-x);
        mBranchFactors[i] = r_ratios[i] * (x > 0.0 ? -std::expm1(-x) / x : 1.0);
        mElasticFactor += mBranchFactors[i];
        for (std::size_t a = 0; a < 6; ++a) mHistory[a] += mBranchDecays[i] * mBranchStresses[i][a] - mBranchFactors[i] * mElasticStress[a];
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<LawHypothesis THypothesis>
typename ViscoHyperelasticLaw<THypothesis>::Response ViscoHyperelasticLaw<THypothesis>::CalculateElasticResponse(
    const Properties& rProperties,
    const Kinematics& rKinematics,
    double& rDamage) const
{
    Response response = ElasticLaw().CalculateIsochoricResponse(rProperties, rKinematics);
    rDamage = 0.0;
    if (rProperties.Has(MULLINS_R) && response.Energy < mMaximumEnergy) {
        const double scale = rProperties[MULLINS_M] + (rProperties.Has(MULLINS_BETA) ? rProperties[MULLINS_BETA] * mMaximumEnergy : 0.0);
        const double x = (mMaximumEnergy - response.Energy) / scale;
        rDamage = std::erf(x) / rProperties[MULLINS_R];
        // The derivative of the energy is the stress
        const double slope = 2.0 / std::sqrt(Globals::Pi) * std::exp(-x * x) / (rProperties[MULLINS_R] * scale);
        for (auto& r_row : response.Tangent) {
            for (double& r_value : r_row) r_value *= 1.0 - rDamage;
        }
        BaseType::AddProduct(slope, response.Stress, response.Stress, response.Tangent);
        for (double& r_value : response.Stress) r_value *= 1.0 - rDamage;
    }
    return response;
}

/***********************************************************************************/
/***********************************************************************************/

template<LawHypothesis THypothesis>
typename ViscoHyperelasticLaw<THypothesis>::Response ViscoHyperelasticLaw<THypothesis>::CalculateIsochoricResponse(
    const Properties& rProperties,
    const Kinematics& rKinematics) const
{
    double damage;
    Response response = CalculateElasticResponse(rProperties, rKinematics, damage);
    for (std::size_t i = 0; i < 6; ++i) {
        response.Stress[i] = mElasticFactor * response.Stress[i] + mHistory[i];
        for (std::size_t j = 0; j < 6; ++j) response.Tangent[i][j] *= mElasticFactor;
    }
    return response;
}

/***********************************************************************************/
/***********************************************************************************/

template<LawHypothesis THypothesis>
void ViscoHyperelasticLaw<THypothesis>::FinalizeResponse(
    ConstitutiveLaw::Parameters& rValues,
    const bool IsSpatial)
{
    KRATOS_TRY

    PrepareResponse(rValues);
    Tensor C;
    this->CalculateElementResponse(rValues, IsSpatial, C); // In plane stress it finds the thickness
    const Response response = CalculateElasticResponse(rValues.GetMaterialProperties(), Kinematics(C), mDamage);
    for (std::size_t i = 0; i < mBranchStresses.size(); ++i) {
        for (std::size_t a = 0; a < 6; ++a) mBranchStresses[i][a] = mBranchDecays[i] * mBranchStresses[i][a] + mBranchFactors[i] * (response.Stress[a] - mElasticStress[a]);
    }
    mElasticStress = response.Stress;
    mMaximumEnergy = std::max(mMaximumEnergy, response.Energy);
    mInverseShift = mCurrentInverseShift;
    this->mStepTime.Finish(rValues.GetProcessInfo());

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<LawHypothesis THypothesis>
bool ViscoHyperelasticLaw<THypothesis>::Has(const Variable<double>& rVariable)
{
    return rVariable == MULLINS_DAMAGE;
}

template<LawHypothesis THypothesis>
double& ViscoHyperelasticLaw<THypothesis>::GetValue(const Variable<double>& rVariable, double& rValue)
{
    if (rVariable == MULLINS_DAMAGE) rValue = mDamage;
    return rValue;
}

/***********************************************************************************/
/***********************************************************************************/

template<LawHypothesis THypothesis>
int ViscoHyperelasticLaw<THypothesis>::Check(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo) const
{
    ElasticLaw().Check(rMaterialProperties, rElementGeometry, rCurrentProcessInfo);

    KRATOS_ERROR_IF(rMaterialProperties.Has(VISCO_HYPERELASTIC_RATIOS) != rMaterialProperties.Has(VISCO_HYPERELASTIC_TIMES))
        << "VISCO_HYPERELASTIC_RATIOS and VISCO_HYPERELASTIC_TIMES must be together in the properties." << std::endl;
    KRATOS_ERROR_IF_NOT(rMaterialProperties.Has(VISCO_HYPERELASTIC_RATIOS) || rMaterialProperties.Has(MULLINS_R))
        << "The properties have neither VISCO_HYPERELASTIC_RATIOS nor MULLINS_R. Use the base law alone." << std::endl;
    if (rMaterialProperties.Has(VISCO_HYPERELASTIC_RATIOS)) {
        const Vector& r_ratios = rMaterialProperties[VISCO_HYPERELASTIC_RATIOS];
        const Vector& r_times = rMaterialProperties[VISCO_HYPERELASTIC_TIMES];
        KRATOS_ERROR_IF_NOT(r_ratios.size() == r_times.size()) << "VISCO_HYPERELASTIC_RATIOS has " << r_ratios.size() << " values and VISCO_HYPERELASTIC_TIMES has " << r_times.size() << "." << std::endl;
        for (std::size_t i = 0; i < r_ratios.size(); ++i) {
            KRATOS_ERROR_IF(r_ratios[i] < 0.0) << "VISCO_HYPERELASTIC_RATIOS cannot have negative values: " << r_ratios[i] << "." << std::endl;
            KRATOS_ERROR_IF_NOT(r_times[i] > 0.0) << "VISCO_HYPERELASTIC_TIMES must be positive: " << r_times[i] << "." << std::endl;
        }
    }
    if (rMaterialProperties.Has(WLF_C1)) {
        KRATOS_ERROR_IF_NOT(rMaterialProperties.Has(WLF_C2) && rMaterialProperties.Has(REFERENCE_TEMPERATURE)) << "WLF_C1 needs WLF_C2 and REFERENCE_TEMPERATURE in the properties." << std::endl;
        KRATOS_ERROR_IF_NOT(rMaterialProperties[WLF_C2] > 0.0) << "WLF_C2 must be positive." << std::endl;
        for (const auto& r_node : rElementGeometry) KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(TEMPERATURE, r_node)
    }
    KRATOS_ERROR_IF(!rMaterialProperties.Has(MULLINS_R) && (rMaterialProperties.Has(MULLINS_M) || rMaterialProperties.Has(MULLINS_BETA))) << "MULLINS_R is not defined in the properties." << std::endl;
    if (rMaterialProperties.Has(MULLINS_R)) {
        KRATOS_ERROR_IF(rMaterialProperties[MULLINS_R] < 1.0) << "MULLINS_R must be 1 or larger." << std::endl;
        KRATOS_ERROR_IF_NOT(rMaterialProperties.Has(MULLINS_M) && rMaterialProperties[MULLINS_M] > 0.0) << "MULLINS_M must be in the properties, and it must be positive." << std::endl;
        KRATOS_ERROR_IF(rMaterialProperties.Has(MULLINS_BETA) && rMaterialProperties[MULLINS_BETA] < 0.0) << "MULLINS_BETA cannot be negative." << std::endl;
    }
    return 0;
}

/***********************************************************************************/
/***********************************************************************************/

template<LawHypothesis THypothesis>
void ViscoHyperelasticLaw<THypothesis>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType)
    rSerializer.save("ElasticLaw", mpElasticLaw);
    rSerializer.save("BranchStresses", mBranchStresses);
    rSerializer.save("ElasticStress", mElasticStress);
    rSerializer.save("MaximumEnergy", mMaximumEnergy);
    rSerializer.save("Damage", mDamage);
    rSerializer.save("InverseShift", mInverseShift);
}

template<LawHypothesis THypothesis>
void ViscoHyperelasticLaw<THypothesis>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType)
    rSerializer.load("ElasticLaw", mpElasticLaw);
    rSerializer.load("BranchStresses", mBranchStresses);
    rSerializer.load("ElasticStress", mElasticStress);
    rSerializer.load("MaximumEnergy", mMaximumEnergy);
    rSerializer.load("Damage", mDamage);
    rSerializer.load("InverseShift", mInverseShift);
}

/***********************************************************************************/
/***********************************************************************************/

template class ViscoHyperelasticLaw<LawHypothesis::ThreeDimensional>;
template class ViscoHyperelasticLaw<LawHypothesis::PlaneStrain>;
template class ViscoHyperelasticLaw<LawHypothesis::PlaneStress>;
template class ViscoHyperelasticLaw<LawHypothesis::Axisymmetric>;

} // namespace Kratos
