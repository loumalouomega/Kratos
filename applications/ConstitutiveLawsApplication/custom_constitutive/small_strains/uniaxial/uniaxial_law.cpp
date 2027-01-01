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

// Application includes
#include "custom_constitutive/small_strains/explicit/models/mazars_damage_model.h"
#include "custom_constitutive/small_strains/explicit/models/mu_damage_model.h"
#include "custom_constitutive/small_strains/uniaxial/uniaxial_law.h"
#include "custom_constitutive/small_strains/uniaxial/models/kent_park_concrete_model.h"
#include "custom_constitutive/small_strains/uniaxial/models/menegotto_pinto_model.h"
#include "custom_constitutive/small_strains/uniaxial/models/prestressing_steel_model.h"
#include "custom_constitutive/small_strains/uniaxial/models/uniaxial_chaboche_model.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

template<class TModel>
ConstitutiveLaw::Pointer UniaxialLaw<TModel>::Clone() const
{
    return Kratos::make_shared<UniaxialLaw>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel>
void UniaxialLaw<TModel>::GetLawFeatures(Features& rFeatures)
{
    rFeatures.mOptions.Set(INFINITESIMAL_STRAINS);
    rFeatures.mStrainMeasures.push_back(StrainMeasure_Infinitesimal);
    rFeatures.mStrainSize = 1;
    rFeatures.mSpaceDimension = 3;
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel>
void UniaxialLaw<TModel>::InitializeMaterial(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues)
{
    ResetMaterial(rMaterialProperties, rElementGeometry, rShapeFunctionsValues);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel>
void UniaxialLaw<TModel>::ResetMaterial(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues)
{
    mState.fill(0.0);
    mStepTime.Reset();
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel>
UniaxialResponse UniaxialLaw<TModel>::Calculate(
    ConstitutiveLaw::Parameters& rValues,
    StateType& rState)
{
    const TModel model(rValues);
    double strain = rValues.GetStrainVector()[0];
    if (HasInitialState()) {
        const auto& r_initial_state = GetInitialState();
        if (r_initial_state.GetInitialStrainVector().size() > 0) strain -= r_initial_state.GetInitialStrainVector()[0];
        // The initial stress enters as the elastic strain that produces it
        if (r_initial_state.GetInitialStressVector().size() > 0) strain += r_initial_state.GetInitialStressVector()[0] / model.GetYoungModulus();
    }
    const ProcessInfo& r_process_info = rValues.GetProcessInfo();
    return model.Calculate(strain, mStepTime.GetDeltaTime(r_process_info), mState, rState);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel>
void UniaxialLaw<TModel>::CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    KRATOS_TRY

    StateType state;
    const UniaxialResponse response = Calculate(rValues, state);
    if (rValues.IsSetStressVector()) {
        Vector& r_stress_vector = rValues.GetStressVector();
        if (r_stress_vector.size() != 1) r_stress_vector.resize(1, false);
        r_stress_vector[0] = response.Stress;
    }
    if (rValues.GetOptions().Is(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR)) {
        Matrix& r_constitutive_matrix = rValues.GetConstitutiveMatrix();
        if (r_constitutive_matrix.size1() != 1 || r_constitutive_matrix.size2() != 1) r_constitutive_matrix.resize(1, 1, false);
        r_constitutive_matrix(0, 0) = response.Tangent;
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel>
void UniaxialLaw<TModel>::FinalizeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    StateType state;
    Calculate(rValues, state);
    mState = state;
    mStepTime.Finish(rValues.GetProcessInfo());
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel>
bool UniaxialLaw<TModel>::Has(const Variable<double>& rThisVariable)
{
    double value;
    return TModel::GetInternalVariable(mState, rThisVariable, value);
}

template<class TModel>
bool UniaxialLaw<TModel>::Has(const Variable<Vector>& rThisVariable)
{
    return rThisVariable == INTERNAL_VARIABLES;
}

template<class TModel>
double& UniaxialLaw<TModel>::GetValue(const Variable<double>& rThisVariable, double& rValue)
{
    TModel::GetInternalVariable(mState, rThisVariable, rValue);
    return rValue;
}

template<class TModel>
Vector& UniaxialLaw<TModel>::GetValue(const Variable<Vector>& rThisVariable, Vector& rValue)
{
    if (rThisVariable == INTERNAL_VARIABLES) {
        if (rValue.size() != mState.size()) rValue.resize(mState.size(), false);
        std::copy(mState.begin(), mState.end(), rValue.begin());
    }
    return rValue;
}

template<class TModel>
void UniaxialLaw<TModel>::SetValue(
    const Variable<Vector>& rThisVariable,
    const Vector& rValue,
    const ProcessInfo& rCurrentProcessInfo)
{
    if (rThisVariable == INTERNAL_VARIABLES) {
        KRATOS_ERROR_IF(rValue.size() != mState.size()) << "INTERNAL_VARIABLES has " << rValue.size() << " values instead of " << mState.size() << "." << std::endl;
        std::copy(rValue.begin(), rValue.end(), mState.begin());
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel>
double& UniaxialLaw<TModel>::CalculateValue(
    ConstitutiveLaw::Parameters& rValues,
    const Variable<double>& rThisVariable,
    double& rValue)
{
    StateType state;
    if (rThisVariable == TANGENT_MODULUS) {
        rValue = Calculate(rValues, state).Tangent;
    } else if (rThisVariable == STRAIN_ENERGY) {
        const double stress = Calculate(rValues, state).Stress;
        rValue = 0.5 * stress * stress / TModel(rValues).GetYoungModulus();
    } else if (Has(rThisVariable)) {
        Calculate(rValues, state);
        TModel::GetInternalVariable(state, rThisVariable, rValue);
    }
    return rValue;
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel>
int UniaxialLaw<TModel>::Check(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo) const
{
    return TModel::Check(rMaterialProperties);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel>
void UniaxialLaw<TModel>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, ConstitutiveLaw)
    Vector state(mState.size());
    std::copy(mState.begin(), mState.end(), state.begin());
    rSerializer.save("State", state);
    rSerializer.save("StepTime", mStepTime);
}

template<class TModel>
void UniaxialLaw<TModel>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, ConstitutiveLaw)
    Vector state;
    rSerializer.load("State", state);
    std::copy(state.begin(), state.end(), mState.begin());
    rSerializer.load("StepTime", mStepTime);
}

/***********************************************************************************/
/***********************************************************************************/

template class UniaxialLaw<KentParkConcreteModel>;
template class UniaxialLaw<MenegottoPintoModel>;
template class UniaxialLaw<PrestressingSteelModel>;
template class UniaxialLaw<UniaxialChabocheModel>;
template class UniaxialLaw<UniaxialDamageModel<MazarsDamageModel>>;
template class UniaxialLaw<UniaxialDamageModel<MuDamageModel>>;

} // namespace Kratos
