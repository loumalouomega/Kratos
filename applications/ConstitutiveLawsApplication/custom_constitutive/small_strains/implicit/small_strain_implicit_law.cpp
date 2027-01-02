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
// Project includes
#include "includes/checks.h"

// Application includes
#include "custom_constitutive/small_strains/implicit/small_strain_implicit_law.h"
#include "custom_constitutive/small_strains/implicit/models/multiphase_steel_model.h"
#include "custom_constitutive/small_strains/implicit/models/ductile_damage_models.h"
#include "custom_constitutive/small_strains/implicit/models/creep_damage_models.h"
#include "custom_constitutive/small_strains/implicit/models/distributed_cracking_model.h"
#include "custom_constitutive/small_strains/implicit/models/hardening_soil_model.h"
#include "custom_constitutive/small_strains/implicit/models/multi_surface_model.h"
#include "custom_constitutive/small_strains/implicit/models/principal_stress_plasticity_model.h"
#include "custom_constitutive/small_strains/implicit/models/critical_state_model.h"
#include "custom_constitutive/small_strains/implicit/models/lee_fenves_model.h"
#include "custom_constitutive/small_strains/implicit/models/chaboche_model.h"
#include "custom_constitutive/small_strains/implicit/models/lemaitre_creep_model.h"
#include "custom_constitutive/small_strains/implicit/models/von_mises_isotropic_hardening_model.h"

namespace Kratos
{

template<class TModel, std::size_t TVoigtSize>
ConstitutiveLaw::Pointer SmallStrainImplicitLaw<TModel, TVoigtSize>::Clone() const
{
    return Kratos::make_shared<SmallStrainImplicitLaw>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel, std::size_t TVoigtSize>
void SmallStrainImplicitLaw<TModel, TVoigtSize>::ResetMaterial(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues)
{
    mState.fill(0.0);
    mStrain.fill(0.0);
    mIntegrationFailed = false;
    mOutOfPlaneStress = 0.0;
    mIsStateInitialized = false;
    mSuction = -1.0;
    mInitialSuction = -1.0;
    mImplex.Reset();
    if constexpr (UsesCharacteristicLength) mCharacteristicLength = ImplicitModelUtilities::CalculateRegularizationLength(rMaterialProperties, rElementGeometry);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel, std::size_t TVoigtSize>
typename SmallStrainImplicitLaw<TModel, TVoigtSize>::StrainType SmallStrainImplicitLaw<TModel, TVoigtSize>::CalculateStrain(
    ConstitutiveLaw::Parameters& rValues,
    const TModel& rModel)
{
    StrainType strain = this->CalculateElementStrain(rValues);
    if constexpr (requires { rModel.CalculateFreeStrain(); }) {
        const double free_strain = rModel.CalculateFreeStrain();
        for (std::size_t i = 0; i < 3; ++i) strain[i] -= free_strain;
    }
    if constexpr (HasInitialStateOfModel) {
        StrainType stress{};
        this->GetInitialStress(stress);
        const StateType initial_state = rModel.CalculateInitialState(stress);
        for (std::size_t i = 0; i < 6; ++i) strain[i] += initial_state[i];
        if (!mIsStateInitialized) {
            // It is the same one in each call until the end of the first step
            mState = initial_state;
            std::copy(initial_state.begin(), initial_state.begin() + 6, mStrain.begin());
        }
        return strain;
    }

    // The initial stress enters as the elastic strain that produces it, so it takes part in the yield condition
    StrainType initial_stress;
    if (this->GetInitialStress(initial_stress)) {
        StateStrainMatrixType derivative{};
        for (std::size_t i = 0; i < 6; ++i) derivative[i][i] = 1.0;
        SmallMatrixFactorization<6> elastic_matrix;
        KRATOS_ERROR_IF_NOT(elastic_matrix.Factorize(IntegratorType::CalculateTangent(rModel, StateType{}, derivative)))
            << "The elastic matrix is singular." << std::endl;
        const StrainType elastic_strain = elastic_matrix.Solve(initial_stress);
        for (std::size_t i = 0; i < 6; ++i) strain[i] += elastic_strain[i];
    }
    return strain;
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel, std::size_t TVoigtSize>
typename SmallStrainImplicitLaw<TModel, TVoigtSize>::IntegratorType::Result SmallStrainImplicitLaw<TModel, TVoigtSize>::Integrate(
    ConstitutiveLaw::Parameters& rValues,
    const TModel& rModel,
    const StrainType& rStrain,
    StateType& rState,
    StateStrainMatrixType* pStateDerivative)
{
    const ProcessInfo& r_process_info = rValues.GetProcessInfo();
    const double delta_time = this->mStepTime.GetDeltaTime(r_process_info);

    StrainType strain_increment;
    for (std::size_t i = 0; i < 6; ++i) strain_increment[i] = rStrain[i] - mStrain[i];

    const auto result = IntegratorType::Integrate(rModel, mState, strain_increment, delta_time, typename IntegratorType::Settings(), rState, pStateDerivative);
    mIntegrationFailed = !result.Converged();
    if (mIntegrationFailed) {
        const bool allowed = r_process_info.Has(LOCAL_INTEGRATION_FAILURE_ALLOWED) && r_process_info[LOCAL_INTEGRATION_FAILURE_ALLOWED];
        KRATOS_ERROR_IF_NOT(allowed) << "The integration of the constitutive law has not converged with " << result.Substeps
            << " substeps. Strain increment: " << Vector(rValues.GetStrainVector()) << ". Use smaller steps." << std::endl;

        // Elastic prediction
        rState = mState;
        for (std::size_t i = 0; i < 6; ++i) rState[i] += strain_increment[i];
        if (pStateDerivative) {
            *pStateDerivative = StateStrainMatrixType{};
            for (std::size_t i = 0; i < 6; ++i) (*pStateDerivative)[i][i] = 1.0;
        }
    }
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel, std::size_t TVoigtSize>
void SmallStrainImplicitLaw<TModel, TVoigtSize>::InitializeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    if (ImplexIntegration::IsRequired(rValues.GetMaterialProperties())) mImplex.StartStep();
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel, std::size_t TVoigtSize>
void SmallStrainImplicitLaw<TModel, TVoigtSize>::CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    KRATOS_TRY

    const Flags& r_options = rValues.GetOptions();
    const bool compute_stress = r_options.Is(ConstitutiveLaw::COMPUTE_STRESS);
    const bool compute_tangent = r_options.Is(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR);

    const TModel model = CreateModel(rValues);
    const StrainType strain = CalculateStrain(rValues, model);
    if (!compute_stress && !compute_tangent) return;

    if constexpr (HasImplex) {
        if (mImplex.IsActive(rValues.GetMaterialProperties())) {
            StrainType strain_increment, stress;
            for (std::size_t i = 0; i < 6; ++i) strain_increment[i] = strain[i] - mStrain[i];
            std::array<StrainType, 6> tangent;
            model.CalculateImplexResponse(mState, strain_increment, mImplex.Extrapolate(rValues.GetProcessInfo()), stress, tangent);
            if (compute_stress) this->SetStress(stress, rValues.GetStressVector());
            if (compute_tangent) this->SetTangent(tangent, rValues.GetConstitutiveMatrix());
            return;
        }
    }

    StateType state;
    StateStrainMatrixType state_derivative;
    Integrate(rValues, model, strain, state, compute_tangent ? &state_derivative : nullptr);

    if (compute_stress) this->SetStress(IntegratorType::CalculateStress(model, state), rValues.GetStressVector());
    if (compute_tangent) this->SetTangent(IntegratorType::CalculateTangent(model, state, state_derivative), rValues.GetConstitutiveMatrix());

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel, std::size_t TVoigtSize>
void SmallStrainImplicitLaw<TModel, TVoigtSize>::FinalizeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    KRATOS_TRY

    const TModel model = CreateModel(rValues);
    const StrainType strain = CalculateStrain(rValues, model);
    StateType state;
    const auto result = Integrate(rValues, model, strain, state, nullptr);
    KRATOS_ERROR_IF_NOT(result.Converged()) << "The step has been accepted, but the constitutive law has not converged." << std::endl;
    if constexpr (HasImplex) {
        if (mImplex.IsActive(rValues.GetMaterialProperties())) mImplex.FinishStep(model.CalculateImplexVariable(mState, state), rValues.GetProcessInfo());
    }
    mState = state;
    mStrain = strain;
    mIsStateInitialized = true;
    this->mStepTime.Finish(rValues.GetProcessInfo());
    if constexpr (TVoigtSize == 3) mOutOfPlaneStress = IntegratorType::CalculateStress(model, state)[2];

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel, std::size_t TVoigtSize>
bool SmallStrainImplicitLaw<TModel, TVoigtSize>::Has(const Variable<bool>& rThisVariable)
{
    return rThisVariable == LOCAL_INTEGRATION_FAILED;
}

template<class TModel, std::size_t TVoigtSize>
bool SmallStrainImplicitLaw<TModel, TVoigtSize>::Has(const Variable<double>& rThisVariable)
{
    // During the step CalculateValue gives them
    if (HasImplex && ImplexIntegration::Has(rThisVariable)) return !mImplex.IsStepStarted();
    if (TVoigtSize == 3 && rThisVariable == OUT_OF_PLANE_STRESS) return true;
    // The parameter of the properties that the strength reduction method changes
    if constexpr (requires { TModel::HasStrengthReduction; }) {
        if (rThisVariable == STRENGTH_REDUCTION_FACTOR) return true;
    }
    double value;
    return TModel::GetInternalVariable(mState, rThisVariable, value);
}

template<class TModel, std::size_t TVoigtSize>
bool SmallStrainImplicitLaw<TModel, TVoigtSize>::Has(const Variable<Vector>& rThisVariable)
{
    return rThisVariable == INTERNAL_VARIABLES || rThisVariable == PLASTIC_STRAIN_VECTOR;
}

template<class TModel, std::size_t TVoigtSize>
bool& SmallStrainImplicitLaw<TModel, TVoigtSize>::GetValue(const Variable<bool>& rThisVariable, bool& rValue)
{
    rValue = rThisVariable == LOCAL_INTEGRATION_FAILED && mIntegrationFailed;
    return rValue;
}

template<class TModel, std::size_t TVoigtSize>
double& SmallStrainImplicitLaw<TModel, TVoigtSize>::GetValue(const Variable<double>& rThisVariable, double& rValue)
{
    if (HasImplex && ImplexIntegration::Has(rThisVariable)) {
        rValue = mImplex.GetValue(rThisVariable);
        return rValue;
    }
    if (TVoigtSize == 3 && rThisVariable == OUT_OF_PLANE_STRESS) rValue = mOutOfPlaneStress;
    else if (!TModel::GetInternalVariable(mState, rThisVariable, rValue)) rValue = 0.0;
    return rValue;
}

template<class TModel, std::size_t TVoigtSize>
Vector& SmallStrainImplicitLaw<TModel, TVoigtSize>::GetValue(const Variable<Vector>& rThisVariable, Vector& rValue)
{
    if (rThisVariable == INTERNAL_VARIABLES) {
        rValue.resize(mState.size() + mStrain.size(), false);
        std::copy(mState.begin(), mState.end(), rValue.begin());
        std::copy(mStrain.begin(), mStrain.end(), rValue.begin() + mState.size());
    } else if (rThisVariable == PLASTIC_STRAIN_VECTOR) {
        rValue.resize(TVoigtSize, false);
        for (std::size_t i = 0; i < TVoigtSize; ++i) rValue[i] = mStrain[this->GetModelIndex(i)] - mState[this->GetModelIndex(i)];
    }
    return rValue;
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel, std::size_t TVoigtSize>
double& SmallStrainImplicitLaw<TModel, TVoigtSize>::CalculateValue(
    ConstitutiveLaw::Parameters& rValues,
    const Variable<double>& rThisVariable,
    double& rValue)
{
    if (HasImplex && ImplexIntegration::Has(rThisVariable)) {
        if (!mImplex.IsStepStarted()) return GetValue(rThisVariable, rValue);
        const TModel model = CreateModel(rValues);
        StateType state;
        Integrate(rValues, model, CalculateStrain(rValues, model), state, nullptr);
        if constexpr (HasImplex) rValue = mImplex.CalculateValue(rThisVariable, model.CalculateImplexVariable(mState, state), rValues.GetProcessInfo());
    } else if (rThisVariable == ELASTIC_PREDICTOR_FUNCTION) {
        const TModel model = CreateModel(rValues);
        if constexpr (requires { model.CalculateElasticPredictorFunction(mState, mStrain, 0.0); }) {
            StrainType strain_increment = CalculateStrain(rValues, model);
            for (std::size_t i = 0; i < 6; ++i) strain_increment[i] -= mStrain[i];
            rValue = model.CalculateElasticPredictorFunction(mState, strain_increment, rValues.GetProcessInfo()[ELASTIC_PREDICTOR_STEP]);
        }
    } else if (rThisVariable == STRAIN_ENERGY) {
        // The first components of the state are the elastic strain
        const TModel model = CreateModel(rValues);
        StateType state;
        Integrate(rValues, model, CalculateStrain(rValues, model), state, nullptr);
        if constexpr (requires { model.CalculateStrainEnergy(state); }) {
            rValue = model.CalculateStrainEnergy(state);
            return rValue;
        }
        const auto stress = IntegratorType::CalculateStress(model, state);
        rValue = 0.0;
        for (std::size_t i = 0; i < 6; ++i) rValue += 0.5 * stress[i] * state[i];
    } else if (rThisVariable == DAMAGE_INCREMENT) {
        double previous;
        rValue = 0.0;
        if (TModel::GetInternalVariable(mState, DAMAGE, previous)) {
            const TModel model = CreateModel(rValues);
            StateType state;
            Integrate(rValues, model, CalculateStrain(rValues, model), state, nullptr);
            TModel::GetInternalVariable(state, DAMAGE, rValue);
            rValue -= previous;
        }
    } else if (rThisVariable == INELASTIC_STRAIN_INCREMENT || rThisVariable == INELASTIC_STRAIN_RATIO) {
        const TModel model = CreateModel(rValues);
        const StrainType strain = CalculateStrain(rValues, model);
        StateType state;
        Integrate(rValues, model, strain, state, nullptr);
        array_1d<double, 6> inelastic, elastic;
        for (std::size_t i = 0; i < 6; ++i) {
            elastic[i] = state[i];
            inelastic[i] = strain[i] - mStrain[i] - state[i] + mState[i];
        }
        // Equivalent value of the deviatoric part. The shear components are two times the ones of the tensor
        auto calculate_equivalent = [](const array_1d<double, 6>& rStrain) {
            const double mean = (rStrain[0] + rStrain[1] + rStrain[2]) / 3.0;
            double square = 0.0;
            for (std::size_t i = 0; i < 3; ++i) square += std::pow(rStrain[i] - mean, 2) + 0.5 * std::pow(rStrain[3 + i], 2);
            return std::sqrt(2.0 / 3.0 * square);
        };
        rValue = calculate_equivalent(inelastic);
        if (rThisVariable == INELASTIC_STRAIN_RATIO) {
            const double equivalent = calculate_equivalent(elastic);
            rValue = equivalent > 0.0 ? rValue / equivalent : 0.0;
        }
    }
    return rValue;
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel, std::size_t TVoigtSize>
void SmallStrainImplicitLaw<TModel, TVoigtSize>::SetValue(
    const Variable<double>& rThisVariable,
    const double& rValue,
    const ProcessInfo& rCurrentProcessInfo)
{
    if (UsesSuction && rThisVariable == SUCTION) mSuction = std::max(rValue, 0.0);
    if (UsesSuction && rThisVariable == INITIAL_SUCTION) mInitialSuction = std::max(rValue, 0.0);
}

template<class TModel, std::size_t TVoigtSize>
void SmallStrainImplicitLaw<TModel, TVoigtSize>::SetValue(
    const Variable<Vector>& rThisVariable,
    const Vector& rValue,
    const ProcessInfo& rCurrentProcessInfo)
{
    if (rThisVariable == INTERNAL_VARIABLES) {
        KRATOS_ERROR_IF(rValue.size() != mState.size() + mStrain.size()) << "INTERNAL_VARIABLES has " << rValue.size() << " values instead of "
            << mState.size() + mStrain.size() << "." << std::endl;
        std::copy(rValue.begin(), rValue.begin() + mState.size(), mState.begin());
        std::copy(rValue.begin() + mState.size(), rValue.end(), mStrain.begin());
        mIsStateInitialized = true;
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel, std::size_t TVoigtSize>
int SmallStrainImplicitLaw<TModel, TVoigtSize>::Check(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo) const
{
    const int check = ConstitutiveLaw::Check(rMaterialProperties, rElementGeometry, rCurrentProcessInfo);
    KRATOS_ERROR_IF(!HasImplex && ImplexIntegration::IsRequired(rMaterialProperties)) << "This law does not have the IMPL-EX integration (IMPLEX_INTEGRATION)." << std::endl;
    return check != 0 ? check : TModel::Check(rMaterialProperties);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel, std::size_t TVoigtSize>
void SmallStrainImplicitLaw<TModel, TVoigtSize>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType)
    Vector state(mState.size()), strain(mStrain.size());
    std::copy(mState.begin(), mState.end(), state.begin());
    std::copy(mStrain.begin(), mStrain.end(), strain.begin());
    rSerializer.save("State", state);
    rSerializer.save("Strain", strain);
    rSerializer.save("OutOfPlaneStress", mOutOfPlaneStress);
    rSerializer.save("CharacteristicLength", mCharacteristicLength);
    rSerializer.save("IsStateInitialized", mIsStateInitialized);
    rSerializer.save("Suction", mSuction);
    rSerializer.save("InitialSuction", mInitialSuction);
    rSerializer.save("Implex", mImplex);
}

template<class TModel, std::size_t TVoigtSize>
void SmallStrainImplicitLaw<TModel, TVoigtSize>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType)
    Vector state, strain;
    rSerializer.load("State", state);
    rSerializer.load("Strain", strain);
    rSerializer.load("OutOfPlaneStress", mOutOfPlaneStress);
    rSerializer.load("CharacteristicLength", mCharacteristicLength);
    rSerializer.load("IsStateInitialized", mIsStateInitialized);
    rSerializer.load("Suction", mSuction);
    rSerializer.load("InitialSuction", mInitialSuction);
    rSerializer.load("Implex", mImplex);
    std::copy(state.begin(), state.end(), mState.begin());
    std::copy(strain.begin(), strain.end(), mStrain.begin());
}

/***********************************************************************************/
/***********************************************************************************/

template class SmallStrainImplicitLaw<LemaitreCreepModel, 3>;
template class SmallStrainImplicitLaw<LemaitreCreepModel, 4>;
template class SmallStrainImplicitLaw<LemaitreCreepModel, 6>;
template class SmallStrainImplicitLaw<ChabocheModel, 3>;
template class SmallStrainImplicitLaw<ChabocheModel, 4>;
template class SmallStrainImplicitLaw<ChabocheModel, 6>;
template class SmallStrainImplicitLaw<LeeFenvesModel, 3>;
template class SmallStrainImplicitLaw<LeeFenvesModel, 4>;
template class SmallStrainImplicitLaw<LeeFenvesModel, 6>;
template class SmallStrainImplicitLaw<BarcelonaBasicModel, 3>;
template class SmallStrainImplicitLaw<BarcelonaBasicModel, 4>;
template class SmallStrainImplicitLaw<BarcelonaBasicModel, 6>;
template class SmallStrainImplicitLaw<ModifiedCamClayModel, 3>;
template class SmallStrainImplicitLaw<ModifiedCamClayModel, 4>;
template class SmallStrainImplicitLaw<ModifiedCamClayModel, 6>;
template class SmallStrainImplicitLaw<HoekBrownModel, 3>;
template class SmallStrainImplicitLaw<HoekBrownModel, 4>;
template class SmallStrainImplicitLaw<HoekBrownModel, 6>;
template class SmallStrainImplicitLaw<MohrCoulombModel, 3>;
template class SmallStrainImplicitLaw<MohrCoulombModel, 4>;
template class SmallStrainImplicitLaw<MohrCoulombModel, 6>;
template class SmallStrainImplicitLaw<SmoothMohrCoulombModel, 3>;
template class SmallStrainImplicitLaw<SmoothMohrCoulombModel, 4>;
template class SmallStrainImplicitLaw<SmoothMohrCoulombModel, 6>;
template class SmallStrainImplicitLaw<IwanModel, 3>;
template class SmallStrainImplicitLaw<IwanModel, 4>;
template class SmallStrainImplicitLaw<IwanModel, 6>;
template class SmallStrainImplicitLaw<CamClayIwanModel, 3>;
template class SmallStrainImplicitLaw<CamClayIwanModel, 4>;
template class SmallStrainImplicitLaw<CamClayIwanModel, 6>;
template class SmallStrainImplicitLaw<HardeningSoilSmallModel, 3>;
template class SmallStrainImplicitLaw<HardeningSoilSmallModel, 4>;
template class SmallStrainImplicitLaw<HardeningSoilSmallModel, 6>;
template class SmallStrainImplicitLaw<DistributedCrackingModel, 3>;
template class SmallStrainImplicitLaw<DistributedCrackingModel, 4>;
template class SmallStrainImplicitLaw<DistributedCrackingModel, 6>;
template class SmallStrainImplicitLaw<HayhurstCreepDamageModel, 3>;
template class SmallStrainImplicitLaw<HayhurstCreepDamageModel, 4>;
template class SmallStrainImplicitLaw<HayhurstCreepDamageModel, 6>;
template class SmallStrainImplicitLaw<KachanovCreepDamageModel, 3>;
template class SmallStrainImplicitLaw<KachanovCreepDamageModel, 4>;
template class SmallStrainImplicitLaw<KachanovCreepDamageModel, 6>;
template class SmallStrainImplicitLaw<RousselierModel, 3>;
template class SmallStrainImplicitLaw<RousselierModel, 4>;
template class SmallStrainImplicitLaw<RousselierModel, 6>;
template class SmallStrainImplicitLaw<GTNModel, 3>;
template class SmallStrainImplicitLaw<GTNModel, 4>;
template class SmallStrainImplicitLaw<GTNModel, 6>;
template class SmallStrainImplicitLaw<MultiphaseSteelModel, 3>;
template class SmallStrainImplicitLaw<MultiphaseSteelModel, 4>;
template class SmallStrainImplicitLaw<MultiphaseSteelModel, 6>;
template class SmallStrainImplicitLaw<VonMisesIsotropicHardeningModel, 3>;
template class SmallStrainImplicitLaw<VonMisesIsotropicHardeningModel, 4>;
template class SmallStrainImplicitLaw<VonMisesIsotropicHardeningModel, 6>;

} // namespace Kratos
