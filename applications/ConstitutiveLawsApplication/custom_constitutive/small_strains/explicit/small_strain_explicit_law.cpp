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
#include "custom_constitutive/small_strains/explicit/small_strain_explicit_law.h"
#include "custom_constitutive/small_strains/explicit/models/mazars_damage_model.h"
#include "custom_constitutive/small_strains/explicit/models/concrete_creep_model.h"
#include "custom_constitutive/small_strains/explicit/models/mu_damage_model.h"
#include "custom_constitutive/small_strains/explicit/models/phase_field_elastic_model.h"
#include "custom_constitutive/small_strains/explicit/models/norton_hoff_model.h"
#include "custom_constitutive/small_strains/explicit/models/swelling_clay_model.h"
#include "custom_constitutive/small_strains/implicit/implicit_model_utilities.h"
#include "custom_utilities/dual_number.h"
#include "custom_utilities/local_newton_solver.h"

namespace Kratos
{

template<class TModel, std::size_t TVoigtSize>
ConstitutiveLaw::Pointer SmallStrainExplicitLaw<TModel, TVoigtSize>::Clone() const
{
    return Kratos::make_shared<SmallStrainExplicitLaw>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel, std::size_t TVoigtSize>
void SmallStrainExplicitLaw<TModel, TVoigtSize>::ResetMaterial(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues)
{
    mState.fill(0.0);
    mSuction = -1.0;
    mInitialSuction = -1.0;
    mImplex.Reset();
    mCharacteristicLength = ImplicitModelUtilities::CalculateRegularizationLength(rMaterialProperties, rElementGeometry);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel, std::size_t TVoigtSize>
typename SmallStrainExplicitLaw<TModel, TVoigtSize>::StrainType SmallStrainExplicitLaw<TModel, TVoigtSize>::CalculateStrain(
    ConstitutiveLaw::Parameters& rValues,
    const TModel& rModel)
{
    StrainType strain = this->CalculateElementStrain(rValues);

    // The initial stress enters as the elastic strain that produces it
    StrainType initial_stress;
    if (this->GetInitialStress(initial_stress)) {
        std::array<StrainType, 6> matrix;
        rModel.CalculateSecantMatrix(StrainType{}, StateType{}, matrix);
        SmallMatrixFactorization<6> elastic_matrix;
        KRATOS_ERROR_IF_NOT(elastic_matrix.Factorize(matrix)) << "The elastic matrix is singular." << std::endl;
        const StrainType elastic_strain = elastic_matrix.Solve(initial_stress);
        for (std::size_t i = 0; i < 6; ++i) strain[i] += elastic_strain[i];
    }
    return strain;
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel, std::size_t TVoigtSize>
void SmallStrainExplicitLaw<TModel, TVoigtSize>::InitializeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    if (ImplexIntegration::IsRequired(rValues.GetMaterialProperties())) mImplex.StartStep();
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel, std::size_t TVoigtSize>
void SmallStrainExplicitLaw<TModel, TVoigtSize>::CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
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
            StateType state = mState;
            state[0] = std::clamp(mState[0] + mImplex.Extrapolate(rValues.GetProcessInfo()), 0.0, TModel::MaximumDamage);
            std::array<StrainType, 6> matrix;
            model.CalculateSecantMatrix(strain, state, matrix);
            StrainType stress{};
            for (std::size_t i = 0; i < 6; ++i) for (std::size_t j = 0; j < 6; ++j) stress[i] += matrix[i][j] * strain[j];
            if (compute_stress) this->SetStress(stress, rValues.GetStressVector());
            if (compute_tangent) this->SetTangent(matrix, rValues.GetConstitutiveMatrix());
            return;
        }
    }

    const ProcessInfo& r_process_info = rValues.GetProcessInfo();
    const double delta_time = this->mStepTime.GetDeltaTime(r_process_info);
    const Properties& r_properties = rValues.GetMaterialProperties();
    const bool is_secant = r_properties.Has(TANGENT_OPERATOR_ESTIMATION) && r_properties[TANGENT_OPERATOR_ESTIMATION] == static_cast<int>(TangentOperatorEstimation::Secant);

    StrainType stress;
    std::array<StrainType, 6> tangent;
    if (compute_tangent && !is_secant) {
        using DualType = DualNumber<6>;
        std::array<DualType, 6> dual_strain, dual_stress;
        std::array<DualType, TModel::StateSize> dual_state;
        for (std::size_t i = 0; i < 6; ++i) dual_strain[i] = DualType::Variable(strain[i], i);
        model.CalculateStress(dual_strain, mState, delta_time, dual_stress, dual_state);
        for (std::size_t i = 0; i < 6; ++i) {
            stress[i] = dual_stress[i].Value;
            for (std::size_t j = 0; j < 6; ++j) tangent[i][j] = dual_stress[i].Derivatives[j];
        }
    } else {
        StateType state;
        model.CalculateStress(strain, mState, delta_time, stress, state);
        if (compute_tangent) model.CalculateSecantMatrix(strain, state, tangent);
    }

    if (compute_stress) this->SetStress(stress, rValues.GetStressVector());
    if (compute_tangent) this->SetTangent(tangent, rValues.GetConstitutiveMatrix());

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel, std::size_t TVoigtSize>
void SmallStrainExplicitLaw<TModel, TVoigtSize>::FinalizeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    KRATOS_TRY

    const TModel model = CreateModel(rValues);
    const ProcessInfo& r_process_info = rValues.GetProcessInfo();
    StrainType stress;
    StateType state;
    model.CalculateStress(CalculateStrain(rValues, model), mState, this->mStepTime.GetDeltaTime(r_process_info), stress, state);
    if constexpr (HasImplex) {
        if (mImplex.IsActive(rValues.GetMaterialProperties())) mImplex.FinishStep(state[0] - mState[0], r_process_info);
    }
    mState = state;
    this->mStepTime.Finish(r_process_info);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel, std::size_t TVoigtSize>
bool SmallStrainExplicitLaw<TModel, TVoigtSize>::Has(const Variable<double>& rThisVariable)
{
    // During the step CalculateValue gives them
    if (HasImplex && ImplexIntegration::Has(rThisVariable)) return !mImplex.IsStepStarted();
    double value;
    return TModel::GetInternalVariable(mState, rThisVariable, value);
}

template<class TModel, std::size_t TVoigtSize>
bool SmallStrainExplicitLaw<TModel, TVoigtSize>::Has(const Variable<Vector>& rThisVariable)
{
    return rThisVariable == INTERNAL_VARIABLES;
}

template<class TModel, std::size_t TVoigtSize>
double& SmallStrainExplicitLaw<TModel, TVoigtSize>::GetValue(const Variable<double>& rThisVariable, double& rValue)
{
    if (HasImplex && ImplexIntegration::Has(rThisVariable)) {
        rValue = mImplex.GetValue(rThisVariable);
        return rValue;
    }
    TModel::GetInternalVariable(mState, rThisVariable, rValue);
    return rValue;
}

template<class TModel, std::size_t TVoigtSize>
Vector& SmallStrainExplicitLaw<TModel, TVoigtSize>::GetValue(const Variable<Vector>& rThisVariable, Vector& rValue)
{
    if (rThisVariable == INTERNAL_VARIABLES) {
        if (rValue.size() != mState.size()) rValue.resize(mState.size(), false);
        std::copy(mState.begin(), mState.end(), rValue.begin());
    }
    return rValue;
}

template<class TModel, std::size_t TVoigtSize>
void SmallStrainExplicitLaw<TModel, TVoigtSize>::SetValue(
    const Variable<double>& rThisVariable,
    const double& rValue,
    const ProcessInfo& rCurrentProcessInfo)
{
    if (UsesSuction && rThisVariable == SUCTION) mSuction = std::max(rValue, 0.0);
    if (UsesSuction && rThisVariable == INITIAL_SUCTION) mInitialSuction = std::max(rValue, 0.0);
}

template<class TModel, std::size_t TVoigtSize>
void SmallStrainExplicitLaw<TModel, TVoigtSize>::SetValue(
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

template<class TModel, std::size_t TVoigtSize>
double& SmallStrainExplicitLaw<TModel, TVoigtSize>::CalculateValue(
    ConstitutiveLaw::Parameters& rValues,
    const Variable<double>& rThisVariable,
    double& rValue)
{
    if (HasImplex && ImplexIntegration::Has(rThisVariable)) {
        if (!mImplex.IsStepStarted()) return GetValue(rThisVariable, rValue);
        const TModel model = CreateModel(rValues);
        const ProcessInfo& r_process_info = rValues.GetProcessInfo();
        StrainType stress;
        StateType state;
        model.CalculateStress(CalculateStrain(rValues, model), mState, this->mStepTime.GetDeltaTime(r_process_info), stress, state);
        rValue = mImplex.CalculateValue(rThisVariable, state[0] - mState[0], r_process_info);
    } else if (rThisVariable == ELASTIC_PREDICTOR_FUNCTION) {
        const TModel model = CreateModel(rValues);
        if constexpr (requires { model.CalculateElasticPredictorFunction(StrainType{}, mState, 0.0); }) rValue = model.CalculateElasticPredictorFunction(CalculateStrain(rValues, model), mState, rValues.GetProcessInfo()[ELASTIC_PREDICTOR_STEP]);
    } else if (Has(rThisVariable)) {
        const TModel model = CreateModel(rValues);
        const ProcessInfo& r_process_info = rValues.GetProcessInfo();
        StrainType stress;
        StateType state;
        model.CalculateStress(CalculateStrain(rValues, model), mState, this->mStepTime.GetDeltaTime(r_process_info), stress, state);
        TModel::GetInternalVariable(state, rThisVariable, rValue);
    } else if (HasResponseValue(rValues, rThisVariable, rValue)) {
        return rValue;
    } else if (rThisVariable == STRAIN_ENERGY) {
        // The unloading goes to the origin
        const TModel model = CreateModel(rValues);
        const ProcessInfo& r_process_info = rValues.GetProcessInfo();
        const StrainType strain = CalculateStrain(rValues, model);
        StrainType stress;
        StateType state;
        model.CalculateStress(strain, mState, this->mStepTime.GetDeltaTime(r_process_info), stress, state);
        if constexpr (requires { model.CalculateStrainEnergy(stress, state); }) {
            rValue = model.CalculateStrainEnergy(stress, state);
            return rValue;
        }
        rValue = 0.0;
        for (std::size_t i = 0; i < 6; ++i) rValue += 0.5 * stress[i] * strain[i];
    }
    return rValue;
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel, std::size_t TVoigtSize>
int SmallStrainExplicitLaw<TModel, TVoigtSize>::Check(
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
void SmallStrainExplicitLaw<TModel, TVoigtSize>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType)
    Vector state(mState.size());
    std::copy(mState.begin(), mState.end(), state.begin());
    rSerializer.save("State", state);
    rSerializer.save("CharacteristicLength", mCharacteristicLength);
    rSerializer.save("Suction", mSuction);
    rSerializer.save("InitialSuction", mInitialSuction);
    rSerializer.save("Implex", mImplex);
}

template<class TModel, std::size_t TVoigtSize>
void SmallStrainExplicitLaw<TModel, TVoigtSize>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType)
    Vector state;
    rSerializer.load("State", state);
    std::copy(state.begin(), state.end(), mState.begin());
    rSerializer.load("CharacteristicLength", mCharacteristicLength);
    rSerializer.load("Suction", mSuction);
    rSerializer.load("InitialSuction", mInitialSuction);
    rSerializer.load("Implex", mImplex);
}

/***********************************************************************************/
/***********************************************************************************/

template class SmallStrainExplicitLaw<MazarsDamageModel, 3>;
template class SmallStrainExplicitLaw<MazarsDamageModel, 4>;
template class SmallStrainExplicitLaw<MazarsDamageModel, 6>;
template class SmallStrainExplicitLaw<ConcreteCreepModel<KelvinChainCreep>, 3>;
template class SmallStrainExplicitLaw<ConcreteCreepModel<KelvinChainCreep>, 4>;
template class SmallStrainExplicitLaw<ConcreteCreepModel<KelvinChainCreep>, 6>;
template class SmallStrainExplicitLaw<ConcreteCreepModel<BurgersCreep>, 3>;
template class SmallStrainExplicitLaw<ConcreteCreepModel<BurgersCreep>, 4>;
template class SmallStrainExplicitLaw<ConcreteCreepModel<BurgersCreep>, 6>;
template class SmallStrainExplicitLaw<ConcreteCreepModel<KelvinChainCreep, MuDamageModel>, 3>;
template class SmallStrainExplicitLaw<ConcreteCreepModel<KelvinChainCreep, MuDamageModel>, 4>;
template class SmallStrainExplicitLaw<ConcreteCreepModel<KelvinChainCreep, MuDamageModel>, 6>;
template class SmallStrainExplicitLaw<ConcreteCreepModel<BurgersCreep, MuDamageModel>, 3>;
template class SmallStrainExplicitLaw<ConcreteCreepModel<BurgersCreep, MuDamageModel>, 4>;
template class SmallStrainExplicitLaw<ConcreteCreepModel<BurgersCreep, MuDamageModel>, 6>;
template class SmallStrainExplicitLaw<NortonHoffModel, 3>;
template class SmallStrainExplicitLaw<NortonHoffModel, 4>;
template class SmallStrainExplicitLaw<NortonHoffModel, 6>;
template class SmallStrainExplicitLaw<SwellingClayModel, 3>;
template class SmallStrainExplicitLaw<SwellingClayModel, 4>;
template class SmallStrainExplicitLaw<SwellingClayModel, 6>;
template class SmallStrainExplicitLaw<MuDamageModel, 3>;
template class SmallStrainExplicitLaw<MuDamageModel, 4>;
template class SmallStrainExplicitLaw<MuDamageModel, 6>;
template class SmallStrainExplicitLaw<PhaseFieldElasticModel, 3>;
template class SmallStrainExplicitLaw<PhaseFieldElasticModel, 4>;
template class SmallStrainExplicitLaw<PhaseFieldElasticModel, 6>;

} // namespace Kratos
