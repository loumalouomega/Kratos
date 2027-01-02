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
#include <algorithm>

// Project includes
#include "includes/variables.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/interface/cohesive_law.h"
#include "custom_constitutive/interface/models/linear_cohesive_model.h"
#include "custom_constitutive/interface/models/frictional_joint_model.h"
#include "custom_constitutive/interface/models/mixed_mode_bilinear_cohesive_model.h"
#include "custom_constitutive/interface/models/park_paulino_roesler_model.h"
#include "custom_constitutive/interface/models/pile_interface_models.h"
#include "custom_utilities/dual_number.h"

namespace Kratos
{

template<class TModel, std::size_t TDim>
ConstitutiveLaw::Pointer CohesiveLaw<TModel, TDim>::Clone() const
{
    return Kratos::make_shared<CohesiveLaw>(*this);
}

template<class TModel, std::size_t TDim>
void CohesiveLaw<TModel, TDim>::GetLawFeatures(Features& rFeatures)
{
    rFeatures.mOptions.Set(TDim == 3 ? THREE_DIMENSIONAL_LAW : PLANE_STRAIN_LAW);
    rFeatures.mOptions.Set(INFINITESIMAL_STRAINS);
    rFeatures.mOptions.Set(ISOTROPIC);
    rFeatures.mStrainMeasures.push_back(StrainMeasure_Infinitesimal);
    rFeatures.mStrainSize = TDim;
    rFeatures.mSpaceDimension = TDim;
}

template<class TModel, std::size_t TDim>
typename CohesiveLaw<TModel, TDim>::OpeningType CohesiveLaw<TModel, TDim>::GetOpening(const ConstitutiveLaw::Parameters& rValues)
{
    // The opening is always given by the element
    const Vector& r_strain = const_cast<ConstitutiveLaw::Parameters&>(rValues).GetStrainVector();
    OpeningType opening{};
    for (std::size_t i = 0; i < TDim; ++i) opening[GetModelIndex(i)] = r_strain[i];
    return opening;
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel, std::size_t TDim>
TModel CohesiveLaw<TModel, TDim>::CreateModel(ConstitutiveLaw::Parameters& rValues)
{
    if constexpr (std::is_constructible_v<TModel, ConstitutiveLaw::Parameters&>) {
        return TModel(rValues);
    } else {
        return TModel(rValues.GetMaterialProperties());
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel, std::size_t TDim>
void CohesiveLaw<TModel, TDim>::CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    KRATOS_TRY

    const Flags& r_options = rValues.GetOptions();
    const bool compute_stress = r_options.Is(ConstitutiveLaw::COMPUTE_STRESS), compute_tangent = r_options.Is(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR);
    if (!compute_stress && !compute_tangent) return;

    const TModel model = CreateModel(rValues);
    const OpeningType opening = GetOpening(rValues);
    OpeningType traction;
    if (compute_tangent) {
        using DualType = DualNumber<TDim>;
        std::array<DualType, 3> dual_opening{}, dual_traction{};
        std::array<DualType, TModel::StateSize> state{};
        for (std::size_t i = 0; i < TDim; ++i) dual_opening[GetModelIndex(i)] = DualType::Variable(opening[GetModelIndex(i)], i);
        model.CalculateTraction(dual_opening, mState, rValues.GetProcessInfo(), dual_traction, state);
        Matrix& r_matrix = rValues.GetConstitutiveMatrix();
        if (r_matrix.size1() != TDim || r_matrix.size2() != TDim) r_matrix.resize(TDim, TDim, false);
        for (std::size_t i = 0; i < TDim; ++i) {
            const auto& r_component = dual_traction[GetModelIndex(i)];
            for (std::size_t j = 0; j < TDim; ++j) r_matrix(i, j) = r_component.Derivatives[j];
            traction[GetModelIndex(i)] = r_component.Value;
        }
    } else {
        StateType state;
        model.CalculateTraction(opening, mState, rValues.GetProcessInfo(), traction, state);
    }
    if (compute_stress) {
        Vector& r_stress = rValues.GetStressVector();
        if (r_stress.size() != TDim) r_stress.resize(TDim, false);
        for (std::size_t i = 0; i < TDim; ++i) r_stress[i] = traction[GetModelIndex(i)];
    }

    KRATOS_CATCH("")
}

template<class TModel, std::size_t TDim>
void CohesiveLaw<TModel, TDim>::FinalizeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    KRATOS_TRY

    OpeningType traction;
    StateType state;
    CreateModel(rValues).CalculateTraction(GetOpening(rValues), mState, rValues.GetProcessInfo(), traction, state);
    mState = state;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel, std::size_t TDim>
bool CohesiveLaw<TModel, TDim>::Has(const Variable<double>& rThisVariable)
{
    double value;
    return TModel::GetInternalVariable(mState, rThisVariable, value);
}

template<class TModel, std::size_t TDim>
bool CohesiveLaw<TModel, TDim>::Has(const Variable<Vector>& rThisVariable)
{
    return rThisVariable == INTERNAL_VARIABLES;
}

template<class TModel, std::size_t TDim>
double& CohesiveLaw<TModel, TDim>::GetValue(const Variable<double>& rThisVariable, double& rValue)
{
    TModel::GetInternalVariable(mState, rThisVariable, rValue);
    return rValue;
}

template<class TModel, std::size_t TDim>
Vector& CohesiveLaw<TModel, TDim>::GetValue(const Variable<Vector>& rThisVariable, Vector& rValue)
{
    if (rThisVariable == INTERNAL_VARIABLES) {
        if (rValue.size() != mState.size()) rValue.resize(mState.size(), false);
        std::copy(mState.begin(), mState.end(), rValue.begin());
    }
    return rValue;
}

template<class TModel, std::size_t TDim>
void CohesiveLaw<TModel, TDim>::SetValue(
    const Variable<Vector>& rThisVariable,
    const Vector& rValue,
    const ProcessInfo& rCurrentProcessInfo)
{
    if (rThisVariable == INTERNAL_VARIABLES) {
        KRATOS_ERROR_IF(rValue.size() != mState.size()) << "INTERNAL_VARIABLES has " << rValue.size() << " values instead of " << mState.size() << "." << std::endl;
        std::copy(rValue.begin(), rValue.end(), mState.begin());
    }
}

template<class TModel, std::size_t TDim>
double& CohesiveLaw<TModel, TDim>::CalculateValue(
    ConstitutiveLaw::Parameters& rValues,
    const Variable<double>& rThisVariable,
    double& rValue)
{
    if (rThisVariable == ELASTIC_PREDICTOR_FUNCTION) {
        const TModel model = CreateModel(rValues);
        if constexpr (requires { model.CalculateElasticPredictorFunction(OpeningType{}, mState, 0.0); }) rValue = model.CalculateElasticPredictorFunction(GetOpening(rValues), mState, rValues.GetProcessInfo()[ELASTIC_PREDICTOR_STEP]);
    } else if (Has(rThisVariable) || rThisVariable == STRAIN_ENERGY) {
        const TModel model = CreateModel(rValues);
        const OpeningType opening = GetOpening(rValues);
        OpeningType traction;
        StateType state;
        model.CalculateTraction(opening, mState, rValues.GetProcessInfo(), traction, state);
        if (rThisVariable == STRAIN_ENERGY) rValue = model.CalculateStrainEnergy(opening, state);
        else TModel::GetInternalVariable(state, rThisVariable, rValue);
    }
    return rValue;
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel, std::size_t TDim>
int CohesiveLaw<TModel, TDim>::Check(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo) const
{
    return TModel::Check(rMaterialProperties);
}

template<class TModel, std::size_t TDim>
void CohesiveLaw<TModel, TDim>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType)
    Vector state(mState.size());
    std::copy(mState.begin(), mState.end(), state.begin());
    rSerializer.save("State", state);
}

template<class TModel, std::size_t TDim>
void CohesiveLaw<TModel, TDim>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType)
    Vector state;
    rSerializer.load("State", state);
    std::copy(state.begin(), state.end(), mState.begin());
}

/***********************************************************************************/
/***********************************************************************************/

template class CohesiveLaw<LinearCohesiveModel, 2>;
template class CohesiveLaw<LinearCohesiveModel, 3>;
template class CohesiveLaw<FrictionalJointModel, 2>;
template class CohesiveLaw<FrictionalJointModel, 3>;
template class CohesiveLaw<MixedModeBilinearCohesiveModel, 2>;
template class CohesiveLaw<MixedModeBilinearCohesiveModel, 3>;
template class CohesiveLaw<ParkPaulinoRoeslerModel, 2>;
template class CohesiveLaw<ParkPaulinoRoeslerModel, 3>;
template class CohesiveLaw<PileShaftModel, 2>;
template class CohesiveLaw<PileShaftModel, 3>;
template class CohesiveLaw<PileTipModel, 2>;
template class CohesiveLaw<PileTipModel, 3>;

} // namespace Kratos
