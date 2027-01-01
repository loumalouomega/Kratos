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
#include "custom_constitutive/small_strains/implicit/models/lemaitre_creep_model.h"
#include "custom_constitutive/small_strains/implicit/models/von_mises_isotropic_hardening_model.h"
#include "custom_utilities/constitutive_law_utilities.h"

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
void SmallStrainImplicitLaw<TModel, TVoigtSize>::GetLawFeatures(Features& rFeatures)
{
    if constexpr (TVoigtSize == 6) {
        rFeatures.mOptions.Set(THREE_DIMENSIONAL_LAW);
    } else if constexpr (TVoigtSize == 4) {
        rFeatures.mOptions.Set(AXISYMMETRIC_LAW);
    } else {
        rFeatures.mOptions.Set(PLANE_STRAIN_LAW);
    }
    rFeatures.mOptions.Set(INFINITESIMAL_STRAINS);
    rFeatures.mStrainMeasures.push_back(StrainMeasure_Infinitesimal);
    rFeatures.mStrainMeasures.push_back(StrainMeasure_Deformation_Gradient);
    rFeatures.mStrainSize = GetStrainSize();
    rFeatures.mSpaceDimension = WorkingSpaceDimension();
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel, std::size_t TVoigtSize>
void SmallStrainImplicitLaw<TModel, TVoigtSize>::InitializeMaterial(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues)
{
    ResetMaterial(rMaterialProperties, rElementGeometry, rShapeFunctionsValues);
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
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel, std::size_t TVoigtSize>
typename SmallStrainImplicitLaw<TModel, TVoigtSize>::StrainType SmallStrainImplicitLaw<TModel, TVoigtSize>::CalculateStrain(
    ConstitutiveLaw::Parameters& rValues,
    const TModel& rModel)
{
    Vector& r_strain_vector = rValues.GetStrainVector();
    if (rValues.GetOptions().IsNot(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN)) {
        KRATOS_ERROR_IF(TVoigtSize == 4) << "The axisymmetric law needs the strain from the element." << std::endl;
        if (r_strain_vector.size() != TVoigtSize) r_strain_vector.resize(TVoigtSize, false);
        const Matrix& r_F = rValues.GetDeformationGradientF();
        const std::size_t dimension = WorkingSpaceDimension();
        BoundedMatrix<double, 3, 3> green_lagrange = ZeroMatrix(3, 3);
        for (std::size_t i = 0; i < dimension; ++i) {
            for (std::size_t j = 0; j < dimension; ++j) {
                for (std::size_t k = 0; k < dimension; ++k) green_lagrange(i, j) += 0.5 * r_F(k, i) * r_F(k, j);
            }
            green_lagrange(i, i) -= 0.5;
        }
        constexpr std::array<std::array<std::size_t, 2>, 6> tensor_indices = {{{0, 0}, {1, 1}, {2, 2}, {0, 1}, {1, 2}, {0, 2}}};
        for (std::size_t i = 0; i < TVoigtSize; ++i) {
            const auto& r_indices = tensor_indices[GetModelIndex(i)];
            r_strain_vector[i] = (r_indices[0] == r_indices[1] ? 1.0 : 2.0) * green_lagrange(r_indices[0], r_indices[1]);
        }
    }

    StrainType strain{};
    for (std::size_t i = 0; i < TVoigtSize; ++i) strain[GetModelIndex(i)] = r_strain_vector[i];

    if (HasInitialState()) {
        const auto& r_initial_state = GetInitialState();
        const Vector& r_initial_strain = r_initial_state.GetInitialStrainVector();
        const Vector& r_initial_stress = r_initial_state.GetInitialStressVector();
        for (std::size_t i = 0; i < std::min(TVoigtSize, r_initial_strain.size()); ++i) strain[GetModelIndex(i)] -= r_initial_strain[i];

        // The initial stress enters as the elastic strain that produces it, so it takes part in the yield condition
        if (r_initial_stress.size() == TVoigtSize && norm_inf(r_initial_stress) > 0.0) {
            StateStrainMatrixType derivative{};
            for (std::size_t i = 0; i < 6; ++i) derivative[i][i] = 1.0;
            SmallMatrixFactorization<6> elastic_matrix;
            KRATOS_ERROR_IF_NOT(elastic_matrix.Factorize(IntegratorType::CalculateTangent(rModel, StateType{}, derivative)))
                << "The elastic matrix is singular." << std::endl;
            StrainType initial_stress{};
            for (std::size_t i = 0; i < TVoigtSize; ++i) initial_stress[GetModelIndex(i)] = r_initial_stress[i];
            const StrainType elastic_strain = elastic_matrix.Solve(initial_stress);
            for (std::size_t i = 0; i < 6; ++i) strain[i] += elastic_strain[i];
        }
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
    const double delta_time = r_process_info.Has(DELTA_TIME) ? r_process_info[DELTA_TIME] : 0.0;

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
void SmallStrainImplicitLaw<TModel, TVoigtSize>::CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    KRATOS_TRY

    const Flags& r_options = rValues.GetOptions();
    const bool compute_stress = r_options.Is(ConstitutiveLaw::COMPUTE_STRESS);
    const bool compute_tangent = r_options.Is(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR);

    const TModel model(rValues);
    const StrainType strain = CalculateStrain(rValues, model);
    if (!compute_stress && !compute_tangent) return;

    StateType state;
    StateStrainMatrixType state_derivative;
    Integrate(rValues, model, strain, state, compute_tangent ? &state_derivative : nullptr);

    if (compute_stress) {
        const StrainType stress = IntegratorType::CalculateStress(model, state);
        Vector& r_stress_vector = rValues.GetStressVector();
        if (r_stress_vector.size() != TVoigtSize) r_stress_vector.resize(TVoigtSize, false);
        for (std::size_t i = 0; i < TVoigtSize; ++i) r_stress_vector[i] = stress[GetModelIndex(i)];
    }

    if (compute_tangent) {
        const auto tangent = IntegratorType::CalculateTangent(model, state, state_derivative);
        Matrix& r_constitutive_matrix = rValues.GetConstitutiveMatrix();
        if (r_constitutive_matrix.size1() != TVoigtSize || r_constitutive_matrix.size2() != TVoigtSize) r_constitutive_matrix.resize(TVoigtSize, TVoigtSize, false);
        for (std::size_t i = 0; i < TVoigtSize; ++i) {
            for (std::size_t j = 0; j < TVoigtSize; ++j) r_constitutive_matrix(i, j) = tangent[GetModelIndex(i)][GetModelIndex(j)];
        }
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel, std::size_t TVoigtSize>
void SmallStrainImplicitLaw<TModel, TVoigtSize>::FinalizeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    KRATOS_TRY

    const TModel model(rValues);
    const StrainType strain = CalculateStrain(rValues, model);
    StateType state;
    const auto result = Integrate(rValues, model, strain, state, nullptr);
    KRATOS_ERROR_IF_NOT(result.Converged()) << "The step has been accepted, but the constitutive law has not converged." << std::endl;
    mState = state;
    mStrain = strain;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

// The stress measures are the same in small strain

template<class TModel, std::size_t TVoigtSize>
void SmallStrainImplicitLaw<TModel, TVoigtSize>::CalculateMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) { CalculateMaterialResponseCauchy(rValues); }

template<class TModel, std::size_t TVoigtSize>
void SmallStrainImplicitLaw<TModel, TVoigtSize>::CalculateMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) { CalculateMaterialResponseCauchy(rValues); }

template<class TModel, std::size_t TVoigtSize>
void SmallStrainImplicitLaw<TModel, TVoigtSize>::CalculateMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) { CalculateMaterialResponseCauchy(rValues); }

template<class TModel, std::size_t TVoigtSize>
void SmallStrainImplicitLaw<TModel, TVoigtSize>::FinalizeMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) { FinalizeMaterialResponseCauchy(rValues); }

template<class TModel, std::size_t TVoigtSize>
void SmallStrainImplicitLaw<TModel, TVoigtSize>::FinalizeMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) { FinalizeMaterialResponseCauchy(rValues); }

template<class TModel, std::size_t TVoigtSize>
void SmallStrainImplicitLaw<TModel, TVoigtSize>::FinalizeMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) { FinalizeMaterialResponseCauchy(rValues); }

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
    if (!TModel::GetInternalVariable(mState, rThisVariable, rValue)) rValue = 0.0;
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
        for (std::size_t i = 0; i < TVoigtSize; ++i) rValue[i] = mStrain[GetModelIndex(i)] - mState[GetModelIndex(i)];
    }
    return rValue;
}

/***********************************************************************************/
/***********************************************************************************/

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
    const int check = BaseType::Check(rMaterialProperties, rElementGeometry, rCurrentProcessInfo);
    return check != 0 ? check : TModel::Check(rMaterialProperties);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TModel, std::size_t TVoigtSize>
void SmallStrainImplicitLaw<TModel, TVoigtSize>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, ConstitutiveLaw)
    Vector state(mState.size()), strain(mStrain.size());
    std::copy(mState.begin(), mState.end(), state.begin());
    std::copy(mStrain.begin(), mStrain.end(), strain.begin());
    rSerializer.save("State", state);
    rSerializer.save("Strain", strain);
}

template<class TModel, std::size_t TVoigtSize>
void SmallStrainImplicitLaw<TModel, TVoigtSize>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, ConstitutiveLaw)
    Vector state, strain;
    rSerializer.load("State", state);
    rSerializer.load("Strain", strain);
    std::copy(state.begin(), state.end(), mState.begin());
    std::copy(strain.begin(), strain.end(), mStrain.begin());
}

/***********************************************************************************/
/***********************************************************************************/

template class SmallStrainImplicitLaw<LemaitreCreepModel, 3>;
template class SmallStrainImplicitLaw<LemaitreCreepModel, 4>;
template class SmallStrainImplicitLaw<LemaitreCreepModel, 6>;
template class SmallStrainImplicitLaw<VonMisesIsotropicHardeningModel, 3>;
template class SmallStrainImplicitLaw<VonMisesIsotropicHardeningModel, 4>;
template class SmallStrainImplicitLaw<VonMisesIsotropicHardeningModel, 6>;

} // namespace Kratos
