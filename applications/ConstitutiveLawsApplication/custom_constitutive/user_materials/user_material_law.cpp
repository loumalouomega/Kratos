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

// Project includes
#include "includes/kratos_components.h"
#include "utilities/math_utils.h"

// Application includes
#include "custom_constitutive/user_materials/user_material_law.h"

namespace Kratos
{

template<UserMaterialHypothesis THypothesis>
typename ConstitutiveLaw::StressMeasure UserMaterialLaw<THypothesis>::GetStressMeasure()
{
    return IsFiniteStrain() ? ConstitutiveLaw::StressMeasure_PK2 : ConstitutiveLaw::StressMeasure_Cauchy;
}

template<UserMaterialHypothesis THypothesis>
typename ConstitutiveLaw::StrainMeasure UserMaterialLaw<THypothesis>::GetStrainMeasure()
{
    return IsFiniteStrain() ? ConstitutiveLaw::StrainMeasure_GreenLagrange : ConstitutiveLaw::StrainMeasure_Infinitesimal;
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
void UserMaterialLaw<THypothesis>::GetLawFeatures(typename ConstitutiveLaw::Features& rFeatures)
{
    BaseType::GetLawFeatures(rFeatures);
    if constexpr (THypothesis == UserMaterialHypothesis::PlaneStress) {
        rFeatures.mOptions.Set(ConstitutiveLaw::PLANE_STRAIN_LAW, false);
        rFeatures.mOptions.Set(ConstitutiveLaw::PLANE_STRESS_LAW);
    }
    if (IsFiniteStrain()) {
        rFeatures.mOptions.Set(ConstitutiveLaw::INFINITESIMAL_STRAINS, false);
        rFeatures.mOptions.Set(ConstitutiveLaw::FINITE_STRAINS);
        rFeatures.mStrainMeasures = {ConstitutiveLaw::StrainMeasure_Deformation_Gradient, ConstitutiveLaw::StrainMeasure_GreenLagrange};
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
void UserMaterialLaw<THypothesis>::ResetMaterial(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues)
{
    mStrain.fill(0.0);
    mStress.fill(0.0);
    noalias(mDeformationGradient) = IdentityMatrix(3);
    mState = GetInitialState();
    mFieldValues = CalculateFields(rMaterialProperties, rElementGeometry, rShapeFunctionsValues);
    mStoredEnergy = 0.0;
    mDissipatedEnergy = 0.0;
    mIntegrationFailed = false;
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
bool UserMaterialLaw<THypothesis>::Integrate(
    ConstitutiveLaw::Parameters& rValues,
    StepData& rData) const
{
    KRATOS_ERROR << "The library of the material is not defined." << std::endl;
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
typename UserMaterialLaw<THypothesis>::StepData UserMaterialLaw<THypothesis>::CalculateStep(
    ConstitutiveLaw::Parameters& rValues,
    const bool ComputeTangent,
    std::vector<double>& rFieldValues)
{
    KRATOS_TRY

    KRATOS_ERROR_IF_NOT(IsConfigured()) << "The constitutive law does not have any library. Give its settings in \"constitutive_law\"." << std::endl;

    const ProcessInfo& r_process_info = rValues.GetProcessInfo();
    rFieldValues = CalculateFields(rValues.GetMaterialProperties(), rValues.GetElementGeometry(), rValues.GetShapeFunctionsValues());

    StepData data;
    data.DeltaTime = r_process_info.Has(DELTA_TIME) ? r_process_info[DELTA_TIME] : 0.0;
    data.Time = r_process_info.Has(TIME) ? r_process_info[TIME] : 0.0;
    data.ComputeTangent = ComputeTangent;
    data.PreviousStress = mStress;
    data.pPreviousFields = &mFieldValues;
    data.pFields = &rFieldValues;
    data.State = mState;
    data.StoredEnergy = mStoredEnergy;
    data.DissipatedEnergy = mDissipatedEnergy;
    noalias(data.PreviousDeformationGradient) = mDeformationGradient;

    if (IsFiniteStrain()) {
        KRATOS_ERROR_IF(this->HasInitialState()) << "The finite strain laws of a library do not accept an initial state." << std::endl;
        noalias(data.DeformationGradient) = GetDeformationGradient3D(rValues);
    } else {
        noalias(data.DeformationGradient) = IdentityMatrix(3);
        data.PreviousStrain = mStrain;
        data.Strain = this->CalculateElementStrain(rValues);
        VoigtVector initial_stress;
        if (this->GetInitialStress(initial_stress)) {
            const VoigtVector elastic_strain = CalculateInitialElasticStrain(rValues, initial_stress, rFieldValues);
            for (std::size_t i = 0; i < 6; ++i) data.Strain[i] += elastic_strain[i];
        }
    }

    mIntegrationFailed = !Integrate(rValues, data);
    if (!mIntegrationFailed) {
        for (const std::size_t i : GetActiveComponents()) mIntegrationFailed = mIntegrationFailed || !std::isfinite(data.Stress[i]);
        if (mIntegrationFailed) data.Message = "The stress is not finite.";
    }
    if (mIntegrationFailed) {
        const bool allowed = r_process_info.Has(LOCAL_INTEGRATION_FAILURE_ALLOWED) && r_process_info[LOCAL_INTEGRATION_FAILURE_ALLOWED];
        KRATOS_ERROR_IF_NOT(allowed) << "The library could not integrate the material. Use smaller steps. " << data.Message << std::endl;

        // The step without changes, which gives the elastic tangent in most of the laws
        StepData initial = data;
        initial.Strain = initial.PreviousStrain;
        noalias(initial.DeformationGradient) = initial.PreviousDeformationGradient;
        initial.pFields = initial.pPreviousFields;
        initial.State = mState;
        initial.DeltaTime = 0.0;
        initial.ComputeTangent = true;
        KRATOS_ERROR_IF_NOT(Integrate(rValues, initial)) << "The library could not integrate the material without changes of the strain. " << initial.Message << std::endl;
        data.Stress = mStress;
        data.Tangent = initial.Tangent;
        data.State = mState;
        data.StoredEnergy = mStoredEnergy;
        data.DissipatedEnergy = mDissipatedEnergy;
    }
    return data;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
typename UserMaterialLaw<THypothesis>::VoigtVector UserMaterialLaw<THypothesis>::CalculateInitialElasticStrain(
    ConstitutiveLaw::Parameters& rValues,
    const VoigtVector& rInitialStress,
    const std::vector<double>& rFieldValues) const
{
    StepData data;
    noalias(data.PreviousDeformationGradient) = IdentityMatrix(3);
    noalias(data.DeformationGradient) = IdentityMatrix(3);
    data.State = GetInitialState();
    data.pPreviousFields = &rFieldValues;
    data.pFields = &rFieldValues;
    KRATOS_ERROR_IF_NOT(Integrate(rValues, data)) << "The library could not give the elastic tangent. " << data.Message << std::endl;

    const auto& r_components = GetActiveComponents();
    const std::size_t size = r_components.size();
    Matrix tangent(size, size);
    Vector stress(size), strain(size);
    for (std::size_t i = 0; i < size; ++i) {
        stress[i] = rInitialStress[r_components[i]];
        for (std::size_t j = 0; j < size; ++j) tangent(i, j) = data.Tangent[r_components[i]][r_components[j]];
    }
    MathUtils<double>::Solve(tangent, strain, stress);

    VoigtVector result{};
    for (std::size_t i = 0; i < size; ++i) result[r_components[i]] = strain[i];
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
void UserMaterialLaw<THypothesis>::CalculateResponse(
    ConstitutiveLaw::Parameters& rValues,
    const bool IsSpatial,
    const bool DivideByJacobian)
{
    const Flags& r_options = rValues.GetOptions();
    const bool compute_stress = r_options.Is(ConstitutiveLaw::COMPUTE_STRESS);
    const bool compute_tangent = r_options.Is(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR);

    if (!IsFiniteStrain()) {
        if (!compute_stress && !compute_tangent) {
            this->CalculateElementStrain(rValues);
            return;
        }
        std::vector<double> field_values;
        const StepData data = CalculateStep(rValues, compute_tangent, field_values);
        if (compute_stress) this->SetStress(data.Stress, rValues.GetStressVector());
        if (compute_tangent) this->SetTangent(data.Tangent, rValues.GetConstitutiveMatrix());
        return;
    }

    // The element receives the strain of the configuration of the stress
    const Tensor deformation_gradient = GetDeformationGradient3D(rValues);
    if (r_options.IsNot(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN) && rValues.IsSetStrainVector()) {
        Tensor strain;
        if (IsSpatial) { // Almansi
            Tensor inverse;
            double determinant;
            MathUtils<double>::InvertMatrix3(deformation_gradient, inverse, determinant);
            noalias(strain) = IdentityMatrix(3) - prod(trans(inverse), inverse); // Two times the strain, as in the shear components
        } else { // Green-Lagrange
            noalias(strain) = prod(trans(deformation_gradient), deformation_gradient) - IdentityMatrix(3);
        }
        VoigtVector strain_vector = TensorToStress(strain);
        for (std::size_t i = 0; i < 3; ++i) strain_vector[i] *= 0.5;
        this->SetStress(strain_vector, rValues.GetStrainVector());
    }
    if (!compute_stress && !compute_tangent) return;

    std::vector<double> field_values;
    StepData data = CalculateStep(rValues, compute_tangent, field_values);
    if (IsSpatial) {
        const auto push_forward = LogarithmicStrainUtilities::CalculatePushForwardMatrix(deformation_gradient);
        const double factor = DivideByJacobian ? 1.0 / MathUtils<double>::Det3(deformation_gradient) : 1.0;
        array_1d<double, 6> stress;
        BoundedMatrix<double, 6, 6> tangent;
        for (std::size_t i = 0; i < 6; ++i) {
            stress[i] = data.Stress[i];
            for (std::size_t j = 0; j < 6; ++j) tangent(i, j) = data.Tangent[i][j];
        }
        const array_1d<double, 6> spatial_stress = factor * prod(push_forward, stress);
        const BoundedMatrix<double, 6, 6> auxiliary = factor * prod(push_forward, tangent);
        const BoundedMatrix<double, 6, 6> spatial_tangent = prod(auxiliary, trans(push_forward));
        for (std::size_t i = 0; i < 6; ++i) {
            data.Stress[i] = spatial_stress[i];
            for (std::size_t j = 0; j < 6; ++j) data.Tangent[i][j] = spatial_tangent(i, j);
        }
    }
    if (compute_stress) this->SetStress(data.Stress, rValues.GetStressVector());
    if (compute_tangent) this->SetTangent(data.Tangent, rValues.GetConstitutiveMatrix());
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
void UserMaterialLaw<THypothesis>::CalculateMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues)
{
    CalculateResponse(rValues, false, false);
}

template<UserMaterialHypothesis THypothesis>
void UserMaterialLaw<THypothesis>::CalculateMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues)
{
    CalculateResponse(rValues, true, false);
}

template<UserMaterialHypothesis THypothesis>
void UserMaterialLaw<THypothesis>::CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    CalculateResponse(rValues, true, true);
}

template<UserMaterialHypothesis THypothesis>
void UserMaterialLaw<THypothesis>::CalculateMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues)
{
    CalculateMaterialResponsePK2(rValues);
    if (IsFiniteStrain() && rValues.GetOptions().Is(ConstitutiveLaw::COMPUTE_STRESS)) {
        this->TransformStresses(rValues.GetStressVector(), rValues.GetDeformationGradientF(), rValues.GetDeterminantF(), ConstitutiveLaw::StressMeasure_PK2, ConstitutiveLaw::StressMeasure_PK1);
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
void UserMaterialLaw<THypothesis>::FinalizeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    std::vector<double> field_values;
    StepData data = CalculateStep(rValues, false, field_values);
    if (mIntegrationFailed) return; // The strategy does not accept the step
    mStrain = data.Strain;
    mStress = data.Stress;
    noalias(mDeformationGradient) = data.DeformationGradient;
    mState = std::move(data.State);
    mFieldValues = std::move(field_values);
    mStoredEnergy = data.StoredEnergy;
    mDissipatedEnergy = data.DissipatedEnergy;
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
bool UserMaterialLaw<THypothesis>::Has(const Variable<bool>& rVariable)
{
    return rVariable == LOCAL_INTEGRATION_FAILED;
}

template<UserMaterialHypothesis THypothesis>
bool UserMaterialLaw<THypothesis>::Has(const Variable<double>& rVariable)
{
    double value;
    return rVariable == STRAIN_ENERGY || rVariable == DISSIPATION || GetStateVariable(mState, rVariable, value);
}

template<UserMaterialHypothesis THypothesis>
bool UserMaterialLaw<THypothesis>::Has(const Variable<Vector>& rVariable)
{
    Vector value;
    return rVariable == INTERNAL_VARIABLES || GetStateVariable(mState, rVariable, value);
}

template<UserMaterialHypothesis THypothesis>
bool& UserMaterialLaw<THypothesis>::GetValue(const Variable<bool>& rVariable, bool& rValue)
{
    rValue = rVariable == LOCAL_INTEGRATION_FAILED && mIntegrationFailed;
    return rValue;
}

template<UserMaterialHypothesis THypothesis>
double& UserMaterialLaw<THypothesis>::GetValue(const Variable<double>& rVariable, double& rValue)
{
    if (GetStateVariable(mState, rVariable, rValue)) return rValue;
    rValue = rVariable == STRAIN_ENERGY ? mStoredEnergy : (rVariable == DISSIPATION ? mDissipatedEnergy : 0.0);
    return rValue;
}

template<UserMaterialHypothesis THypothesis>
Vector& UserMaterialLaw<THypothesis>::GetValue(const Variable<Vector>& rVariable, Vector& rValue)
{
    if (rVariable == INTERNAL_VARIABLES) {
        rValue.resize(mState.size(), false);
        std::copy(mState.begin(), mState.end(), rValue.begin());
    } else if (!GetStateVariable(mState, rVariable, rValue)) {
        rValue.resize(0, false);
    }
    return rValue;
}

template<UserMaterialHypothesis THypothesis>
void UserMaterialLaw<THypothesis>::SetValue(
    const Variable<Vector>& rVariable,
    const Vector& rValue,
    const ProcessInfo& rCurrentProcessInfo)
{
    if (rVariable != INTERNAL_VARIABLES) return;
    KRATOS_ERROR_IF(rValue.size() != mState.size()) << "The law has " << mState.size() << " internal variables, and " << rValue.size() << " are given." << std::endl;
    std::copy(rValue.begin(), rValue.end(), mState.begin());
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
double& UserMaterialLaw<THypothesis>::CalculateValue(
    ConstitutiveLaw::Parameters& rValues,
    const Variable<double>& rVariable,
    double& rValue)
{
    rValue = 0.0;
    if (!Has(rVariable)) return rValue;
    std::vector<double> field_values;
    const StepData data = CalculateStep(rValues, false, field_values);
    if (!GetStateVariable(data.State, rVariable, rValue)) {
        rValue = rVariable == STRAIN_ENERGY ? data.StoredEnergy : data.DissipatedEnergy;
    }
    return rValue;
}

template<UserMaterialHypothesis THypothesis>
Vector& UserMaterialLaw<THypothesis>::CalculateValue(
    ConstitutiveLaw::Parameters& rValues,
    const Variable<Vector>& rVariable,
    Vector& rValue)
{
    if (Has(rVariable)) {
        std::vector<double> field_values;
        const StepData data = CalculateStep(rValues, false, field_values);
        if (!GetStateVariable(data.State, rVariable, rValue)) {
            rValue.resize(data.State.size(), false);
            std::copy(data.State.begin(), data.State.end(), rValue.begin());
        }
    }
    return rValue;
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
int UserMaterialLaw<THypothesis>::Check(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_ERROR_IF_NOT(IsConfigured()) << "The constitutive law does not have any library. Give its settings in \"constitutive_law\"." << std::endl;
    KRATOS_ERROR_IF(THypothesis == UserMaterialHypothesis::PlaneStress && IsFiniteStrain())
        << "The plane stress laws of a library only work in small strain. Use a three-dimensional law and a wrapper of plane stress." << std::endl;
    return 0;
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
const std::vector<std::size_t>& UserMaterialLaw<THypothesis>::GetActiveComponents()
{
    static const std::vector<std::size_t> components = [] {
        if constexpr (THypothesis == UserMaterialHypothesis::ThreeDimensional) return std::vector<std::size_t>{0, 1, 2, 3, 4, 5};
        else if constexpr (THypothesis == UserMaterialHypothesis::PlaneStress) return std::vector<std::size_t>{0, 1, 3};
        else return std::vector<std::size_t>{0, 1, 2, 3};
    }();
    return components;
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
typename UserMaterialLaw<THypothesis>::Field UserMaterialLaw<THypothesis>::ReadField(
    const std::string& rName,
    const Kratos::Parameters Value)
{
    Field field;
    field.Name = rName;
    if (Value.IsNumber()) {
        field.Value = Value.GetDouble();
    } else {
        KRATOS_ERROR_IF_NOT(Value.IsString()) << "\"" << rName << "\" must be a number or the name of a variable. Given: " << Value << std::endl;
        const std::string name = Value.GetString();
        KRATOS_ERROR_IF_NOT(KratosComponents<Variable<double>>::Has(name)) << "\"" << name << "\", given for \"" << rName << "\", is not a scalar variable." << std::endl;
        field.pVariable = &KratosComponents<Variable<double>>::Get(name);
    }
    return field;
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
std::vector<double> UserMaterialLaw<THypothesis>::CalculateFields(
    const Properties& rMaterialProperties,
    const GeometryType& rGeometry,
    const Vector& rShapeFunctionsValues) const
{
    std::vector<double> values;
    values.reserve(mFields.size());
    for (const auto& r_field : mFields) {
        double value = r_field.Value;
        if (r_field.pVariable) {
            const auto& r_variable = *r_field.pVariable;
            const bool has_nodes = rGeometry.size() > 0 && rGeometry.size() == rShapeFunctionsValues.size();
            if (has_nodes && rGeometry[0].SolutionStepsDataHas(r_variable)) {
                value = 0.0;
                for (std::size_t i = 0; i < rGeometry.size(); ++i) value += rShapeFunctionsValues[i] * rGeometry[i].FastGetSolutionStepValue(r_variable);
            } else if (has_nodes && std::all_of(rGeometry.begin(), rGeometry.end(), [&r_variable](const Node& rNode) { return rNode.Has(r_variable); })) {
                value = 0.0;
                for (std::size_t i = 0; i < rGeometry.size(); ++i) value += rShapeFunctionsValues[i] * rGeometry[i].GetValue(r_variable);
            } else if (rMaterialProperties.Has(r_variable)) {
                value = rMaterialProperties[r_variable];
            }
        }
        values.push_back(value);
    }
    return values;
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
typename UserMaterialLaw<THypothesis>::Tensor UserMaterialLaw<THypothesis>::GetDeformationGradient3D(ConstitutiveLaw::Parameters& rValues)
{
    KRATOS_ERROR_IF_NOT(rValues.IsSetDeformationGradientF()) << "The finite strain laws need the deformation gradient." << std::endl;
    const Matrix& r_F = rValues.GetDeformationGradientF();
    KRATOS_ERROR_IF(THypothesis == UserMaterialHypothesis::Axisymmetric && r_F.size1() != 3) << "The axisymmetric law needs the deformation gradient with 3 x 3 components." << std::endl;
    Tensor result = IdentityMatrix(3);
    for (std::size_t i = 0; i < r_F.size1(); ++i) {
        for (std::size_t j = 0; j < r_F.size2(); ++j) result(i, j) = r_F(i, j);
    }
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
typename UserMaterialLaw<THypothesis>::Tensor UserMaterialLaw<THypothesis>::StressToTensor(const VoigtVector& rStress)
{
    Tensor tensor;
    for (std::size_t i = 0; i < 3; ++i) tensor(i, i) = rStress[i];
    tensor(0, 1) = tensor(1, 0) = rStress[3];
    tensor(1, 2) = tensor(2, 1) = rStress[4];
    tensor(0, 2) = tensor(2, 0) = rStress[5];
    return tensor;
}

template<UserMaterialHypothesis THypothesis>
typename UserMaterialLaw<THypothesis>::VoigtVector UserMaterialLaw<THypothesis>::TensorToStress(const Tensor& rTensor)
{
    return {rTensor(0, 0), rTensor(1, 1), rTensor(2, 2), rTensor(0, 1), rTensor(1, 2), rTensor(0, 2)};
}

template<UserMaterialHypothesis THypothesis>
typename UserMaterialLaw<THypothesis>::VoigtVector UserMaterialLaw<THypothesis>::PullBackStress(
    const VoigtVector& rCauchyStress,
    const Tensor& rDeformationGradient)
{
    Tensor inverse;
    double determinant;
    MathUtils<double>::InvertMatrix3(rDeformationGradient, inverse, determinant);
    const Tensor auxiliary = determinant * prod(inverse, StressToTensor(rCauchyStress));
    return TensorToStress(prod(auxiliary, trans(inverse)));
}

template<UserMaterialHypothesis THypothesis>
typename UserMaterialLaw<THypothesis>::VoigtVector UserMaterialLaw<THypothesis>::PushForwardStress(
    const VoigtVector& rPK2Stress,
    const Tensor& rDeformationGradient)
{
    const Tensor auxiliary = prod(rDeformationGradient, StressToTensor(rPK2Stress)) / MathUtils<double>::Det3(rDeformationGradient);
    return TensorToStress(prod(auxiliary, trans(rDeformationGradient)));
}

/***********************************************************************************/
/***********************************************************************************/

template<UserMaterialHypothesis THypothesis>
void UserMaterialLaw<THypothesis>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType)
    Matrix history(2, 6), deformation_gradient = mDeformationGradient;
    for (std::size_t i = 0; i < 6; ++i) {
        history(0, i) = mStrain[i];
        history(1, i) = mStress[i];
    }
    rSerializer.save("History", history);
    rSerializer.save("DeformationGradient", deformation_gradient);
    rSerializer.save("State", mState);
    rSerializer.save("FieldValues", mFieldValues);
    rSerializer.save("StoredEnergy", mStoredEnergy);
    rSerializer.save("DissipatedEnergy", mDissipatedEnergy);
    rSerializer.save("IntegrationFailed", mIntegrationFailed);
}

template<UserMaterialHypothesis THypothesis>
void UserMaterialLaw<THypothesis>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType)
    Matrix history, deformation_gradient;
    rSerializer.load("History", history);
    rSerializer.load("DeformationGradient", deformation_gradient);
    for (std::size_t i = 0; i < 6; ++i) {
        mStrain[i] = history(0, i);
        mStress[i] = history(1, i);
    }
    noalias(mDeformationGradient) = deformation_gradient;
    rSerializer.load("State", mState);
    rSerializer.load("FieldValues", mFieldValues);
    rSerializer.load("StoredEnergy", mStoredEnergy);
    rSerializer.load("DissipatedEnergy", mDissipatedEnergy);
    rSerializer.load("IntegrationFailed", mIntegrationFailed);
}

/***********************************************************************************/
/***********************************************************************************/

template class UserMaterialLaw<UserMaterialHypothesis::ThreeDimensional>;
template class UserMaterialLaw<UserMaterialHypothesis::PlaneStrain>;
template class UserMaterialLaw<UserMaterialHypothesis::PlaneStress>;
template class UserMaterialLaw<UserMaterialHypothesis::Axisymmetric>;

} // namespace Kratos
