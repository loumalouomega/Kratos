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
#include "utilities/math_utils.h"

// Application includes
#include "custom_constitutive/wrappers/logarithmic_strain_law.h"

namespace Kratos
{

template<std::size_t TVoigtSize>
ConstitutiveLaw::Pointer LogarithmicStrainLaw<TVoigtSize>::Clone() const
{
    return Kratos::make_shared<LogarithmicStrainLaw>(*this);
}

template<std::size_t TVoigtSize>
ConstitutiveLaw::Pointer LogarithmicStrainLaw<TVoigtSize>::Create(Kratos::Parameters NewParameters) const
{
    return Create(NewParameters, Properties());
}

template<std::size_t TVoigtSize>
ConstitutiveLaw::Pointer LogarithmicStrainLaw<TVoigtSize>::Create(
    Kratos::Parameters NewParameters,
    const Properties& rProperties) const
{
    // The plane stress law creates its own base law
    if (IsPlaneStress()) return Kratos::make_shared<LogarithmicStrainLaw>(this->BaseLaw().Create(NewParameters, rProperties));
    return Kratos::make_shared<LogarithmicStrainLaw>(this->CreateBaseLaw(NewParameters, rProperties));
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
void LogarithmicStrainLaw<TVoigtSize>::GetLawFeatures(ConstitutiveLaw::Features& rFeatures)
{
    if constexpr (TVoigtSize == 6) {
        rFeatures.mOptions.Set(ConstitutiveLaw::THREE_DIMENSIONAL_LAW);
    } else if constexpr (TVoigtSize == 4) {
        rFeatures.mOptions.Set(ConstitutiveLaw::AXISYMMETRIC_LAW);
    } else if (IsPlaneStress()) {
        rFeatures.mOptions.Set(ConstitutiveLaw::PLANE_STRESS_LAW);
    } else {
        rFeatures.mOptions.Set(ConstitutiveLaw::PLANE_STRAIN_LAW);
    }
    rFeatures.mOptions.Set(ConstitutiveLaw::FINITE_STRAINS);
    rFeatures.mStrainMeasures.push_back(ConstitutiveLaw::StrainMeasure_Deformation_Gradient);
    rFeatures.mStrainMeasures.push_back(ConstitutiveLaw::StrainMeasure_GreenLagrange);
    rFeatures.mStrainSize = this->GetStrainSize();
    rFeatures.mSpaceDimension = this->WorkingSpaceDimension();
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
int LogarithmicStrainLaw<TVoigtSize>::Check(
    const Properties& rMaterialProperties,
    const ConstitutiveLaw::GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo) const
{
    const int check = BaseType::Check(rMaterialProperties, rElementGeometry, rCurrentProcessInfo);
    if (check != 0) return check;

    ConstitutiveLaw::Features features;
    this->BaseLaw().GetLawFeatures(features);
    KRATOS_ERROR_IF(features.mOptions.Is(ConstitutiveLaw::FINITE_STRAINS)) << "The base law of a logarithmic strain law must be a small strain one." << std::endl;
    return 0;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
template<class TFunction>
void LogarithmicStrainLaw<TVoigtSize>::ExecuteInLogarithmicSpace(
    ConstitutiveLaw::Parameters& rValues,
    const TFunction& rFunction)
{
    KRATOS_TRY

    KRATOS_ERROR_IF_NOT(rValues.IsSetDeformationGradientF()) << "The logarithmic strain law needs the deformation gradient." << std::endl;
    KRATOS_ERROR_IF(TVoigtSize == 4 && rValues.GetDeformationGradientF().size1() != 3) << "The axisymmetric law needs the deformation gradient with 3 x 3 components." << std::endl;

    Data3D data;
    auto values_3d = this->CreateParameters3D(rValues, data);
    const Utilities::Tensor deformation_gradient = data.DeformationGradient;
    const auto kinematics = Utilities::CalculateKinematics(deformation_gradient);

    // In the logarithmic space there is not a deformation gradient. The equivalent one is for the laws that recompute the strain
    noalias(data.Strain) = kinematics.Strain;
    for (std::size_t i = 0; i < 3; ++i) data.DeformationGradient(i, i) = 1.0 + data.Strain[i];
    data.DeformationGradient(0, 1) = data.DeformationGradient(1, 0) = 0.5 * data.Strain[3];
    data.DeformationGradient(1, 2) = data.DeformationGradient(2, 1) = 0.5 * data.Strain[4];
    data.DeformationGradient(0, 2) = data.DeformationGradient(2, 0) = 0.5 * data.Strain[5];
    values_3d.SetDeterminantF(1.0);
    values_3d.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);

    PlaneStressData plane_stress_data;
    if (IsPlaneStress()) {
        plane_stress_data.DeformationGradient = subrange(data.DeformationGradient, 0, 2, 0, 2);
        this->ReduceVector(data.Strain, plane_stress_data.Strain);
        plane_stress_data.Stress = ZeroVector(3);
        plane_stress_data.Tangent = ZeroMatrix(3, 3);
        values_3d.SetDeformationGradientF(plane_stress_data.DeformationGradient);
        values_3d.SetStrainVector(plane_stress_data.Strain);
        values_3d.SetStressVector(plane_stress_data.Stress);
        values_3d.SetConstitutiveMatrix(plane_stress_data.Tangent);
        if (this->HasInitialState()) this->BaseLaw().SetInitialState(this->pGetInitialState());
    } else {
        this->UpdateInitialState();
    }
    rFunction(values_3d, data, kinematics, deformation_gradient);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
void LogarithmicStrainLaw<TVoigtSize>::CalculateResponse(
    ConstitutiveLaw::Parameters& rValues,
    const bool IsSpatial,
    const bool DivideByJacobian)
{
    const Flags& r_options = rValues.GetOptions();
    const bool compute_stress = r_options.Is(ConstitutiveLaw::COMPUTE_STRESS);
    const bool compute_tangent = r_options.Is(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR);

    ExecuteInLogarithmicSpace(rValues, [&](ConstitutiveLaw::Parameters& rValues3D, Data3D& rData, const Utilities::Kinematics& rKinematics, const Utilities::Tensor& rF) {
        // The element receives the strain of the configuration of the stress
        if (r_options.IsNot(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN) && rValues.IsSetStrainVector()) {
            Utilities::Tensor strain_tensor;
            if (IsSpatial) { // Almansi
                Utilities::Tensor inverse_F;
                double determinant;
                MathUtils<double>::InvertMatrix3(rF, inverse_F, determinant);
                noalias(strain_tensor) = 0.5 * (IdentityMatrix(3) - prod(trans(inverse_F), inverse_F));
            } else { // Green-Lagrange
                noalias(strain_tensor) = 0.5 * (prod(trans(rF), rF) - IdentityMatrix(3));
            }
            Vector strain(6);
            for (std::size_t i = 0; i < 3; ++i) strain[i] = strain_tensor(i, i);
            strain[3] = 2.0 * strain_tensor(0, 1);
            strain[4] = 2.0 * strain_tensor(1, 2);
            strain[5] = 2.0 * strain_tensor(0, 2);
            this->ReduceVector(strain, rValues.GetStrainVector());
        }
        if (!compute_stress && !compute_tangent) return;

        rValues3D.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true); // The tangent needs it
        this->BaseLaw().CalculateMaterialResponseCauchy(rValues3D);
        if (IsPlaneStress()) {
            for (std::size_t i = 0; i < TVoigtSize; ++i) {
                rData.Stress[this->GetIndex3D(i)] = rValues3D.GetStressVector()[i];
                for (std::size_t j = 0; j < TVoigtSize; ++j) rData.Tangent(this->GetIndex3D(i), this->GetIndex3D(j)) = rValues3D.GetConstitutiveMatrix()(i, j);
            }
        }

        Utilities::VoigtMatrix push_forward;
        if (IsSpatial) push_forward = Utilities::CalculatePushForwardMatrix(rF);
        const double factor = DivideByJacobian ? 1.0 / MathUtils<double>::Det3(rF) : 1.0;

        if (compute_stress) {
            Vector stress = factor * prod(trans(rKinematics.Projection), rData.Stress);
            if (IsSpatial) stress = Vector(prod(push_forward, stress));
            this->ReduceVector(stress, rValues.GetStressVector());
        }
        if (compute_tangent) {
            const Utilities::VoigtVector logarithmic_stress = rData.Stress;
            const Matrix auxiliary = prod(trans(rKinematics.Projection), rData.Tangent);
            Matrix tangent = factor * (prod(auxiliary, rKinematics.Projection) + Utilities::CalculateGeometricTangent(rKinematics, logarithmic_stress));
            if (IsSpatial) tangent = prod(push_forward, Matrix(prod(tangent, trans(push_forward))));
            this->ReduceMatrix(tangent, rValues.GetConstitutiveMatrix());
        }
    });
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
void LogarithmicStrainLaw<TVoigtSize>::CalculateMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues)
{
    CalculateResponse(rValues, false, false);
}

template<std::size_t TVoigtSize>
void LogarithmicStrainLaw<TVoigtSize>::CalculateMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues)
{
    CalculateResponse(rValues, true, false);
}

template<std::size_t TVoigtSize>
void LogarithmicStrainLaw<TVoigtSize>::CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    CalculateResponse(rValues, true, true);
}

template<std::size_t TVoigtSize>
void LogarithmicStrainLaw<TVoigtSize>::CalculateMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues)
{
    CalculateMaterialResponsePK2(rValues);
    if (rValues.GetOptions().Is(ConstitutiveLaw::COMPUTE_STRESS)) {
        this->TransformStresses(rValues.GetStressVector(), rValues.GetDeformationGradientF(), rValues.GetDeterminantF(), ConstitutiveLaw::StressMeasure_PK2, ConstitutiveLaw::StressMeasure_PK1);
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
void LogarithmicStrainLaw<TVoigtSize>::InitializeResponse(ConstitutiveLaw::Parameters& rValues)
{
    ExecuteInLogarithmicSpace(rValues, [&](auto& rValues3D, auto&, const auto&, const auto&) {
        this->BaseLaw().InitializeMaterialResponseCauchy(rValues3D);
    });
}

template<std::size_t TVoigtSize>
void LogarithmicStrainLaw<TVoigtSize>::FinalizeResponse(ConstitutiveLaw::Parameters& rValues)
{
    ExecuteInLogarithmicSpace(rValues, [&](auto& rValues3D, auto&, const auto&, const auto&) {
        this->BaseLaw().FinalizeMaterialResponseCauchy(rValues3D);
    });
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
double& LogarithmicStrainLaw<TVoigtSize>::CalculateValue(ConstitutiveLaw::Parameters& rValues, const Variable<double>& rVariable, double& rValue)
{
    ExecuteInLogarithmicSpace(rValues, [&](auto& rValues3D, auto&, const auto&, const auto&) { this->BaseLaw().CalculateValue(rValues3D, rVariable, rValue); });
    return rValue;
}

template<std::size_t TVoigtSize>
Vector& LogarithmicStrainLaw<TVoigtSize>::CalculateValue(ConstitutiveLaw::Parameters& rValues, const Variable<Vector>& rVariable, Vector& rValue)
{
    ExecuteInLogarithmicSpace(rValues, [&](auto& rValues3D, auto&, const auto&, const auto&) { this->BaseLaw().CalculateValue(rValues3D, rVariable, rValue); });
    return rValue;
}

template<std::size_t TVoigtSize>
Matrix& LogarithmicStrainLaw<TVoigtSize>::CalculateValue(ConstitutiveLaw::Parameters& rValues, const Variable<Matrix>& rVariable, Matrix& rValue)
{
    ExecuteInLogarithmicSpace(rValues, [&](auto& rValues3D, auto&, const auto&, const auto&) { this->BaseLaw().CalculateValue(rValues3D, rVariable, rValue); });
    return rValue;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
void LogarithmicStrainLaw<TVoigtSize>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType)
}

template<std::size_t TVoigtSize>
void LogarithmicStrainLaw<TVoigtSize>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType)
}

/***********************************************************************************/
/***********************************************************************************/

template class LogarithmicStrainLaw<3>;
template class LogarithmicStrainLaw<4>;
template class LogarithmicStrainLaw<6>;

} // namespace Kratos
