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
// System includes
#include <algorithm>
#include <cmath>
#include <limits>

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/wrappers/stress_state_reduction_law.h"
#include "custom_utilities/local_newton_solver.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

template<std::size_t TVoigtSize>
ConstitutiveLaw::Pointer StressStateReductionLaw<TVoigtSize>::Clone() const
{
    return Kratos::make_shared<StressStateReductionLaw>(*this);
}

template<std::size_t TVoigtSize>
ConstitutiveLaw::Pointer StressStateReductionLaw<TVoigtSize>::Create(Kratos::Parameters NewParameters) const
{
    return Create(NewParameters, Properties());
}

template<std::size_t TVoigtSize>
ConstitutiveLaw::Pointer StressStateReductionLaw<TVoigtSize>::Create(
    Kratos::Parameters NewParameters,
    const Properties& rProperties) const
{
    return Kratos::make_shared<StressStateReductionLaw>(this->CreateBaseLaw(NewParameters, rProperties));
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
void StressStateReductionLaw<TVoigtSize>::GetLawFeatures(ConstitutiveLaw::Features& rFeatures)
{
    if (this->mpBaseLaw) this->mpBaseLaw->GetLawFeatures(rFeatures);
    rFeatures.mOptions.Set(ConstitutiveLaw::THREE_DIMENSIONAL_LAW, false);
    if constexpr (TVoigtSize == 3) rFeatures.mOptions.Set(ConstitutiveLaw::PLANE_STRESS_LAW);
    rFeatures.mStrainSize = this->GetStrainSize();
    rFeatures.mSpaceDimension = this->WorkingSpaceDimension();
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
void StressStateReductionLaw<TVoigtSize>::ResetMaterial(
    const Properties& rMaterialProperties,
    const ConstitutiveLaw::GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues)
{
    BaseType::ResetMaterial(rMaterialProperties, rElementGeometry, rShapeFunctionsValues);
    mConstrainedStrain.fill(0.0);
    mIntegrationFailed = false;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
void StressStateReductionLaw<TVoigtSize>::SetElementStrain(
    Parameters& rValues,
    Vector& rStrain3D) const
{
    Vector& r_strain = rValues.GetStrainVector();
    // The truss elements always give the strain, without the flag
    if constexpr (TVoigtSize == 3) {
        if (rValues.GetOptions().IsNot(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN) && rValues.IsSetDeformationGradientF()) {
            const Matrix& r_F = rValues.GetDeformationGradientF();
            const Matrix right_cauchy_green = prod(trans(r_F), r_F);
            if (r_strain.size() != TVoigtSize) r_strain.resize(TVoigtSize, false);
            r_strain[0] = 0.5 * (right_cauchy_green(0, 0) - 1.0);
            r_strain[1] = 0.5 * (right_cauchy_green(1, 1) - 1.0);
            r_strain[2] = right_cauchy_green(0, 1);
        }
    }
    for (std::size_t i = 0; i < TVoigtSize; ++i) rStrain3D[this->GetIndex3D(i)] = r_strain[i];
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
template<class TFunction>
void StressStateReductionLaw<TVoigtSize>::SolveAndExecute(
    Parameters& rValues,
    const ConstitutiveLaw::StressMeasure Measure,
    const TFunction& rFunction)
{
    KRATOS_TRY

    constexpr std::size_t maximum_iterations = 50;
    constexpr std::size_t maximum_line_search_iterations = 8;
    constexpr double relative_tolerance = 1.0e-10;
    constexpr double strain_tolerance = 1.0e-14; // For the absolute one, multiplied by the stiffness

    Data3D data;
    auto values_3d = this->CreateParameters3D(rValues, data);
    data.DeformationGradient = IdentityMatrix(3);
    data.DeterminantF = 1.0;
    values_3d.SetDeterminantF(1.0);
    values_3d.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
    values_3d.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    values_3d.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, true);
    this->UpdateInitialState();

    Vector strain = ZeroVector(6);
    SetElementStrain(rValues, strain);

    // Stress of the 3D law. Some laws modify the strain vector, so it is always set again. Returns the largest stress that must be zero
    const auto calculate = [&](const ConstrainedVector& rConstrainedStrain) {
        for (std::size_t i = 0; i < ConstrainedSize; ++i) strain[GetConstrainedIndex3D(i)] = rConstrainedStrain[i];
        noalias(data.Strain) = strain;
        this->BaseLaw().CalculateMaterialResponse(values_3d, Measure);
        double residual = 0.0;
        for (std::size_t i = 0; i < ConstrainedSize; ++i) {
            const double stress = data.Stress[GetConstrainedIndex3D(i)];
            if (!std::isfinite(stress)) return std::numeric_limits<double>::infinity();
            residual = std::max(residual, std::abs(stress));
        }
        return residual;
    };

    using FactorizationType = SmallMatrixFactorization<ConstrainedSize>;
    FactorizationType factorization;
    const auto factorize = [&]() {
        typename FactorizationType::MatrixType matrix;
        for (std::size_t i = 0; i < ConstrainedSize; ++i) {
            for (std::size_t j = 0; j < ConstrainedSize; ++j) matrix[i][j] = data.Tangent(GetConstrainedIndex3D(i), GetConstrainedIndex3D(j));
        }
        return factorization.Factorize(matrix);
    };
    const auto get_constrained_stress = [&]() {
        ConstrainedVector stress;
        for (std::size_t i = 0; i < ConstrainedSize; ++i) stress[i] = data.Stress[GetConstrainedIndex3D(i)];
        return stress;
    };

    ConstrainedVector constrained_strain = mConstrainedStrain;
    double residual = calculate(constrained_strain);
    mIntegrationFailed = true;
    bool is_factorized = false;
    for (std::size_t iteration = 0; iteration < maximum_iterations; ++iteration) {
        is_factorized = std::isfinite(residual) && factorize();
        if (!is_factorized) break;

        double scale = 0.0, stiffness = 0.0;
        for (std::size_t i = 0; i < TVoigtSize; ++i) scale = std::max(scale, std::abs(data.Stress[this->GetIndex3D(i)]));
        for (std::size_t i = 0; i < ConstrainedSize; ++i) {
            stiffness = std::max(stiffness, std::abs(data.Tangent(GetConstrainedIndex3D(i), GetConstrainedIndex3D(i))));
        }
        if (residual <= relative_tolerance * scale + strain_tolerance * stiffness) {
            mIntegrationFailed = false;
            break;
        }

        const auto correction = factorization.Solve(get_constrained_stress());
        double factor = 1.0;
        ConstrainedVector new_strain;
        for (std::size_t i_search = 0; i_search < maximum_line_search_iterations; ++i_search) {
            for (std::size_t i = 0; i < ConstrainedSize; ++i) new_strain[i] = constrained_strain[i] - factor * correction[i];
            const double new_residual = calculate(new_strain);
            if (new_residual < residual || i_search + 1 == maximum_line_search_iterations) {
                residual = new_residual;
                break;
            }
            factor *= 0.5;
        }
        constrained_strain = new_strain;
    }

    if (mIntegrationFailed) {
        const ProcessInfo& r_process_info = rValues.GetProcessInfo();
        const bool allowed = r_process_info.Has(LOCAL_INTEGRATION_FAILURE_ALLOWED) && r_process_info[LOCAL_INTEGRATION_FAILURE_ALLOWED];
        KRATOS_ERROR_IF_NOT(allowed) << "The law \"" << this->BaseLaw().Info() << "\" does not have a solution with zero stress in the other directions. "
            << "The remaining stress is " << residual << ", with the strain " << Vector(rValues.GetStrainVector()) << ". Use smaller steps." << std::endl;
    }

    // Condensation. The stress is corrected with the remaining one
    Vector stress(TVoigtSize);
    Matrix tangent(TVoigtSize, TVoigtSize);
    for (std::size_t i = 0; i < TVoigtSize; ++i) {
        stress[i] = data.Stress[this->GetIndex3D(i)];
        for (std::size_t j = 0; j < TVoigtSize; ++j) tangent(i, j) = data.Tangent(this->GetIndex3D(i), this->GetIndex3D(j));
    }
    if (!mIntegrationFailed) {
        const auto strain_correction = factorization.Solve(get_constrained_stress());
        for (std::size_t k = 0; k < ConstrainedSize; ++k) {
            constrained_strain[k] -= strain_correction[k];
            for (std::size_t i = 0; i < TVoigtSize; ++i) stress[i] -= data.Tangent(this->GetIndex3D(i), GetConstrainedIndex3D(k)) * strain_correction[k];
        }
        for (std::size_t j = 0; j < TVoigtSize; ++j) {
            ConstrainedVector column;
            for (std::size_t k = 0; k < ConstrainedSize; ++k) column[k] = data.Tangent(GetConstrainedIndex3D(k), this->GetIndex3D(j));
            const auto solution = factorization.Solve(column);
            for (std::size_t i = 0; i < TVoigtSize; ++i) {
                for (std::size_t k = 0; k < ConstrainedSize; ++k) tangent(i, j) -= data.Tangent(this->GetIndex3D(i), GetConstrainedIndex3D(k)) * solution[k];
            }
        }
    }

    // The function receives the strain of the solution
    for (std::size_t i = 0; i < ConstrainedSize; ++i) strain[GetConstrainedIndex3D(i)] = constrained_strain[i];
    noalias(data.Strain) = strain;
    values_3d.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, rValues.GetOptions().Is(ConstitutiveLaw::COMPUTE_STRESS));
    values_3d.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, rValues.GetOptions().Is(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR));
    rFunction(values_3d, constrained_strain, stress, tangent);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
void StressStateReductionLaw<TVoigtSize>::CalculateResponse(
    Parameters& rValues,
    const ConstitutiveLaw::StressMeasure Measure)
{
    SolveAndExecute(rValues, Measure, [&](Parameters&, const ConstrainedVector&, const Vector& rStress, const Matrix& rTangent) {
        // The truss elements do not set the flag, so with one component the stress is always written
        if (rValues.GetOptions().Is(ConstitutiveLaw::COMPUTE_STRESS) || (TVoigtSize == 1 && rValues.IsSetStressVector())) {
            Vector& r_stress = rValues.GetStressVector();
            if (r_stress.size() != TVoigtSize) r_stress.resize(TVoigtSize, false);
            noalias(r_stress) = rStress;
        }
        if (rValues.GetOptions().Is(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR)) {
            Matrix& r_tangent = rValues.GetConstitutiveMatrix();
            if (r_tangent.size1() != TVoigtSize || r_tangent.size2() != TVoigtSize) r_tangent.resize(TVoigtSize, TVoigtSize, false);
            noalias(r_tangent) = rTangent;
        }
    });
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
void StressStateReductionLaw<TVoigtSize>::InitializeResponse(
    Parameters& rValues,
    const ConstitutiveLaw::StressMeasure Measure)
{
    KRATOS_TRY

    // The strain of the components with zero stress is the one of the last step
    Data3D data;
    auto values_3d = this->CreateParameters3D(rValues, data);
    data.DeformationGradient = IdentityMatrix(3);
    values_3d.SetDeterminantF(1.0);
    values_3d.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
    SetElementStrain(rValues, data.Strain);
    for (std::size_t i = 0; i < ConstrainedSize; ++i) data.Strain[GetConstrainedIndex3D(i)] = mConstrainedStrain[i];
    this->UpdateInitialState();
    this->BaseLaw().InitializeMaterialResponse(values_3d, Measure);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
void StressStateReductionLaw<TVoigtSize>::FinalizeResponse(
    Parameters& rValues,
    const ConstitutiveLaw::StressMeasure Measure)
{
    SolveAndExecute(rValues, Measure, [&](Parameters& rValues3D, const ConstrainedVector& rConstrainedStrain, const Vector&, const Matrix&) {
        if (this->BaseLaw().RequiresFinalizeMaterialResponse()) this->BaseLaw().FinalizeMaterialResponse(rValues3D, Measure);
        mConstrainedStrain = rConstrainedStrain;
    });
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
bool StressStateReductionLaw<TVoigtSize>::Has(const Variable<bool>& rVariable)
{
    return rVariable == LOCAL_INTEGRATION_FAILED || BaseType::Has(rVariable);
}

template<std::size_t TVoigtSize>
bool StressStateReductionLaw<TVoigtSize>::Has(const Variable<double>& rVariable)
{
    return rVariable == OUT_OF_PLANE_STRAIN || BaseType::Has(rVariable);
}

template<std::size_t TVoigtSize>
bool& StressStateReductionLaw<TVoigtSize>::GetValue(const Variable<bool>& rVariable, bool& rValue)
{
    if (rVariable == LOCAL_INTEGRATION_FAILED) {
        rValue = false;
        if (this->BaseLaw().Has(rVariable)) this->BaseLaw().GetValue(rVariable, rValue);
        rValue = rValue || mIntegrationFailed;
        return rValue;
    }
    return BaseType::GetValue(rVariable, rValue);
}

template<std::size_t TVoigtSize>
double& StressStateReductionLaw<TVoigtSize>::GetValue(const Variable<double>& rVariable, double& rValue)
{
    if (rVariable == OUT_OF_PLANE_STRAIN) {
        for (std::size_t i = 0; i < ConstrainedSize; ++i) {
            if (GetConstrainedIndex3D(i) == 2) rValue = mConstrainedStrain[i];
        }
        return rValue;
    }
    return BaseType::GetValue(rVariable, rValue);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
double& StressStateReductionLaw<TVoigtSize>::CalculateValue(Parameters& rValues, const Variable<double>& rVariable, double& rValue)
{
    SolveAndExecute(rValues, this->GetStressMeasure(), [&](Parameters& rValues3D, const ConstrainedVector&, const Vector&, const Matrix& rTangent) {
        if (rVariable == TANGENT_MODULUS) rValue = rTangent(0, 0);
        else this->BaseLaw().CalculateValue(rValues3D, rVariable, rValue);
    });
    return rValue;
}

template<std::size_t TVoigtSize>
Vector& StressStateReductionLaw<TVoigtSize>::CalculateValue(Parameters& rValues, const Variable<Vector>& rVariable, Vector& rValue)
{
    SolveAndExecute(rValues, this->GetStressMeasure(), [&](Parameters& rValues3D, const ConstrainedVector&, const Vector&, const Matrix&) {
        this->BaseLaw().CalculateValue(rValues3D, rVariable, rValue);
    });
    return rValue;
}

template<std::size_t TVoigtSize>
Matrix& StressStateReductionLaw<TVoigtSize>::CalculateValue(Parameters& rValues, const Variable<Matrix>& rVariable, Matrix& rValue)
{
    SolveAndExecute(rValues, this->GetStressMeasure(), [&](Parameters& rValues3D, const ConstrainedVector&, const Vector&, const Matrix&) {
        this->BaseLaw().CalculateValue(rValues3D, rVariable, rValue);
    });
    return rValue;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
void StressStateReductionLaw<TVoigtSize>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType)
    for (std::size_t i = 0; i < ConstrainedSize; ++i) rSerializer.save("ConstrainedStrain", mConstrainedStrain[i]);
    rSerializer.save("IntegrationFailed", mIntegrationFailed);
}

template<std::size_t TVoigtSize>
void StressStateReductionLaw<TVoigtSize>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType)
    for (std::size_t i = 0; i < ConstrainedSize; ++i) rSerializer.load("ConstrainedStrain", mConstrainedStrain[i]);
    rSerializer.load("IntegrationFailed", mIntegrationFailed);
}

/***********************************************************************************/
/***********************************************************************************/

template class StressStateReductionLaw<1>;
template class StressStateReductionLaw<3>;

} // namespace Kratos
