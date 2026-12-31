// KRATOS ___                _   _ _         _   _             __                       _
//       / __\___  _ __  ___| |_(_) |_ _   _| |_(_)_   _____  / /  __ ___      _____   /_\  _ __  _ __
//      / /  / _ \| '_ \/ __| __| | __| | | | __| \ \ / / _ \/ /  / _` \ \ /\ / / __| //_\\| '_ \| '_  |
//     / /__| (_) | | | \__ \ |_| | |_| |_| | |_| |\ V /  __/ /__| (_| |\ V  V /\__ \/  _  \ |_) | |_) |
//     \____/\___/|_| |_|___/\__|_|\__|\__,_|\__|_| \_/ \___\____/\__,_| \_/\_/ |___/\_/ \_/ .__/| .__/
//                                                                                         |_|   |_|
//
//  License:         BSD License
//                   license: structural_mechanics_application/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

// System includes

// External includes

// Project includes
#include "utilities/math_utils.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "structural_mechanics_application_variables.h"
#include "custom_utilities/advanced_constitutive_law_utilities.h"
#include "custom_constitutive/finite_strains/hyperelasticity/generic_hyper_elastic_law_3d.h"
#include "custom_constitutive/finite_strains/hyperelasticity/generic_hyper_elastic_potentials.h"

namespace Kratos
{

namespace
{

/// If the strain energy is a function of the invariants. The potentials that are a function of the stretches only use
/// the parts of this class that do not depend on it, through GenericHyperElasticSpectralLaw3D
template<class TPotential>
constexpr bool IsInvariantBased = requires { TPotential::NumberOfInvariants; };

/// The structural tensors a0 x a0 of the fibre families, empty for the isotropic potentials
template<class TPotential>
auto CalculateStructuralTensors(const Properties& rMaterialProperties)
{
    HyperElasticInvariantsUtilities::StructuralTensorsType<TPotential::NumberOfInvariants> structural_tensors;
    if constexpr (TPotential::RequiresFibres) {
        const std::array<const array_1d<double, 3>*, 2> directions{&rMaterialProperties[FIBER_DIRECTION_1], &rMaterialProperties[FIBER_DIRECTION_2]};
        for (std::size_t fibre = 0; fibre < directions.size(); ++fibre) {
            const auto& r_direction = *directions[fibre];
            const double square_norm = inner_prod(r_direction, r_direction);
            for (std::size_t k = 0; k < 6; ++k) {
                const auto& r_index = HyperElasticInvariantsUtilities::VoigtIndexes[k];
                structural_tensors[fibre][k] = r_direction[r_index[0]] * r_direction[r_index[1]] / square_norm;
            }
        }
    }
    return structural_tensors;
}

} // namespace

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential>
ConstitutiveLaw::Pointer GenericHyperElasticLaw3D<TPotential>::Clone() const
{
    return Kratos::make_shared<GenericHyperElasticLaw3D<TPotential>>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential>
void GenericHyperElasticLaw3D<TPotential>::GetLawFeatures(Features& rFeatures)
{
    // Set the type of law
    rFeatures.mOptions.Set(THREE_DIMENSIONAL_LAW);
    rFeatures.mOptions.Set(FINITE_STRAINS);
    rFeatures.mOptions.Set(TPotential::RequiresFibres ? ANISOTROPIC : ISOTROPIC);

    // Set strain measure required by the constitutive law
    rFeatures.mStrainMeasures.push_back(StrainMeasure_GreenLagrange);
    rFeatures.mStrainMeasures.push_back(StrainMeasure_Deformation_Gradient);

    // Set the strain size
    rFeatures.mStrainSize = GetStrainSize();

    // Set the space dimension
    rFeatures.mSpaceDimension = WorkingSpaceDimension();
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential>
void GenericHyperElasticLaw3D<TPotential>::CalculateMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues)
{
    CalculateResponse(rValues, StressMeasure_PK1);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential>
void GenericHyperElasticLaw3D<TPotential>::CalculateMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues)
{
    CalculateResponse(rValues, StressMeasure_PK2);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential>
void GenericHyperElasticLaw3D<TPotential>::CalculateMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues)
{
    CalculateResponse(rValues, StressMeasure_Kirchhoff);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential>
void GenericHyperElasticLaw3D<TPotential>::CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    CalculateResponse(rValues, StressMeasure_Cauchy);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential>
double& GenericHyperElasticLaw3D<TPotential>::CalculateValue(
    ConstitutiveLaw::Parameters& rParameterValues,
    const Variable<double>& rThisVariable,
    double& rValue
    )
{
    if (rThisVariable == STRAIN_ENERGY) {
        KinematicVariables kinematics;
        CalculateKinematics(rParameterValues, false, true, kinematics);
        rValue = CalculateStrainEnergy(kinematics, rParameterValues.GetMaterialProperties());
    }

    return rValue;
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential>
Vector& GenericHyperElasticLaw3D<TPotential>::CalculateValue(
    ConstitutiveLaw::Parameters& rParameterValues,
    const Variable<Vector>& rThisVariable,
    Vector& rValue
    )
{
    const bool is_strain = rThisVariable == STRAIN ||
                           rThisVariable == GREEN_LAGRANGE_STRAIN_VECTOR ||
                           rThisVariable == ALMANSI_STRAIN_VECTOR ||
                           rThisVariable == HENCKY_STRAIN_VECTOR ||
                           rThisVariable == BIOT_STRAIN_VECTOR;
    const bool is_stress = rThisVariable == STRESSES ||
                           rThisVariable == PK2_STRESS_VECTOR ||
                           rThisVariable == KIRCHHOFF_STRESS_VECTOR ||
                           rThisVariable == CAUCHY_STRESS_VECTOR;

    if (is_strain || is_stress) {
        KinematicVariables kinematics;
        CalculateKinematics(rParameterValues, false, true, kinematics);

        VoigtVectorType result = kinematics.Strain;
        if (rThisVariable == ALMANSI_STRAIN_VECTOR) {
            Utilities::CalculateAlmansiStrain(kinematics, result);
        } else if (rThisVariable == HENCKY_STRAIN_VECTOR || rThisVariable == BIOT_STRAIN_VECTOR) {
            const Matrix right_cauchy_green = prod(trans(kinematics.F), kinematics.F);
            Vector strain(6);
            if (rThisVariable == HENCKY_STRAIN_VECTOR) {
                AdvancedConstitutiveLawUtilities<6>::CalculateHenckyStrain(right_cauchy_green, strain);
            } else {
                AdvancedConstitutiveLawUtilities<6>::CalculateBiotStrain(right_cauchy_green, strain);
            }
            result = strain;
        } else if (is_stress) {
            const auto measure = rThisVariable == KIRCHHOFF_STRESS_VECTOR ? StressMeasure_Kirchhoff :
                                 (rThisVariable == CAUCHY_STRESS_VECTOR ? StressMeasure_Cauchy : StressMeasure_PK2);
            VoigtMatrixType constitutive_matrix;
            CalculateStressResponse(kinematics, rParameterValues.GetMaterialProperties(), measure, true, false, result, constitutive_matrix);
        }
        WriteVector(result, rValue);
    }

    return rValue;
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential>
Matrix& GenericHyperElasticLaw3D<TPotential>::CalculateValue(
    ConstitutiveLaw::Parameters& rParameterValues,
    const Variable<Matrix>& rThisVariable,
    Matrix& rValue
    )
{
    if (rThisVariable == GREEN_LAGRANGE_STRAIN_TENSOR || rThisVariable == ALMANSI_STRAIN_TENSOR) {
        Vector strain_vector;
        CalculateValue(rParameterValues, rThisVariable == ALMANSI_STRAIN_TENSOR ? ALMANSI_STRAIN_VECTOR : GREEN_LAGRANGE_STRAIN_VECTOR, strain_vector);
        rValue = MathUtils<double>::StrainVectorToTensor(strain_vector);
    } else if (rThisVariable == CONSTITUTIVE_MATRIX ||
               rThisVariable == CONSTITUTIVE_MATRIX_PK2 ||
               rThisVariable == CONSTITUTIVE_MATRIX_KIRCHHOFF) {
        KinematicVariables kinematics;
        CalculateKinematics(rParameterValues, false, true, kinematics);

        const auto measure = rThisVariable == CONSTITUTIVE_MATRIX_KIRCHHOFF ? StressMeasure_Kirchhoff : StressMeasure_PK2;
        VoigtVectorType stress;
        VoigtMatrixType constitutive_matrix;
        CalculateStressResponse(kinematics, rParameterValues.GetMaterialProperties(), measure, false, true, stress, constitutive_matrix);
        WriteMatrix(constitutive_matrix, rValue);
    }

    return rValue;
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential>
int GenericHyperElasticLaw3D<TPotential>::Check(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    KRATOS_ERROR_IF(rMaterialProperties.Has(DENSITY) && rMaterialProperties[DENSITY] < 0.0) << "DENSITY is negative." << std::endl;

    if constexpr (TPotential::RequiresFibres) {
        for (const auto* p_variable : {&FIBER_DIRECTION_1, &FIBER_DIRECTION_2}) {
            KRATOS_ERROR_IF_NOT(rMaterialProperties.Has(*p_variable)) << p_variable->Name() << " is not defined for the " << TPotential::Name << " potential" << std::endl;
            KRATOS_ERROR_IF_NOT(norm_2(rMaterialProperties[*p_variable]) > std::numeric_limits<double>::epsilon()) << p_variable->Name() << " is null" << std::endl;
        }
    }

    return TPotential::Check(rMaterialProperties);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential>
void GenericHyperElasticLaw3D<TPotential>::CalculateKinematics(
    ConstitutiveLaw::Parameters& rValues,
    const bool UseProvidedStrain,
    const bool RequiresDeformationGradient,
    KinematicVariables& rKinematics
    ) const
{
    // The components that are not provided by the 2D elements are the ones of the plane strain state
    noalias(rKinematics.F) = IdentityMatrix(3);
    if (!UseProvidedStrain || RequiresDeformationGradient) {
        const auto& r_f = rValues.GetDeformationGradientF();
        for (IndexType i = 0; i < r_f.size1(); ++i) {
            for (IndexType j = 0; j < r_f.size2(); ++j) {
                rKinematics.F(i, j) = r_f(i, j);
            }
        }
    }

    if (UseProvidedStrain) {
        const auto& r_strain = rValues.GetStrainVector();
        noalias(rKinematics.Strain) = ZeroVector(6);
        for (IndexType i = 0; i < GetStrainSize(); ++i) {
            rKinematics.Strain[GetVoigtComponent(i)] = r_strain[i];
        }
        Utilities::CalculateKinematicsFromStrain(rKinematics);
    } else {
        Utilities::CalculateKinematicsFromDeformationGradient(rKinematics);
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential>
double GenericHyperElasticLaw3D<TPotential>::CalculateStrainEnergy(
    const KinematicVariables& rKinematics,
    const Properties& rMaterialProperties
    ) const
{
    if constexpr (IsInvariantBased<TPotential>) {
        constexpr SizeType N = TPotential::NumberOfInvariants;
        const auto structural_tensors = CalculateStructuralTensors<TPotential>(rMaterialProperties);
        Utilities::InvariantsType<N> invariants;
        Utilities::CalculateInvariants<N>(rKinematics, structural_tensors, invariants);

        return TPotential::StrainEnergy(invariants, TPotential::GetParameters(rMaterialProperties));
    } else {
        KRATOS_ERROR << "The " << TPotential::Name << " potential requires GenericHyperElasticSpectralLaw3D" << std::endl;
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential>
void GenericHyperElasticLaw3D<TPotential>::CalculatePK2Response(
    const KinematicVariables& rKinematics,
    const Properties& rMaterialProperties,
    const bool ComputeStress,
    const bool ComputeConstitutiveMatrix,
    VoigtVectorType& rStress,
    VoigtMatrixType& rConstitutiveMatrix
    ) const
{
    if constexpr (IsInvariantBased<TPotential>) {
        constexpr SizeType N = TPotential::NumberOfInvariants;
        const auto structural_tensors = CalculateStructuralTensors<TPotential>(rMaterialProperties);
        Utilities::InvariantsType<N> invariants, gradient;
        Utilities::HessianType<N> hessian;
        Utilities::CalculateInvariants<N>(rKinematics, structural_tensors, invariants);
        TPotential::Derivatives(invariants, TPotential::GetParameters(rMaterialProperties), gradient, hessian);

        if (ComputeStress) {
            Utilities::CalculatePK2Stress<N>(rKinematics, structural_tensors, gradient, rStress);
        }
        if (ComputeConstitutiveMatrix) {
            Utilities::CalculatePK2ConstitutiveMatrix<N>(rKinematics, structural_tensors, gradient, hessian, rConstitutiveMatrix);
        }
    } else {
        KRATOS_ERROR << "The " << TPotential::Name << " potential requires GenericHyperElasticSpectralLaw3D" << std::endl;
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential>
void GenericHyperElasticLaw3D<TPotential>::CalculateResponse(
    ConstitutiveLaw::Parameters& rValues,
    const StressMeasure RequestedMeasure
    ) const
{
    KRATOS_TRY

    const auto& r_flags = rValues.GetOptions();
    const bool use_provided_strain = r_flags.Is(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN);
    const bool compute_stress = r_flags.Is(ConstitutiveLaw::COMPUTE_STRESS);
    const bool compute_constitutive_matrix = r_flags.Is(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR);

    KinematicVariables kinematics;
    CalculateKinematics(rValues, use_provided_strain, RequestedMeasure != StressMeasure_PK2, kinematics);

    if (!use_provided_strain) {
        if (RequestedMeasure == StressMeasure_Kirchhoff || RequestedMeasure == StressMeasure_Cauchy) {
            VoigtVectorType almansi_strain;
            Utilities::CalculateAlmansiStrain(kinematics, almansi_strain);
            WriteVector(almansi_strain, rValues.GetStrainVector());
        } else {
            WriteVector(kinematics.Strain, rValues.GetStrainVector());
        }
    }

    if (compute_stress || compute_constitutive_matrix) {
        VoigtVectorType stress;
        VoigtMatrixType constitutive_matrix;
        CalculateStressResponse(kinematics, rValues.GetMaterialProperties(), RequestedMeasure, compute_stress, compute_constitutive_matrix, stress, constitutive_matrix);
        if (compute_stress) {
            WriteVector(stress, rValues.GetStressVector());
        }
        if (compute_constitutive_matrix) {
            WriteMatrix(constitutive_matrix, rValues.GetConstitutiveMatrix());
        }
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential>
void GenericHyperElasticLaw3D<TPotential>::CalculateStressResponse(
    const KinematicVariables& rKinematics,
    const Properties& rMaterialProperties,
    const StressMeasure RequestedMeasure,
    const bool ComputeStress,
    const bool ComputeConstitutiveMatrix,
    VoigtVectorType& rStress,
    VoigtMatrixType& rConstitutiveMatrix
    ) const
{
    CalculatePK2Response(rKinematics, rMaterialProperties, ComputeStress, ComputeConstitutiveMatrix, rStress, rConstitutiveMatrix);

    if (RequestedMeasure == StressMeasure_Kirchhoff || RequestedMeasure == StressMeasure_Cauchy) {
        Utilities::PushForward(rKinematics.F, ComputeStress, ComputeConstitutiveMatrix, rStress, rConstitutiveMatrix);
        if (RequestedMeasure == StressMeasure_Cauchy) {
            if (ComputeStress) {
                rStress /= GetVolumeRatio(rKinematics);
            }
            if (ComputeConstitutiveMatrix) {
                rConstitutiveMatrix /= GetVolumeRatio(rKinematics);
            }
        }
    } else if (RequestedMeasure == StressMeasure_PK1 && ComputeStress) {
        // P = F S, only the upper triangle is stored
        const VoigtVectorType pk2_stress = rStress;
        for (IndexType k = 0; k < VoigtSize; ++k) {
            const IndexType i = Utilities::VoigtIndexes[k][0];
            const IndexType j = Utilities::VoigtIndexes[k][1];
            rStress[k] = 0.0;
            for (IndexType a = 0; a < Dimension; ++a) {
                rStress[k] += rKinematics.F(i, a) * pk2_stress[Utilities::VoigtComponent(a, j)];
            }
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential>
void GenericHyperElasticLaw3D<TPotential>::WriteVector(
    const VoigtVectorType& rInput,
    Vector& rOutput
    ) const
{
    const SizeType strain_size = GetStrainSize();
    if (rOutput.size() != strain_size) {
        rOutput.resize(strain_size, false);
    }
    for (IndexType i = 0; i < strain_size; ++i) {
        rOutput[i] = rInput[GetVoigtComponent(i)];
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential>
void GenericHyperElasticLaw3D<TPotential>::WriteMatrix(
    const VoigtMatrixType& rInput,
    Matrix& rOutput
    ) const
{
    const SizeType strain_size = GetStrainSize();
    if (rOutput.size1() != strain_size || rOutput.size2() != strain_size) {
        rOutput.resize(strain_size, strain_size, false);
    }
    for (IndexType i = 0; i < strain_size; ++i) {
        for (IndexType j = 0; j < strain_size; ++j) {
            rOutput(i, j) = rInput(GetVoigtComponent(i), GetVoigtComponent(j));
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

#define KRATOS_INSTANTIATE_LAW(TPotentialName, TBaseLaw) template class GenericHyperElasticLaw3D<TPotentialName##Potential>;
KRATOS_FOR_EACH_GENERIC_HYPERELASTIC_POTENTIAL(KRATOS_INSTANTIATE_LAW)
#undef KRATOS_INSTANTIATE_LAW

} // namespace Kratos
