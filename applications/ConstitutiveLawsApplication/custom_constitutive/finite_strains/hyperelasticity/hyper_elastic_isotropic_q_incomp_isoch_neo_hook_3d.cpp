// KRATOS ___                _   _ _         _   _             __                       _
//       / __\___  _ __  ___| |_(_) |_ _   _| |_(_)_   _____  / /  __ ___      _____   /_\  _ __  _ __
//      / /  / _ \| '_ \/ __| __| | __| | | | __| \ \ / / _ \/ /  / _` \ \ /\ / / __| //_\\| '_ \| '_  |
//     / /__| (_) | | | \__ \ |_| | |_| |_| | |_| |\ V /  __/ /__| (_| |\ V  V /\__ \/  _  \ |_) | |_) |
//     \____/\___/|_| |_|___/\__|_|\__|\__,_|\__|_| \_/ \___\____/\__,_| \_/\_/ |___/\_/ \_/ .__/| .__/
//                                                                                         |_|   |_|
//
//  License:         BSD License
//                     license: structural_mechanics_application/license.txt
//
//  Main authors:    Alejandro Cornejo
//
// System includes
#include <iostream>

// External includes

// Project includes
#include "hyper_elastic_isotropic_q_incomp_isoch_neo_hook_3d.h"

namespace Kratos
{
//******************************CONSTRUCTOR*******************************************
/***********************************************************************************/

HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D::HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D()
    : HyperElasticIsotropicNeoHookean3D()
{
}

//******************************COPY CONSTRUCTOR**************************************
/***********************************************************************************/

HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D::HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D(
    const HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D& rOther
    ) : HyperElasticIsotropicNeoHookean3D(rOther)
{
}

//********************************CLONE***********************************************
/***********************************************************************************/

ConstitutiveLaw::Pointer HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D::Clone() const
{
    return Kratos::make_shared<HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D>(*this);
}

//*******************************DESTRUCTOR*******************************************
/***********************************************************************************/

HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D::
~HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D()
{
};

/***********************************************************************************/
/***********************************************************************************/

void HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D::CalculateMaterialResponsePK1(
    ConstitutiveLaw::Parameters& rValues
    )
{
    CalculateMaterialResponsePK2(rValues);

    Vector& r_stress_vector                = rValues.GetStressVector();
    const Matrix& r_deformation_gradient_f = rValues.GetDeformationGradientF();
    const double determinant_f             = rValues.GetDeterminantF();

    TransformStresses(r_stress_vector, r_deformation_gradient_f, determinant_f, StressMeasure_PK2, StressMeasure_PK1);
}

/***********************************************************************************/
/***********************************************************************************/

void HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D::CalculateMaterialResponsePK2(
    ConstitutiveLaw::Parameters& rValues
    )
{
    KRATOS_TRY;

    // Get Values to compute the constitutive law:
    Flags &r_flags = rValues.GetOptions();

    const SizeType dimension = WorkingSpaceDimension();

    const Properties& material_properties  = rValues.GetMaterialProperties();
    Vector& r_strain_vector                = rValues.GetStrainVector();

    // The material properties
    const double young_modulus = material_properties[YOUNG_MODULUS];
    const double poisson_coefficient = material_properties[POISSON_RATIO];

    // The deformation gradient
    const Matrix& r_deformation_gradient_f = rValues.GetDeformationGradientF();
    double determinant_f = rValues.GetDeterminantF();
    KRATOS_ERROR_IF(determinant_f < 0.0) << "Deformation gradient determinant (detF) < 0.0 : " << determinant_f << std::endl;

    const double mu = young_modulus / (2.0 * (1.0 + poisson_coefficient));
    const double C1 = 0.5 * mu;

    Matrix C_tensor(dimension, dimension);

    if(r_flags.IsNot(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN)) {
        CalculateGreenLagrangianStrain(rValues, r_strain_vector);
        noalias(C_tensor) = prod(trans(r_deformation_gradient_f), r_deformation_gradient_f);
    } else {
        Matrix strain_tensor(dimension, dimension);
        noalias(strain_tensor) = MathUtils<double>::StrainVectorToTensor(r_strain_vector);
        noalias(C_tensor) = 2.0 * strain_tensor + IdentityMatrix(dimension);
        determinant_f = std::sqrt(MathUtils<double>::Det(C_tensor));
    }

    if (r_flags.Is(COMPUTE_CONSTITUTIVE_TENSOR) || r_flags.Is(COMPUTE_STRESS))
        CalculateStressAndConstitutiveMatrixPK2(C_tensor, rValues.GetElementGeometry().GetValue(PRESSURE), C1, rValues.GetStressVector(), rValues.GetConstitutiveMatrix(), r_flags);

    KRATOS_CATCH("");
}

/***********************************************************************************/
/***********************************************************************************/

void HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D::CalculateMaterialResponseKirchhoff(
    ConstitutiveLaw::Parameters& rValues
    )
{
    CalculateMaterialResponsePK2(rValues);

    const auto &r_flags = rValues.GetOptions();
    // The PK2 response provides the Green-Lagrange strain, while the Kirchhoff one must provide the Almansi strain
    if (r_flags.IsNot(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN)) {
        CalculateAlmansiStrain(rValues, rValues.GetStrainVector());
    }
    if (r_flags.Is(ConstitutiveLaw::COMPUTE_STRESS)) {
        Vector &r_integrated_stress_vector = rValues.GetStressVector();
        Matrix stress_matrix(3, 3);
        noalias(stress_matrix) = MathUtils<double>::StressVectorToTensor(r_integrated_stress_vector);
        ContraVariantPushForward(stress_matrix, rValues.GetDeformationGradientF()); // Kirchhoff
        noalias(r_integrated_stress_vector) = MathUtils<double>::StressTensorToVector(stress_matrix, r_integrated_stress_vector.size());
    }
    if (r_flags.Is(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR)) {
        PushForwardConstitutiveMatrix(rValues.GetConstitutiveMatrix(), rValues.GetDeformationGradientF());
    }
}

/***********************************************************************************/
/***********************************************************************************/

void HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D::CalculateMaterialResponseCauchy(
    ConstitutiveLaw::Parameters& rValues
    )
{
    CalculateMaterialResponseKirchhoff(rValues);

    Vector& r_stress_vector       = rValues.GetStressVector();
    Matrix& r_constitutive_matrix = rValues.GetConstitutiveMatrix();
    const double determinant_f    = rValues.GetDeterminantF();

    // Set to Cauchy Stress:
    r_stress_vector       /= determinant_f;
    r_constitutive_matrix /= determinant_f;
}

/***********************************************************************************/
/***********************************************************************************/

double& HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D::CalculateValue(
    ConstitutiveLaw::Parameters& rParameterValues,
    const Variable<double>& rThisVariable,
    double& rValue
    )
{
    if (rThisVariable == STRAIN_ENERGY) {
        const Properties& r_material_properties = rParameterValues.GetMaterialProperties();
        const double young_modulus = r_material_properties[YOUNG_MODULUS];
        const double poisson_coefficient = r_material_properties[POISSON_RATIO];
        const double mu = young_modulus / (2.0 * (1.0 + poisson_coefficient));
        const double bulk_modulus = young_modulus / (3.0 * (1.0 - 2.0 * poisson_coefficient));

        const Matrix& r_deformation_gradient_f = rParameterValues.GetDeformationGradientF();
        const double determinant_f = rParameterValues.GetDeterminantF();
        const double pressure = rParameterValues.GetElementGeometry().GetValue(PRESSURE);

        // Trace of C = F^T F
        const double trace_c = std::pow(norm_frobenius(r_deformation_gradient_f), 2);

        // Perturbed Lagrangian potential. If p = -K (J - 1), the volumetric energy is K / 2 (J - 1)^2
        rValue = 0.5 * mu * (trace_c / std::cbrt(determinant_f * determinant_f) - 3.0)
            - pressure * (determinant_f - 1.0) - 0.5 * pressure * pressure / bulk_modulus;
        return rValue;
    }

    return BaseType::CalculateValue(rParameterValues, rThisVariable, rValue);
}

/***********************************************************************************/
/***********************************************************************************/

void HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D::InitializeMaterialResponsePK1(
    ConstitutiveLaw::Parameters& rValues
    )
{
}

/***********************************************************************************/
/***********************************************************************************/

void HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D::InitializeMaterialResponsePK2(
    ConstitutiveLaw::Parameters& rValues
    )
{
}

/***********************************************************************************/
/***********************************************************************************/

void HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D::InitializeMaterialResponseCauchy(
    ConstitutiveLaw::Parameters& rValues
    )
{
}

/***********************************************************************************/
/***********************************************************************************/

void HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D::InitializeMaterialResponseKirchhoff(
    ConstitutiveLaw::Parameters& rValues
    )
{
}

/***********************************************************************************/
/***********************************************************************************/

void HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D::FinalizeMaterialResponsePK1(
    ConstitutiveLaw::Parameters& rValues
    )
{
}

/***********************************************************************************/
/***********************************************************************************/

void HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D::FinalizeMaterialResponsePK2(
    ConstitutiveLaw::Parameters& rValues
    )
{
}

/***********************************************************************************/
/***********************************************************************************/

void HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D::FinalizeMaterialResponseCauchy(
    ConstitutiveLaw::Parameters& rValues
    )
{
}

/***********************************************************************************/
/***********************************************************************************/

void HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D::FinalizeMaterialResponseKirchhoff(
    ConstitutiveLaw::Parameters& rValues
    )
{
}

//*************************CONSTITUTIVE LAW GENERAL FEATURES *************************
/***********************************************************************************/

void HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D::GetLawFeatures(
    Features& rFeatures
    )
{
    //Set the type of law
    rFeatures.mOptions.Set( THREE_DIMENSIONAL_LAW );
    rFeatures.mOptions.Set( FINITE_STRAINS );
    rFeatures.mOptions.Set( ISOTROPIC );

    //Set strain measure required by the consitutive law
    rFeatures.mStrainMeasures.push_back(StrainMeasure_GreenLagrange);
    rFeatures.mStrainMeasures.push_back(StrainMeasure_Deformation_Gradient);

    //Set the strain size
    rFeatures.mStrainSize = VoigtSize;

    //Set the spacedimension
    rFeatures.mSpaceDimension = WorkingSpaceDimension();
}

/***********************************************************************************/
/***********************************************************************************/

int HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D::Check(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    KRATOS_ERROR_IF(rMaterialProperties[YOUNG_MODULUS] <= 0.0) << "YOUNG_MODULUS is null or negative." << std::endl;

    const double tolerance = 1.0e-12;
    const double nu_upper_bound = 0.5;
    const double nu_lower_bound = -1.0;
    const double nu = rMaterialProperties[POISSON_RATIO];
    KRATOS_ERROR_IF((nu_upper_bound - nu) < tolerance) << "POISSON_RATIO is above the upper bound 0.5." << std::endl;
    KRATOS_ERROR_IF((nu - nu_lower_bound) < tolerance) << "POISSON_RATIO is below the lower bound -1.0." << std::endl;
    KRATOS_ERROR_IF(rMaterialProperties[DENSITY] < 0.0) << "DENSITY is negative." << std::endl;
    KRATOS_ERROR_IF_NOT(rElementGeometry.Has(PRESSURE)) << "Elemental PRESSURE is not set by the element..." << std::endl;

    return 0;
}

/***********************************************************************************/
/***********************************************************************************/
void HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D::CalculateStressAndConstitutiveMatrixPK2(
    const Matrix& rC,
    const double Pressure,
    const double C1,
    Vector& rStress,
    Matrix &rTangentTensor,
    const Flags& rFlags
)
{
    KRATOS_TRY
    double v[308];
    const double one_third = 1.0 / 3.0;
    v[1]=rC(0,0);
    v[2]=rC(0,1);
    v[3]=rC(0,2);
    v[4]=rC(1,0);
    v[5]=rC(1,1);
    v[58]=-(v[2]*v[4])+v[1]*v[5];
    v[6]=rC(1,2);
    v[167]=-(v[3]*v[5])+v[2]*v[6];
    v[154]=v[3]*v[4]-v[1]*v[6];
    v[7]=rC(2,0);
    v[8]=rC(2,1);
    v[82]=-(v[5]*v[7])+v[4]*v[8];
    v[9]=rC(2,2);
    v[135]=v[3]*v[8]-v[2]*v[9];
    v[66]=v[6]*v[7]-v[4]*v[9];
    v[46]=-(v[3]*v[7])+v[1]*v[9];
    v[38]=-(v[6]*v[8])+v[5]*v[9];
    v[14]=v[1]*v[38]+v[2]*v[66]+v[3]*v[82];
    v[10]=C1;
    v[11]=Pressure;
    v[12]=std::sqrt(v[14]);
    v[202]=-(v[11]*v[12]);
    v[31]=(2*v[10])/std::pow(v[12],2.0*one_third);
    v[13]=v[1]+v[5]+v[9];
    v[207]=v[13];
    v[204]=-one_third*v[13];
    v[205]=v[204];
    v[34]=v[205]*v[31];
    v[208]=v[202]+v[34];
    v[15]=v[38]/v[14];
    v[206]=-(v[11]*v[15]);
    v[55]=-one_third*v[15];
    v[44]=1e0+v[207]*v[55];
    v[17]=v[135]/v[14];
    v[18]=v[167]/v[14];
    v[20]=v[46]/v[14];
    v[96]=-one_third*v[20];
    v[91]=1e0+v[207]*v[96];
    v[21]=v[154]/v[14];
    v[24]=v[58]/v[14];
    v[116]=-one_third*v[24];
    v[112]=1e0+v[116]*v[207];
    if (rFlags.Is(ConstitutiveLaw::COMPUTE_STRESS)) {
        rStress[0]=v[12]*v[206]+v[31]*v[44];
        rStress[1]=v[20]*v[202]+v[31]*v[91];
        rStress[2]=v[202]*v[24]+v[112]*v[31];
        rStress[3]=v[17]*v[208];
        rStress[4]=v[208]*v[21];
        rStress[5]=v[18]*v[208];
    }
    if (rFlags.Is(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR)) {
        BoundedMatrix<double, 3, 3> inverse_C;
        double det_C;
        MathUtils<double>::InvertMatrix(rC, inverse_C, det_C);
        const double J = std::sqrt(det_C);
        const double isochoric_factor = 2.0 * C1 / std::pow(J, 2.0 * one_third);
        const double trace_C = rC(0, 0) + rC(1, 1) + rC(2, 2);

        // D = 2 * dS/dC, with S = isochoric_factor * (I - tr(C) / 3 * inv(C)) - p * J * inv(C)
        for (IndexType a = 0; a < 6; ++a) {
            const IndexType i = this->msIndexVoigt3D6C[a][0];
            const IndexType j = this->msIndexVoigt3D6C[a][1];
            const double delta_ij = (i == j) ? 1.0 : 0.0;
            for (IndexType b = 0; b < 6; ++b) {
                const IndexType k = this->msIndexVoigt3D6C[b][0];
                const IndexType l = this->msIndexVoigt3D6C[b][1];
                const double delta_kl = (k == l) ? 1.0 : 0.0;
                const double G_ij_G_kl = inverse_C(i, j) * inverse_C(k, l);
                const double G_ik_G_jl = inverse_C(i, k) * inverse_C(j, l) + inverse_C(i, l) * inverse_C(j, k);
                rTangentTensor(a, b) = isochoric_factor * one_third * (
                        -2.0 * (delta_ij * inverse_C(k, l) + inverse_C(i, j) * delta_kl)
                        + 2.0 * one_third * trace_C * G_ij_G_kl + trace_C * G_ik_G_jl)
                    - Pressure * J * (G_ij_G_kl - G_ik_G_jl);
            }
        }
    }
    KRATOS_CATCH("");
}

} // Namespace Kratos
