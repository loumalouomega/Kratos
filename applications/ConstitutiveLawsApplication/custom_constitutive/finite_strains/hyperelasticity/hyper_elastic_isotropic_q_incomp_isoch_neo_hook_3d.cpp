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
    double det_C;
    Matrix inv_C(3, 3);
    MathUtils<double>::InvertMatrix3(rC, inv_C, det_C);

    const double J = std::sqrt(det_C);
    const double I1 = rC(0, 0) + rC(1, 1) + rC(2, 2);
    const double isochoric_factor = 2.0 * C1 / std::pow(J, 2.0 / 3.0);

    // Tensor indices of each Voigt component
    constexpr IndexType indices[VoigtSize][2] = {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {1, 2}, {0, 2}};

    // S = 2 C1 J^(-2/3) (I - I1/3 inv(C)) - p J inv(C)
    if (rFlags.Is(ConstitutiveLaw::COMPUTE_STRESS)) {
        for (IndexType a = 0; a < VoigtSize; ++a) {
            const double identity_a = a < 3 ? 1.0 : 0.0;
            const double inv_C_a = inv_C(indices[a][0], indices[a][1]);
            rStress[a] = isochoric_factor * (identity_a - I1 / 3.0 * inv_C_a) - Pressure * J * inv_C_a;
        }
    }

    // D = 2 dS/dC, with a constant pressure
    if (rFlags.Is(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR)) {
        for (IndexType a = 0; a < VoigtSize; ++a) {
            const IndexType i = indices[a][0];
            const IndexType j = indices[a][1];
            const double identity_a = a < 3 ? 1.0 : 0.0;
            for (IndexType b = 0; b < VoigtSize; ++b) {
                const IndexType k = indices[b][0];
                const IndexType l = indices[b][1];
                const double identity_b = b < 3 ? 1.0 : 0.0;
                const double inv_C_product = inv_C(i, j) * inv_C(k, l);
                const double inv_C_derivative = 0.5 * (inv_C(i, k) * inv_C(j, l) + inv_C(i, l) * inv_C(j, k)); // -d(inv(C))/dC
                rTangentTensor(a, b) = 2.0 / 3.0 * isochoric_factor * (I1 / 3.0 * inv_C_product + I1 * inv_C_derivative - identity_a * inv_C(k, l) - inv_C(i, j) * identity_b)
                    - Pressure * J * (inv_C_product - 2.0 * inv_C_derivative);
            }
        }
    }
    KRATOS_CATCH("");
}

} // Namespace Kratos
