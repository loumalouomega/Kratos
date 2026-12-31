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
//  Main authors:    Ruben Zorrilla
//

// System includes

// External includes

// Project includes
#include "containers/model.h"
#include "geometries/triangle_2d_3.h"
#include "includes/model_part.h"
#include "includes/process_info.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/finite_strains/hyperelasticity/hyper_elastic_isotropic_neo_hookean_3d.h"
#include "custom_constitutive/finite_strains/hyperelasticity/hyper_elastic_isotropic_q_incomp_isoch_neo_hook_3d.h"
#include "custom_constitutive/finite_strains/hyperelasticity/hyper_elastic_simo_taylor_neo_hookean_3d.h"
#include "custom_constitutive/finite_strains/hyperelasticity/hyper_elastic_isotropic_neo_hookean_plane_strain_2d.h"
#include "custom_constitutive/finite_strains/hyperelasticity/hyper_elastic_simo_taylor_neo_hookean_plane_strain_2d.h"
#include "custom_utilities/constitutive_law_utilities.h"
#include "tests/cpp_tests/constitutive_laws_fast_suite.h"

namespace Kratos::Testing
{

namespace
{
    void AuxiliaryHyperElasticConstitutiveLawTest(
        const Matrix& rDeformationGradient,
        const double YoungModulus,
        const double PoissonRatio,
        ConstitutiveLaw::Pointer pConstitutiveLaw,
        Vector& rStress,
        Matrix& rConstitutiveMatrix)
    {
        // Calculate the input strain from the deformation field
        const std::size_t strain_size = pConstitutiveLaw->GetStrainSize();
        Vector E_vector(strain_size);
        const double det_F = MathUtils<double>::Det(rDeformationGradient);
        Matrix C_matrix = prod(trans(rDeformationGradient), rDeformationGradient);
        if (strain_size == 3) {
            ConstitutiveLawUtilities<3>::CalculateGreenLagrangianStrain(C_matrix, E_vector);
        } else {
            ConstitutiveLawUtilities<6>::CalculateGreenLagrangianStrain(C_matrix, E_vector);
        }

        // Set the material properties container
        Properties material_properties;
        material_properties.SetValue(YOUNG_MODULUS, YoungModulus);
        material_properties.SetValue(POISSON_RATIO, PoissonRatio);

        // Set the constitutive law options
        Flags cl_options;
        cl_options.Set(ConstitutiveLaw::COMPUTE_STRESS, true);
        cl_options.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
        cl_options.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, true);

        // Set the constitutive law input parameters
        ConstitutiveLaw::Parameters cl_parameters;
        cl_parameters.SetOptions(cl_options);
        cl_parameters.SetStrainVector(E_vector);
        cl_parameters.SetDeterminantF(det_F);
        cl_parameters.SetDeformationGradientF(rDeformationGradient);
        cl_parameters.SetMaterialProperties(material_properties);

        // Set the constitutive law output containers
        cl_parameters.SetStressVector(rStress);
        cl_parameters.SetConstitutiveMatrix(rConstitutiveMatrix);

        // Call the CL to calculate the material response
        pConstitutiveLaw->CalculateMaterialResponsePK2(cl_parameters);
    }

    /**
     * @brief Computes the Almansi strain vector e = 0.5 * (I - inv(F * F^T)) from the deformation gradient
     */
    Vector ReferenceAlmansiStrain(const Matrix& rDeformationGradient)
    {
        const std::size_t dimension = rDeformationGradient.size1();
        const Matrix B_matrix = prod(rDeformationGradient, trans(rDeformationGradient));
        Matrix inverse_B_matrix(dimension, dimension);
        double det_B;
        MathUtils<double>::InvertMatrix(B_matrix, inverse_B_matrix, det_B);
        const Matrix almansi_tensor = 0.5 * (IdentityMatrix(dimension) - inverse_B_matrix);
        return MathUtils<double>::StrainTensorToVector(almansi_tensor, dimension == 2 ? 3 : 6);
    }

    /**
     * @brief Checks that the Kirchhoff response and the CalculateValue interface return the Almansi strain
     * @details The strain is calculated from the deformation gradient (the strain is not provided by the "element")
     */
    void CheckAlmansiStrain(
        const Matrix& rDeformationGradient,
        ConstitutiveLaw::Pointer pConstitutiveLaw)
    {
        const std::size_t strain_size = pConstitutiveLaw->GetStrainSize();

        Properties material_properties;
        material_properties.SetValue(YOUNG_MODULUS, 250.0);
        material_properties.SetValue(POISSON_RATIO, 0.25);

        // The strain is requested alone, as the elements do
        Flags cl_options;
        cl_options.Set(ConstitutiveLaw::COMPUTE_STRESS, false);
        cl_options.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, false);
        cl_options.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, false);

        Vector strain_vector = ZeroVector(strain_size);
        ConstitutiveLaw::Parameters cl_parameters;
        cl_parameters.SetOptions(cl_options);
        cl_parameters.SetStrainVector(strain_vector);
        cl_parameters.SetDeterminantF(MathUtils<double>::Det(rDeformationGradient));
        cl_parameters.SetDeformationGradientF(rDeformationGradient);
        cl_parameters.SetMaterialProperties(material_properties);

        const Vector reference_almansi = ReferenceAlmansiStrain(rDeformationGradient);

        // Kirchhoff response
        pConstitutiveLaw->CalculateMaterialResponseKirchhoff(cl_parameters);
        KRATOS_EXPECT_VECTOR_NEAR(strain_vector, reference_almansi, 1.0e-12);

        // CalculateValue interface
        Vector almansi_value;
        pConstitutiveLaw->CalculateValue(cl_parameters, ALMANSI_STRAIN_VECTOR, almansi_value);
        KRATOS_EXPECT_VECTOR_NEAR(almansi_value, reference_almansi, 1.0e-12);

        // The Green-Lagrange strain must not be modified
        Vector green_lagrange_value;
        pConstitutiveLaw->CalculateValue(cl_parameters, GREEN_LAGRANGE_STRAIN_VECTOR, green_lagrange_value);
        const Matrix C_matrix = prod(trans(rDeformationGradient), rDeformationGradient);
        const Matrix green_lagrange_tensor = 0.5 * (C_matrix - IdentityMatrix(rDeformationGradient.size1()));
        const Vector reference_green_lagrange = MathUtils<double>::StrainTensorToVector(green_lagrange_tensor, strain_size);
        KRATOS_EXPECT_VECTOR_NEAR(green_lagrange_value, reference_green_lagrange, 1.0e-12);
    }
}

KRATOS_TEST_CASE_IN_SUITE(ConstitutiveLawHyperElasticIsotropicNeoHookeanPlaneStrain2D, KratosConstitutiveLawsFastSuite)
{
    // Set the deformation field and test settings
    Matrix def_grad = ZeroMatrix(2,2);
    def_grad(0,0) = 2.0;
    def_grad(1,1) = 3.0/4.0;
    def_grad(1,0) = 1.0;
    const double poisson_ratio = 0.25;
    const double young_modulus = 250.0;
    auto p_neo_hookean_cl = Kratos::make_shared<HyperElasticIsotropicNeoHookeanPlaneStrain2D>();

    // Perform the material response calculation
    Matrix C_mat(3,3);
    Vector pk2_vect(3);
    AuxiliaryHyperElasticConstitutiveLawTest(def_grad, young_modulus, poisson_ratio, p_neo_hookean_cl, pk2_vect, C_mat);

    // Check the results
    std::vector<double> pk2_stress_result({85.1366277027,-32.1188648649,19.8178297297});
    std::vector<double> const_mat_row_0_result({13.6816861486,68.767442042,-18.2422481982});
    KRATOS_EXPECT_VECTOR_NEAR(pk2_vect, pk2_stress_result, 1.0e-8);
    KRATOS_EXPECT_VECTOR_NEAR(row(C_mat, 0), const_mat_row_0_result, 1.0e-8);
}

KRATOS_TEST_CASE_IN_SUITE(ConstitutiveLawHyperElasticIsotropicNeoHookean3D, KratosConstitutiveLawsFastSuite)
{
    // Set the deformation field and test settings
    Matrix def_grad = ZeroMatrix(3,3);
    def_grad(0,0) = 2.0;
    def_grad(1,1) = 3.0/4.0;
    def_grad(2,2) = 0.5;
    def_grad(0,2) = 0.5;
    def_grad(1,0) = 1.0;
    def_grad(2,0) = 1.0;
    const double poisson_ratio = 0.25;
    const double young_modulus = 250.0;
    auto p_neo_hookean_cl = Kratos::make_shared<HyperElasticIsotropicNeoHookean3D>();

    // Perform the material response calculation
    Matrix C_mat(6,6);
    Vector pk2_vect(6);
    AuxiliaryHyperElasticConstitutiveLawTest(def_grad, young_modulus, poisson_ratio, p_neo_hookean_cl, pk2_vect, C_mat);

    // Check the results
    std::vector<double> pk2_stress_result({-296.16585060235,-956.44226827292,-3861.6585060235,528.22113413646,-1584.6634024094,1188.497551807});
    std::vector<double> const_mat_row_0_result({1984.6634024094,3883.8460487278,18261.970621684,-2646.2178698792,7938.6536096375,-5953.9902072281});
    KRATOS_EXPECT_VECTOR_NEAR(pk2_vect, pk2_stress_result, 1.0e-8);
    KRATOS_EXPECT_VECTOR_NEAR(row(C_mat, 0), const_mat_row_0_result, 1.0e-8);
}

KRATOS_TEST_CASE_IN_SUITE(ConstitutiveLawHyperElasticSimoTaylorNeoHookeanPlaneStrain2D, KratosConstitutiveLawsFastSuite)
{
    // Set the deformation field and test settings
    Matrix def_grad = ZeroMatrix(2,2);
    def_grad(0,0) = 2.0;
    def_grad(1,1) = 3.0/4.0;
    def_grad(1,0) = 1.0;
    const double young_modulus = 250.0;
    const double poisson_ratio = 0.49995;
    auto p_simo_taylor_cl = Kratos::make_shared<HyperElasticSimoTaylorNeoHookeanPlaneStrain2D>();

    // Perform the material response calculation
    Matrix C_mat(3,3);
    Vector pk2_vect(3);
    AuxiliaryHyperElasticConstitutiveLawTest(def_grad, young_modulus, poisson_ratio, p_simo_taylor_cl, pk2_vect, C_mat);

    // Check the results. The reference is the analytical 3D solution with F33 = 1
    std::vector<double> pk2_stress_result({130237.150885108,1157161.850951154,-173564.738039332});
    std::vector<double> const_mat_row_0_result({52085.320750702,925903.549078684,-69461.227079960});
    KRATOS_EXPECT_VECTOR_NEAR(pk2_vect, pk2_stress_result, 1.0e-5);
    KRATOS_EXPECT_VECTOR_NEAR(row(C_mat, 0), const_mat_row_0_result, 1.0e-5);
}

KRATOS_TEST_CASE_IN_SUITE(ConstitutiveLawHyperElasticSimoTaylorNeoHookean3D, KratosConstitutiveLawsFastSuite)
{
    // Set the deformation field and test settings
    Matrix def_grad = ZeroMatrix(3,3);
    def_grad(0,0) = 2.0;
    def_grad(1,1) = 3.0/4.0;
    def_grad(2,2) = 0.5;
    def_grad(0,2) = 0.5;
    def_grad(1,0) = 1.0;
    def_grad(2,0) = 1.0;
    const double young_modulus = 250.0;
    const double poisson_ratio = 0.49995;
    auto p_simo_taylor_cl = Kratos::make_shared<HyperElasticSimoTaylorNeoHookean3D>();

    // Perform the material response calculation
    Matrix C_mat(6,6);
    Vector pk2_vect(6);
    AuxiliaryHyperElasticConstitutiveLawTest(def_grad, young_modulus, poisson_ratio, p_simo_taylor_cl, pk2_vect, C_mat);

    // Check the results
    std::vector<double> pk2_stress_result({-716740.113382,-1911574.06118,-7168843.43147,955867.158235,-2867601.47471,2150701.10603});
    std::vector<double> const_mat_row_0_result({3336930.174379,6349857.4992591,30503623.332614,-4449525.130806,13348575.392418,-10011431.544314});
    KRATOS_EXPECT_VECTOR_NEAR(pk2_vect, pk2_stress_result, 1.0e-5);
    KRATOS_EXPECT_VECTOR_NEAR(row(C_mat, 0), const_mat_row_0_result, 1.0e-5);
}

KRATOS_TEST_CASE_IN_SUITE(ConstitutiveLawHyperElasticIsotropicNeoHookeanPlaneStrain2DAlmansiStrain, KratosConstitutiveLawsFastSuite)
{
    Matrix def_grad = ZeroMatrix(2,2);
    def_grad(0,0) = 2.0;
    def_grad(1,1) = 3.0/4.0;
    def_grad(1,0) = 1.0;
    CheckAlmansiStrain(def_grad, Kratos::make_shared<HyperElasticIsotropicNeoHookeanPlaneStrain2D>());
}

KRATOS_TEST_CASE_IN_SUITE(ConstitutiveLawHyperElasticIsotropicNeoHookean3DAlmansiStrain, KratosConstitutiveLawsFastSuite)
{
    Matrix def_grad = ZeroMatrix(3,3);
    def_grad(0,0) = 2.0;
    def_grad(1,1) = 3.0/4.0;
    def_grad(2,2) = 0.5;
    def_grad(0,2) = 0.5;
    def_grad(1,0) = 1.0;
    def_grad(2,0) = 1.0;
    CheckAlmansiStrain(def_grad, Kratos::make_shared<HyperElasticIsotropicNeoHookean3D>());
}

KRATOS_TEST_CASE_IN_SUITE(ConstitutiveLawHyperElasticSimoTaylorNeoHookean3DAlmansiStrain, KratosConstitutiveLawsFastSuite)
{
    Matrix def_grad = ZeroMatrix(3,3);
    def_grad(0,0) = 2.0;
    def_grad(1,1) = 3.0/4.0;
    def_grad(2,2) = 0.5;
    def_grad(0,2) = 0.5;
    def_grad(1,0) = 1.0;
    def_grad(2,0) = 1.0;
    CheckAlmansiStrain(def_grad, Kratos::make_shared<HyperElasticSimoTaylorNeoHookean3D>());
}

KRATOS_TEST_CASE_IN_SUITE(ConstitutiveLawHyperElasticSimoTaylorNeoHookeanPlaneStrain2DAlmansiStrain, KratosConstitutiveLawsFastSuite)
{
    Matrix def_grad = ZeroMatrix(2,2);
    def_grad(0,0) = 2.0;
    def_grad(1,1) = 3.0/4.0;
    def_grad(1,0) = 1.0;
    CheckAlmansiStrain(def_grad, Kratos::make_shared<HyperElasticSimoTaylorNeoHookeanPlaneStrain2D>());
}

KRATOS_TEST_CASE_IN_SUITE(ConstitutiveLawHyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3DAlmansiStrain, KratosConstitutiveLawsFastSuite)
{
    Matrix def_grad = ZeroMatrix(3,3);
    def_grad(0,0) = 2.0;
    def_grad(1,1) = 3.0/4.0;
    def_grad(2,2) = 0.5;
    def_grad(0,2) = 0.5;
    def_grad(1,0) = 1.0;
    def_grad(2,0) = 1.0;
    CheckAlmansiStrain(def_grad, Kratos::make_shared<HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D>());
}

KRATOS_TEST_CASE_IN_SUITE(ConstitutiveLawHyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3DStrainEnergy, KratosConstitutiveLawsFastSuite)
{
    const double young_modulus = 200.0;
    const double poisson_ratio = 0.45;
    const double bulk_modulus = young_modulus / (3.0 * (1.0 - 2.0 * poisson_ratio));

    Properties material_properties;
    material_properties.SetValue(YOUNG_MODULUS, young_modulus);
    material_properties.SetValue(POISSON_RATIO, poisson_ratio);
    Geometry<Node> geometry;
    ProcessInfo process_info;
    HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D law;

    Vector strain(6), stress(6);
    Matrix constitutive_matrix(6, 6);
    ConstitutiveLaw::Parameters parameters(geometry, material_properties, process_info);
    parameters.SetStrainVector(strain);
    parameters.SetStressVector(stress);
    parameters.SetConstitutiveMatrix(constitutive_matrix);

    Matrix F = IdentityMatrix(3);
    F(0,0) = 1.2;
    F(1,1) = 0.9;
    F(2,2) = 1.05;
    F(0,1) = 0.15;
    F(1,2) = -0.1;
    F(2,0) = 0.05;

    const auto calculate_energy = [&](const Matrix& rF) {
        const double det_F = MathUtils<double>::Det(rF);
        parameters.SetDeformationGradientF(rF);
        parameters.SetDeterminantF(det_F);
        double energy;
        return law.CalculateValue(parameters, STRAIN_ENERGY, energy);
    };

    // The undeformed state has no energy
    geometry.SetValue(PRESSURE, 0.0);
    KRATOS_EXPECT_NEAR(calculate_energy(IdentityMatrix(3)), 0.0, 1.0e-12);

    // The derivative of the energy with respect to F with a constant pressure is the PK1 stress, P = F * S
    const double delta = 1.0e-5;
    for (const double pressure : {-35.0, 0.0, 20.0}) {
        geometry.SetValue(PRESSURE, pressure);
        const double det_F = MathUtils<double>::Det(F);
        parameters.SetDeformationGradientF(F);
        parameters.SetDeterminantF(det_F);
        parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
        law.CalculateMaterialResponsePK2(parameters);
        const Matrix pk1 = prod(F, MathUtils<double>::StressVectorToTensor(stress));
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                Matrix F_plus = F, F_minus = F;
                F_plus(i,j) += delta;
                F_minus(i,j) -= delta;
                KRATOS_EXPECT_NEAR((calculate_energy(F_plus) - calculate_energy(F_minus)) / (2.0 * delta), pk1(i,j), 1.0e-6);
            }
        }
    }

    // With the pressure given by the element, the volumetric energy is K / 2 * (J - 1)^2
    const double det_F = MathUtils<double>::Det(F);
    geometry.SetValue(PRESSURE, 0.0);
    const double isochoric_energy = calculate_energy(F);
    geometry.SetValue(PRESSURE, - bulk_modulus * (det_F - 1.0));
    KRATOS_EXPECT_NEAR(calculate_energy(F) - isochoric_energy, 0.5 * bulk_modulus * std::pow(det_F - 1.0, 2), 1.0e-10);
}

KRATOS_TEST_CASE_IN_SUITE(ConstitutiveLawHyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3DTangent, KratosConstitutiveLawsFastSuite)
{
    Properties material_properties;
    material_properties.SetValue(YOUNG_MODULUS, 200.0);
    material_properties.SetValue(POISSON_RATIO, 0.45);
    Geometry<Node> geometry;
    ProcessInfo process_info;
    HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D law;

    // The strain is given by the element, and all the shear components are different from zero
    Vector strain(6), stress(6);
    Matrix tangent(6, 6);
    const Matrix F = IdentityMatrix(3);
    ConstitutiveLaw::Parameters parameters(geometry, material_properties, process_info);
    parameters.SetStressVector(stress);
    parameters.SetConstitutiveMatrix(tangent);
    parameters.SetDeformationGradientF(F);
    parameters.SetDeterminantF(1.0);
    parameters.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
    parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, true);

    const auto calculate_stress = [&](const std::size_t Component, const double Increment) {
        strain[0] = 0.2; strain[1] = -0.1; strain[2] = 0.15; strain[3] = 0.1; strain[4] = -0.08; strain[5] = 0.06;
        strain[Component] += Increment;
        parameters.SetStrainVector(strain);
        law.CalculateMaterialResponsePK2(parameters);
        return Vector(stress);
    };

    const double delta = 1.0e-5;
    for (const double pressure : {-35.0, 0.0, 20.0}) {
        geometry.SetValue(PRESSURE, pressure);
        Matrix numerical_tangent(6, 6);
        for (std::size_t j = 0; j < 6; ++j) {
            column(numerical_tangent, j) = (calculate_stress(j, delta) - calculate_stress(j, -delta)) / (2.0 * delta);
        }
        calculate_stress(0, 0.0);
        KRATOS_EXPECT_MATRIX_NEAR(tangent, numerical_tangent, 1.0e-5);
        KRATOS_EXPECT_MATRIX_NEAR(tangent, trans(tangent), 1.0e-10);
    }
}

} // namespace Kratos::Testing
