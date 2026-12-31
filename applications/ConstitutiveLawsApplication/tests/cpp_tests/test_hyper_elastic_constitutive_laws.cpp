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
#include "includes/kratos_components.h"
#include "includes/model_part.h"
#include "includes/process_info.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/finite_strains/hyperelasticity/hyper_elastic_isotropic_kirchhoff_3d.h"
#include "custom_constitutive/finite_strains/hyperelasticity/hyper_elastic_isotropic_kirchhoff_plane_strain_2d.h"
#include "custom_constitutive/finite_strains/hyperelasticity/hyper_elastic_isotropic_kirchhoff_plane_stress_2d.h"
#include "custom_constitutive/finite_strains/hyperelasticity/hyper_elastic_isotropic_neo_hookean_3d.h"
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

    // Check the results
    std::vector<double> pk2_stress_result({130225.260981,1157119.58917,-173559.604765});
    std::vector<double> const_mat_row_0_result({52084.5269495,925908.757144,-69464.5550685});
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

/**
 * The PK2 stress of the Saint Venant-Kirchhoff laws must be the derivative of the strain energy: F * S = dW/dF
 */
KRATOS_TEST_CASE_IN_SUITE(ConstitutiveLawHyperElasticIsotropicKirchhoffStrainEnergy, KratosConstitutiveLawsFastSuite)
{
    const std::vector<ConstitutiveLaw::Pointer> laws = {
        Kratos::make_shared<HyperElasticIsotropicKirchhoff3D>(),
        Kratos::make_shared<HyperElasticIsotropicKirchhoffPlaneStrain2D>(),
        Kratos::make_shared<HyperElasticIsotropicKirchhoffPlaneStress2D>()
    };
    Properties material_properties;
    material_properties.SetValue(YOUNG_MODULUS, 250.0);
    material_properties.SetValue(POISSON_RATIO, 0.25);

    for (const auto& p_law : laws) {
        const std::size_t dimension = p_law->WorkingSpaceDimension();
        const std::size_t strain_size = p_law->GetStrainSize();
        const auto calculate_energy = [&](const Matrix& rF) {
            Flags cl_options;
            Vector strain = ZeroVector(strain_size);
            ConstitutiveLaw::Parameters cl_parameters;
            cl_parameters.SetOptions(cl_options);
            cl_parameters.SetStrainVector(strain);
            cl_parameters.SetDeterminantF(MathUtils<double>::Det(rF));
            cl_parameters.SetDeformationGradientF(rF);
            cl_parameters.SetMaterialProperties(material_properties);
            double energy = 0.0;
            p_law->CalculateValue(cl_parameters, STRAIN_ENERGY, energy);
            return energy;
        };

        Matrix F(dimension, dimension);
        for (std::size_t i = 0; i < dimension; ++i) {
            for (std::size_t j = 0; j < dimension; ++j) {
                F(i, j) = (i == j ? 1.0 : 0.0) + 0.05 * (i + 1) - 0.03 * j;
            }
        }
        Vector stress = ZeroVector(strain_size);
        Matrix constitutive_matrix = ZeroMatrix(strain_size, strain_size);
        AuxiliaryHyperElasticConstitutiveLawTest(F, 250.0, 0.25, p_law, stress, constitutive_matrix);
        const Matrix PK1 = prod(F, MathUtils<double>::StressVectorToTensor(stress));

        const double delta = 1.0e-5;
        for (std::size_t i = 0; i < dimension; ++i) {
            for (std::size_t j = 0; j < dimension; ++j) {
                Matrix F_plus = F, F_minus = F;
                F_plus(i, j) += delta;
                F_minus(i, j) -= delta;
                KRATOS_EXPECT_NEAR(PK1(i, j), (calculate_energy(F_plus) - calculate_energy(F_minus)) / (2.0 * delta), 1.0e-6);
            }
        }
        KRATOS_EXPECT_NEAR(calculate_energy(IdentityMatrix(dimension)), 0.0, 1.0e-12);
    }
}

// The stiffness matrix of the Q1P0 element must be the derivative of the residual, for any value of the stored pressure
KRATOS_TEST_CASE_IN_SUITE(TotalLagrangianQ1P0MixedStiffnessMatrixHyperElastic, KratosConstitutiveLawsWithStructuralElementsSuite)
{
    const std::vector<std::pair<std::string, std::string>> elements_and_laws{{"TotalLagrangianQ1P0MixedElement3D8N", "HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D"}, {"TotalLagrangianQ1P0MixedElement2D4N", "HyperElasticPlaneStrain2DLaw"}, {"TotalLagrangianElement3D8N", "HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D"}};
    for (const auto& [element_name, law_name] : elements_and_laws) {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("ModelPart", 2);
        r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
        r_model_part.AddNodalSolutionStepVariable(VOLUME_ACCELERATION);

        auto p_prop = r_model_part.CreateNewProperties(0);
        p_prop->SetValue(YOUNG_MODULUS, 1.0e6);
        p_prop->SetValue(POISSON_RATIO, 0.45);
        p_prop->SetValue(CONSTITUTIVE_LAW, KratosComponents<ConstitutiveLaw>::Get(law_name).Clone());

        const auto& r_element = KratosComponents<Element>::Get(element_name);
        const std::size_t dimension = r_element.GetGeometry().WorkingSpaceDimension();
        const std::size_t size = r_element.GetGeometry().size() * dimension;
        Matrix coordinates;
        r_element.GetGeometry().PointsLocalCoordinates(coordinates);
        std::vector<ModelPart::IndexType> node_ids;
        for (std::size_t i = 0; i < coordinates.size1(); ++i) {
            node_ids.push_back(i + 1);
            r_model_part.CreateNewNode(i + 1, 3.0 + coordinates(i, 0), coordinates(i, 1), dimension == 3 ? coordinates(i, 2) : 0.0);
        }

        const auto& r_pi = r_model_part.GetProcessInfo();
        auto p_elem = r_model_part.CreateNewElement(element_name, 1, node_ids, p_prop);
        p_elem->Initialize(r_pi);

        Vector displacements(size);
        for (std::size_t i = 0; i < size; ++i) {
            displacements[i] = 0.05 * std::sin(1.0 + 2.3 * i);
        }

        auto set_displacements = [&r_model_part, dimension](const Vector& rDisplacements) {
            for (auto& r_node : r_model_part.Nodes()) {
                auto& r_displacement = r_node.FastGetSolutionStepValue(DISPLACEMENT);
                for (std::size_t d = 0; d < dimension; ++d) {
                    r_displacement[d] = rDisplacements[dimension * (r_node.Id() - 1) + d];
                }
                noalias(r_node.Coordinates()) = r_node.GetInitialPosition() + r_displacement;
            }
        };

        for (const double pressure : {0.0, 1.0e5}) {
            p_elem->SetValue(PRESSURE, pressure);

            Matrix lhs;
            Vector rhs;
            set_displacements(displacements);
            p_elem->CalculateLocalSystem(lhs, rhs, r_pi);

            const double perturbation = 1.0e-6;
            Matrix numerical_lhs(size, size);
            for (std::size_t j = 0; j < size; ++j) {
                Vector rhs_plus, rhs_minus;
                Vector perturbed_displacements = displacements;
                perturbed_displacements[j] += perturbation;
                set_displacements(perturbed_displacements);
                p_elem->CalculateRightHandSide(rhs_plus, r_pi);
                perturbed_displacements[j] -= 2.0 * perturbation;
                set_displacements(perturbed_displacements);
                p_elem->CalculateRightHandSide(rhs_minus, r_pi);
                noalias(column(numerical_lhs, j)) = (rhs_minus - rhs_plus) / (2.0 * perturbation);
            }

            KRATOS_EXPECT_LT(norm_frobenius(lhs - numerical_lhs), 1.0e-6 * norm_frobenius(numerical_lhs));
        }
    }
}

} // namespace Kratos::Testing
