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

// External includes

// Project includes
#include "includes/process_info.h"
#include "containers/model.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "tests/cpp_tests/constitutive_laws_fast_suite.h"

// Integrator
#include "custom_constitutive/auxiliary_files/cl_integrators/generic_cl_integrator_kinematic_plasticity.h"

// Yield surfaces
#include "custom_constitutive/auxiliary_files/yield_surfaces/generic_yield_surface.h"
#include "custom_constitutive/auxiliary_files/yield_surfaces/von_mises_yield_surface.h"

// Plastic potentials
#include "custom_constitutive/auxiliary_files/plastic_potentials/generic_plastic_potential.h"
#include "custom_constitutive/auxiliary_files/plastic_potentials/von_mises_plastic_potential.h"

// Constitutive law
#include "custom_constitutive/finite_strains/hyperelasticity/hyper_elastic_isotropic_kirchhoff_3d.h"
#include "custom_constitutive/small_strains/plasticity/generic_small_strain_kinematic_plasticity.h"
#include "custom_constitutive/finite_strains/plasticity/generic_finite_strain_kinematic_plasticity.h"
#include "includes/model_part.h"
#include "geometries/tetrahedra_3d_4.h"
#include "geometries/quadrilateral_2d_4.h"

namespace Kratos::Testing
{

namespace
{
/// Constitutive law with kinematic hardening (modulus 100.0) and without isotropic hardening, evaluated with strain and stress tensors
class KinematicPlasticityTester
{
public:
    KinematicPlasticityTester(const std::string& rLawName, const int HardeningType, const double StressCoefficient = 0.1)
        : mIsFiniteStrain(rLawName.find("Finite") != std::string::npos),
          mpLaw(KratosComponents<ConstitutiveLaw>::Get(rLawName).Clone())
    {
        auto p_node = [](const std::size_t Id, const double X, const double Y, const double Z) { return Kratos::make_intrusive<Node>(Id, X, Y, Z); };
        if (mpLaw->WorkingSpaceDimension() == 3) {
            mpGeometry = Kratos::make_shared<Tetrahedra3D4<Node>>(p_node(1, 0.0, 0.0, 0.0), p_node(2, 1.0, 0.0, 0.0), p_node(3, 0.0, 1.0, 0.0), p_node(4, 0.0, 0.0, 1.0));
        } else {
            mpGeometry = Kratos::make_shared<Quadrilateral2D4<Node>>(p_node(1, 0.0, 0.0, 0.0), p_node(2, 1.0, 0.0, 0.0), p_node(3, 1.0, 1.0, 0.0), p_node(4, 0.0, 1.0, 0.0));
        }
        mProperties.SetValue(YOUNG_MODULUS, 1000.0);
        mProperties.SetValue(POISSON_RATIO, 0.3);
        mProperties.SetValue(YIELD_STRESS, 1.0);
        mProperties.SetValue(FRACTURE_ENERGY, 1.0e6);
        mProperties.SetValue(HARDENING_CURVE, 3); // Perfect plasticity
        mProperties.SetValue(KINEMATIC_HARDENING_TYPE, HardeningType);
        Vector parameters(HardeningType + 1);
        parameters[0] = 100.0;
        if (HardeningType > 0) parameters[1] = 50.0;
        if (HardeningType > 1) parameters[2] = StressCoefficient;
        mProperties.SetValue(KINEMATIC_PLASTICITY_PARAMETERS, parameters);
        mpLaw->InitializeMaterial(mProperties, *mpGeometry, Vector(mpGeometry->size()));
    }

    /// The deformation gradient is the identity plus the given strain, which is considered by the finite strain laws
    Matrix CalculateStress(const Matrix& rStrain, const bool Finalize = false)
    {
        const std::size_t dimension = rStrain.size1();
        Vector strain = MathUtils<double>::StrainTensorToVector(rStrain), stress(strain.size());
        Matrix D(strain.size(), strain.size()), F = IdentityMatrix(dimension);
        if (mIsFiniteStrain) F += rStrain;

        const ProcessInfo process_info;
        ConstitutiveLaw::Parameters parameters(*mpGeometry, mProperties, process_info);
        parameters.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, !mIsFiniteStrain);
        parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
        parameters.SetStrainVector(strain);
        parameters.SetStressVector(stress);
        parameters.SetConstitutiveMatrix(D);
        parameters.SetDeformationGradientF(F);
        parameters.SetDeterminantF(MathUtils<double>::Det(F));
        mpLaw->CalculateMaterialResponseCauchy(parameters);
        const Matrix stress_tensor = MathUtils<double>::StressVectorToTensor(stress);
        if (Finalize) {
            mpLaw->InitializeMaterialResponseCauchy(parameters);
            mpLaw->FinalizeMaterialResponseCauchy(parameters);
        }
        return stress_tensor;
    }

    /// The strain through the thickness (and the lateral one, if it is free) is obtained with the condition of null stress
    Matrix CalculateStressWithFreeStrains(Matrix& rStrain, const std::vector<std::size_t>& rFreeComponents)
    {
        for (std::size_t iteration = 0; iteration < 200; ++iteration) {
            const Matrix stress = CalculateStress(rStrain);
            double residual = 0.0;
            for (const auto i : rFreeComponents) {
                residual = std::max(residual, std::abs(stress(i, i)));
                rStrain(i, i) -= stress(i, i) / 1500.0;
            }
            if (residual < 1.0e-10) break;
        }
        return CalculateStress(rStrain, true);
    }

private:
    bool mIsFiniteStrain;
    ConstitutiveLaw::Pointer mpLaw;
    Geometry<Node>::Pointer mpGeometry;
    Properties mProperties;
};
}

/**
* Check the correct calculation of the integrated stress with the CL's in small strain
*/

KRATOS_TEST_CASE_IN_SUITE(ConstitutiveLawIntegrateStressPlasticitySmallStrainKinematicInternalVariables, KratosConstitutiveLawsFastSuite)
{
    //
    // Test: check correct behavior of internal and calculated variables
    //

    typedef GenericSmallStrainKinematicPlasticity <GenericConstitutiveLawIntegratorKinematicPlasticity<VonMisesYieldSurface<VonMisesPlasticPotential<6>>>> VM;

    Model current_model;
    ModelPart& r_test_model_part = current_model.CreateModelPart("Main");
    VM cl = VM();

    KRATOS_EXPECT_FALSE(cl.Has(UNIAXIAL_STRESS));  // = False, in order to use CalculateValue())
    KRATOS_EXPECT_FALSE(cl.Has(EQUIVALENT_PLASTIC_STRAIN));  // = False, in order to use CalculateValue())
    KRATOS_EXPECT_FALSE(cl.Has(BACK_STRESS_VECTOR));  // = False, in order to use CalculateValue())
    KRATOS_EXPECT_FALSE(cl.Has(BACK_STRESS_TENSOR));  // = False, in order to use CalculateValue())
    KRATOS_EXPECT_TRUE(cl.Has(PLASTIC_DISSIPATION));  // = True
    KRATOS_EXPECT_TRUE(cl.Has(PLASTIC_STRAIN_VECTOR));  // = True
    KRATOS_EXPECT_TRUE(cl.Has(PLASTIC_STRAIN_TENSOR));  // = True
    KRATOS_EXPECT_TRUE(cl.Has(INTERNAL_VARIABLES));  // = True

    // Here we assume VoigtSize=6
    Vector internal_variables_w(7);
    internal_variables_w[0] = 0.0;
    internal_variables_w[1] = 0.1;
    internal_variables_w[2] = 0.2;
    internal_variables_w[3] = 0.3;
    internal_variables_w[4] = 0.4;
    internal_variables_w[5] = 0.5;
    internal_variables_w[6] = 0.6;
    cl.SetValue(INTERNAL_VARIABLES, internal_variables_w, r_test_model_part.GetProcessInfo());
    Vector internal_variables_r;  // CL should internally resize it to 6
    cl.GetValue(INTERNAL_VARIABLES, internal_variables_r);

    KRATOS_EXPECT_NEAR(internal_variables_r.size(), 7., 1.e-5);  // = True
    KRATOS_EXPECT_NEAR(internal_variables_r[0], 0.0, 1.e-5);  // = True
    KRATOS_EXPECT_NEAR(internal_variables_r[1], 0.1, 1.e-5);  // = True
    KRATOS_EXPECT_NEAR(internal_variables_r[2], 0.2, 1.e-5);  // = True
    KRATOS_EXPECT_NEAR(internal_variables_r[3], 0.3, 1.e-5);  // = True
    KRATOS_EXPECT_NEAR(internal_variables_r[4], 0.4, 1.e-5);  // = True
    KRATOS_EXPECT_NEAR(internal_variables_r[5], 0.5, 1.e-5);  // = True
    KRATOS_EXPECT_NEAR(internal_variables_r[6], 0.6, 1.e-5);  // = True
}

KRATOS_TEST_CASE_IN_SUITE(ConstitutiveLawIntegrateStressPlasticitySmallStrainKinematic, KratosConstitutiveLawsFastSuite)
{
    typedef GenericSmallStrainKinematicPlasticity <GenericConstitutiveLawIntegratorKinematicPlasticity<VonMisesYieldSurface<VonMisesPlasticPotential<6>>>> VM;

    ConstitutiveLaw::Parameters cl_parameters;
    Properties material_properties;
    Vector stress_vector, strain_vector;

    Model current_model;
    ModelPart& r_test_model_part = current_model.CreateModelPart("Main");

    Node::Pointer p_node_1 = r_test_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    Node::Pointer p_node_2 = r_test_model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    Node::Pointer p_node_3 = r_test_model_part.CreateNewNode(3, 0.0, 1.0, 0.0);
    Node::Pointer p_node_4 = r_test_model_part.CreateNewNode(4, 0.0, 0.0, 1.0);

    Tetrahedra3D4<Node> Geom = Tetrahedra3D4<Node>(p_node_1, p_node_2, p_node_3, p_node_4);

    stress_vector = ZeroVector(6);
    strain_vector = ZeroVector(6);
    strain_vector[0] = 0.0;
    strain_vector[1] = 0.0;
    strain_vector[2] = -1.1e-04;
    strain_vector[3] = 0.0;
    strain_vector[4] = 0.0;
    strain_vector[5] = 0.0;

    material_properties.SetValue(YOUNG_MODULUS, 206900000000.0);
    material_properties.SetValue(POISSON_RATIO, 0.29);
    material_properties.SetValue(YIELD_STRESS, 1.5e6);
    material_properties.SetValue(FRICTION_ANGLE, 32.0);
    material_properties.SetValue(DILATANCY_ANGLE, 16.0);
    material_properties.SetValue(SOFTENING_TYPE, 1);
    material_properties.SetValue(FRACTURE_ENERGY, 1.5e2);
    material_properties.SetValue(HARDENING_CURVE, 3);
    material_properties.SetValue(KINEMATIC_HARDENING_TYPE, 1);
    Vector kin_hard_parameters = ZeroVector(3);
    kin_hard_parameters[0] = 15.0e9;
    material_properties.SetValue(KINEMATIC_PLASTICITY_PARAMETERS, kin_hard_parameters);

    // Set constitutive law flags:
    Flags& r_constitutive_law_options=cl_parameters.GetOptions();
    r_constitutive_law_options.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
    r_constitutive_law_options.Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    r_constitutive_law_options.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, false);

    cl_parameters.SetElementGeometry(Geom);
    cl_parameters.SetProcessInfo(r_test_model_part.GetProcessInfo());
    cl_parameters.SetMaterialProperties(material_properties);
    cl_parameters.SetStrainVector(strain_vector);
    cl_parameters.SetStressVector(stress_vector);
    Matrix const_matrix;
    cl_parameters.SetConstitutiveMatrix(const_matrix);

    // Create the CL
    VM VonMisesCL = VM();
    std::vector<double> VMres = {-1.72469e+07,-1.72469e+07,-1.96943e+07,0,0,0};

    double plastic_dissipation;
    Vector TestVM(6);

    VonMisesCL.CalculateMaterialResponseCauchy(cl_parameters);
    VonMisesCL.FinalizeMaterialResponseCauchy(cl_parameters);
    TestVM = cl_parameters.GetStressVector();
    VonMisesCL.GetValue(PLASTIC_DISSIPATION, plastic_dissipation);
    KRATOS_WARNING_IF("TestPlasticity", plastic_dissipation < 1.0e-12) << "VonMises:: This test is not in plastic range" << std::endl;


    // Check the results
    const double tolerance = 1.0e-4;
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(VMres, TestVM, tolerance);
}

/**
* Check the correct calculation of the integrated stress with the CL's in finite strain
*/
KRATOS_TEST_CASE_IN_SUITE(ConstitutiveLawIntegrateStressPlasticityFiniteStrainKinematic, KratosConstitutiveLawsFastSuite)
{
    typedef GenericFiniteStrainKinematicPlasticity<GenericConstitutiveLawIntegratorKinematicPlasticity<VonMisesYieldSurface<VonMisesPlasticPotential<6>>>> VM;

    ConstitutiveLaw::Parameters cl_parameters;
    Properties material_properties;
    Vector stress_vector, strain_vector;

    Model current_model;
    ModelPart& r_test_model_part = current_model.CreateModelPart("Main");

    Node::Pointer p_node_1 = r_test_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    Node::Pointer p_node_2 = r_test_model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    Node::Pointer p_node_3 = r_test_model_part.CreateNewNode(3, 0.0, 1.0, 0.0);
    Node::Pointer p_node_4 = r_test_model_part.CreateNewNode(4, 0.0, 0.0, 1.0);

    Tetrahedra3D4<Node> Geom = Tetrahedra3D4<Node>(p_node_1, p_node_2, p_node_3, p_node_4);

    stress_vector = ZeroVector(6);
    strain_vector = ZeroVector(6);
    strain_vector[0] = 0.0;
    strain_vector[1] = 0.0;
    strain_vector[2] = -1.1e-04;
    strain_vector[3] = 0.0;
    strain_vector[4] = 0.0;
    strain_vector[5] = 0.0;
    Matrix deformation_gradient = ZeroMatrix(3, 3);
    deformation_gradient(0,0) = 1.0;
    deformation_gradient(1,1) = 1.0;
    deformation_gradient(2,2) = (1.0 -1.1e-04);

    material_properties.SetValue(YOUNG_MODULUS, 206900000000.0);
    material_properties.SetValue(POISSON_RATIO, 0.29);
    material_properties.SetValue(YIELD_STRESS, 1.5e6);
    material_properties.SetValue(FRICTION_ANGLE, 32.0);
    material_properties.SetValue(DILATANCY_ANGLE, 16.0);
    material_properties.SetValue(SOFTENING_TYPE, 1);
    material_properties.SetValue(FRACTURE_ENERGY, 1.5e2);
    material_properties.SetValue(HARDENING_CURVE, 3);
    material_properties.SetValue(KINEMATIC_HARDENING_TYPE, 1);
    Vector kin_hard_parameters = ZeroVector(3);
    kin_hard_parameters[0] = 15.0e9;
    material_properties.SetValue(KINEMATIC_PLASTICITY_PARAMETERS, kin_hard_parameters);

    // Set constitutive law flags:
    Flags& r_constitutive_law_options=cl_parameters.GetOptions();
    r_constitutive_law_options.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, false);
    r_constitutive_law_options.Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    r_constitutive_law_options.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, false);

    cl_parameters.SetElementGeometry(Geom);
    cl_parameters.SetProcessInfo(r_test_model_part.GetProcessInfo());
    cl_parameters.SetMaterialProperties(material_properties);
    cl_parameters.SetStrainVector(strain_vector);
    cl_parameters.SetStressVector(stress_vector);
    cl_parameters.SetDeformationGradientF(deformation_gradient);
    cl_parameters.SetDeterminantF(MathUtils<double>::Det(deformation_gradient));
    Matrix const_matrix = ZeroMatrix(6, 6);
    cl_parameters.SetConstitutiveMatrix(const_matrix);

    // Create the CL
    VM VonMisesCL = VM();
    std::vector<double> VMres = {-1.72477e+07,-1.72477e+07,-1.96951e+07,0,0,0};

    double plastic_dissipation;
    Vector TestVM(6);

    VonMisesCL.CalculateMaterialResponsePK2(cl_parameters);
    VonMisesCL.FinalizeMaterialResponsePK2(cl_parameters);
    TestVM = cl_parameters.GetStressVector();
    VonMisesCL.GetValue(PLASTIC_DISSIPATION, plastic_dissipation);
    KRATOS_WARNING_IF("TestPlasticity", plastic_dissipation < 1.0e-12) << "VonMises:: This test is not in plastic range" << std::endl;


    // Check the results
    const double tolerance = 0.1e6;
    KRATOS_EXPECT_VECTOR_NEAR(VMres, TestVM, tolerance);
}

/**
* Check that the stresses do not depend on the axes
*/
KRATOS_TEST_CASE_IN_SUITE(KinematicPlasticityRotatedAxes, KratosConstitutiveLawsFastSuite)
{
    const std::vector<std::string> laws{
        "SmallStrainKinematicPlasticity3DVonMisesVonMises", "SmallStrainKinematicPlasticityPlaneStressVonMisesVonMises",
        "FiniteStrainKinematicPlasticity3DVonMisesVonMises", "FiniteStrainKinematicPlasticityPlaneStressVonMisesVonMises"};
    for (const auto& r_law : laws) {
        const std::size_t dimension = r_law.find("3D") != std::string::npos ? 3 : 2;
        Matrix strain = ZeroMatrix(dimension, dimension);
        strain(0, 0) = 5.0e-3;
        strain(1, 1) = -1.0e-3;

        for (const int hardening_type : {0, 1, 2}) {
            for (const auto& [angle_z, angle_x] : {std::pair{30.0, 0.0}, std::pair{45.0, 0.0}, std::pair{20.0, 50.0}}) {
                const double cz = std::cos(angle_z * Globals::Pi / 180.0), sz = std::sin(angle_z * Globals::Pi / 180.0);
                const double cx = std::cos(angle_x * Globals::Pi / 180.0), sx = std::sin(angle_x * Globals::Pi / 180.0);
                Matrix rotation = IdentityMatrix(dimension);
                rotation(0, 0) = cz;
                rotation(0, 1) = -sz;
                rotation(1, 0) = sz;
                rotation(1, 1) = cz;
                if (dimension == 3) {
                    Matrix rotation_x = IdentityMatrix(3);
                    rotation_x(1, 1) = cx;
                    rotation_x(1, 2) = -sx;
                    rotation_x(2, 1) = sx;
                    rotation_x(2, 2) = cx;
                    rotation = prod(Matrix(rotation), rotation_x);
                }

                KinematicPlasticityTester reference(r_law, hardening_type), rotated(r_law, hardening_type);
                for (std::size_t step = 1; step <= 10; ++step) {
                    const Matrix step_strain = 0.1 * step * strain;
                    const Matrix rotated_strain = prod(rotation, Matrix(prod(step_strain, trans(rotation))));
                    const Matrix stress = reference.CalculateStress(step_strain, true);
                    const Matrix rotated_stress = rotated.CalculateStress(rotated_strain, true);
                    const Matrix expected_stress = prod(rotation, Matrix(prod(stress, trans(rotation))));
                    KRATOS_EXPECT_MATRIX_NEAR(rotated_stress, expected_stress, 1.0e-9);
                }
            }
        }
    }
}

/**
* Check that the slope of the uniaxial test is the one of the elastic and kinematic hardening moduli
*/
KRATOS_TEST_CASE_IN_SUITE(KinematicPlasticityUniaxialModulus, KratosConstitutiveLawsFastSuite)
{
    for (const std::string law : {"SmallStrainKinematicPlasticity3DVonMisesVonMises", "SmallStrainKinematicPlasticityPlaneStressVonMisesVonMises"}) {
        const bool is_3d = law.find("3D") != std::string::npos;
        KinematicPlasticityTester tester(law, 0);
        Matrix strain = is_3d ? ZeroMatrix(3, 3) : ZeroMatrix(2, 2);
        const std::size_t number_of_steps = 40;
        double intermediate_stress = 0.0, stress = 0.0;
        for (std::size_t step = 1; step <= number_of_steps; ++step) {
            strain(0, 0) = 1.0e-2 * step / number_of_steps; // The yield strain is 1.0e-3
            stress = tester.CalculateStressWithFreeStrains(strain, is_3d ? std::vector<std::size_t>{1, 2} : std::vector<std::size_t>{1})(0, 0);
            if (2 * step == number_of_steps) {
                intermediate_stress = stress;
            }
        }
        const double tangent = (stress - intermediate_stress) / 5.0e-3;
        KRATOS_EXPECT_NEAR(1.0 / (1.0 / tangent - 1.0 / 1000.0), 100.0, 0.1);
    }
}

/**
* Check that the plane stress law converges to the 3D one without stress through the thickness when the steps are smaller
*/
KRATOS_TEST_CASE_IN_SUITE(KinematicPlasticityPlaneStressAs3D, KratosConstitutiveLawsFastSuite)
{
    for (const int hardening_type : {0, 1, 2}) {
        auto calculate_difference = [&](const std::size_t NumberOfSteps) {
            KinematicPlasticityTester law_3d("SmallStrainKinematicPlasticity3DVonMisesVonMises", hardening_type);
            KinematicPlasticityTester plane_stress_law("SmallStrainKinematicPlasticityPlaneStressVonMisesVonMises", hardening_type);
            Matrix strain = ZeroMatrix(2, 2), strain_3d = ZeroMatrix(3, 3), stress, stress_3d;
            for (std::size_t step = 1; step <= NumberOfSteps; ++step) {
                const double factor = static_cast<double>(step) / NumberOfSteps;
                strain(0, 0) = strain_3d(0, 0) = 4.0e-3 * factor;
                strain(1, 1) = strain_3d(1, 1) = -0.8e-3 * factor;
                strain(0, 1) = strain(1, 0) = strain_3d(0, 1) = strain_3d(1, 0) = 2.0e-3 * factor;
                stress = plane_stress_law.CalculateStress(strain, true);
                stress_3d = law_3d.CalculateStressWithFreeStrains(strain_3d, {2});
            }
            return norm_frobenius(stress - project(stress_3d, range(0, 2), range(0, 2))) / norm_frobenius(stress);
        };
        const double difference = calculate_difference(40);
        const double small_steps_difference = calculate_difference(160);
        KRATOS_EXPECT_LT(small_steps_difference, 0.01);
        KRATOS_EXPECT_LT(small_steps_difference, 0.3 * difference);
    }
}

/**
* Check the Araujo-Voyiadjis hardening with pure shear, where the back stress is obtained by integrating its equation
*/
KRATOS_TEST_CASE_IN_SUITE(KinematicPlasticityAraujoVoyiadjis, KratosConstitutiveLawsFastSuite)
{
    const double shear_modulus = 1000.0 / 2.6, maximum_strain = 5.0e-3;
    const double yield_shear = 1.0 / std::sqrt(3.0), yield_strain = 0.5 * yield_shear / shear_modulus;

    auto calculate_shear = [&](const std::string& rLawName, const int HardeningType, const double StressCoefficient, const std::size_t NumberOfSteps) {
        KinematicPlasticityTester law(rLawName, HardeningType, StressCoefficient);
        Matrix strain = ZeroMatrix(3, 3), stress;
        for (std::size_t step = 1; step <= NumberOfSteps; ++step) {
            strain(0, 1) = strain(1, 0) = maximum_strain * step / NumberOfSteps;
            stress = law.CalculateStress(strain, true);
        }
        return stress(0, 1);
    };

    const std::string law_name = "SmallStrainKinematicPlasticity3DVonMisesVonMises";
    for (const double stress_coefficient : {0.0, 0.1, 0.5}) {
        // The stress minus the back stress is constant, so both have the same increment
        double back_stress = 0.0;
        const std::size_t number_of_increments = 100000;
        const double strain_increment = (maximum_strain - yield_strain) / number_of_increments;
        for (std::size_t i = 0; i < number_of_increments; ++i) {
            // d(back_stress) = 2/3 k1 dep - k2 back_stress dp + k3 d(stress), with dp = 2/sqrt(3) dep and d(stress) = 2 G (de - dep)
            const double hardening = (2.0 / 3.0 * 100.0 - 50.0 * 2.0 / std::sqrt(3.0) * back_stress) / (1.0 - stress_coefficient);
            back_stress += hardening * 2.0 * shear_modulus / (2.0 * shear_modulus + hardening) * strain_increment;
        }
        const double reference = yield_shear + back_stress;

        KRATOS_EXPECT_RELATIVE_NEAR(calculate_shear(law_name, 2, stress_coefficient, 1), reference, 0.1);
        KRATOS_EXPECT_RELATIVE_NEAR(calculate_shear(law_name, 2, stress_coefficient, 20), reference, 0.005);
        KRATOS_EXPECT_RELATIVE_NEAR(calculate_shear(law_name, 2, stress_coefficient, 1000), reference, 5.0e-4);
        if (stress_coefficient == 0.0) { // Armstrong-Frederick
            KRATOS_EXPECT_NEAR(calculate_shear(law_name, 2, 0.0, 20), calculate_shear(law_name, 1, 0.0, 20), 1.0e-4);
        }
    }
}

} // namespace Kratos::Testing
