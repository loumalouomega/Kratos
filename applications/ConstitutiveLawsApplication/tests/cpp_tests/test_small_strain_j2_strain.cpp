//    |  /           |
//    ' /   __|  _ \ __|
//    . \  (     |\__ `
//   _|\_\___|_| _|___/
//                   Multi-Physics
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//

#include "constitutive_laws_fast_suite.h"
#include "constitutive_laws_application_variables.h"
#include "geometries/tetrahedra_3d_4.h"
#include "containers/model.h"
#include "geometries/triangle_2d_3.h"
#include "includes/kratos_components.h"
#include "includes/mat_variables.h"

namespace Kratos::Testing
{
namespace J2StrainTestUtilities
{
constexpr double YoungModulus = 200000.0;
constexpr double PoissonRatio = 0.3;

struct Response
{
    Vector Strain;
    Vector Stress;
    Matrix Tangent;
};

Geometry<Node>::Pointer CreateGeometry(const std::size_t Dimension)
{
    auto p_node_1 = Kratos::make_intrusive<Node>(1, 0.0, 0.0, 0.0);
    auto p_node_2 = Kratos::make_intrusive<Node>(2, 1.0, 0.0, 0.0);
    auto p_node_3 = Kratos::make_intrusive<Node>(3, 0.0, 1.0, 0.0);
    if (Dimension == 2) {
        return Kratos::make_shared<Triangle2D3<Node>>(p_node_1, p_node_2, p_node_3);
    }
    auto p_node_4 = Kratos::make_intrusive<Node>(4, 0.0, 0.0, 1.0);
    return Kratos::make_shared<Tetrahedra3D4<Node>>(p_node_1, p_node_2, p_node_3, p_node_4);
}

Matrix CreateDeformationGradient(const std::size_t Dimension)
{
    Matrix F = IdentityMatrix(Dimension);
    F(0, 0) += 4.0e-3;
    F(0, 1) += 3.0e-3;
    F(1, 0) -= 1.0e-3;
    F(1, 1) -= 2.0e-3;
    if (Dimension == 3) {
        F(0, 2) += 2.0e-3;
        F(1, 2) -= 1.5e-3;
        F(2, 1) += 5.0e-3;
        F(2, 2) += 1.0e-3;
    }
    return F;
}

// Green-Lagrange strain with components xx, yy, zz, xy, yz, xz (the first four in plane strain)
Vector CalculateStrain(const Matrix& rF, const std::size_t StrainSize)
{
    Matrix strain_tensor = ZeroMatrix(3, 3);
    for (std::size_t i = 0; i < rF.size1(); ++i) {
        for (std::size_t j = 0; j < rF.size1(); ++j) {
            for (std::size_t k = 0; k < rF.size1(); ++k) {
                strain_tensor(i, j) += 0.5 * rF(k, i) * rF(k, j);
            }
        }
        strain_tensor(i, i) -= 0.5;
    }

    Vector strain(StrainSize);
    strain[0] = strain_tensor(0, 0);
    strain[1] = strain_tensor(1, 1);
    strain[2] = strain_tensor(2, 2);
    strain[3] = 2.0 * strain_tensor(0, 1);
    if (StrainSize == 6) {
        strain[4] = 2.0 * strain_tensor(1, 2);
        strain[5] = 2.0 * strain_tensor(0, 2);
    }
    return strain;
}

// Calculates the response NumberOfCalls times, always with the same strain vector, as the elements do
Response CalculateResponse(
    const std::string& rLawName,
    const double YieldStress,
    const bool UseElementProvidedStrain,
    const Vector& rInitialStrain,
    const std::size_t NumberOfCalls
    )
{
    auto p_law = KratosComponents<ConstitutiveLaw>::Get(rLawName).Clone();
    const std::size_t dimension = p_law->WorkingSpaceDimension();
    const std::size_t strain_size = p_law->GetStrainSize();

    Properties properties(1);
    properties.SetValue(YOUNG_MODULUS, YoungModulus);
    properties.SetValue(POISSON_RATIO, PoissonRatio);
    properties.SetValue(YIELD_STRESS, YieldStress);
    properties.SetValue(ISOTROPIC_HARDENING_MODULUS, 1000.0);
    properties.SetValue(EXPONENTIAL_SATURATION_YIELD_STRESS, YieldStress);
    properties.SetValue(HARDENING_EXPONENT, 0.0);

    ProcessInfo process_info;
    if (rInitialStrain.size() > 0) {
        process_info.SetValue(INITIAL_STRAIN, rInitialStrain);
    }

    const auto p_geometry = CreateGeometry(dimension);
    const Vector shape_functions = ScalarVector(p_geometry->size(), 1.0 / p_geometry->size());
    p_law->InitializeMaterial(properties, *p_geometry, shape_functions);

    const Matrix F = CreateDeformationGradient(dimension);
    Response response{ZeroVector(strain_size), ZeroVector(strain_size), ZeroMatrix(strain_size, strain_size)};

    ConstitutiveLaw::Parameters parameters(*p_geometry, properties, process_info);
    parameters.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, UseElementProvidedStrain);
    parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, true);
    parameters.SetShapeFunctionsValues(shape_functions);
    parameters.SetDeformationGradientF(F);
    parameters.SetDeterminantF(MathUtils<double>::Det(F));
    parameters.SetStrainVector(response.Strain);
    parameters.SetStressVector(response.Stress);
    parameters.SetConstitutiveMatrix(response.Tangent);

    for (std::size_t i = 0; i < NumberOfCalls; ++i) {
        if (UseElementProvidedStrain) {
            noalias(response.Strain) = CalculateStrain(F, strain_size);
        }
        p_law->CalculateMaterialResponsePK2(parameters);
    }

    return response;
}

double CalculateStrainEnergy(const std::string& rLawName, const double YieldStress, const bool ProvideStrain)
{
    auto p_law = KratosComponents<ConstitutiveLaw>::Get(rLawName).Clone();

    Properties properties(1);
    properties.SetValue(YOUNG_MODULUS, YoungModulus);
    properties.SetValue(POISSON_RATIO, PoissonRatio);
    properties.SetValue(YIELD_STRESS, YieldStress);
    properties.SetValue(ISOTROPIC_HARDENING_MODULUS, 1000.0);
    properties.SetValue(EXPONENTIAL_SATURATION_YIELD_STRESS, YieldStress);
    properties.SetValue(HARDENING_EXPONENT, 0.0);

    const ProcessInfo process_info;
    const auto p_geometry = CreateGeometry(3);
    const Vector shape_functions = ScalarVector(4, 0.25);
    p_law->InitializeMaterial(properties, *p_geometry, shape_functions);

    const Matrix F = CreateDeformationGradient(3);
    Vector strain = ProvideStrain ? CalculateStrain(F, 6) : Vector(ZeroVector(6));
    Vector stress = ZeroVector(6);
    Matrix tangent = ZeroMatrix(6, 6);

    ConstitutiveLaw::Parameters parameters(*p_geometry, properties, process_info);
    parameters.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, ProvideStrain);
    parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    parameters.SetShapeFunctionsValues(shape_functions);
    parameters.SetDeformationGradientF(F);
    parameters.SetStrainVector(strain);
    parameters.SetStressVector(stress);
    parameters.SetConstitutiveMatrix(tangent);
    p_law->FinalizeMaterialResponsePK2(parameters);

    if (!ProvideStrain) {
        noalias(strain) = ZeroVector(6); // The Lagrangian elements ask for the energy without calculating the strain
    }
    double strain_energy = 0.0;
    return p_law->CalculateValue(parameters, STRAIN_ENERGY, strain_energy);
}

void CheckStrainFromDeformationGradient(const std::string& rLawName)
{
    const double shear_modulus = YoungModulus / (2.0 * (1.0 + PoissonRatio));

    for (const double yield_stress : {1.0e9, 250.0}) {
        const auto reference = CalculateResponse(rLawName, yield_stress, true, Vector(), 1);
        const auto response = CalculateResponse(rLawName, yield_stress, false, Vector(), 1);

        // The low yield stress has to give a plastic state
        if (yield_stress > 1.0e6) {
            KRATOS_EXPECT_NEAR(reference.Tangent(3, 3), shear_modulus, 1.0e-6);
        } else {
            KRATOS_EXPECT_LT(reference.Tangent(3, 3), 0.9 * shear_modulus);
        }

        KRATOS_EXPECT_VECTOR_NEAR(response.Strain, reference.Strain, 1.0e-14);
        KRATOS_EXPECT_VECTOR_NEAR(response.Stress, reference.Stress, 1.0e-8);
        KRATOS_EXPECT_MATRIX_NEAR(response.Tangent, reference.Tangent, 1.0e-5);
    }
}

void CheckInitialStrain(const std::string& rLawName, const std::size_t StrainSize)
{
    Vector initial_strain = ZeroVector(StrainSize);
    initial_strain[0] = 1.0e-3;
    initial_strain[3] = -2.0e-3;

    const auto reference = CalculateResponse(rLawName, 250.0, true, initial_strain, 1);
    const auto response = CalculateResponse(rLawName, 250.0, false, initial_strain, 1);
    KRATOS_EXPECT_VECTOR_NEAR(response.Stress, reference.Stress, 1.0e-8);

    // The initial strain must not be accumulated in each call
    const auto second_response = CalculateResponse(rLawName, 250.0, false, initial_strain, 2);
    KRATOS_EXPECT_VECTOR_NEAR(second_response.Strain, response.Strain, 1.0e-14);
    KRATOS_EXPECT_VECTOR_NEAR(second_response.Stress, response.Stress, 1.0e-8);
}
} // namespace J2StrainTestUtilities

KRATOS_TEST_CASE_IN_SUITE(SmallStrainJ2Plasticity3DStrainFromDeformationGradient, KratosConstitutiveLawsFastSuite)
{
    J2StrainTestUtilities::CheckStrainFromDeformationGradient("SmallStrainJ2Plasticity3DLaw");
}

KRATOS_TEST_CASE_IN_SUITE(SmallStrainJ2PlasticityPlaneStrain2DStrainFromDeformationGradient, KratosConstitutiveLawsFastSuite)
{
    J2StrainTestUtilities::CheckStrainFromDeformationGradient("SmallStrainJ2PlasticityPlaneStrain2DLaw");
}

KRATOS_TEST_CASE_IN_SUITE(SmallStrainJ2PlasticityPlaneStrain2DRejectsAxisymmetricDeformationGradient, KratosConstitutiveLawsFastSuite)
{
    // The axisymmetric Lagrangian elements give a 3x3 F
    auto p_law = KratosComponents<ConstitutiveLaw>::Get("SmallStrainJ2PlasticityPlaneStrain2DLaw").Clone();
    const Matrix F = IdentityMatrix(3);
    Vector strain = ZeroVector(4);
    ConstitutiveLaw::Parameters parameters;
    parameters.SetDeformationGradientF(F);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(p_law->CalculateValue(parameters, STRAIN, strain), "needs a 2x2 deformation gradient, got 3x3");
}

KRATOS_TEST_CASE_IN_SUITE(PlasticityIsotropicKinematicJ2StrainFromDeformationGradient, KratosConstitutiveLawsFastSuite)
{
    J2StrainTestUtilities::CheckStrainFromDeformationGradient("PlasticityIsotropicKinematicJ2Law");
}

// With linear isotropic hardening both laws are the same
KRATOS_TEST_CASE_IN_SUITE(PlasticityIsotropicKinematicJ2StrainEnergy, KratosConstitutiveLawsFastSuite)
{
    for (const double yield_stress : {1.0e9, 250.0}) { // Elastic and plastic
        std::vector<double> energies;
        for (const std::string law_name : {"SmallStrainJ2Plasticity3DLaw", "PlasticityIsotropicKinematicJ2Law"}) {
            for (const bool provide_strain : {true, false}) {
                energies.push_back(J2StrainTestUtilities::CalculateStrainEnergy(law_name, yield_stress, provide_strain));
            }
        }
        KRATOS_EXPECT_GT(energies[0], 0.1);
        for (const double energy : energies) {
            KRATOS_EXPECT_RELATIVE_NEAR(energy, energies[0], 1.0e-10);
        }
    }
}

// The Updated Lagrangian element converts the stress of the small strain laws, but not the one of the laws that already do it
KRATOS_TEST_CASE_IN_SUITE(LawsWithCauchyStressAreNotSmallStrainLaws, KratosConstitutiveLawsFastSuite)
{
    for (const std::string law_name : {"FiniteStrainIsotropicPlasticity3DVonMisesVonMises", "FiniteStrainKinematicPlasticity3DVonMisesVonMises", "GenericAnisotropic3DLaw", "SerialParallelRuleOfMixturesLaw3D", "ParallelRuleOfMixturesLaw3D"}) {
        ConstitutiveLaw::Features features;
        KratosComponents<ConstitutiveLaw>::Get(law_name).Clone()->GetLawFeatures(features);
        KRATOS_EXPECT_TRUE(features.mOptions.IsNot(ConstitutiveLaw::INFINITESIMAL_STRAINS));
        KRATOS_EXPECT_EQ(features.mStrainSize, 6);
        KRATOS_EXPECT_EQ(features.mSpaceDimension, 3);
    }
}

KRATOS_TEST_CASE_IN_SUITE(SmallStrainJ2Plasticity3DInitialStrain, KratosConstitutiveLawsFastSuite)
{
    J2StrainTestUtilities::CheckInitialStrain("SmallStrainJ2Plasticity3DLaw", 6);
}

KRATOS_TEST_CASE_IN_SUITE(SmallStrainJ2PlasticityPlaneStrain2DInitialStrain, KratosConstitutiveLawsFastSuite)
{
    J2StrainTestUtilities::CheckInitialStrain("SmallStrainJ2PlasticityPlaneStrain2DLaw", 4);
}

// The Lagrangian elements must not consider a plane strain law with 4 strain components as axisymmetric
KRATOS_TEST_CASE_IN_SUITE(SmallStrainJ2PlasticityPlaneStrain2DLagrangianElements, KratosConstitutiveLawsWithStructuralElementsSuite)
{
    for (const std::string element_name : {"TotalLagrangianElement2D4N", "UpdatedLagrangianElement2D4N", "TotalLagrangianQ1P0MixedElement2D4N"}) {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("Main", 2);
        r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
        r_model_part.AddNodalSolutionStepVariable(VOLUME_ACCELERATION);
        r_model_part.CreateNewNode(1, 1.0, 0.0, 0.0);
        r_model_part.CreateNewNode(2, 2.1, 0.1, 0.0);
        r_model_part.CreateNewNode(3, 2.0, 1.0, 0.0);
        r_model_part.CreateNewNode(4, 0.9, 1.2, 0.0);

        std::vector<Element::Pointer> elements;
        for (const std::string law_name : {"LinearElasticPlaneStrain2DLaw", "SmallStrainJ2PlasticityPlaneStrain2DLaw"}) {
            const std::size_t id = elements.size() + 1;
            auto p_properties = r_model_part.CreateNewProperties(id);
            p_properties->SetValue(YOUNG_MODULUS, J2StrainTestUtilities::YoungModulus);
            p_properties->SetValue(POISSON_RATIO, J2StrainTestUtilities::PoissonRatio);
            p_properties->SetValue(YIELD_STRESS, 1.0e9); // Elastic
            p_properties->SetValue(ISOTROPIC_HARDENING_MODULUS, 0.0);
            p_properties->SetValue(EXPONENTIAL_SATURATION_YIELD_STRESS, 1.0e9);
            p_properties->SetValue(HARDENING_EXPONENT, 1.0);
            p_properties->SetValue(CONSTITUTIVE_LAW, KratosComponents<ConstitutiveLaw>::Get(law_name).Clone());
            elements.push_back(r_model_part.CreateNewElement(element_name, id, {1, 2, 3, 4}, p_properties));
            elements.back()->Initialize(r_model_part.GetProcessInfo());
        }

        const std::vector<std::pair<double, double>> displacements{{0.01, 0.02}, {-0.013, 0.017}, {0.021, -0.008}, {-0.004, 0.012}};
        for (auto& r_node : r_model_part.Nodes()) {
            auto& r_displacement = r_node.FastGetSolutionStepValue(DISPLACEMENT);
            r_displacement[0] = displacements[r_node.Id() - 1].first;
            r_displacement[1] = displacements[r_node.Id() - 1].second;
            noalias(r_node.Coordinates()) = r_node.GetInitialPosition() + r_displacement;
        }

        std::vector<Matrix> lhs(2);
        std::vector<Vector> rhs(2);
        for (std::size_t i = 0; i < 2; ++i) {
            elements[i]->CalculateLocalSystem(lhs[i], rhs[i], r_model_part.GetProcessInfo());
        }
        KRATOS_EXPECT_GT(norm_2(rhs[0]), 1.0);
        KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(rhs[1], rhs[0], 1.0e-8);
        KRATOS_EXPECT_LT(norm_frobenius(lhs[1] - lhs[0]), 1.0e-8 * norm_frobenius(lhs[0]));
    }
}

// The derivatives of the stress must use the tangent of the law, also in nonlinear laws and laws with 4 strain components
KRATOS_TEST_CASE_IN_SUITE(NonlinearLawsTotalLagrangianShapeSensitivities, KratosConstitutiveLawsWithStructuralElementsSuite)
{
    const std::string element_name = "TotalLagrangianElement2D4N";
    for (const std::string law_name : {"HyperElasticPlaneStrain2DLaw", "SmallStrainJ2PlasticityPlaneStrain2DLaw"}) {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("ModelPart", 2);
        r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
        r_model_part.AddNodalSolutionStepVariable(ACCELERATION);
        r_model_part.AddNodalSolutionStepVariable(VOLUME_ACCELERATION);

        auto p_prop = r_model_part.CreateNewProperties(0);
        p_prop->SetValue(YOUNG_MODULUS, 1.0e6);
        p_prop->SetValue(POISSON_RATIO, 0.3);
        p_prop->SetValue(DENSITY, 1000.0);
        p_prop->SetValue(YIELD_STRESS, 4.0e4); // Elastic, but the derivatives of the strain are larger than the strain
        p_prop->SetValue(ISOTROPIC_HARDENING_MODULUS, 0.0);
        p_prop->SetValue(EXPONENTIAL_SATURATION_YIELD_STRESS, 4.0e4);
        p_prop->SetValue(HARDENING_EXPONENT, 1.0);
        p_prop->SetValue(CONSTITUTIVE_LAW, KratosComponents<ConstitutiveLaw>::Get(law_name).Clone());

        r_model_part.CreateNewNode(1, 1.0, 0.0, 0.0);
        r_model_part.CreateNewNode(2, 2.1, 0.1, 0.0);
        r_model_part.CreateNewNode(3, 2.0, 1.0, 0.0);
        r_model_part.CreateNewNode(4, 0.9, 1.2, 0.0);
        const std::vector<double> displacements{0.01, 0.02, -0.013, 0.017, 0.021, -0.008, -0.004, 0.012};
        for (auto& r_node : r_model_part.Nodes()) {
            const std::size_t index = 2 * (r_node.Id() - 1);
            r_node.FastGetSolutionStepValue(DISPLACEMENT_X) = displacements[index];
            r_node.FastGetSolutionStepValue(DISPLACEMENT_Y) = displacements[index + 1];
            r_node.FastGetSolutionStepValue(ACCELERATION_X) = 3.0 * r_node.Id();
            r_node.FastGetSolutionStepValue(ACCELERATION_Y) = 20.0 - 4.0 * r_node.Id();
            r_node.FastGetSolutionStepValue(VOLUME_ACCELERATION_X) = 2.0;
            r_node.FastGetSolutionStepValue(VOLUME_ACCELERATION_Y) = -9.8;
            noalias(r_node.Coordinates()) = r_node.GetInitialPosition() + r_node.FastGetSolutionStepValue(DISPLACEMENT);
        }

        const auto& r_pi = r_model_part.GetProcessInfo();
        auto p_elem = r_model_part.CreateNewElement(element_name, 1, {1, 2, 3, 4}, p_prop);
        p_elem->Initialize(r_pi);

        Matrix sensitivity_matrix;
        p_elem->CalculateSensitivityMatrix(SHAPE_SENSITIVITY, sensitivity_matrix, r_pi);

        auto calculate_residual = [&p_elem, &r_pi]() -> Vector {
            Vector residual, acceleration;
            Matrix mass_matrix;
            p_elem->CalculateRightHandSide(residual, r_pi);
            p_elem->CalculateMassMatrix(mass_matrix, r_pi);
            p_elem->GetSecondDerivativesVector(acceleration);
            return residual - prod(mass_matrix, acceleration);
        };

        // The displacements are constant, so the original and the current positions move together
        const double perturbation = 1.0e-6;
        auto move_node = [](Node& rNode, const std::size_t Direction, const double Delta) {
            rNode.GetInitialPosition()[Direction] += Delta;
            rNode.Coordinates()[Direction] += Delta;
        };
        Matrix numerical_sensitivity_matrix(8, 8);
        for (auto& r_node : r_model_part.Nodes()) {
            for (std::size_t direction = 0; direction < 2; ++direction) {
                move_node(r_node, direction, perturbation);
                const Vector residual_plus = calculate_residual();
                move_node(r_node, direction, -2.0 * perturbation);
                const Vector residual_minus = calculate_residual();
                move_node(r_node, direction, perturbation);
                noalias(row(numerical_sensitivity_matrix, 2 * (r_node.Id() - 1) + direction)) = (residual_plus - residual_minus) / (2.0 * perturbation);
            }
        }

        KRATOS_EXPECT_LT(norm_frobenius(sensitivity_matrix - numerical_sensitivity_matrix), 1.0e-6 * norm_frobenius(numerical_sensitivity_matrix));
    }
}

} // namespace Kratos::Testing
