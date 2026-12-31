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

// System includes

// External includes

// Project includes
#include "geometries/quadrilateral_3d_4.h"
#include "includes/stream_serializer.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/structural_elements_constitutive_laws/thickness_integrated_composite_constitutive_law.h"
#include "custom_constitutive/structural_elements_constitutive_laws/thickness_integrated_isotropic_constitutive_law.h"
#include "tests/cpp_tests/constitutive_laws_fast_suite.h"

namespace Kratos::Testing
{

namespace
{
/// Generalized constitutive matrix and stresses of a section with isotropic layers in the plane (without Poisson effect), given their
/// Young moduli. The transverse shear moduli YZ and XZ of the layers are 2.0 and 6.0
Matrix CalculateSectionResponse(
    const std::vector<double>& rZCoordinates,
    const std::vector<double>& rAngles,
    const std::vector<double>& rThicknesses,
    const std::vector<double>& rYoungModuli,
    Vector& rStrain,
    Vector& rStress)
{
    auto p_node = [](const std::size_t Id, const double X, const double Y) { return Kratos::make_intrusive<Node>(Id, X, Y, 0.0); };
    Quadrilateral3D4<Node> geometry(p_node(1, 0.0, 0.0), p_node(2, 1.0, 0.0), p_node(3, 1.0, 1.0), p_node(4, 0.0, 1.0));

    Properties properties(0);
    properties.SetValue(THICKNESS, 1.0);
    Vector elastic_constants = ZeroVector(6);
    for (std::size_t i = 0; i < rYoungModuli.size(); ++i) {
        auto p_layer = Kratos::make_shared<Properties>(i + 1);
        p_layer->SetValue(CONSTITUTIVE_LAW, KratosComponents<ConstitutiveLaw>::Get("LinearElasticPlaneStress2DLaw").Clone());
        p_layer->SetValue(YOUNG_MODULUS, rYoungModuli[i]);
        p_layer->SetValue(POISSON_RATIO, 0.0);
        elastic_constants[0] = elastic_constants[1] = elastic_constants[2] = rYoungModuli[i];
        p_layer->SetValue(ORTHOTROPIC_ELASTIC_CONSTANTS, elastic_constants);
        p_layer->SetValue(SHEAR_MODULUS_YZ, 2.0);
        p_layer->SetValue(SHEAR_MODULUS_XZ, 6.0);
        properties.AddSubProperties(p_layer);
    }

    ThicknessIntegratedCompositeConstitutiveLaw law(rZCoordinates, rAngles, rThicknesses);
    law.InitializeMaterial(properties, geometry, Vector(4));

    ProcessInfo process_info;
    ConstitutiveLaw::Parameters parameters(geometry, properties, process_info);
    Matrix constitutive_matrix(8, 8);
    parameters.SetStrainVector(rStrain);
    parameters.SetStressVector(rStress);
    parameters.SetConstitutiveMatrix(constitutive_matrix);
    parameters.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
    parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, true);
    law.CalculateMaterialResponseCauchy(parameters);
    return constitutive_matrix;
}

// Stabilization of the transverse shear, t^2 / (t^2 + 0.1 * h^2), for the unit thickness and geometry used here
constexpr double shear_stabilization = 1.0 / 1.1;
}

KRATOS_TEST_CASE_IN_SUITE(ThicknessIntegratedCompositeConstitutiveLawMissingLayers, KratosConstitutiveLawsFastSuite)
{
    // Two layers, but no subproperties
    ThicknessIntegratedCompositeConstitutiveLaw law({-0.25, 0.25}, {0.0, 90.0}, {0.5, 0.5});
    Properties properties;
    Geometry<Node> geometry;
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        law.InitializeMaterial(properties, geometry, Vector(0)),
        "The number of subproperties (0) is lower than the number of layers (2)");
}

KRATOS_TEST_CASE_IN_SUITE(ThicknessIntegratedCompositeConstitutiveLawSerialization, KratosConstitutiveLawsFastSuite)
{
    // The serializer checks that the names in save and load are the same
    ThicknessIntegratedCompositeConstitutiveLaw law({-0.25, 0.25}, {0.0, 90.0}, {0.5, 0.5});
    ThicknessIntegratedCompositeConstitutiveLaw loaded_law;
    StreamSerializer serializer(Serializer::SERIALIZER_TRACE_ERROR);
    serializer.save("Law", law);
    serializer.load("Law", loaded_law);

    // The number of layers is kept
    Properties properties;
    Geometry<Node> geometry;
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        loaded_law.InitializeMaterial(properties, geometry, Vector(0)),
        "The number of subproperties (0) is lower than the number of layers (2)");
}

KRATOS_TEST_CASE_IN_SUITE(ThicknessIntegratedCompositeConstitutiveLawShearFactors, KratosConstitutiveLawsWithStructuralElementsSuite)
{
    Vector strain = ZeroVector(8), stress(8);

    // The factor of a uniform section is 5/6, also with an eccentric reference surface
    for (const double eccentricity : {0.0, 0.5, -2.0}) {
        const auto D = CalculateSectionResponse({eccentricity - 0.3, eccentricity + 0.2}, {0.0, 0.0}, {0.4, 0.6}, {5.0, 5.0}, strain, stress);
        KRATOS_EXPECT_NEAR(D(6, 6), 5.0 / 6.0 * 2.0 * shear_stabilization, 1.0e-10);
        KRATOS_EXPECT_NEAR(D(7, 7), 5.0 / 6.0 * 6.0 * shear_stabilization, 1.0e-10);
    }

    // Two layers with different stiffness, the analytical factor does not depend on the order of the layers
    const double factor = 5842805.0 / 7099212.0;
    for (const auto& r_young_moduli : {std::vector<double>{3.75, 1.0}, std::vector<double>{1.0, 3.75}}) {
        const auto D = CalculateSectionResponse({-0.25, 0.25}, {0.0, 0.0}, {0.5, 0.5}, r_young_moduli, strain, stress);
        KRATOS_EXPECT_NEAR(D(6, 6), factor * 2.0 * shear_stabilization, 1.0e-10);
        KRATOS_EXPECT_NEAR(D(7, 7), factor * 6.0 * shear_stabilization, 1.0e-10);
    }
}

KRATOS_TEST_CASE_IN_SUITE(ThicknessIntegratedCompositeConstitutiveLawShearModuliRotation, KratosConstitutiveLawsWithStructuralElementsSuite)
{
    Vector strain = ZeroVector(8), stress(8);
    strain[6] = 0.01;
    strain[7] = -0.03;
    const double factor = 5.0 / 6.0 * shear_stabilization;

    // The moduli are swapped in a layer at 90 degrees
    auto D = CalculateSectionResponse({0.0}, {90.0}, {1.0}, {5.0}, strain, stress);
    KRATOS_EXPECT_NEAR(D(6, 6), factor * 6.0, 1.0e-10);
    KRATOS_EXPECT_NEAR(D(7, 7), factor * 2.0, 1.0e-10);
    KRATOS_EXPECT_NEAR(D(6, 7), 0.0, 1.0e-10);

    // At 45 degrees both shear components are coupled, but the factor of a single layer is always 5/6
    for (const double angle : {45.0, -45.0}) {
        D = CalculateSectionResponse({0.0}, {angle}, {1.0}, {5.0}, strain, stress);
        KRATOS_EXPECT_NEAR(D(6, 6), factor * 4.0, 1.0e-10);
        KRATOS_EXPECT_NEAR(D(7, 7), factor * 4.0, 1.0e-10);
        KRATOS_EXPECT_NEAR(D(6, 7), factor * std::copysign(2.0, angle), 1.0e-10);
        KRATOS_EXPECT_NEAR(D(7, 6), D(6, 7), 1.0e-10);
        const Vector expected_stress = prod(D, strain);
        KRATOS_EXPECT_VECTOR_NEAR(stress, expected_stress, 1.0e-10);
    }
}

KRATOS_TEST_CASE_IN_SUITE(ThicknessIntegratedCompositeConstitutiveLawBending, KratosConstitutiveLawsWithStructuralElementsSuite)
{
    // The bending of each layer around its own middle surface is considered in the stresses, not only in the constitutive matrix
    const double young = 5.0;
    const std::vector<std::vector<double>> thicknesses{{1.0}, {0.5, 0.5}, {0.2, 0.8}};
    const std::vector<std::vector<double>> z_coordinates{{0.0}, {-0.25, 0.25}, {-0.4, 0.1}};
    for (std::size_t i = 0; i < thicknesses.size(); ++i) {
        const std::size_t number_of_layers = thicknesses[i].size();
        for (std::size_t j = 0; j < 6; ++j) {
            Vector strain = ZeroVector(8), stress(8);
            strain[j] = 1.0e-7;
            const auto D = CalculateSectionResponse(z_coordinates[i], std::vector<double>(number_of_layers, 0.0), thicknesses[i], std::vector<double>(number_of_layers, young), strain, stress);
            const double modulus = (j % 3 == 2) ? 0.5 * young : young;
            const double reference = (j < 3) ? modulus : modulus / 12.0;
            KRATOS_EXPECT_NEAR(D(j, j), reference, 1.0e-10);
            KRATOS_EXPECT_NEAR(stress[j] / strain[j], reference, 1.0e-5);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(ThicknessIntegratedCompositeConstitutiveLawLayerOrder, KratosConstitutiveLawsWithStructuralElementsSuite)
{
    // The position of each layer is given by its z-coordinate, so the layers can be defined from the bottom or from the top
    Vector strain(8), stress(8), reference_stress(8);
    for (std::size_t i = 0; i < 8; ++i) {
        strain[i] = 1.0e-7 * (i + 1.0);
    }
    const auto reference = CalculateSectionResponse({-0.4, -0.05, 0.3}, {0.0, 90.0, 0.0}, {0.2, 0.5, 0.3}, {1.0, 7.0, 3.0}, strain, reference_stress);
    const auto reversed = CalculateSectionResponse({0.3, -0.05, -0.4}, {0.0, 90.0, 0.0}, {0.3, 0.5, 0.2}, {3.0, 7.0, 1.0}, strain, stress);
    KRATOS_EXPECT_MATRIX_NEAR(reversed, reference, 1.0e-10);
    KRATOS_EXPECT_VECTOR_NEAR(stress, reference_stress, 1.0e-16);
}

KRATOS_TEST_CASE_IN_SUITE(ThicknessIntegratedConstitutiveLawsInitialStrain, KratosConstitutiveLawsWithStructuralElementsSuite)
{
    auto p_node = [](const std::size_t Id, const double X, const double Y) { return Kratos::make_intrusive<Node>(Id, X, Y, 0.0); };
    const Quadrilateral3D4<Node> geometry(p_node(1, 0.0, 0.0), p_node(2, 1.0, 0.0), p_node(3, 1.0, 1.0), p_node(4, 0.0, 1.0));
    Properties properties(0);
    properties.SetValue(THICKNESS, 1.0);
    for (std::size_t i = 0; i < 2; ++i) {
        auto p_layer = Kratos::make_shared<Properties>(i + 1);
        p_layer->SetValue(CONSTITUTIVE_LAW, KratosComponents<ConstitutiveLaw>::Get("LinearElasticPlaneStress2DLaw").Clone());
        p_layer->SetValue(YOUNG_MODULUS, 5.0 + 10.0 * i);
        p_layer->SetValue(POISSON_RATIO, 0.3);
        properties.AddSubProperties(p_layer);
    }

    const std::vector<ConstitutiveLaw::Pointer> laws{
        Kratos::make_shared<ThicknessIntegratedCompositeConstitutiveLaw>(std::vector<double>{-0.2, 0.3}, std::vector<double>{0.0, 30.0}, std::vector<double>{0.6, 0.4}),
        Kratos::make_shared<ThicknessIntegratedIsotropicConstitutiveLaw>(5)};
    for (const auto& rp_law : laws) {
        rp_law->InitializeMaterial(properties, geometry, Vector(4));

        Vector strain(8), stress(8), initial_strain(8);
        for (std::size_t i = 0; i < 8; ++i) {
            strain[i] = 1.0e-4 * std::sin(3.0 * i + 1.0);
            initial_strain[i] = 1.0e-4 * std::cos(2.0 * i + 1.0);
        }
        const Vector total_strain = strain;
        Matrix D(8, 8);
        const ProcessInfo process_info;
        ConstitutiveLaw::Parameters parameters(geometry, properties, process_info);
        parameters.SetStrainVector(strain);
        parameters.SetStressVector(stress);
        parameters.SetConstitutiveMatrix(D);
        parameters.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
        parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
        parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, true);

        for (const std::size_t size : {8, 3}) {
            initial_strain.resize(size, true);
            Vector elastic_strain = total_strain;
            for (std::size_t i = 0; i < size; ++i) {
                elastic_strain[i] -= initial_strain[i];
            }

            // The outputs without initial state, given the elastic strain
            Matrix reference_moment, reference_top, moment, top;
            rp_law->SetInitialState(nullptr);
            noalias(strain) = elastic_strain;
            rp_law->CalculateMaterialResponseCauchy(parameters);
            const Vector reference_stress = stress;
            const Vector expected_stress = prod(D, elastic_strain);
            KRATOS_EXPECT_VECTOR_NEAR(stress, expected_stress, 1.0e-12);
            rp_law->CalculateValue(parameters, SHELL_MOMENT, reference_moment);
            const bool has_surface_stress = rp_law == laws[1]; // The composite law does not calculate it
            if (has_surface_stress) {
                rp_law->CalculateValue(parameters, SHELL_STRESS_TOP_SURFACE, reference_top);
            }

            // The total strain is not modified, so the result is always the same
            rp_law->SetInitialState(Kratos::make_intrusive<InitialState>(initial_strain));
            noalias(strain) = total_strain;
            for (std::size_t i = 0; i < 2; ++i) {
                rp_law->CalculateMaterialResponseCauchy(parameters);
                KRATOS_EXPECT_VECTOR_NEAR(stress, reference_stress, 1.0e-12);
                KRATOS_EXPECT_VECTOR_NEAR(strain, total_strain, 1.0e-16);
                rp_law->CalculateValue(parameters, SHELL_MOMENT, moment);
                KRATOS_EXPECT_MATRIX_NEAR(moment, reference_moment, 1.0e-12);
                if (has_surface_stress) {
                    rp_law->CalculateValue(parameters, SHELL_STRESS_TOP_SURFACE, top);
                    KRATOS_EXPECT_MATRIX_NEAR(top, reference_top, 1.0e-12);
                }
                KRATOS_EXPECT_VECTOR_NEAR(strain, total_strain, 1.0e-16);
            }

            // Free expansion
            strain.clear();
            for (std::size_t i = 0; i < size; ++i) {
                strain[i] = initial_strain[i];
            }
            rp_law->CalculateMaterialResponseCauchy(parameters);
            KRATOS_EXPECT_NEAR(norm_2(stress), 0.0, 1.0e-12);
            noalias(strain) = total_strain;
        }

        rp_law->SetInitialState(Kratos::make_intrusive<InitialState>(Vector(ZeroVector(6))));
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(
            rp_law->CalculateMaterialResponseCauchy(parameters),
            "The initial strain and stress of a shell must have 3 (membrane) or 8 (membrane, bending and shear) components, not 6");
        rp_law->SetInitialState(Kratos::make_intrusive<InitialState>(Vector(ScalarVector(8, 1.0)), InitialState::InitialImposingType::STRESS_ONLY));
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(
            rp_law->CalculateMaterialResponseCauchy(parameters),
            "The initial stress is not supported, only the initial strain");
    }
}

KRATOS_TEST_CASE_IN_SUITE(ThicknessIntegratedConstitutiveLawsInitialStrainPlasticity, KratosConstitutiveLawsWithStructuralElementsSuite)
{
    auto p_node = [](const std::size_t Id, const double X, const double Y) { return Kratos::make_intrusive<Node>(Id, X, Y, 0.0); };
    const Quadrilateral3D4<Node> geometry(p_node(1, 0.0, 0.0), p_node(2, 1.0, 0.0), p_node(3, 1.0, 1.0), p_node(4, 0.0, 1.0));
    Properties properties(0);
    properties.SetValue(THICKNESS, 1.0);
    auto p_layer = Kratos::make_shared<Properties>(1);
    p_layer->SetValue(CONSTITUTIVE_LAW, KratosComponents<ConstitutiveLaw>::Get("SmallStrainIsotropicPlasticityPlaneStressVonMisesVonMises").Clone());
    p_layer->SetValue(YOUNG_MODULUS, 1000.0);
    p_layer->SetValue(POISSON_RATIO, 0.3);
    p_layer->SetValue(YIELD_STRESS, 1.0);
    p_layer->SetValue(FRACTURE_ENERGY, 1.0e6);
    p_layer->SetValue(HARDENING_CURVE, 3); // Perfect plasticity
    properties.AddSubProperties(p_layer);

    // The yield strain is 1.0e-3
    Vector initial_strain = ZeroVector(8);
    initial_strain[0] = 5.0e-3;
    initial_strain[4] = 5.0e-3;

    const std::vector<ConstitutiveLaw::Pointer> laws{
        Kratos::make_shared<ThicknessIntegratedCompositeConstitutiveLaw>(std::vector<double>{0.0}, std::vector<double>{0.0}, std::vector<double>{1.0}),
        Kratos::make_shared<ThicknessIntegratedIsotropicConstitutiveLaw>(5)};
    for (const auto& rp_law : laws) {
        for (const bool free_expansion : {true, false}) {
            const auto p_law = rp_law->Clone();
            p_law->InitializeMaterial(properties, geometry, Vector(4));
            p_law->SetInitialState(Kratos::make_intrusive<InitialState>(initial_strain));

            Vector strain = initial_strain, stress(8);
            if (!free_expansion) {
                strain.clear();
            }
            Matrix D(8, 8);
            const ProcessInfo process_info;
            ConstitutiveLaw::Parameters parameters(geometry, properties, process_info);
            parameters.SetStrainVector(strain);
            parameters.SetStressVector(stress);
            parameters.SetConstitutiveMatrix(D);
            parameters.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
            parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);

            const Vector total_strain = strain;
            p_law->InitializeMaterialResponseCauchy(parameters);
            KRATOS_EXPECT_VECTOR_NEAR(strain, total_strain, 1.0e-16);
            p_law->CalculateMaterialResponseCauchy(parameters);
            const Vector calculated_stress = stress; // The vector is modified when finalizing
            p_law->FinalizeMaterialResponseCauchy(parameters);
            KRATOS_EXPECT_VECTOR_NEAR(strain, total_strain, 1.0e-16);

            // The material yields only if the initial strain is restrained
            double dissipation = 0.0;
            p_law->GetValue(PLASTIC_DISSIPATION, dissipation);
            if (free_expansion) {
                KRATOS_EXPECT_NEAR(norm_2(calculated_stress), 0.0, 1.0e-12);
                KRATOS_EXPECT_NEAR(dissipation, 0.0, 1.0e-16);
            } else {
                KRATOS_EXPECT_LT(calculated_stress[0], 0.0);
                KRATOS_EXPECT_GT(dissipation, 0.0);
            }
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(ThicknessIntegratedCompositeConstitutiveLawSurfaceStresses, KratosConstitutiveLawsWithStructuralElementsSuite)
{
    auto p_node = [](const std::size_t Id, const double X, const double Y) { return Kratos::make_intrusive<Node>(Id, X, Y, 0.0); };
    const Quadrilateral3D4<Node> geometry(p_node(1, 0.0, 0.0), p_node(2, 1.0, 0.0), p_node(3, 1.0, 1.0), p_node(4, 0.0, 1.0));
    const double thickness = 0.5;

    // One set of properties for each layer, the first one is isotropic
    Properties properties(0);
    properties.SetValue(THICKNESS, thickness);
    properties.SetValue(YOUNG_MODULUS, 100.0);
    properties.SetValue(POISSON_RATIO, 0.3);
    auto p_isotropic = Kratos::make_shared<Properties>(1);
    p_isotropic->SetValue(CONSTITUTIVE_LAW, KratosComponents<ConstitutiveLaw>::Get("LinearElasticPlaneStress2DLaw").Clone());
    p_isotropic->SetValue(YOUNG_MODULUS, 100.0);
    p_isotropic->SetValue(POISSON_RATIO, 0.3);
    auto p_stiff = Kratos::make_shared<Properties>(*p_isotropic);
    p_stiff->SetId(2);
    p_stiff->SetValue(YOUNG_MODULUS, 300.0);
    auto p_orthotropic = Kratos::make_shared<Properties>(3);
    Vector elastic_constants(6);
    elastic_constants[0] = 300.0;
    elastic_constants[1] = elastic_constants[2] = 100.0;
    elastic_constants[3] = elastic_constants[4] = elastic_constants[5] = 0.25;
    p_orthotropic->SetValue(CONSTITUTIVE_LAW, KratosComponents<ConstitutiveLaw>::Get("GenericAnisotropicPlaneStress2DLaw").Clone());
    p_orthotropic->SetValue(ORTHOTROPIC_ELASTIC_CONSTANTS, elastic_constants);
    p_orthotropic->SetValue(SHEAR_MODULUS_XY, 60.0);
    p_orthotropic->SetValue(SHEAR_MODULUS_YZ, 60.0);
    p_orthotropic->SetValue(SHEAR_MODULUS_XZ, 60.0);
    p_orthotropic->SetValue(EULER_ANGLES, ZeroVector(3));
    p_orthotropic->SetValue(ISOTROPIC_ANISOTROPIC_YIELD_RATIO, ScalarVector(6, 1.0));
    p_orthotropic->AddSubProperties(p_isotropic);

    Vector strain(8), stress(8), initial_strain(8);
    for (std::size_t i = 0; i < 8; ++i) {
        strain[i] = 1.0e-6 * std::sin(3.0 * i + 1.0);
        initial_strain[i] = 1.0e-6 * std::cos(2.0 * i + 1.0);
    }
    const Vector total_strain = strain;
    Matrix D(8, 8);
    const ProcessInfo process_info;

    // Forces, moments and stresses (top, middle and bottom) of a law, and the von Mises stress of each surface and the maximum one
    auto calculate = [&](ConstitutiveLaw& rLaw, const Properties& rProperties, std::vector<Matrix>& rStresses, std::vector<double>& rVonMises) {
        ConstitutiveLaw::Parameters parameters(geometry, rProperties, process_info);
        parameters.SetStrainVector(strain);
        parameters.SetStressVector(stress);
        parameters.SetConstitutiveMatrix(D);
        parameters.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
        parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
        rLaw.SetInitialState(Kratos::make_intrusive<InitialState>(initial_strain));
        rStresses.clear();
        rVonMises.clear();
        for (const auto* p_variable : {&SHELL_FORCE, &SHELL_MOMENT, &SHELL_STRESS_TOP_SURFACE, &SHELL_STRESS_MIDDLE_SURFACE, &SHELL_STRESS_BOTTOM_SURFACE}) {
            Matrix value;
            rLaw.CalculateValue(parameters, *p_variable, value);
            rStresses.push_back(value);
            KRATOS_EXPECT_VECTOR_NEAR(strain, total_strain, 1.0e-16);
        }
        for (const auto* p_variable : {&VON_MISES_STRESS_TOP_SURFACE, &VON_MISES_STRESS_MIDDLE_SURFACE, &VON_MISES_STRESS_BOTTOM_SURFACE, &VON_MISES_STRESS}) {
            double value;
            rLaw.CalculateValue(parameters, *p_variable, value);
            rVonMises.push_back(value);
        }
    };
    const double tolerance = 1.0e-11;

    // Equal isotropic layers are the same as the elastic shell law
    std::vector<Matrix> reference, stresses;
    std::vector<double> reference_von_mises, von_mises;
    auto p_elastic_law = KratosComponents<ConstitutiveLaw>::Get("ReissnerMindlinShellElasticConstitutiveLaw").Clone();
    calculate(*p_elastic_law, properties, reference, reference_von_mises);
    Properties layered_properties(4);
    layered_properties.SetValue(THICKNESS, thickness);
    layered_properties.AddSubProperties(p_isotropic);
    ThicknessIntegratedCompositeConstitutiveLaw isotropic_law({0.0}, {30.0}, {thickness});
    isotropic_law.InitializeMaterial(layered_properties, geometry, Vector(4));
    calculate(isotropic_law, layered_properties, stresses, von_mises);
    for (std::size_t i = 0; i < reference.size(); ++i) {
        KRATOS_EXPECT_MATRIX_NEAR(stresses[i], reference[i], tolerance);
    }
    KRATOS_EXPECT_VECTOR_NEAR(von_mises, reference_von_mises, tolerance);

    // The stresses are proportional to the Young modulus of the layer of each surface, for any order of the layers. The middle surface is between
    // both layers, so the upper one is considered
    layered_properties.AddSubProperties(p_stiff);
    for (const bool stiff_layer_on_top : {true, false}) {
        const double z = stiff_layer_on_top ? -0.25 * thickness : 0.25 * thickness;
        ThicknessIntegratedCompositeConstitutiveLaw law({z, -z}, {0.0, 30.0}, {0.5 * thickness, 0.5 * thickness});
        law.InitializeMaterial(layered_properties, geometry, Vector(4));
        calculate(law, layered_properties, stresses, von_mises);
        for (std::size_t i = 0; i < 3; ++i) {
            const double factor = ((i < 2) == stiff_layer_on_top) ? 3.0 : 1.0;
            const Matrix expected_stress = factor * reference[2 + i];
            KRATOS_EXPECT_MATRIX_NEAR(stresses[2 + i], expected_stress, tolerance);
            KRATOS_EXPECT_NEAR(von_mises[i], factor * reference_von_mises[i], tolerance);
        }
        KRATOS_EXPECT_NEAR(von_mises[3], std::max({von_mises[0], von_mises[1], von_mises[2]}), tolerance);
    }

    // The stresses of a rotated orthotropic layer are the ones of the resultants, in the axes of the shell
    Properties orthotropic_properties(5);
    orthotropic_properties.SetValue(THICKNESS, thickness);
    orthotropic_properties.AddSubProperties(p_orthotropic);
    ThicknessIntegratedCompositeConstitutiveLaw orthotropic_law({0.0}, {30.0}, {thickness});
    orthotropic_law.InitializeMaterial(orthotropic_properties, geometry, Vector(4));
    calculate(orthotropic_law, orthotropic_properties, stresses, von_mises);
    const Matrix expected_force = thickness * stresses[3];
    const Matrix expected_moment = std::pow(thickness, 2) / 12.0 * (stresses[2] - stresses[4]);
    KRATOS_EXPECT_MATRIX_NEAR(stresses[0], expected_force, tolerance);
    KRATOS_EXPECT_MATRIX_NEAR(stresses[1], expected_moment, tolerance);
}

KRATOS_TEST_CASE_IN_SUITE(ThicknessIntegratedConstitutiveLawsAverages, KratosConstitutiveLawsWithStructuralElementsSuite)
{
    auto p_node = [](const std::size_t Id, const double X, const double Y) { return Kratos::make_intrusive<Node>(Id, X, Y, 0.0); };
    const Quadrilateral3D4<Node> geometry(p_node(1, 0.0, 0.0), p_node(2, 1.0, 0.0), p_node(3, 1.0, 1.0), p_node(4, 0.0, 1.0));
    const double thickness = 0.1;
    const ProcessInfo process_info;

    // The layers have the same material, but different thicknesses and angles
    auto create_properties = [&](const std::string& rLawName) {
        auto p_properties = Kratos::make_shared<Properties>(0);
        p_properties->SetValue(THICKNESS, thickness);
        for (std::size_t i = 1; i < 3; ++i) {
            auto p_layer = Kratos::make_shared<Properties>(i);
            p_layer->SetValue(CONSTITUTIVE_LAW, KratosComponents<ConstitutiveLaw>::Get(rLawName).Clone());
            p_layer->SetValue(YOUNG_MODULUS, 1000.0);
            p_layer->SetValue(POISSON_RATIO, 0.3);
            p_layer->SetValue(YIELD_STRESS, 1.0);
            p_layer->SetValue(FRACTURE_ENERGY, 1.0e6);
            p_layer->SetValue(HARDENING_CURVE, 3); // Perfect plasticity
            p_properties->AddSubProperties(p_layer);
        }
        return p_properties;
    };
    const std::vector<ConstitutiveLaw::Pointer> laws{
        Kratos::make_shared<ThicknessIntegratedIsotropicConstitutiveLaw>(5),
        Kratos::make_shared<ThicknessIntegratedCompositeConstitutiveLaw>(std::vector<double>{-0.02, 0.03}, std::vector<double>{0.0, 30.0}, std::vector<double>{0.06, 0.04})};

    Vector strain(8), stress(8);
    Matrix D(8, 8);
    auto calculate = [&](ConstitutiveLaw& rLaw, const Properties& rProperties, auto Function) {
        ConstitutiveLaw::Parameters parameters(geometry, rProperties, process_info);
        parameters.SetStrainVector(strain);
        parameters.SetStressVector(stress);
        parameters.SetConstitutiveMatrix(D);
        parameters.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
        parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
        const Vector total_strain = strain;
        Function(rLaw, parameters);
        KRATOS_EXPECT_VECTOR_NEAR(strain, total_strain, 1.0e-16);
        KRATOS_EXPECT_EQ(stress.size(), 8);
        KRATOS_EXPECT_EQ(&parameters.GetMaterialProperties(), &rProperties);
    };

    // The strain energy is the work of the forces and moments, per unit of volume. The previous value of the output is not considered
    const auto p_elastic_properties = create_properties("LinearElasticPlaneStress2DLaw");
    const std::vector<double> membrane_strain{1.0e-3, -2.0e-4, 3.0e-4}, curvature{1.0e-2, 2.0e-3, -6.0e-3};
    for (const auto& rp_law : laws) {
        const auto p_law = rp_law->Clone();
        p_law->InitializeMaterial(*p_elastic_properties, geometry, Vector(4));
        for (const auto& [membrane, bending] : {std::pair{1.0, 0.0}, std::pair{0.0, 1.0}, std::pair{1.0, 1.0}}) {
            strain.clear();
            for (std::size_t i = 0; i < 3; ++i) {
                strain[i] = membrane * membrane_strain[i];
                strain[3 + i] = bending * curvature[i];
            }
            double energy = 7.0;
            calculate(*p_law, *p_elastic_properties, [&](auto& rLaw, auto& rParameters) { rLaw.CalculateValue(rParameters, STRAIN_ENERGY, energy); });
            calculate(*p_law, *p_elastic_properties, [&](auto& rLaw, auto& rParameters) { rLaw.CalculateMaterialResponseCauchy(rParameters); });
            KRATOS_EXPECT_GT(energy, 0.0);
            KRATOS_EXPECT_NEAR(energy, 0.5 * inner_prod(strain, stress) / thickness, 1.0e-14);
        }
    }

    // Yielding, the yield strain is 1.0e-3
    const auto p_plastic_properties = create_properties("SmallStrainIsotropicPlasticityPlaneStressVonMisesVonMises");
    for (const double bending : {0.0, 1.0}) {
        strain.clear();
        if (bending == 0.0) {
            strain[0] = 5.0e-3;
            strain[2] = 2.0e-3;
        } else {
            strain[3] = 0.1;
        }
        std::vector<Vector> plastic_strains;
        std::vector<double> equivalent_strains;
        for (const auto& rp_law : laws) {
            const auto p_law = rp_law->Clone();
            p_law->InitializeMaterial(*p_plastic_properties, geometry, Vector(4));
            calculate(*p_law, *p_plastic_properties, [&](auto& rLaw, auto& rParameters) {
                rLaw.InitializeMaterialResponseCauchy(rParameters);
                rLaw.CalculateMaterialResponseCauchy(rParameters);
                rLaw.FinalizeMaterialResponseCauchy(rParameters);
                stress.resize(8, false); // It is modified when finalizing
                D.resize(8, 8, false);
            });
            double uniaxial_stress = 0.0, equivalent_strain = 0.0;
            calculate(*p_law, *p_plastic_properties, [&](auto& rLaw, auto& rParameters) { rLaw.CalculateValue(rParameters, UNIAXIAL_STRESS, uniaxial_stress); });
            calculate(*p_law, *p_plastic_properties, [&](auto& rLaw, auto& rParameters) { rLaw.CalculateValue(rParameters, EQUIVALENT_PLASTIC_STRAIN, equivalent_strain); });
            if (bending == 0.0) {
                KRATOS_EXPECT_NEAR(uniaxial_stress, 1.0, 1.0e-4);
            }
            KRATOS_EXPECT_TRUE(std::isfinite(equivalent_strain));
            KRATOS_EXPECT_GT(equivalent_strain, 0.0);
            equivalent_strains.push_back(equivalent_strain);

            // The value does not depend on the previous one
            Vector plastic_strain = ScalarVector(3, 7.0), new_plastic_strain = ZeroVector(3);
            p_law->GetValue(PLASTIC_STRAIN_VECTOR, plastic_strain);
            p_law->GetValue(PLASTIC_STRAIN_VECTOR, new_plastic_strain);
            KRATOS_EXPECT_VECTOR_NEAR(plastic_strain, new_plastic_strain, 1.0e-16);
            plastic_strains.push_back(plastic_strain);
        }
        // In tension the state is uniform, so the angles of the layers have no influence
        if (bending == 0.0) {
            KRATOS_EXPECT_GT(plastic_strains[0][0], 1.0e-3);
            KRATOS_EXPECT_VECTOR_NEAR(plastic_strains[0], plastic_strains[1], 1.0e-8);
            KRATOS_EXPECT_NEAR(equivalent_strains[0], equivalent_strains[1], 1.0e-8);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(ThicknessIntegratedIsotropicConstitutiveLawNumberOfPoints, KratosConstitutiveLawsFastSuite)
{
    const ThicknessIntegratedIsotropicConstitutiveLaw law;
    for (const int number_of_points : {-1, 0, 1, 2, 4}) {
        Parameters settings;
        settings.AddInt("thickness_integration_points", number_of_points);
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(
            law.Create(settings),
            "\"thickness_integration_points\" is " + std::to_string(number_of_points) + ", but it must be an odd number equal to or greater than 3");
    }
    for (const int number_of_points : {3, 5, 7}) {
        Parameters settings;
        settings.AddInt("thickness_integration_points", number_of_points);
        const auto p_law = std::dynamic_pointer_cast<ThicknessIntegratedIsotropicConstitutiveLaw>(law.Create(settings));
        KRATOS_EXPECT_EQ(p_law->GetNumberOfThicknessIntegrationPoints(), static_cast<std::size_t>(number_of_points));
    }
}

KRATOS_TEST_CASE_IN_SUITE(ThicknessIntegratedCompositeConstitutiveLawVectorRotation, KratosConstitutiveLawsWithStructuralElementsSuite)
{
    auto p_node = [](const std::size_t Id, const double X, const double Y) { return Kratos::make_intrusive<Node>(Id, X, Y, 0.0); };
    const Quadrilateral3D4<Node> geometry(p_node(1, 0.0, 0.0), p_node(2, 1.0, 0.0), p_node(3, 1.0, 1.0), p_node(4, 0.0, 1.0));
    const double thickness = 0.1;
    const ProcessInfo process_info;

    Vector elastic_constants(6);
    elastic_constants[0] = 3000.0;
    elastic_constants[1] = elastic_constants[2] = 1000.0;
    elastic_constants[3] = elastic_constants[4] = elastic_constants[5] = 0.25;

    // Very small strains, so all the stress measures are equal
    Vector strain = ZeroVector(8), stress(8);
    strain[0] = 5.0e-8;
    strain[1] = -1.0e-8;
    strain[2] = 2.0e-8;
    const Vector membrane_strain = project(strain, range(0, 3));
    Matrix D(8, 8);

    // The value of a variable for two layers with the given angles, and the forces divided by the thickness
    auto calculate = [&](const std::string& rLawName, const std::vector<double>& rAngles, const Variable<Vector>& rVariable, Vector& rMeanStress) {
        Properties properties(0);
        properties.SetValue(THICKNESS, thickness);
        for (std::size_t i = 1; i < 3; ++i) {
            auto p_layer = Kratos::make_shared<Properties>(i);
            p_layer->SetValue(CONSTITUTIVE_LAW, KratosComponents<ConstitutiveLaw>::Get(rLawName).Clone());
            p_layer->SetValue(YOUNG_MODULUS, 1000.0);
            p_layer->SetValue(POISSON_RATIO, 0.3);
            p_layer->SetValue(YIELD_STRESS, 1.0);
            p_layer->SetValue(FRACTURE_ENERGY, 1.0e6);
            p_layer->SetValue(HARDENING_CURVE, 3); // Perfect plasticity
            p_layer->SetValue(KINEMATIC_HARDENING_TYPE, 0);
            p_layer->SetValue(KINEMATIC_PLASTICITY_PARAMETERS, ScalarVector(1, 100.0));
            p_layer->SetValue(ORTHOTROPIC_ELASTIC_CONSTANTS, elastic_constants);
            p_layer->SetValue(SHEAR_MODULUS_XY, 600.0);
            p_layer->SetValue(SHEAR_MODULUS_YZ, 600.0);
            p_layer->SetValue(SHEAR_MODULUS_XZ, 600.0);
            p_layer->SetValue(EULER_ANGLES, ZeroVector(3));
            p_layer->SetValue(ISOTROPIC_ANISOTROPIC_YIELD_RATIO, ScalarVector(6, 1.0));
            auto p_isotropic = Kratos::make_shared<Properties>(10 + i);
            p_isotropic->SetValue(CONSTITUTIVE_LAW, KratosComponents<ConstitutiveLaw>::Get("LinearElasticPlaneStress2DLaw").Clone());
            p_isotropic->SetValue(YOUNG_MODULUS, 1000.0);
            p_isotropic->SetValue(POISSON_RATIO, 0.3);
            p_layer->AddSubProperties(p_isotropic);
            properties.AddSubProperties(p_layer);
        }
        ThicknessIntegratedCompositeConstitutiveLaw law({-0.02, 0.03}, rAngles, {0.06, 0.04});
        law.InitializeMaterial(properties, geometry, Vector(4));

        ConstitutiveLaw::Parameters parameters(geometry, properties, process_info);
        parameters.SetStrainVector(strain);
        parameters.SetStressVector(stress);
        parameters.SetConstitutiveMatrix(D);
        parameters.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
        parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
        law.InitializeMaterialResponseCauchy(parameters);
        law.CalculateMaterialResponseCauchy(parameters);
        rMeanStress = project(stress, range(0, 3)) / thickness;
        law.FinalizeMaterialResponseCauchy(parameters);
        Vector value = ZeroVector(3);
        if (law.Has(rVariable)) {
            law.GetValue(rVariable, value);
        } else {
            law.CalculateValue(parameters, rVariable, value);
        }
        return value;
    };

    // The averages of the stresses and strains are the ones of the section
    Vector mean_stress;
    const std::vector<double> angles{30.0, -70.0};
    for (const std::string law_name : {"GenericAnisotropicPlaneStress2DLaw", "LinearElasticPlaneStress2DLaw"}) {
        for (const auto* p_variable : {&CAUCHY_STRESS_VECTOR, &KIRCHHOFF_STRESS_VECTOR, &PK2_STRESS_VECTOR}) {
            const Vector value = calculate(law_name, angles, *p_variable, mean_stress);
            KRATOS_EXPECT_GT(norm_2(mean_stress), 1.0e-5);
            KRATOS_EXPECT_VECTOR_NEAR(value, mean_stress, 1.0e-11);
        }
        KRATOS_EXPECT_VECTOR_NEAR(calculate(law_name, angles, GREEN_LAGRANGE_STRAIN_VECTOR, mean_stress), membrane_strain, 1.0e-16);
    }
    KRATOS_EXPECT_VECTOR_NEAR(calculate("LinearElasticPlaneStress2DLaw", angles, STRESSES, mean_stress), mean_stress, 1.0e-11);
    for (const auto* p_variable : {&STRAIN, &ALMANSI_STRAIN_VECTOR}) {
        KRATOS_EXPECT_VECTOR_NEAR(calculate("LinearElasticPlaneStress2DLaw", angles, *p_variable, mean_stress), membrane_strain, 1.0e-16);
    }

    // The internal variables, with yielding (the yield strain is 1.0e-3). They are the ones of the layer axes, rotated
    const double angle = 30.0;
    const double c = std::cos(angle * Globals::Pi / 180.0), s = std::sin(angle * Globals::Pi / 180.0);
    const Vector yielding_strain = 1.0e5 * strain;
    Vector layer_strain = ZeroVector(8);
    layer_strain[0] = c * c * yielding_strain[0] + s * s * yielding_strain[1] + c * s * yielding_strain[2];
    layer_strain[1] = s * s * yielding_strain[0] + c * c * yielding_strain[1] - c * s * yielding_strain[2];
    layer_strain[2] = 2.0 * c * s * (yielding_strain[1] - yielding_strain[0]) + (c * c - s * s) * yielding_strain[2];
    for (const auto* p_variable : {&BACK_STRESS_VECTOR, &PLASTIC_STRAIN_VECTOR}) {
        const std::string law_name = "SmallStrainKinematicPlasticityPlaneStressVonMisesVonMises";
        strain = layer_strain;
        const Vector layer_value = calculate(law_name, {0.0, 0.0}, *p_variable, mean_stress);
        KRATOS_EXPECT_GT(norm_2(layer_value), 1.0e-3);

        // The shear component of the strains is twice the one of the tensor
        const double factor = (*p_variable == PLASTIC_STRAIN_VECTOR) ? 2.0 : 1.0;
        const double shear = layer_value[2] / factor;
        Vector expected_value(3);
        expected_value[0] = c * c * layer_value[0] + s * s * layer_value[1] - 2.0 * c * s * shear;
        expected_value[1] = s * s * layer_value[0] + c * c * layer_value[1] + 2.0 * c * s * shear;
        expected_value[2] = factor * (c * s * (layer_value[0] - layer_value[1]) + (c * c - s * s) * shear);

        strain = yielding_strain;
        KRATOS_EXPECT_VECTOR_NEAR(calculate(law_name, {angle, angle}, *p_variable, mean_stress), expected_value, 1.0e-9 * norm_2(expected_value));
    }
}

} // namespace Kratos::Testing
