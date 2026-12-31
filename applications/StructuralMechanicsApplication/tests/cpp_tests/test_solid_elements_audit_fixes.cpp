// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//  Main authors:    Kratos Team
//

// System includes
#include <cmath>

// Project includes
#include "containers/model.h"
#include "includes/serializer.h"
#include "structural_mechanics_fast_suite.h"
#include "structural_mechanics_application_variables.h"
#include "custom_elements/solid_elements/total_lagrangian.h"
#include "custom_elements/solid_elements/small_displacement_bbar.h"
#include "custom_elements/solid_elements/total_lagrangian_q1p0_mixed_element.h"
#include "custom_elements/solid_elements/small_displacement_mixed_volumetric_strain_element.h"
#include "custom_elements/solid_elements/small_displacement_mixed_volumetric_strain_oss_element.h"
#include "custom_elements/solid_elements/total_lagrangian_mixed_volumetric_strain_element.h"
#include "custom_elements/solid_elements/axisym_total_lagrangian.h"
#include "custom_elements/solid_elements/solid_shell_element_sprism_3D6N.h"

namespace Kratos::Testing
{

KRATOS_TEST_CASE_IN_SUITE(AxisymTotalLagrangian_CalculateB_OffDiagonalCoupling, KratosStructuralMechanicsFastSuite)
{
    Model current_model;
    auto& r_model_part = current_model.CreateModelPart("ModelPart", 2);
    r_model_part.GetProcessInfo().SetValue(DOMAIN_SIZE, 2);
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);

    auto p_prop = r_model_part.CreateNewProperties(0);
    p_prop->SetValue(YOUNG_MODULUS, 1.0e6);
    p_prop->SetValue(POISSON_RATIO, 0.0);
    const auto& r_cl = KratosComponents<ConstitutiveLaw>::Get("LinearElasticAxisym2DLaw");
    p_prop->SetValue(CONSTITUTIVE_LAW, r_cl.Clone());

    auto p_n1 = r_model_part.CreateNewNode(1, 1.0, 0.0, 0.0);
    auto p_n2 = r_model_part.CreateNewNode(2, 2.0, 0.0, 0.0);
    auto p_n3 = r_model_part.CreateNewNode(3, 1.0, 1.0, 0.0);
    for (auto& r_node : r_model_part.Nodes()) {
        r_node.AddDof(DISPLACEMENT_X);
        r_node.AddDof(DISPLACEMENT_Y);
    }

    auto p_elem = r_model_part.CreateNewElement("AxisymTotalLagrangianElement2D3N", 1, {1, 2, 3}, p_prop);
    const auto& r_pi = r_model_part.GetProcessInfo();
    p_elem->Initialize(r_pi);

    // Pure shear-like radial gradient u_r = 0.2 * Z, u_z = 0 -> F(0,1) = 0.2, E_zz = 0.02
    // Verify strain energy gradient: d(Psi)/d(u_r3) = -RHS[4] via finite difference of STRAIN_ENERGY
    for (auto& r_node : r_model_part.Nodes()) {
        r_node.FastGetSolutionStepValue(DISPLACEMENT_X) = 0.2 * r_node.Y0();
        r_node.FastGetSolutionStepValue(DISPLACEMENT_Y) = 0.0;
        r_node.Coordinates() = r_node.GetInitialPosition() + r_node.FastGetSolutionStepValue(DISPLACEMENT);
    }

    Vector rhs;
    p_elem->CalculateRightHandSide(rhs, r_pi);

    std::vector<double> energy_0;
    p_elem->CalculateOnIntegrationPoints(STRAIN_ENERGY, energy_0, r_pi);
    // Element area = 0.5, 1 GP at centroid (original radius r = 4/3), weight = 2*pi*r*area
    const double weight = 2.0 * Globals::Pi * (4.0 / 3.0) * 0.5;
    const double eps = 1e-7;
    p_n3->FastGetSolutionStepValue(DISPLACEMENT_X) += eps;
    p_n3->Coordinates() = p_n3->GetInitialPosition() + p_n3->FastGetSolutionStepValue(DISPLACEMENT);
    std::vector<double> energy_pert;
    p_elem->CalculateOnIntegrationPoints(STRAIN_ENERGY, energy_pert, r_pi);

    const double fd_dPsi_du_r3 = weight * (energy_pert[0] - energy_0[0]) / eps;
    KRATOS_EXPECT_NEAR(-rhs[4], fd_dPsi_du_r3, 1.0);
}

KRATOS_TEST_CASE_IN_SUITE(SmallDisplacementBbar2D_VonMisesEquibiaxial, KratosStructuralMechanicsFastSuite)
{
    Model current_model;
    auto& r_model_part = current_model.CreateModelPart("ModelPart", 1);
    r_model_part.GetProcessInfo().SetValue(DOMAIN_SIZE, 2);
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);

    auto p_prop = r_model_part.CreateNewProperties(0);
    p_prop->SetValue(YOUNG_MODULUS, 1.0e6);
    p_prop->SetValue(POISSON_RATIO, 0.25);
    p_prop->SetValue(THICKNESS, 1.0);
    const auto& r_cl = KratosComponents<ConstitutiveLaw>::Get("LinearElasticAxisym2DLaw");
    p_prop->SetValue(CONSTITUTIVE_LAW, r_cl.Clone());

    r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_model_part.CreateNewNode(3, 1.0, 1.0, 0.0);
    r_model_part.CreateNewNode(4, 0.0, 1.0, 0.0);
    for (auto& r_node : r_model_part.Nodes()) {
        r_node.AddDof(DISPLACEMENT_X);
        r_node.AddDof(DISPLACEMENT_Y);
    }

    auto p_elem = r_model_part.CreateNewElement("SmallDisplacementBbarElement2D4N", 1, {1, 2, 3, 4}, p_prop);
    const auto& r_pi = r_model_part.GetProcessInfo();
    p_elem->Initialize(r_pi);

    // Equibiaxial strain: eps_xx = eps_yy = 1e-3 => sigma_xx = sigma_yy != 0
    const double eps = 1e-3;
    for (auto& r_node : r_model_part.Nodes()) {
        r_node.FastGetSolutionStepValue(DISPLACEMENT_X) = eps * r_node.X0();
        r_node.FastGetSolutionStepValue(DISPLACEMENT_Y) = eps * r_node.Y0();
    }

    std::vector<Vector> stresses;
    std::vector<double> vm_stresses;
    p_elem->CalculateOnIntegrationPoints(CAUCHY_STRESS_VECTOR, stresses, r_pi);
    p_elem->CalculateOnIntegrationPoints(VON_MISES_STRESS, vm_stresses, r_pi);

    KRATOS_EXPECT_EQ(vm_stresses.size(), 4);
    for (std::size_t gp = 0; gp < vm_stresses.size(); ++gp) {
        const double sxx = stresses[gp][0];
        const double syy = stresses[gp][1];
        const double sxy = stresses[gp][3];
        const double expected_vm = std::sqrt(sxx * sxx - sxx * syy + syy * syy + 3.0 * sxy * sxy);
        KRATOS_EXPECT_GT(expected_vm, 1.0);
        KRATOS_EXPECT_NEAR(vm_stresses[gp], expected_vm, 1e-6);
    }

    // Should short-circuit cleanly when constitutive law does not require finalize
    p_elem->FinalizeSolutionStep(r_pi);
}

KRATOS_TEST_CASE_IN_SUITE(SolidElements_InfoStrings, KratosStructuralMechanicsFastSuite)
{
    Model current_model;
    auto& r_model_part = current_model.CreateModelPart("ModelPart", 1);
    auto p_prop = r_model_part.CreateNewProperties(0);

    r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_model_part.CreateNewNode(3, 1.0, 1.0, 0.0);
    r_model_part.CreateNewNode(4, 0.0, 1.0, 0.0);

    auto p_tl = r_model_part.CreateNewElement("TotalLagrangianElement2D4N", 1, {1, 2, 3, 4}, p_prop);
    auto p_sd_mvse = r_model_part.CreateNewElement("SmallDisplacementMixedVolumetricStrainElement2D4N", 2, {1, 2, 3, 4}, p_prop);
    auto p_tl_mvse = r_model_part.CreateNewElement("TotalLagrangianMixedVolumetricStrainElement2D3N", 3, {1, 2, 3}, p_prop);

    KRATOS_EXPECT_NE(p_tl->Info().find("Total Lagrangian Solid Element #1"), std::string::npos);
    KRATOS_EXPECT_NE(p_sd_mvse->Info().find("Small Displacement Mixed Volumetric Strain Element #2"), std::string::npos);
    KRATOS_EXPECT_NE(p_tl_mvse->Info().find("Total Lagrangian Mixed Volumetric Strain Element #3"), std::string::npos);
}

KRATOS_TEST_CASE_IN_SUITE(TotalLagrangianQ1P0Mixed_2DAndAxisym, KratosStructuralMechanicsFastSuite)
{
    for (const std::string cl_name : {"LinearElasticPlaneStrain2DLaw", "LinearElasticAxisym2DLaw"}) {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("ModelPart", 2);
        r_model_part.GetProcessInfo().SetValue(DOMAIN_SIZE, 2);
        r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);

        auto p_prop = r_model_part.CreateNewProperties(0);
        p_prop->SetValue(YOUNG_MODULUS, 1.0e6);
        p_prop->SetValue(POISSON_RATIO, 0.45);
        p_prop->SetValue(THICKNESS, 1.0);
        const auto& r_cl = KratosComponents<ConstitutiveLaw>::Get(cl_name);
        p_prop->SetValue(CONSTITUTIVE_LAW, r_cl.Clone());

        r_model_part.CreateNewNode(1, 1.0, 0.0, 0.0);
        r_model_part.CreateNewNode(2, 2.0, 0.0, 0.0);
        r_model_part.CreateNewNode(3, 2.0, 1.0, 0.0);
        r_model_part.CreateNewNode(4, 1.0, 1.0, 0.0);
        for (auto& r_node : r_model_part.Nodes()) {
            r_node.AddDof(DISPLACEMENT_X);
            r_node.AddDof(DISPLACEMENT_Y);
        }

        auto p_elem = r_model_part.CreateNewElement("TotalLagrangianQ1P0MixedElement2D4N", 1, {1, 2, 3, 4}, p_prop);
        const auto& r_pi = r_model_part.GetProcessInfo();
        p_elem->Initialize(r_pi);

        for (auto& r_node : r_model_part.Nodes()) {
            r_node.FastGetSolutionStepValue(DISPLACEMENT_X) = 1e-3 * r_node.X0();
            r_node.FastGetSolutionStepValue(DISPLACEMENT_Y) = 0.5e-3 * r_node.Y0();
            r_node.Coordinates() = r_node.GetInitialPosition() + r_node.FastGetSolutionStepValue(DISPLACEMENT);
        }

        if (cl_name == "LinearElasticPlaneStrain2DLaw") {
            Matrix lhs;
            Vector rhs;
            p_elem->CalculateLocalSystem(lhs, rhs, r_pi);
            for (std::size_t i = 0; i < lhs.size1(); ++i) {
                KRATOS_EXPECT_TRUE(std::isfinite(rhs[i]));
                for (std::size_t j = 0; j < lhs.size2(); ++j) {
                    KRATOS_EXPECT_TRUE(std::isfinite(lhs(i, j)));
                }
            }
        } else {
            Vector rhs;
            p_elem->CalculateRightHandSide(rhs, r_pi);
            for (std::size_t i = 0; i < rhs.size(); ++i) {
                KRATOS_EXPECT_TRUE(std::isfinite(rhs[i]));
            }
        }
        p_elem->FinalizeNonLinearIteration(r_pi);
        KRATOS_EXPECT_TRUE(std::isfinite(p_elem->GetValue(PRESSURE)));

        // The pressure is minus the bulk modulus times the volume change
        const double hoop_stretch = cl_name == "LinearElasticAxisym2DLaw" ? 1.001 : 1.0;
        const double volume_change = 1.001 * 1.0005 * hoop_stretch - 1.0;
        const double bulk_modulus = 1.0e6 / (3.0 * (1.0 - 2.0 * 0.45));
        KRATOS_EXPECT_RELATIVE_NEAR(p_elem->GetValue(PRESSURE), -bulk_modulus * volume_change, 1.0e-8);
    }
}

// The stiffness matrix of the Q1P0 element must be the derivative of the residual, for any value of the stored pressure
KRATOS_TEST_CASE_IN_SUITE(TotalLagrangianQ1P0MixedStiffnessMatrix, KratosStructuralMechanicsFastSuite)
{
    const std::vector<std::pair<std::string, std::string>> elements_and_laws{{"TotalLagrangianQ1P0MixedElement2D4N", "LinearElasticPlaneStrain2DLaw"}, {"TotalLagrangianQ1P0MixedElement2D4N", "LinearElasticAxisym2DLaw"}, {"TotalLagrangianQ1P0MixedElement3D8N", "LinearElastic3DLaw"}};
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

// The stiffness matrix must be the derivative of the internal forces
KRATOS_TEST_CASE_IN_SUITE(AxisymLagrangianElementsStiffnessMatrix, KratosStructuralMechanicsFastSuite)
{
    for (const std::string element_name : {"AxisymTotalLagrangianElement2D4N", "AxisymUpdatedLagrangianElement2D4N"}) {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("ModelPart", 2);
        r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
        r_model_part.AddNodalSolutionStepVariable(VOLUME_ACCELERATION);

        auto p_prop = r_model_part.CreateNewProperties(0);
        p_prop->SetValue(YOUNG_MODULUS, 1.0e6);
        p_prop->SetValue(POISSON_RATIO, 0.3);
        p_prop->SetValue(CONSTITUTIVE_LAW, KratosComponents<ConstitutiveLaw>::Get("LinearElasticAxisym2DLaw").Clone());

        r_model_part.CreateNewNode(1, 1.0, 0.0, 0.0);
        r_model_part.CreateNewNode(2, 2.1, 0.1, 0.0);
        r_model_part.CreateNewNode(3, 2.0, 1.0, 0.0);
        r_model_part.CreateNewNode(4, 0.9, 1.2, 0.0);

        const auto& r_pi = r_model_part.GetProcessInfo();
        auto p_elem = r_model_part.CreateNewElement(element_name, 1, {1, 2, 3, 4}, p_prop);
        p_elem->Initialize(r_pi);

        Vector displacements(8);
        const std::vector<double> values{0.01, 0.02, -0.013, 0.017, 0.021, -0.008, -0.004, 0.012};
        std::copy(values.begin(), values.end(), displacements.begin());

        auto set_displacements = [&r_model_part](const Vector& rDisplacements) {
            for (auto& r_node : r_model_part.Nodes()) {
                auto& r_displacement = r_node.FastGetSolutionStepValue(DISPLACEMENT);
                r_displacement[0] = rDisplacements[2 * (r_node.Id() - 1)];
                r_displacement[1] = rDisplacements[2 * (r_node.Id() - 1) + 1];
                noalias(r_node.Coordinates()) = r_node.GetInitialPosition() + r_displacement;
            }
        };

        Matrix lhs;
        Vector rhs;
        set_displacements(displacements);
        p_elem->CalculateLocalSystem(lhs, rhs, r_pi);

        const double perturbation = 1.0e-6;
        Matrix numerical_lhs(8, 8);
        for (std::size_t j = 0; j < 8; ++j) {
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

// Both formulations are equivalent, so they must give the same forces and stiffness matrix, also with large rotations
KRATOS_TEST_CASE_IN_SUITE(UpdatedLagrangianElementsEquivalentToTotalLagrangian, KratosStructuralMechanicsFastSuite)
{
    struct TestCase {
        std::string Prefix;
        std::string Suffix;
        std::string LawName;
        bool Rotate;
    };
    const std::vector<TestCase> test_cases{
        {"", "Element3D8N", "LinearElastic3DLaw", true},
        {"", "Element2D4N", "LinearElasticPlaneStrain2DLaw", true},
        {"", "Element2D4N", "LinearElasticPlaneStress2DLaw", true},
        {"Axisym", "Element2D4N", "LinearElasticAxisym2DLaw", false}};

    const std::vector<std::vector<double>> positions{
        {1.0, 0.0, 0.0}, {2.1, 0.1, 0.0}, {2.0, 1.0, 0.1}, {0.9, 1.2, 0.0},
        {1.1, 0.0, 1.0}, {2.0, 0.0, 1.1}, {2.0, 1.1, 1.0}, {1.0, 1.0, 0.9}};

    for (const auto& r_case : test_cases) {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("ModelPart", 2);
        r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
        r_model_part.AddNodalSolutionStepVariable(VOLUME_ACCELERATION);

        auto p_prop = r_model_part.CreateNewProperties(0);
        p_prop->SetValue(YOUNG_MODULUS, 1.0e6);
        p_prop->SetValue(POISSON_RATIO, 0.3);
        p_prop->SetValue(THICKNESS, 0.5);
        p_prop->SetValue(CONSTITUTIVE_LAW, KratosComponents<ConstitutiveLaw>::Get(r_case.LawName).Clone());

        const std::size_t dimension = r_case.Suffix == "Element3D8N" ? 3 : 2;
        std::vector<ModelPart::IndexType> ids;
        for (std::size_t i = 0; i < (dimension == 3 ? 8 : 4); ++i) {
            ids.push_back(i + 1);
            r_model_part.CreateNewNode(i + 1, positions[i][0], positions[i][1], dimension == 3 ? positions[i][2] : 0.0);
        }

        const auto& r_pi = r_model_part.GetProcessInfo();
        auto p_total = r_model_part.CreateNewElement(r_case.Prefix + "TotalLagrangian" + r_case.Suffix, 1, ids, p_prop);
        auto p_updated = r_model_part.CreateNewElement(r_case.Prefix + "UpdatedLagrangian" + r_case.Suffix, 2, ids, p_prop);
        p_total->Initialize(r_pi);
        p_updated->Initialize(r_pi);

        for (const bool rotate : {false, true}) {
            if (rotate && !r_case.Rotate) continue;

            for (auto& r_node : r_model_part.Nodes()) {
                array_1d<double, 3> position = r_node.GetInitialPosition();
                for (std::size_t d = 0; d < dimension; ++d) {
                    position[d] += 0.03 * std::sin(1.0 + 2.3 * (dimension * r_node.Id() + d));
                }
                if (rotate) { // 90 degrees
                    position = array_1d<double, 3>{-position[1], position[0], position[2]};
                }
                noalias(r_node.Coordinates()) = position;
                noalias(r_node.FastGetSolutionStepValue(DISPLACEMENT)) = position - r_node.GetInitialPosition();
            }

            Matrix total_lhs, updated_lhs;
            Vector total_rhs, updated_rhs;
            p_total->CalculateLocalSystem(total_lhs, total_rhs, r_pi);
            p_updated->CalculateLocalSystem(updated_lhs, updated_rhs, r_pi);
            KRATOS_EXPECT_GT(norm_2(total_rhs), 1.0);
            KRATOS_EXPECT_LT(norm_2(updated_rhs - total_rhs), 1.0e-9 * norm_2(total_rhs));
            KRATOS_EXPECT_LT(norm_frobenius(updated_lhs - total_lhs), 1.0e-9 * norm_frobenius(total_lhs));
        }
    }
}

// The forces must not depend on the number of steps used to reach the displacement
KRATOS_TEST_CASE_IN_SUITE(AxisymTotalLagrangianElementForces, KratosStructuralMechanicsFastSuite)
{
    Model current_model;
    auto& r_model_part = current_model.CreateModelPart("ModelPart", 2);
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.AddNodalSolutionStepVariable(VOLUME_ACCELERATION);

    auto p_prop = r_model_part.CreateNewProperties(0);
    p_prop->SetValue(YOUNG_MODULUS, 1.0e6);
    p_prop->SetValue(POISSON_RATIO, 0.3);
    p_prop->SetValue(CONSTITUTIVE_LAW, KratosComponents<ConstitutiveLaw>::Get("LinearElasticAxisym2DLaw").Clone());

    r_model_part.CreateNewNode(1, 1.0, 0.0, 0.0);
    r_model_part.CreateNewNode(2, 2.1, 0.1, 0.0);
    r_model_part.CreateNewNode(3, 2.0, 1.0, 0.0);
    r_model_part.CreateNewNode(4, 0.9, 1.2, 0.0);

    const auto& r_pi = r_model_part.GetProcessInfo();
    auto p_elem = r_model_part.CreateNewElement("AxisymTotalLagrangianElement2D4N", 1, {1, 2, 3, 4}, p_prop);
    p_elem->Initialize(r_pi);

    const std::vector<double> displacements{0.01, 0.02, -0.013, 0.017, 0.021, -0.008, -0.004, 0.012};
    // Calculated outside of Kratos, integrating the virtual work in the original configuration
    const std::vector<double> reference_rhs{-76432.50826, -83723.99459, 134747.6798, -143242.9997, -46807.5702, 158160.6666, 27064.77923, 68806.32767};

    for (const std::size_t number_of_steps : {1, 2}) {
        for (auto& r_node : r_model_part.Nodes()) {
            noalias(r_node.FastGetSolutionStepValue(DISPLACEMENT)) = ZeroVector(3);
        }
        for (std::size_t step = 1; step <= number_of_steps; ++step) {
            r_model_part.CloneTimeStep(r_pi[TIME] + 1.0);
            for (auto& r_node : r_model_part.Nodes()) {
                auto& r_displacement = r_node.FastGetSolutionStepValue(DISPLACEMENT);
                r_displacement[0] = displacements[2 * (r_node.Id() - 1)] * step / number_of_steps;
                r_displacement[1] = displacements[2 * (r_node.Id() - 1) + 1] * step / number_of_steps;
                noalias(r_node.Coordinates()) = r_node.GetInitialPosition() + r_displacement;
            }
        }

        Vector rhs;
        p_elem->CalculateRightHandSide(rhs, r_pi);
        KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(rhs, reference_rhs, 1.0e-8);
    }
}

// The shape sensitivities must be the derivatives of the residual with respect to the original coordinates
KRATOS_TEST_CASE_IN_SUITE(TotalLagrangianShapeSensitivities, KratosStructuralMechanicsFastSuite)
{
    const std::vector<std::tuple<std::string, std::string, double>> cases{
        {"TotalLagrangianElement2D4N", "LinearElasticPlaneStrain2DLaw", 1.0},
        {"TotalLagrangianElement2D4N", "LinearElasticPlaneStrain2DLaw", 2.0},
        {"AxisymTotalLagrangianElement2D4N", "LinearElasticAxisym2DLaw", 1.0},
        {"AxisymTotalLagrangianElement2D4N", "LinearElasticAxisym2DLaw", 2.0}};
    for (const auto& [element_name, law_name, thickness] : cases) {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("ModelPart", 2);
        r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
        r_model_part.AddNodalSolutionStepVariable(ACCELERATION);
        r_model_part.AddNodalSolutionStepVariable(VOLUME_ACCELERATION);

        auto p_prop = r_model_part.CreateNewProperties(0);
        p_prop->SetValue(YOUNG_MODULUS, 1.0e6);
        p_prop->SetValue(POISSON_RATIO, 0.3);
        p_prop->SetValue(DENSITY, 1000.0);
        p_prop->SetValue(THICKNESS, thickness);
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

KRATOS_TEST_CASE_IN_SUITE(MVSE_And_OSS_SubscaleOutputsAndCopy, KratosStructuralMechanicsFastSuite)
{
    for (const char* const elem_name : {
            "SmallDisplacementMixedVolumetricStrainElement2D4N",
            "SmallDisplacementMixedVolumetricStrainOssElement2D4N"}) {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("ModelPart", 1);
        r_model_part.GetProcessInfo().SetValue(DOMAIN_SIZE, 2);
        r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
        r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT_PROJECTION);
        r_model_part.AddNodalSolutionStepVariable(VOLUMETRIC_STRAIN);
        r_model_part.AddNodalSolutionStepVariable(VOLUMETRIC_STRAIN_PROJECTION);

        auto p_prop = r_model_part.CreateNewProperties(0);
        p_prop->SetValue(YOUNG_MODULUS, 1.0e6);
        p_prop->SetValue(POISSON_RATIO, 0.3);
        p_prop->SetValue(THICKNESS, 1.0);
        const auto& r_cl = KratosComponents<ConstitutiveLaw>::Get("LinearElasticPlaneStrain2DLaw");
        p_prop->SetValue(CONSTITUTIVE_LAW, r_cl.Clone());

        r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
        r_model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
        r_model_part.CreateNewNode(3, 1.0, 1.0, 0.0);
        r_model_part.CreateNewNode(4, 0.0, 1.0, 0.0);
        for (auto& r_node : r_model_part.Nodes()) {
            r_node.AddDof(DISPLACEMENT_X);
            r_node.AddDof(DISPLACEMENT_Y);
            r_node.AddDof(VOLUMETRIC_STRAIN);
            r_node.FastGetSolutionStepValue(DISPLACEMENT_X) = 1e-3 * r_node.X0();
            r_node.FastGetSolutionStepValue(VOLUMETRIC_STRAIN) = 1e-3 * (r_node.X0() + r_node.Y0());
        }

        auto p_elem = r_model_part.CreateNewElement(elem_name, 1, {1, 2, 3, 4}, p_prop);
        const auto& r_pi = r_model_part.GetProcessInfo();
        p_elem->Initialize(r_pi);

        // Pass empty output containers to verify resize does not skip computation (item 5.5)
        std::vector<double> vol_subscale;
        p_elem->CalculateOnIntegrationPoints(VOLUMETRIC_STRAIN_SUBSCALE, vol_subscale, r_pi);
        KRATOS_EXPECT_EQ(vol_subscale.size(), 4);
        for (double v : vol_subscale) {
            KRATOS_EXPECT_TRUE(std::isfinite(v));
        }

        std::vector<array_1d<double, 3>> disp_subscale;
        p_elem->CalculateOnIntegrationPoints(DISPLACEMENT_SUBSCALE, disp_subscale, r_pi);
        KRATOS_EXPECT_EQ(disp_subscale.size(), 4);
        // Non-zero grad(VOLUMETRIC_STRAIN) in static mode must produce non-zero DISPLACEMENT_SUBSCALE (item 5.7)
        KRATOS_EXPECT_GT(norm_2(disp_subscale[0]), 0.0);
    }

    // Verify MVSE serialization round-trip (item 5.8) and copy constructor (item 5.9)
    Model current_model;
    auto& r_model_part = current_model.CreateModelPart("ModelPart", 1);
    r_model_part.GetProcessInfo().SetValue(DOMAIN_SIZE, 2);
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.AddNodalSolutionStepVariable(VOLUMETRIC_STRAIN);

    auto p_prop = r_model_part.CreateNewProperties(0);
    p_prop->SetValue(YOUNG_MODULUS, 1.0e6);
    p_prop->SetValue(POISSON_RATIO, 0.3);
    const auto& r_cl = KratosComponents<ConstitutiveLaw>::Get("LinearElasticPlaneStrain2DLaw");
    p_prop->SetValue(CONSTITUTIVE_LAW, r_cl.Clone());

    r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_model_part.CreateNewNode(3, 1.0, 1.0, 0.0);
    r_model_part.CreateNewNode(4, 0.0, 1.0, 0.0);

    auto p_elem = r_model_part.CreateNewElement("SmallDisplacementMixedVolumetricStrainElement2D4N", 1, {1, 2, 3, 4}, p_prop);
    p_elem->Initialize(r_model_part.GetProcessInfo());

    const auto& r_mvse = dynamic_cast<const SmallDisplacementMixedVolumetricStrainElement&>(*p_elem);
    SmallDisplacementMixedVolumetricStrainElement copied(r_mvse);
    std::vector<array_1d<double, 3>> disp_subscale_copy;
    copied.CalculateOnIntegrationPoints(DISPLACEMENT_SUBSCALE, disp_subscale_copy, r_model_part.GetProcessInfo());
    KRATOS_EXPECT_EQ(disp_subscale_copy.size(), 4);

    StreamSerializer serializer;
    serializer.save("elem", p_elem);
    Element::Pointer p_loaded;
    serializer.load("elem", p_loaded);
    KRATOS_EXPECT_EQ(p_loaded->GetIntegrationMethod(), p_elem->GetIntegrationMethod());
}

KRATOS_TEST_CASE_IN_SUITE(Sprism3D6N_CloneAssignAndRestartSerialization, KratosStructuralMechanicsFastSuite)
{
    Model current_model;
    auto& r_model_part = current_model.CreateModelPart("ModelPart", 1);
    r_model_part.GetProcessInfo().SetValue(DOMAIN_SIZE, 3);
    r_model_part.GetProcessInfo().SetValue(IS_RESTARTED, false);
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);

    auto p_prop = r_model_part.CreateNewProperties(0);
    p_prop->SetValue(YOUNG_MODULUS, 1.0e6);
    p_prop->SetValue(POISSON_RATIO, 0.3);
    p_prop->SetValue(INTEGRATION_ORDER, 2);
    p_prop->SetValue(CONSIDER_IMPLICIT_EAS_SPRISM_ELEMENT, false);
    p_prop->SetValue(CONSIDER_TOTAL_LAGRANGIAN_SPRISM_ELEMENT, false);
    const auto& r_cl = KratosComponents<ConstitutiveLaw>::Get("LinearElastic3DLaw");
    p_prop->SetValue(CONSTITUTIVE_LAW, r_cl.Clone());

    auto p_n1 = r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto p_n2 = r_model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    auto p_n3 = r_model_part.CreateNewNode(3, 0.0, 1.0, 0.0);
    auto p_n4 = r_model_part.CreateNewNode(4, 0.0, 0.0, 0.1);
    auto p_n5 = r_model_part.CreateNewNode(5, 1.0, 0.0, 0.1);
    auto p_n6 = r_model_part.CreateNewNode(6, 0.0, 1.0, 0.1);

    auto p_elem = r_model_part.CreateNewElement("SolidShellElementSprism3D6N", 1, {1, 2, 3, 4, 5, 6}, p_prop);
    p_elem->Initialize(r_model_part.GetProcessInfo());
    const auto expected_method = p_elem->GetIntegrationMethod();
    KRATOS_EXPECT_EQ(static_cast<int>(expected_method), 2);

    // Clone must preserve integration order (item 5.11)
    auto p_cloned = p_elem->Clone(2, p_elem->GetGeometry().Points());
    KRATOS_EXPECT_EQ(p_cloned->GetIntegrationMethod(), expected_method);

    // operator= onto freshly constructed element must not crash and must preserve integration order (item 5.12)
    const auto& r_sprism = dynamic_cast<const SolidShellElementSprism3D6N&>(*p_elem);
    SolidShellElementSprism3D6N assigned(3, p_elem->pGetGeometry(), p_prop);
    assigned = r_sprism;
    KRATOS_EXPECT_EQ(assigned.GetIntegrationMethod(), expected_method);

    // Serialization + restart Initialize must preserve integration order (item 5.4)
    StreamSerializer serializer;
    serializer.save("sprism", p_elem);
    Element::Pointer p_restarted;
    serializer.load("sprism", p_restarted);
    r_model_part.GetProcessInfo().SetValue(IS_RESTARTED, true);
    p_restarted->Initialize(r_model_part.GetProcessInfo());
    KRATOS_EXPECT_EQ(p_restarted->GetIntegrationMethod(), expected_method);
}

} // namespace Kratos::Testing
