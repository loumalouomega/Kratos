// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

// System includes
#include <cmath>
#include <functional>
#include <string>
#include <vector>

// Project includes
#include "containers/model.h"
#include "includes/initial_state.h"
#include "structural_mechanics_fast_suite.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos::Testing
{

namespace
{
    using DisplacementFunctionType = std::function<array_1d<double, 3>(const Node&)>;

    const std::vector<std::string> AxisymmetricElementFamilies = {"AxisymSmallDisplacementElement", "AxisymTotalLagrangianElement", "AxisymUpdatedLagrangianElement"};

    /// Creates a model part (buffer of 2) with a single axisymmetric element, defined by the given coordinates
    Element::Pointer CreateAxisymmetricElement(
        ModelPart& rModelPart,
        const std::string& rElementFamily,
        const std::vector<array_1d<double, 2>>& rCoordinates,
        Properties::Pointer pProperties
        )
    {
        rModelPart.GetProcessInfo().SetValue(DOMAIN_SIZE, 2);
        rModelPart.AddNodalSolutionStepVariable(DISPLACEMENT);

        std::vector<ModelPart::IndexType> node_ids;
        for (const auto& r_coordinates : rCoordinates) {
            node_ids.push_back(node_ids.size() + 1);
            auto p_node = rModelPart.CreateNewNode(node_ids.back(), r_coordinates[0], r_coordinates[1], 0.0);
            p_node->AddDof(DISPLACEMENT_X);
            p_node->AddDof(DISPLACEMENT_Y);
            p_node->AddDof(DISPLACEMENT_Z);
        }

        auto p_element = rModelPart.CreateNewElement(rElementFamily + "2D" + std::to_string(rCoordinates.size()) + "N", 1, node_ids, pProperties);
        p_element->Initialize(rModelPart.GetProcessInfo());
        return p_element;
    }

    Properties::Pointer CreateAxisymmetricProperties(
        ModelPart& rModelPart,
        const double YoungModulus = 1.0e3,
        const double PoissonRatio = 0.3
        )
    {
        auto p_properties = rModelPart.CreateNewProperties(0);
        p_properties->SetValue(YOUNG_MODULUS, YoungModulus);
        p_properties->SetValue(POISSON_RATIO, PoissonRatio);
        p_properties->SetValue(CONSTITUTIVE_LAW, KratosComponents<ConstitutiveLaw>::Get("LinearElasticAxisym2DLaw").Clone());
        return p_properties;
    }

    /// Imposes the displacement and moves the mesh, as the solution strategies do
    void MoveAxisymmetricMesh(
        ModelPart& rModelPart,
        const DisplacementFunctionType& rDisplacement
        )
    {
        for (auto& r_node : rModelPart.Nodes()) {
            noalias(r_node.FastGetSolutionStepValue(DISPLACEMENT)) = rDisplacement(r_node);
            noalias(r_node.Coordinates()) = r_node.GetInitialPosition() + r_node.FastGetSolutionStepValue(DISPLACEMENT);
        }
    }

    /// Solves a complete step with the displacement imposed
    void SolveAxisymmetricStep(
        ModelPart& rModelPart,
        const double Time,
        const DisplacementFunctionType& rDisplacement
        )
    {
        rModelPart.CloneTimeStep(Time);
        const auto& r_process_info = rModelPart.GetProcessInfo();
        auto& r_element = rModelPart.GetElement(1);
        r_element.InitializeSolutionStep(r_process_info);
        MoveAxisymmetricMesh(rModelPart, rDisplacement);
        r_element.FinalizeSolutionStep(r_process_info);
    }

    array_1d<double, 3> LargeAxisymmetricDisplacement(const Node& rNode, const double Factor)
    {
        array_1d<double, 3> displacement = ZeroVector(3);
        displacement[0] = Factor * (0.10 * rNode.X0() + 0.05 * rNode.Y0() + 0.02 * rNode.X0() * rNode.Y0());
        displacement[1] = Factor * (0.03 * rNode.X0() - 0.08 * rNode.Y0());
        return displacement;
    }

    std::vector<array_1d<double, 2>> AxisymmetricCoordinates(const std::vector<std::pair<double, double>>& rPoints)
    {
        std::vector<array_1d<double, 2>> coordinates;
        for (const auto& r_point : rPoints) {
            array_1d<double, 2> aux;
            aux[0] = r_point.first;
            aux[1] = r_point.second;
            coordinates.push_back(aux);
        }
        return coordinates;
    }

    const std::vector<std::pair<double, double>> AxisymmetricTriangle = {{1.0, 0.0}, {3.0, 0.0}, {1.0, 2.0}};
    const std::vector<std::pair<double, double>> AxisymmetricDistortedQuadrilateral = {{1.0, 0.0}, {2.2, 0.1}, {2.0, 1.3}, {0.9, 1.0}};
    const std::vector<std::pair<double, double>> AxisymmetricRectangle = {{1.0, 0.0}, {3.0, 0.0}, {3.0, 2.0}, {1.0, 2.0}};
    const std::vector<std::pair<double, double>> AxisymmetricQuadraticRectangle = {{1.0, 0.0}, {3.0, 0.0}, {3.0, 2.0}, {1.0, 2.0}, {2.0, 0.0}, {3.0, 1.0}, {2.0, 2.0}, {1.0, 1.0}};
}

/// The tangent of the total lagrangian element must be the derivative of its residual
KRATOS_TEST_CASE_IN_SUITE(AxisymTotalLagrangianConsistentTangent, KratosStructuralMechanicsFastSuite)
{
    Model current_model;
    auto& r_model_part = current_model.CreateModelPart("ModelPart", 2);
    auto p_element = CreateAxisymmetricElement(r_model_part, "AxisymTotalLagrangianElement", AxisymmetricCoordinates(AxisymmetricDistortedQuadrilateral), CreateAxisymmetricProperties(r_model_part));
    const auto& r_process_info = r_model_part.GetProcessInfo();

    MoveAxisymmetricMesh(r_model_part, [](const Node& rNode) {return LargeAxisymmetricDisplacement(rNode, 1.0);});

    Matrix lhs;
    Vector rhs;
    p_element->CalculateLocalSystem(lhs, rhs, r_process_info);

    const double perturbation = 1.0e-6;
    const double tolerance = 1.0e-6 * norm_frobenius(lhs);
    Vector rhs_plus, rhs_minus;
    for (std::size_t j = 0; j < lhs.size2(); ++j) {
        auto& r_node = p_element->GetGeometry()[j / 2];
        const auto perturb = [&r_node, j](const double Value) {
            r_node.FastGetSolutionStepValue(DISPLACEMENT)[j % 2] += Value;
            r_node.Coordinates()[j % 2] += Value;
        };
        perturb(perturbation);
        p_element->CalculateRightHandSide(rhs_plus, r_process_info);
        perturb(-2.0 * perturbation);
        p_element->CalculateRightHandSide(rhs_minus, r_process_info);
        perturb(perturbation);
        for (std::size_t i = 0; i < lhs.size1(); ++i) {
            KRATOS_EXPECT_NEAR(lhs(i, j), -(rhs_plus[i] - rhs_minus[i]) / (2.0 * perturbation), tolerance);
        }
    }
}

/// With a null stiffness and a prescribed stress only the geometric stiffness remains
KRATOS_TEST_CASE_IN_SUITE(AxisymmetricGeometricStiffness, KratosStructuralMechanicsFastSuite)
{
    for (const std::string element_family : {"AxisymTotalLagrangianElement", "AxisymUpdatedLagrangianElement"}) {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("ModelPart", 2);
        auto p_element = CreateAxisymmetricElement(r_model_part, element_family, AxisymmetricCoordinates(AxisymmetricTriangle), CreateAxisymmetricProperties(r_model_part, 0.0, 0.0));
        const auto& r_process_info = r_model_part.GetProcessInfo();

        Vector stress(4);
        stress[0] = 10.0; stress[1] = 20.0; stress[2] = 30.0; stress[3] = 5.0;
        std::vector<ConstitutiveLaw::Pointer> constitutive_laws;
        p_element->CalculateOnIntegrationPoints(CONSTITUTIVE_LAW, constitutive_laws, r_process_info);
        KRATOS_EXPECT_EQ(constitutive_laws.size(), 1);
        constitutive_laws[0]->SetInitialState(Kratos::make_intrusive<InitialState>(stress, InitialState::InitialImposingType::STRESS_ONLY));

        // A radial translation, that only modifies the radius. The gradients and the area remain constant
        const double radial_displacement = 0.5;
        r_model_part.CloneTimeStep(1.0);
        MoveAxisymmetricMesh(r_model_part, [radial_displacement](const Node& rNode) {
            array_1d<double, 3> displacement = ZeroVector(3);
            displacement[0] = radial_displacement;
            return displacement;
        });

        Matrix lhs;
        p_element->CalculateLeftHandSide(lhs, r_process_info);

        const double radius = 5.0/3.0 + (element_family == "AxisymUpdatedLagrangianElement" ? radial_displacement : 0.0);
        const double weight = 2.0 * Globals::Pi * radius * 2.0;
        const double DN_DX[3][2] = {{-0.5, -0.5}, {0.5, 0.0}, {0.0, 0.5}};
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                const double in_plane = weight * (DN_DX[i][0] * (stress[0] * DN_DX[j][0] + stress[3] * DN_DX[j][1]) + DN_DX[i][1] * (stress[3] * DN_DX[j][0] + stress[1] * DN_DX[j][1]));
                const double hoop = weight * stress[2] / (9.0 * radius * radius);
                KRATOS_EXPECT_NEAR(lhs(2 * i, 2 * j), in_plane + hoop, 1.0e-8);
                KRATOS_EXPECT_NEAR(lhs(2 * i + 1, 2 * j + 1), in_plane, 1.0e-8);
                KRATOS_EXPECT_NEAR(lhs(2 * i, 2 * j + 1), 0.0, 1.0e-8);
                KRATOS_EXPECT_NEAR(lhs(2 * i + 1, 2 * j), 0.0, 1.0e-8);
            }
        }
    }
}

/// The deformation gradient must be the total one, also after several steps
KRATOS_TEST_CASE_IN_SUITE(AxisymmetricDeformationGradientSeveralSteps, KratosStructuralMechanicsFastSuite)
{
    for (const std::string element_family : {"AxisymTotalLagrangianElement", "AxisymUpdatedLagrangianElement"}) {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("ModelPart", 2);
        auto p_element = CreateAxisymmetricElement(r_model_part, element_family, AxisymmetricCoordinates(AxisymmetricTriangle), CreateAxisymmetricProperties(r_model_part));

        // A linear displacement field, then the deformation gradient is constant in the plane
        const auto displacement = [](const Node& rNode, const double Factor) {
            array_1d<double, 3> displacement = ZeroVector(3);
            displacement[0] = Factor * (0.10 * rNode.X0() + 0.05 * rNode.Y0() + 0.1);
            displacement[1] = Factor * (0.03 * rNode.X0() - 0.08 * rNode.Y0());
            return displacement;
        };
        SolveAxisymmetricStep(r_model_part, 1.0, [&displacement](const Node& rNode) {return displacement(rNode, 1.0);});
        SolveAxisymmetricStep(r_model_part, 2.0, [&displacement](const Node& rNode) {return displacement(rNode, 2.0);});

        std::vector<Matrix> deformation_gradient;
        if (element_family == "AxisymUpdatedLagrangianElement") {
            p_element->CalculateOnIntegrationPoints(REFERENCE_DEFORMATION_GRADIENT, deformation_gradient, r_model_part.GetProcessInfo());
        } else {
            p_element->CalculateOnIntegrationPoints(DEFORMATION_GRADIENT, deformation_gradient, r_model_part.GetProcessInfo());
        }

        Matrix reference = IdentityMatrix(3);
        reference(0, 0) = 1.2;
        reference(0, 1) = 0.1;
        reference(1, 0) = 0.06;
        reference(1, 1) = 0.84;
        const double initial_radius = 5.0/3.0;
        const double initial_height = 2.0/3.0;
        reference(2, 2) = 1.0 + 2.0 * (0.10 * initial_radius + 0.05 * initial_height + 0.1) / initial_radius;
        KRATOS_EXPECT_EQ(deformation_gradient.size(), 1);
        KRATOS_EXPECT_MATRIX_NEAR(deformation_gradient[0], reference, 1.0e-12);
    }
}

/// The three formulations must provide the same system in small strains, independently of the steps and of the integration order
KRATOS_TEST_CASE_IN_SUITE(AxisymmetricFormulationsSmallStrain, KratosStructuralMechanicsFastSuite)
{
    for (const int integration_order : {0, 1, 3}) { // 0 is the default one
        std::vector<Matrix> lhs(AxisymmetricElementFamilies.size());
        std::vector<Vector> rhs(AxisymmetricElementFamilies.size());
        for (std::size_t i = 0; i < AxisymmetricElementFamilies.size(); ++i) {
            Model current_model;
            auto& r_model_part = current_model.CreateModelPart("ModelPart", 2);
            auto p_properties = CreateAxisymmetricProperties(r_model_part);
            if (integration_order > 0) p_properties->SetValue(INTEGRATION_ORDER, integration_order);
            auto p_element = CreateAxisymmetricElement(r_model_part, AxisymmetricElementFamilies[i], AxisymmetricCoordinates(AxisymmetricDistortedQuadrilateral), p_properties);

            SolveAxisymmetricStep(r_model_part, 1.0, [](const Node& rNode) {return LargeAxisymmetricDisplacement(rNode, 1.0e-7);});
            r_model_part.CloneTimeStep(2.0);
            p_element->InitializeSolutionStep(r_model_part.GetProcessInfo());
            MoveAxisymmetricMesh(r_model_part, [](const Node& rNode) {return LargeAxisymmetricDisplacement(rNode, 2.0e-7);});
            p_element->CalculateLocalSystem(lhs[i], rhs[i], r_model_part.GetProcessInfo());
        }
        for (std::size_t i = 1; i < AxisymmetricElementFamilies.size(); ++i) {
            KRATOS_EXPECT_MATRIX_NEAR(lhs[i], lhs[0], 1.0e-6 * norm_frobenius(lhs[0]));
            KRATOS_EXPECT_VECTOR_NEAR(rhs[i], rhs[0], 1.0e-6 * norm_2(rhs[0]));
        }
    }
}

/// The mass is the one of the whole ring, and it does not depend on the deformation or the thickness
KRATOS_TEST_CASE_IN_SUITE(AxisymmetricMassMatrix, KratosStructuralMechanicsFastSuite)
{
    const double density = 7.0;
    const double triangle_mass = density * 2.0 * Globals::Pi * 2.0 * 5.0/3.0; // 2 pi rho A r_centroid
    const double rectangle_mass = density * 2.0 * Globals::Pi * 4.0 * 2.0;

    for (const auto& r_element_family : AxisymmetricElementFamilies) {
        for (const auto& r_points : {AxisymmetricTriangle, AxisymmetricRectangle, AxisymmetricQuadraticRectangle}) {
            for (const bool lumped : {true, false}) {
                Model current_model;
                auto& r_model_part = current_model.CreateModelPart("ModelPart", 2);
                auto p_properties = CreateAxisymmetricProperties(r_model_part);
                p_properties->SetValue(DENSITY, density);
                p_properties->SetValue(THICKNESS, 0.1);
                p_properties->SetValue(COMPUTE_LUMPED_MASS_MATRIX, lumped);
                auto p_element = CreateAxisymmetricElement(r_model_part, r_element_family, AxisymmetricCoordinates(r_points), p_properties);
                const double reference_mass = r_points.size() == 3 ? triangle_mass : rectangle_mass;

                for (const double factor : {0.0, 1.0}) {
                    MoveAxisymmetricMesh(r_model_part, [factor](const Node& rNode) {return LargeAxisymmetricDisplacement(rNode, factor);});
                    Matrix mass_matrix;
                    p_element->CalculateMassMatrix(mass_matrix, r_model_part.GetProcessInfo());

                    for (std::size_t direction = 0; direction < 2; ++direction) {
                        double mass = 0.0;
                        for (std::size_t i = direction; i < mass_matrix.size1(); i += 2) {
                            KRATOS_EXPECT_GT(mass_matrix(i, i), 0.0);
                            for (std::size_t j = direction; j < mass_matrix.size2(); j += 2) {
                                mass += mass_matrix(i, j);
                            }
                        }
                        KRATOS_EXPECT_NEAR(mass, reference_mass, 1.0e-8 * reference_mass);
                    }
                }
            }
        }
    }
}

/// The elements work only with the constitutive laws that consider the hoop component
KRATOS_TEST_CASE_IN_SUITE(AxisymmetricElementsCheckConstitutiveLaw, KratosStructuralMechanicsFastSuite)
{
    for (const auto& r_element_family : AxisymmetricElementFamilies) {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("ModelPart", 2);
        auto p_properties = CreateAxisymmetricProperties(r_model_part);
        p_properties->SetValue(DENSITY, 1.0);
        auto p_element = CreateAxisymmetricElement(r_model_part, r_element_family, AxisymmetricCoordinates(AxisymmetricTriangle), p_properties);
        KRATOS_EXPECT_EQ(p_element->Check(r_model_part.GetProcessInfo()), 0);

        p_properties->SetValue(CONSTITUTIVE_LAW, KratosComponents<ConstitutiveLaw>::Get("LinearElasticPlaneStrain2DLaw").Clone());
        p_element->Initialize(r_model_part.GetProcessInfo());
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(p_element->Check(r_model_part.GetProcessInfo()), "Wrong constitutive law used. This is an axisymmetric element!");
    }
}

/// The cloned elements must keep the axisymmetric formulation
KRATOS_TEST_CASE_IN_SUITE(AxisymmetricElementsClone, KratosStructuralMechanicsFastSuite)
{
    for (const auto& r_element_family : AxisymmetricElementFamilies) {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("ModelPart", 2);
        auto p_element = CreateAxisymmetricElement(r_model_part, r_element_family, AxisymmetricCoordinates(AxisymmetricDistortedQuadrilateral), CreateAxisymmetricProperties(r_model_part));
        auto p_clone = p_element->Clone(2, p_element->GetGeometry().Points());

        Matrix lhs, lhs_clone;
        p_element->CalculateLeftHandSide(lhs, r_model_part.GetProcessInfo());
        p_clone->CalculateLeftHandSide(lhs_clone, r_model_part.GetProcessInfo());
        KRATOS_EXPECT_MATRIX_NEAR(lhs_clone, lhs, 1.0e-10);
    }
}

/// The equivalent deformation gradient of the small displacement element includes the hoop stretch
KRATOS_TEST_CASE_IN_SUITE(AxisymSmallDisplacementEquivalentF, KratosStructuralMechanicsFastSuite)
{
    Model current_model;
    auto& r_model_part = current_model.CreateModelPart("ModelPart", 2);
    auto p_element = CreateAxisymmetricElement(r_model_part, "AxisymSmallDisplacementElement", AxisymmetricCoordinates(AxisymmetricTriangle), CreateAxisymmetricProperties(r_model_part));
    MoveAxisymmetricMesh(r_model_part, [](const Node& rNode) {
        array_1d<double, 3> displacement = ZeroVector(3);
        displacement[0] = 0.01 * rNode.X0();
        displacement[1] = 0.02 * rNode.Y0();
        return displacement;
    });

    std::vector<Matrix> deformation_gradient;
    p_element->CalculateOnIntegrationPoints(DEFORMATION_GRADIENT, deformation_gradient, r_model_part.GetProcessInfo());

    Matrix reference = IdentityMatrix(3);
    reference(0, 0) = 1.01;
    reference(1, 1) = 1.02;
    reference(2, 2) = 1.01;
    KRATOS_EXPECT_MATRIX_NEAR(deformation_gradient[0], reference, 1.0e-12);
}

/// The axisymmetric loads are integrated along the whole ring, independently of the thickness
KRATOS_TEST_CASE_IN_SUITE(AxisymmetricLoadConditions, KratosStructuralMechanicsFastSuite)
{
    std::vector<Matrix> pressure_lhs;
    for (const double thickness : {1.0, 0.1}) {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("ModelPart", 2);
        r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
        const auto& r_process_info = r_model_part.GetProcessInfo();
        auto p_properties = r_model_part.CreateNewProperties(0);
        p_properties->SetValue(THICKNESS, thickness);
        r_model_part.CreateNewNode(1, 1.0, 0.0, 0.0);
        r_model_part.CreateNewNode(2, 3.0, 0.0, 0.0);
        for (auto& r_node : r_model_part.Nodes()) {
            r_node.AddDof(DISPLACEMENT_X);
            r_node.AddDof(DISPLACEMENT_Y);
        }

        // Uniform load over an annulus, total area pi * (3^2 - 1^2)
        array_1d<double, 3> load = ZeroVector(3);
        load[1] = -5.0;
        auto p_line_load = r_model_part.CreateNewCondition("AxisymLineLoadCondition2D2N", 1, std::vector<ModelPart::IndexType>{1, 2}, p_properties);
        p_line_load->SetValue(LINE_LOAD, load);
        Vector rhs;
        p_line_load->CalculateRightHandSide(rhs, r_process_info);
        KRATOS_EXPECT_NEAR(rhs[0] + rhs[2], 0.0, 1.0e-10);
        KRATOS_EXPECT_NEAR(rhs[1] + rhs[3], -5.0 * 8.0 * Globals::Pi, 1.0e-10);

        // Ring load
        auto p_point_load = r_model_part.CreateNewCondition("AxisymPointLoadCondition2D1N", 2, std::vector<ModelPart::IndexType>{2}, p_properties);
        p_point_load->SetValue(POINT_LOAD, load);
        p_point_load->CalculateRightHandSide(rhs, r_process_info);
        KRATOS_EXPECT_NEAR(rhs[1], -5.0 * 2.0 * Globals::Pi * 3.0, 1.0e-10);

        // Pressure, including its contribution to the stiffness
        auto p_pressure = r_model_part.CreateNewCondition("AxisymLineLoadCondition2D2N", 3, std::vector<ModelPart::IndexType>{1, 2}, p_properties);
        p_pressure->SetValue(POSITIVE_FACE_PRESSURE, 5.0);
        Matrix lhs;
        p_pressure->CalculateLocalSystem(lhs, rhs, r_process_info);
        KRATOS_EXPECT_NEAR(std::abs(rhs[1] + rhs[3]), 5.0 * 8.0 * Globals::Pi, 1.0e-10);
        pressure_lhs.push_back(lhs);

        // The derivative of the residual, without moving the nodes in the radial direction (the variation of the radius is not linearized)
        const double perturbation = 1.0e-6;
        for (std::size_t j = 0; j < 2; ++j) {
            auto& r_node = p_pressure->GetGeometry()[j];
            Vector rhs_plus, rhs_minus;
            r_node.Coordinates()[1] += perturbation;
            p_pressure->CalculateRightHandSide(rhs_plus, r_process_info);
            r_node.Coordinates()[1] -= 2.0 * perturbation;
            p_pressure->CalculateRightHandSide(rhs_minus, r_process_info);
            r_node.Coordinates()[1] += perturbation;
            for (std::size_t i = 0; i < 4; ++i) {
                KRATOS_EXPECT_NEAR(lhs(i, 2 * j + 1), -(rhs_plus[i] - rhs_minus[i]) / (2.0 * perturbation), 1.0e-6);
            }
        }
    }
    KRATOS_EXPECT_MATRIX_NEAR(pressure_lhs[1], pressure_lhs[0], 1.0e-10);
}

} // namespace Kratos::Testing
