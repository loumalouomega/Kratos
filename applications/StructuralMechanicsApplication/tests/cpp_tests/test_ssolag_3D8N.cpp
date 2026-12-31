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
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <numeric>

// Project includes
#include "containers/model.h"
#include "geometries/hexahedra_3d_8.h"
#include "includes/stream_serializer.h"
#include "structural_mechanics_fast_suite.h"
#include "structural_mechanics_application_variables.h"
#include "custom_constitutive/elastic_isotropic_3d.h"
#include "custom_elements/solid_elements/solid_shell_element_ssolag_3D8N.h"

// Own namespace, as the unity builds join this file with other tests that use the same names
namespace Kratos::Testing::SsolagTests
{

namespace
{

/// Gives access to the protected strains of the element
class SsolagProbe
    : public SolidShellElementSsolag3D8N
{
public:
    using SolidShellElementSsolag3D8N::SolidShellElementSsolag3D8N;
    using SolidShellElementSsolag3D8N::SetConstitutiveLawVector;

    /// C13 and C23 on the requested face
    Vector ShearC(const std::size_t FaceIndex) const
    {
        AssumedStrains strains;
        CalculateAssumedStrains(strains);
        return strains.Faces[FaceIndex].CShear;
    }

    Matrix LocalAxes() const
    {
        AssumedStrains strains;
        CalculateAssumedStrains(strains);
        return strains.LocalAxes;
    }

    /// The C seen by the constitutive law
    Matrix LawC(const std::size_t PointNumber)
    {
        KinematicVariables variables(6, 3, 8);
        SolidShellElementSsolag3D8N::CalculateKinematicVariables(variables, PointNumber, GetIntegrationMethod());
        KRATOS_EXPECT_NEAR(variables.detF, MathUtils<double>::Det(variables.F), 1.0e-12);
        return prod(trans(variables.F), variables.F);
    }

    /// Quadratic energy of the assumed strain field, for the Green-Lagrange or the logarithmic strains
    double StrainEnergy()
    {
        const double young = GetProperties()[YOUNG_MODULUS];
        const double poisson = GetProperties()[POISSON_RATIO];
        const double mu = 0.5 * young / (1.0 + poisson);
        const double lambda = young * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson));
        const auto points = IntegrationPoints();
        KinematicVariables variables(6, 3, 8);
        double energy = 0.0;
        for (std::size_t i = 0; i < points.size(); ++i) {
            SolidShellElementSsolag3D8N::CalculateKinematicVariables(variables, i, GetIntegrationMethod());
            // The energy only needs the principal strains
            const Matrix C = prod(trans(variables.F), variables.F);
            Matrix eigenvectors, eigenvalues;
            MathUtils<double>::GaussSeidelEigenSystem(C, eigenvectors, eigenvalues, 1.0e-24, 100);
            double trace = 0.0;
            double norm = 0.0;
            for (std::size_t j = 0; j < 3; ++j) {
                const double strain = 0.5 * (UseElementProvidedStrain() ? std::log(eigenvalues(j, j)) : eigenvalues(j, j) - 1.0);
                trace += strain;
                norm += strain * strain;
            }
            energy += points[i].Weight() * variables.detJ0 * (0.5 * lambda * trace * trace + mu * norm);
        }
        return energy + StabilizationEnergy();
    }

    /// Equations (40) and (67) of the paper
    double StabilizationEnergy() const
    {
        AssumedStrains strains;
        CalculateAssumedStrains(strains);
        const auto moduli = CalculateStabilizationModuli();
        double energy = 0.0;
        for (std::size_t i = 0; i < 2; ++i) {
            const auto& r_face = strains.Faces[i];
            const auto& r_sides = r_face.SidePoints;
            for (const auto& r_side : r_sides) {
                energy += 0.5 * 4.0 * mElasticStrainRatios[i] * moduli[0] * r_side.Weight * std::pow(r_side.C12 - r_face.CMembrane[2], 2);
            }
            const Matrix metric = prod(trans(r_face.CovariantToLocal), r_face.CovariantToLocal);
            energy += 0.5 * 4.0 / 9.0 * moduli[1] * (metric(0, 0) * std::pow(r_sides[3].CovariantShear - r_sides[1].CovariantShear, 2)
                + metric(1, 1) * std::pow(r_sides[2].CovariantShear - r_sides[0].CovariantShear, 2));
        }
        return energy;
    }

    const array_1d<double, 2>& ElasticStrainRatios() const
    {
        return mElasticStrainRatios;
    }
};

using Position = std::function<array_1d<double, 3>(const array_1d<double, 3>&)>;

array_1d<double, 3> MakePoint(const double X, const double Y, const double Z)
{
    array_1d<double, 3> point;
    point[0] = X;
    point[1] = Y;
    point[2] = Z;
    return point;
}

/// Rotation of a given angle around an axis
Matrix RotationMatrix(const array_1d<double, 3>& rAxis, const double Angle)
{
    const array_1d<double, 3> n = rAxis / norm_2(rAxis);
    Matrix w = ZeroMatrix(3, 3);
    w(0, 1) = -n[2]; w(0, 2) =  n[1];
    w(1, 0) =  n[2]; w(1, 2) = -n[0];
    w(2, 0) = -n[1]; w(2, 1) =  n[0];
    return IdentityMatrix(3) + std::sin(Angle) * w + (1.0 - std::cos(Angle)) * prod(w, w);
}

/// Mesh of solid-shells. The nodes of the upper face are the ones of the lower face plus the number of nodes of the plane
class SsolagMesh
{
public:
    SsolagMesh(
        const std::vector<array_1d<double, 3>>& rNodes,
        const std::vector<std::array<std::size_t, 4>>& rQuadrilaterals,
        const double Young = 1.0e6,
        const double Poisson = 0.3,
        const int IntegrationOrder = 0,
        const double MembraneStabilization = 0.15,
        const double ShearStabilization = 0.15
        )
        : mrModelPart(mModel.CreateModelPart("Mesh", 2))
    {
        mrModelPart.GetProcessInfo().SetValue(DOMAIN_SIZE, 3);
        mrModelPart.AddNodalSolutionStepVariable(DISPLACEMENT);
        mrModelPart.AddNodalSolutionStepVariable(REACTION);
        auto p_properties = mrModelPart.CreateNewProperties(0);
        p_properties->SetValue(YOUNG_MODULUS, Young);
        p_properties->SetValue(POISSON_RATIO, Poisson);
        p_properties->SetValue(DENSITY, 2.0);
        p_properties->SetValue(INTEGRATION_ORDER, IntegrationOrder);
        p_properties->SetValue(MEMBRANE_STABILIZATION_SSOLAG_ELEMENT, MembraneStabilization);
        p_properties->SetValue(SHEAR_STABILIZATION_SSOLAG_ELEMENT, ShearStabilization);
        p_properties->SetValue(CONSTITUTIVE_LAW, KratosComponents<ConstitutiveLaw>::Get("LinearElastic3DLaw").Clone());

        for (std::size_t i = 0; i < rNodes.size(); ++i) {
            mrModelPart.CreateNewNode(i + 1, rNodes[i][0], rNodes[i][1], rNodes[i][2]);
        }
        const std::size_t upper = rNodes.size() / 2;
        for (std::size_t e = 0; e < rQuadrilaterals.size(); ++e) {
            Element::NodesArrayType nodes;
            for (std::size_t i = 0; i < 8; ++i) {
                nodes.push_back(mrModelPart.pGetNode(rQuadrilaterals[e][i % 4] + 1 + (i < 4 ? 0 : upper)));
            }
            mrModelPart.AddElement(Kratos::make_intrusive<SsolagProbe>(e + 1, Kratos::make_shared<Hexahedra3D8<Node>>(nodes), p_properties));
        }
        for (auto& r_node : mrModelPart.Nodes()) {
            r_node.AddDof(DISPLACEMENT_X, REACTION_X);
            r_node.AddDof(DISPLACEMENT_Y, REACTION_Y);
            r_node.AddDof(DISPLACEMENT_Z, REACTION_Z);
        }
        for (auto& r_element : mrModelPart.Elements()) {
            r_element.Initialize(mrModelPart.GetProcessInfo());
        }
    }

    ModelPart& GetModelPart()
    {
        return mrModelPart;
    }

    SsolagProbe& GetElement(const std::size_t Id = 1)
    {
        return dynamic_cast<SsolagProbe&>(mrModelPart.GetElement(Id));
    }

    void Deform(const Position& rPosition)
    {
        for (auto& r_node : mrModelPart.Nodes()) {
            const array_1d<double, 3> x = rPosition(r_node.GetInitialPosition().Coordinates());
            r_node.FastGetSolutionStepValue(DISPLACEMENT) = x - r_node.GetInitialPosition().Coordinates();
        }
    }

    double& Displacement(SsolagProbe& rElement, const std::size_t Dof)
    {
        return rElement.GetGeometry()[Dof / 3].FastGetSolutionStepValue(DISPLACEMENT)[Dof % 3];
    }

    Vector InternalForces(SsolagProbe& rElement)
    {
        Vector rhs;
        rElement.CalculateRightHandSide(rhs, mrModelPart.GetProcessInfo());
        return -rhs;
    }

private:
    Model mModel;
    ModelPart& mrModelPart;
};

/// A distorted element. The faces are not parallel, unless ParallelFaces is set
std::vector<array_1d<double, 3>> DistortedElement(const bool ParallelFaces = false)
{
    if (ParallelFaces) {
        return {MakePoint(0.0, 0.0, 0.0), MakePoint(1.0, 0.1, 0.0), MakePoint(1.2, 1.1, 0.0), MakePoint(-0.1, 0.8, 0.0),
                MakePoint(0.0, 0.0, 0.1), MakePoint(1.0, 0.1, 0.1), MakePoint(1.2, 1.1, 0.1), MakePoint(-0.1, 0.8, 0.1)};
    }
    return {MakePoint(0.0, 0.0, 0.0), MakePoint(1.0, 0.1, 0.03), MakePoint(1.2, 1.1, -0.02), MakePoint(-0.1, 0.8, 0.04),
            MakePoint(0.01, 0.0, 0.1), MakePoint(1.02, 0.08, 0.15), MakePoint(1.18, 1.12, 0.09), MakePoint(-0.1, 0.83, 0.12)};
}

/// Finite rotation (0.3 rad) of a state with strains around 1e-2 and a non homogeneous part
array_1d<double, 3> GeneralState(const array_1d<double, 3>& rX)
{
    Matrix f = IdentityMatrix(3);
    f(0, 0) += 0.010; f(0, 1) += 0.004; f(0, 2) += 0.030;
    f(1, 0) -= 0.003; f(1, 1) -= 0.008; f(1, 2) -= 0.020;
    f(2, 0) += 0.012; f(2, 1) += 0.009; f(2, 2) += 0.006;
    array_1d<double, 3> x = prod(f, rX);
    x[0] += 1.0e-3 * std::sin(3.0 * rX[0] + 5.0 * rX[1] + 40.0 * rX[2]);
    x[1] += 1.0e-3 * std::cos(4.0 * rX[0] - 2.0 * rX[1] + 30.0 * rX[2]);
    x[2] += 1.0e-3 * std::sin(5.0 * rX[0] * rX[1] + 20.0 * rX[2]);
    return prod(RotationMatrix(MakePoint(0.3, 1.0, 0.4), 0.3), x);
}

double RelativeError(const Matrix& rValue, const Matrix& rReference)
{
    return norm_frobenius(rValue - rReference) / norm_frobenius(rReference);
}

double RelativeError(const Vector& rValue, const Vector& rReference)
{
    return norm_2(rValue - rReference) / norm_2(rReference);
}

/// Eigenvalues of a symmetric matrix, in ascending order
std::vector<double> Eigenvalues(const Matrix& rMatrix)
{
    const double scale = norm_frobenius(rMatrix);
    const Matrix scaled_matrix = rMatrix / scale;
    Matrix eigenvectors, eigenvalues;
    // Each iteration eliminates only one term of the matrix
    KRATOS_EXPECT_TRUE(MathUtils<double>::GaussSeidelEigenSystem(scaled_matrix, eigenvectors, eigenvalues, 1.0e-14, 10000));
    std::vector<double> values;
    for (std::size_t i = 0; i < rMatrix.size1(); ++i) {
        values.push_back(scale * eigenvalues(i, i));
    }
    std::sort(values.begin(), values.end());
    return values;
}

/// Eigenvalues of the stiffness matrix for the current displacements
std::vector<double> StiffnessEigenvalues(SsolagMesh& rMesh)
{
    Matrix k;
    rMesh.GetElement().CalculateLeftHandSide(k, rMesh.GetModelPart().GetProcessInfo());
    return Eigenvalues(k);
}

} // namespace

// T1: r = dW/du
KRATOS_TEST_CASE_IN_SUITE(Ssolag3D8N_EnergyConsistency, KratosStructuralMechanicsFastSuite)
{
    // The last cases are without stabilization, with logarithmic strains, and with the enhanced deformation gradient
    for (int order = 0; order < 8; ++order) {
        const double stabilization = order != 5 ? 0.15 : 0.0;
        SsolagMesh mesh(DistortedElement(), {{0, 1, 2, 3}}, 1.0e6, 0.3, order % 5, stabilization, stabilization);
        mesh.GetElement().GetProperties().SetValue(CONSIDER_LOGARITHMIC_STRAIN_SSOLAG_ELEMENT, order == 6);
        mesh.GetElement().GetProperties().SetValue(ENHANCED_DEFORMATION_GRADIENT_SSOLAG_ELEMENT, order == 7);
        mesh.Deform(GeneralState);
        auto& r_element = mesh.GetElement();
        const double h = 1.0e-6;

        const Vector forces = mesh.InternalForces(r_element);
        Vector forces_numerical(24);
        for (std::size_t i = 0; i < 24; ++i) {
            double& r_u = mesh.Displacement(r_element, i);
            const double u0 = r_u;
            r_u = u0 + h;
            mesh.InternalForces(r_element); // Solves the enhanced parameter
            const double w_plus = r_element.StrainEnergy();
            r_u = u0 - h;
            mesh.InternalForces(r_element);
            const double w_minus = r_element.StrainEnergy();
            r_u = u0;
            forces_numerical[i] = (w_plus - w_minus) / (2.0 * h);
        }
        KRATOS_EXPECT_LT(RelativeError(forces, forces_numerical), 1.0e-6);
    }
}

/// Compares the stiffness with the central differences of the internal forces
void CheckTangent(SsolagMesh& rMesh)
{
    auto& r_element = rMesh.GetElement();
    const auto& r_process_info = rMesh.GetModelPart().GetProcessInfo();
    const double h = 1.0e-6;

    Matrix k, k_system;
    Vector r_system;
    r_element.CalculateLeftHandSide(k, r_process_info);
    r_element.CalculateLocalSystem(k_system, r_system, r_process_info);
    KRATOS_EXPECT_LT(RelativeError(k_system, k), 1.0e-12);
    KRATOS_EXPECT_LT(norm_2(r_system + rMesh.InternalForces(r_element)), 1.0e-14 * norm_frobenius(k)); // The forces can be zero

    Matrix k_numerical(24, 24);
    for (std::size_t i = 0; i < 24; ++i) {
        double& r_u = rMesh.Displacement(r_element, i);
        const double u0 = r_u;
        r_u = u0 + h;
        const Vector r_plus = rMesh.InternalForces(r_element);
        r_u = u0 - h;
        const Vector r_minus = rMesh.InternalForces(r_element);
        r_u = u0;
        column(k_numerical, i) = (r_plus - r_minus) / (2.0 * h);
    }
    KRATOS_EXPECT_LT(RelativeError(k, k_numerical), 1.0e-6);
}

// T2: K = dr/du. The last factors make the stabilization the main part of the stiffness
KRATOS_TEST_CASE_IN_SUITE(Ssolag3D8N_TangentConsistency, KratosStructuralMechanicsFastSuite)
{
    for (const double stabilization : {0.0, 0.15, 100.0}) {
        SsolagMesh mesh(DistortedElement(), {{0, 1, 2, 3}}, 1.0e6, 0.3, 0, stabilization, stabilization);
        mesh.Deform(GeneralState);
        CheckTangent(mesh);
        mesh.GetElement().GetProperties().SetValue(CONSIDER_LOGARITHMIC_STRAIN_SSOLAG_ELEMENT, true);
        CheckTangent(mesh);
        mesh.GetElement().GetProperties().SetValue(ENHANCED_DEFORMATION_GRADIENT_SSOLAG_ELEMENT, true);
        CheckTangent(mesh);
        mesh.GetElement().GetProperties().SetValue(CONSIDER_LOGARITHMIC_STRAIN_SSOLAG_ELEMENT, false);
        CheckTangent(mesh);
    }

    // Logarithmic strains with equal eigenvalues: three (with stress and without it), two, and almost equal ones
    const std::vector<array_1d<double, 3>> stretches = {MakePoint(1.0, 1.0, 1.0), MakePoint(1.1, 1.1, 1.1), MakePoint(1.2, 1.2, 0.9), MakePoint(1.2, 0.8, 1.2),
                                                        MakePoint(1.2, 1.2 + 1.0e-5, 0.9), MakePoint(1.1, 1.1 + 1.0e-4, 1.1 - 1.0e-4)};
    for (const auto& r_stretches : stretches) {
        SsolagMesh mesh(DistortedElement(true), {{0, 1, 2, 3}});
        mesh.GetElement().GetProperties().SetValue(CONSIDER_LOGARITHMIC_STRAIN_SSOLAG_ELEMENT, true);
        mesh.Deform([&r_stretches](const array_1d<double, 3>& rX) {
            return MakePoint(r_stretches[0] * rX[0], r_stretches[1] * rX[1], r_stretches[2] * rX[2]);
        });
        CheckTangent(mesh);
    }
}

// T3: a rigid rotation does not change the strains and rotates the forces
KRATOS_TEST_CASE_IN_SUITE(Ssolag3D8N_RigidRotation, KratosStructuralMechanicsFastSuite)
{
    for (int option = 0; option < 3; ++option) {
        SsolagMesh mesh(DistortedElement(), {{0, 1, 2, 3}});
        mesh.GetElement().GetProperties().SetValue(CONSIDER_LOGARITHMIC_STRAIN_SSOLAG_ELEMENT, option == 1);
        mesh.GetElement().GetProperties().SetValue(ENHANCED_DEFORMATION_GRADIENT_SSOLAG_ELEMENT, option == 2);
        mesh.Deform(GeneralState);
        auto& r_element = mesh.GetElement();
        const Vector forces = mesh.InternalForces(r_element);
        const Matrix c = r_element.LawC(0);

        const Matrix rotation = RotationMatrix(MakePoint(1.0, -0.5, 0.7), 1.1);
        mesh.Deform([&rotation](const array_1d<double, 3>& rX) {
            const array_1d<double, 3> x = prod(rotation, GeneralState(rX));
            return x;
        });
        KRATOS_EXPECT_LT(RelativeError(r_element.LawC(0), c), 1.0e-12);

        Vector rotated_forces(24);
        for (std::size_t i = 0; i < 8; ++i) {
            const array_1d<double, 3> rotated = prod(rotation, MakePoint(forces[3 * i], forces[3 * i + 1], forces[3 * i + 2]));
            for (std::size_t j = 0; j < 3; ++j) {
                rotated_forces[3 * i + j] = rotated[j];
            }
        }
        KRATOS_EXPECT_LT(RelativeError(mesh.InternalForces(r_element), rotated_forces), 1.0e-10);
    }
}

// T4: no transverse shear in bending (exact on a cylinder) and in twist (up to higher order terms in the curvature)
KRATOS_TEST_CASE_IN_SUITE(Ssolag3D8N_ShearInBendingAndTwist, KratosStructuralMechanicsFastSuite)
{
    SsolagMesh mesh({MakePoint(0.0, 0.0, 0.0), MakePoint(1.0, 0.0, 0.0), MakePoint(1.0, 0.7, 0.0), MakePoint(0.0, 0.7, 0.0),
                     MakePoint(0.0, 0.0, 0.1), MakePoint(1.0, 0.0, 0.1), MakePoint(1.0, 0.7, 0.1), MakePoint(0.0, 0.7, 0.1)}, {{0, 1, 2, 3}});
    const auto& r_element = mesh.GetElement();

    const double radius = 2.0;
    mesh.Deform([radius](const array_1d<double, 3>& rX) {
        const double angle = rX[0] / radius;
        return MakePoint((radius + rX[2]) * std::sin(angle), rX[1], (radius + rX[2]) * std::cos(angle));
    });
    KRATOS_EXPECT_LT(norm_2(r_element.ShearC(0)), 1.0e-14);
    KRATOS_EXPECT_LT(norm_2(r_element.ShearC(1)), 1.0e-14);

    const double twist = 1.0e-4;
    mesh.Deform([twist](const array_1d<double, 3>& rX) {
        array_1d<double, 3> director = MakePoint(-twist * rX[1], -twist * rX[0], 1.0);
        director /= norm_2(director);
        const array_1d<double, 3> x = MakePoint(rX[0], rX[1], twist * rX[0] * rX[1]) + rX[2] * director;
        return x;
    });
    KRATOS_EXPECT_LT(norm_2(r_element.ShearC(0)), 1.0e-12);
    KRATOS_EXPECT_LT(norm_2(r_element.ShearC(1)), 1.0e-12);
}

// T5: a homogeneous state is exact when the faces are parallel. The Cauchy stresses are given in global axes
KRATOS_TEST_CASE_IN_SUITE(Ssolag3D8N_HomogeneousState, KratosStructuralMechanicsFastSuite)
{
    SsolagMesh mesh(DistortedElement(true), {{0, 1, 2, 3}}, 1.0e6, 0.3, 2);
    Matrix f = IdentityMatrix(3);
    f(0, 0) = 1.05; f(0, 1) = 0.04; f(0, 2) = 0.20;
    f(1, 0) = -0.02; f(1, 1) = 0.97; f(1, 2) = -0.12;
    f(2, 0) = 0.03; f(2, 1) = 0.01; f(2, 2) = 1.02;
    mesh.Deform([&f](const array_1d<double, 3>& rX) {
        const array_1d<double, 3> x = prod(f, rX);
        return x;
    });

    auto& r_element = mesh.GetElement();
    const Matrix axes = r_element.LocalAxes();
    const Matrix c = prod(trans(f), f);
    const Matrix c_axes = prod(c, axes);
    const Matrix c_local = prod(trans(axes), c_axes);
    for (std::size_t i = 0; i < 5; ++i) {
        KRATOS_EXPECT_LT(RelativeError(r_element.LawC(i), c_local), 1.0e-13);
    }

    // S = lambda * tr(E) * I + 2 * mu * E, sigma = F * S * F^T / det(F)
    const double mu = 0.5e6 / 1.3, lambda = 0.3e6 / (1.3 * 0.4);
    const Matrix e = 0.5 * (c - IdentityMatrix(3));
    const Matrix s = lambda * (e(0, 0) + e(1, 1) + e(2, 2)) * IdentityMatrix(3) + 2.0 * mu * e;
    const Matrix s_ft = prod(s, trans(f));
    const Matrix sigma = prod(f, s_ft) / MathUtils<double>::Det(f);
    const Vector expected = MathUtils<double>::StressTensorToVector(sigma, 6);
    std::vector<Vector> stresses;
    r_element.CalculateOnIntegrationPoints(CAUCHY_STRESS_VECTOR, stresses, mesh.GetModelPart().GetProcessInfo());
    KRATOS_EXPECT_EQ(stresses.size(), 8);
    for (const auto& r_stress : stresses) {
        KRATOS_EXPECT_LT(RelativeError(r_stress, expected), 1.0e-11);
    }
}

// T6: same nodal forces after renumbering the nodes and after rotating the mesh in its plane.
// The membrane stabilization uses the 12 component in axes that follow the first side, so it changes with the numbering
KRATOS_TEST_CASE_IN_SUITE(Ssolag3D8N_NumberingAndMeshRotation, KratosStructuralMechanicsFastSuite)
{
    // Forces by node, back in the axes of the original mesh
    const auto nodal_forces = [](const std::size_t Shift, const double Angle, const double MembraneStabilization) {
        const Matrix rotation = RotationMatrix(MakePoint(0.0, 0.0, 1.0), Angle);
        auto nodes = DistortedElement();
        for (auto& r_node : nodes) {
            const array_1d<double, 3> x = prod(rotation, r_node);
            r_node = x;
        }
        SsolagMesh mesh(nodes, {{Shift % 4, (Shift + 1) % 4, (Shift + 2) % 4, (Shift + 3) % 4}}, 1.0e6, 0.3, 0, MembraneStabilization);
        mesh.Deform([&rotation](const array_1d<double, 3>& rX) {
            const array_1d<double, 3> x_original = prod(trans(rotation), rX);
            const array_1d<double, 3> x = prod(rotation, GeneralState(x_original));
            return x;
        });
        auto& r_element = mesh.GetElement();
        const Vector forces = mesh.InternalForces(r_element);
        Vector result(24);
        for (std::size_t i = 0; i < 8; ++i) {
            const array_1d<double, 3> force = prod(trans(rotation), MakePoint(forces[3 * i], forces[3 * i + 1], forces[3 * i + 2]));
            for (std::size_t j = 0; j < 3; ++j) {
                result[3 * (r_element.GetGeometry()[i].Id() - 1) + j] = force[j];
            }
        }
        return result;
    };

    const Vector reference = nodal_forces(0, 0.0, 0.0);
    KRATOS_EXPECT_LT(RelativeError(nodal_forces(1, 0.0, 0.0), reference), 1.0e-10);
    KRATOS_EXPECT_LT(RelativeError(nodal_forces(2, 0.0, 0.0), reference), 1.0e-10);
    KRATOS_EXPECT_LT(RelativeError(nodal_forces(3, 0.0, 0.0), reference), 1.0e-10);

    const Vector stabilized_reference = nodal_forces(0, 0.0, 0.15);
    KRATOS_EXPECT_LT(RelativeError(nodal_forces(0, 0.6, 0.15), stabilized_reference), 1.0e-10);
}

// Eigenvalues of the unit cube in the nearly incompressible limit, section 4.2 of the paper
KRATOS_TEST_CASE_IN_SUITE(Ssolag3D8N_Eigenvalues, KratosStructuralMechanicsFastSuite)
{
    const std::vector<array_1d<double, 3>> cube = {MakePoint(0.0, 0.0, 0.0), MakePoint(1.0, 0.0, 0.0), MakePoint(1.0, 1.0, 0.0), MakePoint(0.0, 1.0, 0.0),
                                                   MakePoint(0.0, 0.0, 1.0), MakePoint(1.0, 0.0, 1.0), MakePoint(1.0, 1.0, 1.0), MakePoint(0.0, 1.0, 1.0)};
    for (const double stabilization : {0.05, 0.15, 0.5}) {
        SsolagMesh mesh(cube, {{0, 1, 2, 3}}, 1.0, 0.499999, 0, stabilization, stabilization);
        KRATOS_EXPECT_NEAR(StiffnessEigenvalues(mesh)[23], 250.0e3, 1.0);
    }

    // Number of null eigenvalues. There are 6 rigid body modes, the others are spurious
    const auto null_eigenvalues = [](const double MembraneStabilization, const double ShearStabilization) {
        SsolagMesh mesh(DistortedElement(), {{0, 1, 2, 3}}, 1.0e6, 0.3, 0, MembraneStabilization, ShearStabilization);
        const auto eigenvalues = StiffnessEigenvalues(mesh);
        return std::count_if(eigenvalues.begin(), eigenvalues.end(), [&eigenvalues](const double Value) {return std::abs(Value) < 1.0e-10 * eigenvalues[23];});
    };
    KRATOS_EXPECT_EQ(null_eigenvalues(0.15, 0.15), 6);
    KRATOS_EXPECT_EQ(null_eigenvalues(0.0, 0.0), 13);
}

/// Solves the patch of section 4.1 of the paper, with the displacements imposed in the contour. Returns the displacements error
double SolvePatch(
    SsolagMesh& rMesh,
    const Position& rExactDisplacement,
    const bool FixUpperFace
    )
{
    auto& r_model_part = rMesh.GetModelPart();
    std::vector<std::size_t> free_dofs;
    for (auto& r_node : r_model_part.Nodes()) {
        const std::size_t index = r_node.Id() - 1;
        if (index % 8 < 4) {
            r_node.FastGetSolutionStepValue(DISPLACEMENT) = rExactDisplacement(r_node.GetInitialPosition().Coordinates());
        } else {
            free_dofs.push_back(3 * index);
            free_dofs.push_back(3 * index + 1);
        }
        if (FixUpperFace ? index % 8 >= 4 : index >= 8) {
            free_dofs.push_back(3 * index + 2);
        }
    }

    for (std::size_t iteration = 0; iteration < 4; ++iteration) {
        Matrix k = ZeroMatrix(48, 48);
        Vector r = ZeroVector(48);
        for (auto& r_element : r_model_part.Elements()) {
            Matrix k_element;
            Vector r_element_rhs;
            r_element.CalculateLocalSystem(k_element, r_element_rhs, r_model_part.GetProcessInfo());
            const auto& r_geometry = r_element.GetGeometry();
            for (std::size_t i = 0; i < 24; ++i) {
                const std::size_t row_index = 3 * (r_geometry[i / 3].Id() - 1) + i % 3;
                r[row_index] += r_element_rhs[i];
                for (std::size_t j = 0; j < 24; ++j) {
                    k(row_index, 3 * (r_geometry[j / 3].Id() - 1) + j % 3) += k_element(i, j);
                }
            }
        }
        const std::size_t size = free_dofs.size();
        Matrix k_free(size, size);
        Vector r_free(size), du(size);
        for (std::size_t i = 0; i < size; ++i) {
            r_free[i] = r[free_dofs[i]];
            for (std::size_t j = 0; j < size; ++j) {
                k_free(i, j) = k(free_dofs[i], free_dofs[j]);
            }
        }
        MathUtils<double>::Solve(k_free, du, r_free);
        for (std::size_t i = 0; i < size; ++i) {
            r_model_part.GetNode(free_dofs[i] / 3 + 1).FastGetSolutionStepValue(DISPLACEMENT)[free_dofs[i] % 3] += du[i];
        }
    }

    double error = 0.0;
    double reference = 0.0;
    for (const auto& r_node : r_model_part.Nodes()) {
        const array_1d<double, 3> expected = rExactDisplacement(r_node.GetInitialPosition().Coordinates());
        const auto& r_displacement = r_node.FastGetSolutionStepValue(DISPLACEMENT);
        for (std::size_t i = 0; i < (FixUpperFace ? 3 : 2); ++i) { // The contraction is not included in the membrane solution
            error = std::max(error, std::abs(r_displacement[i] - expected[i]));
            reference = std::max(reference, std::abs(expected[i]));
        }
    }
    return error / reference;
}

SsolagMesh MakePatch(const double Stabilization)
{
    const double plane[8][2] = {{0.0, 0.0}, {0.24, 0.0}, {0.24, 0.12}, {0.0, 0.12}, {0.04, 0.02}, {0.18, 0.03}, {0.16, 0.08}, {0.08, 0.08}};
    std::vector<array_1d<double, 3>> nodes;
    for (std::size_t i = 0; i < 16; ++i) {
        nodes.push_back(MakePoint(plane[i % 8][0], plane[i % 8][1], i < 8 ? -0.0005 : 0.0005));
    }
    return SsolagMesh(nodes, {{0, 1, 5, 4}, {1, 2, 6, 5}, {2, 3, 7, 6}, {3, 0, 4, 7}, {4, 5, 6, 7}}, 1.0e6, 0.25, 0, Stabilization, Stabilization);
}

// Membrane patch test, section 4.1.1 of the paper. The displacements are 1000 times smaller, to compare with the linear solution
KRATOS_TEST_CASE_IN_SUITE(Ssolag3D8N_MembranePatch, KratosStructuralMechanicsFastSuite)
{
    for (const double stabilization : {0.0, 0.15}) {
        SsolagMesh mesh = MakePatch(stabilization);
        const double error = SolvePatch(mesh, [](const array_1d<double, 3>& rX) {
            return MakePoint((rX[0] + 0.5 * rX[1]) * 1.0e-6, (rX[1] + 0.5 * rX[0]) * 1.0e-6, 0.0);
        }, false);
        KRATOS_EXPECT_LT(error, 1.0e-6);

        for (auto& r_element : mesh.GetModelPart().Elements()) {
            r_element.FinalizeSolutionStep(mesh.GetModelPart().GetProcessInfo());
            KRATOS_EXPECT_NEAR(r_element.GetValue(ALPHA_EAS), 0.0, 1.0e-12);
            std::vector<Vector> stresses;
            r_element.CalculateOnIntegrationPoints(CAUCHY_STRESS_VECTOR, stresses, mesh.GetModelPart().GetProcessInfo());
            for (const auto& r_stress : stresses) {
                KRATOS_EXPECT_NEAR(r_stress[0], 4.0 / 3.0, 1.0e-5);
                KRATOS_EXPECT_NEAR(r_stress[1], 4.0 / 3.0, 1.0e-5);
                KRATOS_EXPECT_NEAR(r_stress[2], 0.0, 1.0e-5);
                KRATOS_EXPECT_NEAR(r_stress[3], 0.4, 1.0e-5);
                KRATOS_EXPECT_NEAR(r_stress[4], 0.0, 1.0e-5);
                KRATOS_EXPECT_NEAR(r_stress[5], 0.0, 1.0e-5);
            }
        }
    }
}

// Bending patch test, section 4.1.2 of the paper, for the linear solution as in the membrane one.
// The displacements are u = -z * grad(w), which give the stresses of the paper. The ones printed in equation (95) have other sign and half of the value
KRATOS_TEST_CASE_IN_SUITE(Ssolag3D8N_BendingPatch, KratosStructuralMechanicsFastSuite)
{
    const double scale = 1.0e-3;
    for (const double stabilization : {0.0, 0.15}) {
        SsolagMesh mesh = MakePatch(stabilization);
        const double error = SolvePatch(mesh, [scale](const array_1d<double, 3>& rX) {
            const double x = rX[0], y = rX[1], z = rX[2], k = 1.0e-3 * scale;
            return MakePoint(-k * (x + 0.5 * y) * z, -k * (y + 0.5 * x) * z, 0.5 * k * (x * x + x * y + y * y));
        }, true);
        KRATOS_EXPECT_LT(error, 1.0e-5);

        for (auto& r_element : mesh.GetModelPart().Elements()) {
            r_element.FinalizeSolutionStep(mesh.GetModelPart().GetProcessInfo());
            KRATOS_EXPECT_NEAR(r_element.GetValue(ALPHA_EAS) / scale, 1.0e-6 / 3.0, 1.0e-3 * 1.0e-6 / 3.0);
            std::vector<Vector> stresses;
            r_element.CalculateOnIntegrationPoints(CAUCHY_STRESS_VECTOR, stresses, mesh.GetModelPart().GetProcessInfo());
            for (std::size_t i = 0; i < 2; ++i) {
                const double sign = i == 0 ? 1.0 : -1.0;
                KRATOS_EXPECT_NEAR(stresses[4 * i][0] / scale, sign * 0.3849, 0.3849e-3);
                KRATOS_EXPECT_NEAR(stresses[4 * i][1] / scale, sign * 0.3849, 0.3849e-3);
                KRATOS_EXPECT_NEAR(stresses[4 * i][2] / scale, 0.0, 0.3849e-3);
                KRATOS_EXPECT_NEAR(stresses[4 * i][3] / scale, sign * 0.1155, 0.3849e-3);
                KRATOS_EXPECT_NEAR(stresses[4 * i][4] / scale, 0.0, 0.3849e-3);
                KRATOS_EXPECT_NEAR(stresses[4 * i][5] / scale, 0.0, 0.3849e-3);
            }
        }
    }
}

// The enhanced parameter depends only on the displacements, not on the previous calls
KRATOS_TEST_CASE_IN_SUITE(Ssolag3D8N_EnhancedParameterHasNoMemory, KratosStructuralMechanicsFastSuite)
{
    SsolagMesh mesh(DistortedElement(), {{0, 1, 2, 3}});
    mesh.Deform(GeneralState);
    auto& r_element = mesh.GetElement();
    const auto& r_process_info = mesh.GetModelPart().GetProcessInfo();
    Matrix k_reference, k;
    Vector r_reference, r;
    r_element.CalculateLocalSystem(k_reference, r_reference, r_process_info);
    const double alpha = r_element.GetValue(ALPHA_EAS);
    KRATOS_EXPECT_GT(std::abs(alpha), 1.0e-5);

    r_element.SetValue(ALPHA_EAS, 0.05);
    r_element.CalculateLocalSystem(k, r, r_process_info);
    KRATOS_EXPECT_NEAR(r_element.GetValue(ALPHA_EAS), alpha, 1.0e-12);
    KRATOS_EXPECT_LT(RelativeError(k, k_reference), 1.0e-10);
    KRATOS_EXPECT_LT(RelativeError(r, r_reference), 1.0e-10);
}

KRATOS_TEST_CASE_IN_SUITE(Ssolag3D8N_LogarithmicStrain, KratosStructuralMechanicsFastSuite)
{
    // Homogeneous state with a compression of 50 % and a rotation. The Kirchhoff stress is the elastic matrix by the logarithmic strain
    const array_1d<double, 3> stretches = MakePoint(1.3, 1.1, 0.5);
    const Matrix R = RotationMatrix(MakePoint(0.3, 1.0, 0.4), 0.8);
    SsolagMesh mesh(DistortedElement(true), {{0, 1, 2, 3}});
    auto& r_element = mesh.GetElement();
    const auto& r_process_info = mesh.GetModelPart().GetProcessInfo();
    r_element.GetProperties().SetValue(CONSIDER_LOGARITHMIC_STRAIN_SSOLAG_ELEMENT, true);
    KRATOS_EXPECT_EQ(r_element.Check(r_process_info), 0);
    mesh.Deform([&stretches, &R](const array_1d<double, 3>& rX) {
        array_1d<double, 3> x = prod(R, MakePoint(stretches[0] * rX[0], stretches[1] * rX[1], stretches[2] * rX[2]));
        return x;
    });
    mesh.InternalForces(r_element);

    const double mu = 0.5e6 / 1.3;
    const double lambda = 0.3e6 / (1.3 * 0.4);
    const double det_F = stretches[0] * stretches[1] * stretches[2];
    Matrix cauchy_stress = ZeroMatrix(3, 3);
    for (std::size_t i = 0; i < 3; ++i) {
        const double value = (lambda * std::log(det_F) + 2.0 * mu * std::log(stretches[i])) / det_F;
        noalias(cauchy_stress) += value * outer_prod(column(R, i), column(R, i));
    }
    const Vector expected_stress = MathUtils<double>::StressTensorToVector(cauchy_stress, 6);
    std::vector<Vector> output;
    r_element.CalculateOnIntegrationPoints(CAUCHY_STRESS_VECTOR, output, r_process_info);
    KRATOS_EXPECT_LT(RelativeError(output[0], expected_stress), 1.0e-10);
    KRATOS_EXPECT_LT(RelativeError(output[4], expected_stress), 1.0e-10);

    // The strain output is always the Green-Lagrange one
    r_element.CalculateOnIntegrationPoints(GREEN_LAGRANGE_STRAIN_VECTOR, output, r_process_info);
    KRATOS_EXPECT_NEAR(output[0][2], 0.5 * (0.25 - 1.0), 1.0e-12);

    // The same forces as with the Green-Lagrange strain when the strains are small
    mesh.Deform([](const array_1d<double, 3>& rX) {
        array_1d<double, 3> x = rX + 1.0e-6 * (GeneralState(rX) - rX);
        return x;
    });
    const Vector logarithmic_forces = mesh.InternalForces(r_element);
    r_element.GetProperties().SetValue(CONSIDER_LOGARITHMIC_STRAIN_SSOLAG_ELEMENT, false);
    KRATOS_EXPECT_LT(RelativeError(logarithmic_forces, mesh.InternalForces(r_element)), 1.0e-5);
}

// The results are given on the points of the rule 2x2x2 of the geometry, for any number of points across the thickness
KRATOS_TEST_CASE_IN_SUITE(Ssolag3D8N_Output, KratosStructuralMechanicsFastSuite)
{
    // Bending of an element with nu = 0, so the strains and the PK2 stresses are linear across the thickness
    const double curvature = 0.01;
    for (int order = 0; order < 5; ++order) {
        SsolagMesh mesh(DistortedElement(true), {{0, 1, 2, 3}}, 1.0e6, 0.0, order);
        mesh.Deform([curvature](const array_1d<double, 3>& rX) {
            return MakePoint(rX[0] * (1.0 + curvature * rX[2]), rX[1], rX[2]);
        });
        auto& r_element = mesh.GetElement();
        const auto& r_process_info = mesh.GetModelPart().GetProcessInfo();
        const auto& r_output_points = r_element.GetGeometry().IntegrationPoints(r_element.GetIntegrationMethod());
        mesh.InternalForces(r_element);

        std::vector<Vector> stresses;
        std::vector<Matrix> stress_tensors;
        std::vector<double> weights;
        r_element.CalculateOnIntegrationPoints(PK2_STRESS_VECTOR, stresses, r_process_info);
        r_element.CalculateOnIntegrationPoints(PK2_STRESS_TENSOR, stress_tensors, r_process_info);
        r_element.CalculateOnIntegrationPoints(INTEGRATION_WEIGHT, weights, r_process_info);
        KRATOS_EXPECT_EQ(r_output_points.size(), 8);
        KRATOS_EXPECT_EQ(stresses.size(), 8);
        KRATOS_EXPECT_EQ(stress_tensors.size(), 8);
        KRATOS_EXPECT_EQ(weights.size(), 8);
        for (std::size_t i = 0; i < 8; ++i) {
            const double z = 0.05 * (1.0 + r_output_points[i].Z());
            const double trace = stresses[i][0] + stresses[i][1];
            KRATOS_EXPECT_NEAR(trace, 1.0e6 * curvature * z, 1.0e-3 * 1.0e6 * curvature * 0.1);
            KRATOS_EXPECT_DOUBLE_EQ(stress_tensors[i](0, 1), stresses[i][3]);
        }
        KRATOS_EXPECT_NEAR(std::accumulate(weights.begin(), weights.end(), 0.0), r_element.GetGeometry().Volume(), 1.0e-12);
    }
}

// The explicit update of the enhanced parameter follows the solution in a sequence of small steps
KRATOS_TEST_CASE_IN_SUITE(Ssolag3D8N_ExplicitEnhancedParameter, KratosStructuralMechanicsFastSuite)
{
    // Returns the error of the parameter relative to the solution, and the one of the internal forces
    const auto explicit_errors = [](const std::size_t Steps) {
        SsolagMesh mesh(DistortedElement(), {{0, 1, 2, 3}});
        auto& r_element = mesh.GetElement();
        const auto& r_process_info = mesh.GetModelPart().GetProcessInfo();
        r_element.GetProperties().SetValue(PURE_EXPLICIT_RHS_COMPUTATION, true);

        for (std::size_t i = 1; i <= Steps; ++i) {
            mesh.InternalForces(r_element);
            const double factor = static_cast<double>(i) / Steps;
            mesh.Deform([factor](const array_1d<double, 3>& rX) {
                const array_1d<double, 3> x = (1.0 - factor) * rX + factor * GeneralState(rX);
                return x;
            });
            r_element.FinalizeNonLinearIteration(r_process_info);
            r_element.FinalizeNonLinearIteration(r_process_info); // The increment can not be added twice
        }
        const double alpha = r_element.GetValue(ALPHA_EAS);
        const Vector forces = mesh.InternalForces(r_element);

        r_element.GetProperties().SetValue(PURE_EXPLICIT_RHS_COMPUTATION, false);
        const Vector reference_forces = mesh.InternalForces(r_element);
        const double reference_alpha = r_element.GetValue(ALPHA_EAS);
        return std::array<double, 2>{std::abs(alpha - reference_alpha), RelativeError(forces, reference_forces)};
    };

    const auto errors = explicit_errors(500);
    KRATOS_EXPECT_LT(errors[0], 1.0e-6);
    KRATOS_EXPECT_LT(errors[1], 1.0e-6);

    // The error of each step is quadratic, and it does not accumulate
    const auto coarse_errors = explicit_errors(250);
    KRATOS_EXPECT_NEAR(coarse_errors[0] / errors[0], 4.0, 0.2);
}

/// Elastic law which says that a part of the in-plane shear strain is plastic, different at each point
class PlasticStrainLaw
    : public ElasticIsotropic3D
{
public:
    ConstitutiveLaw::Pointer Clone() const override
    {
        return Kratos::make_shared<PlasticStrainLaw>(*this);
    }

    bool Has(const Variable<Vector>& rVariable) override
    {
        return rVariable.Name() == "PLASTIC_STRAIN_VECTOR";
    }

    Vector& GetValue(const Variable<Vector>& rVariable, Vector& rValue) override
    {
        rValue = ZeroVector(6);
        rValue[3] = PlasticShear;
        return rValue;
    }

    double PlasticShear = 0.0;
};

// Reduction of the membrane stabilization with the plastic strains, equation (45) of the paper
KRATOS_TEST_CASE_IN_SUITE(Ssolag3D8N_PlasticReduction, KratosStructuralMechanicsFastSuite)
{
    static const Variable<Vector> plastic_strain("PLASTIC_STRAIN_VECTOR");
    if (!KratosComponents<Variable<Vector>>::Has("PLASTIC_STRAIN_VECTOR")) {
        KratosComponents<Variable<Vector>>::Add("PLASTIC_STRAIN_VECTOR", plastic_strain);
    }

    SsolagMesh mesh(DistortedElement(), {{0, 1, 2, 3}});
    mesh.Deform(GeneralState);
    auto& r_element = mesh.GetElement();
    const auto& r_process_info = mesh.GetModelPart().GetProcessInfo();
    r_element.FinalizeSolutionStep(r_process_info);
    KRATOS_EXPECT_DOUBLE_EQ(r_element.ElasticStrainRatios()[0], 1.0); // The elastic law has no plastic strains

    // 60 % and 20 % of plastic strain in the points zeta = -+ 1/sqrt(3)
    const double plastic_parts[2] = {0.6, 0.2};
    std::vector<ConstitutiveLaw::Pointer> laws;
    for (std::size_t i = 0; i < 2; ++i) {
        auto p_law = Kratos::make_shared<PlasticStrainLaw>();
        p_law->PlasticShear = plastic_parts[i] * r_element.LawC(i)(0, 1);
        laws.push_back(p_law);
    }
    r_element.SetConstitutiveLawVector(laws);
    r_element.FinalizeSolutionStep(r_process_info);
    const double near = 0.5 * (1.0 + 1.0 / std::sqrt(3.0));
    KRATOS_EXPECT_NEAR(r_element.ElasticStrainRatios()[0], 0.4 * near + 0.8 * (1.0 - near), 1.0e-10);
    KRATOS_EXPECT_NEAR(r_element.ElasticStrainRatios()[1], 0.8 * near + 0.4 * (1.0 - near), 1.0e-10);
    CheckTangent(mesh);

    KratosComponents<Variable<Vector>>::Remove("PLASTIC_STRAIN_VECTOR");
}

KRATOS_TEST_CASE_IN_SUITE(Ssolag3D8N_MassMatrix, KratosStructuralMechanicsFastSuite)
{
    SsolagMesh mesh(DistortedElement(), {{0, 1, 2, 3}});
    auto& r_element = mesh.GetElement();
    auto& r_process_info = mesh.GetModelPart().GetProcessInfo();
    mesh.Deform(GeneralState);
    const double total_mass = 2.0 * r_element.GetGeometry().DomainSize();

    for (const bool lumped : {false, true}) {
        r_process_info.SetValue(COMPUTE_LUMPED_MASS_MATRIX, lumped);
        Matrix mass;
        r_element.CalculateMassMatrix(mass, r_process_info);
        double sum = 0.0;
        for (std::size_t i = 0; i < 24; i += 3) {
            for (std::size_t j = 0; j < 24; j += 3) {
                sum += mass(i, j);
            }
        }
        KRATOS_EXPECT_NEAR(sum, total_mass, 1.0e-3 * total_mass); // DomainSize uses less integration points
        KRATOS_EXPECT_GT(Eigenvalues(mass)[0], 1.0e-3 * total_mass);
    }
}

KRATOS_TEST_CASE_IN_SUITE(Ssolag3D8N_CloneAndSerialization, KratosStructuralMechanicsFastSuite)
{
    SsolagMesh mesh(DistortedElement(), {{0, 1, 2, 3}}, 1.0e6, 0.3, 2);
    auto& r_model_part = mesh.GetModelPart();
    mesh.Deform(GeneralState);

    Element::Pointer p_element = KratosComponents<Element>::Get("SolidShellElementSsolag3D8N").Create(2, mesh.GetElement().GetGeometry().Points(), r_model_part.pGetProperties(0));
    p_element->Initialize(r_model_part.GetProcessInfo());
    KRATOS_EXPECT_EQ(p_element->Check(r_model_part.GetProcessInfo()), 0);
    Vector reference, value;
    p_element->CalculateRightHandSide(reference, r_model_part.GetProcessInfo());

    // The order must be kept although the properties change
    r_model_part.GetProperties(0).SetValue(INTEGRATION_ORDER, 0);
    const auto p_clone = p_element->Clone(3, p_element->GetGeometry().Points());
    p_clone->CalculateRightHandSide(value, r_model_part.GetProcessInfo());
    KRATOS_EXPECT_VECTOR_NEAR(value, reference, 1.0e-12 * norm_2(reference));
    r_model_part.GetProperties(0).SetValue(INTEGRATION_ORDER, 2);

    StreamSerializer serializer;
    serializer.save("element", p_element);
    Element::Pointer p_loaded;
    serializer.load("element", p_loaded);
    p_loaded->GetProperties().SetValue(INTEGRATION_ORDER, 0);
    r_model_part.GetProcessInfo().SetValue(IS_RESTARTED, true);
    p_loaded->Initialize(r_model_part.GetProcessInfo());
    KRATOS_EXPECT_EQ(dynamic_cast<SolidShellElementSsolag3D8N&>(*p_loaded).IntegrationPoints().size(), 5);
    p_loaded->CalculateRightHandSide(value, r_model_part.GetProcessInfo());
    KRATOS_EXPECT_VECTOR_NEAR(value, reference, 1.0e-12 * norm_2(reference));
}

} // namespace Kratos::Testing::SsolagTests
