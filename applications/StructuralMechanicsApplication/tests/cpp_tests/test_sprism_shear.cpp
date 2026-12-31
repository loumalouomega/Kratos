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

// Project includes
#include "containers/model.h"
#include "geometries/prism_3d_6.h"
#include "includes/global_pointer_variables.h"
#include "structural_mechanics_fast_suite.h"
#include "structural_mechanics_application_variables.h"
#include "custom_elements/solid_elements/solid_shell_element_sprism_3D6N.h"
#include "custom_processes/prism_neighbours_process.h"

namespace Kratos::Testing
{

namespace
{

constexpr double Young = 1.0e6;
constexpr double Poisson = 0.3;
constexpr double Thickness = 0.1;

/// Gives access to the protected shear operators of the element
class SprismShearProbe
    : public SolidShellElementSprism3D6N
{
public:
    using Level = GeometricLevel;
    using SolidShellElementSprism3D6N::SolidShellElementSprism3D6N;

    static Level Face(const std::size_t Index)
    {
        return Index == 0 ? Level::LOWER : Level::UPPER;
    }

    CommonComponents Common()
    {
        CartesianDerivatives derivatives;
        CalculateCartesianDerivatives(derivatives);
        CommonComponents common;
        common.clear();
        CalculateCommonComponents(common, derivatives);
        return common;
    }

    /// C13 and C23 on the requested face
    Vector ShearC(const std::size_t FaceIndex)
    {
        const auto common = Common();
        const auto& r_c = FaceIndex == 0 ? common.CShearLower : common.CShearUpper;
        Vector c(2);
        c[0] = r_c(0, 0);
        c[1] = r_c(1, 0);
        return c;
    }

    Matrix ShearB(const std::size_t FaceIndex)
    {
        const auto common = Common();
        return FaceIndex == 0 ? common.BShearLower : common.BShearUpper;
    }

    Matrix ShearKg(const std::size_t FaceIndex, const array_1d<double, 2>& rS)
    {
        CartesianDerivatives derivatives;
        CalculateCartesianDerivatives(derivatives);
        BoundedMatrix<double, 36, 36> k = ZeroMatrix(36, 36);
        CalculateAndAddShearKgeometric(k, derivatives, rS, Face(FaceIndex));
        Matrix k_element(18, 18);
        for (std::size_t i = 0; i < 18; ++i) {
            for (std::size_t j = 0; j < 18; ++j) {
                k_element(i, j) = k(i, j);
            }
        }
        return k_element;
    }

    /// The deformation gradient given to the constitutive law
    Matrix LawF(const std::size_t PointNumber)
    {
        const auto common = Common();
        const double z = 0.5 / std::sqrt(3.0);
        IntegrationPointsArrayType points;
        points.push_back(IntegrationPoint<3>(1.0/3.0, 1.0/3.0, 0.5 - z, 0.25));
        points.push_back(IntegrationPoint<3>(1.0/3.0, 1.0/3.0, 0.5 + z, 0.25));
        GeneralVariables variables;
        InitializeGeneralVariables(variables);
        CalculateKinematics(variables, common, points, PointNumber, 0.0, 2.0 * points[PointNumber].Z() - 1.0);
        return variables.F;
    }

    /// Saint Venant-Kirchhoff energy of the assumed strain field for the current EAS parameter
    double StrainEnergy()
    {
        const auto common = Common();
        const double z = 0.5 / std::sqrt(3.0);
        IntegrationPointsArrayType points;
        points.push_back(IntegrationPoint<3>(1.0/3.0, 1.0/3.0, 0.5 - z, 0.25));
        points.push_back(IntegrationPoint<3>(1.0/3.0, 1.0/3.0, 0.5 + z, 0.25));

        GeneralVariables variables;
        InitializeGeneralVariables(variables);
        const double mu = 0.5 * Young / (1.0 + Poisson);
        const double lambda = Young * Poisson / ((1.0 + Poisson) * (1.0 - 2.0 * Poisson));
        double energy = 0.0;
        for (std::size_t i = 0; i < points.size(); ++i) {
            CalculateKinematics(variables, common, points, i, GetValue(ALPHA_EAS), 2.0 * points[i].Z() - 1.0);
            const Vector& r_c = variables.C;
            const double e0 = 0.5 * (r_c[0] - 1.0), e1 = 0.5 * (r_c[1] - 1.0), e2 = 0.5 * (r_c[2] - 1.0);
            const double trace = e0 + e1 + e2;
            const double shear = 0.5 * (r_c[3] * r_c[3] + r_c[4] * r_c[4] + r_c[5] * r_c[5]); // 2 * sum(E_ij^2), i<j
            energy += points[i].Weight() * variables.detJ * (0.5 * lambda * trace * trace + mu * (e0 * e0 + e1 * e1 + e2 * e2 + shear));
        }
        return energy;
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

/// Rotation of a given angle around a unit axis
Matrix RotationMatrix(const array_1d<double, 3>& rAxis, const double Angle)
{
    const array_1d<double, 3> n = rAxis / norm_2(rAxis);
    Matrix w = ZeroMatrix(3, 3);
    w(0, 1) = -n[2]; w(0, 2) =  n[1];
    w(1, 0) =  n[2]; w(1, 2) = -n[0];
    w(2, 0) = -n[1]; w(2, 1) =  n[0];
    return IdentityMatrix(3) + std::sin(Angle) * w + (1.0 - std::cos(Angle)) * prod(w, w);
}

/// Distorted flat patch: a triangle surrounded by three neighbours. The first element has the complete patch of nodes
class SprismPatch
{
public:
    explicit SprismPatch(
        const std::size_t CyclicShift = 0,
        const double ReferenceAngle = 0.0,
        const bool IsTapered = false,
        const array_1d<double, 3>& rReferenceAxis = MakePoint(0.0, 0.0, 1.0)
        )
        : mrModelPart(mModel.CreateModelPart("Patch", 2))
    {
        mrModelPart.AddNodalSolutionStepVariable(DISPLACEMENT);
        auto p_properties = mrModelPart.CreateNewProperties(0);
        p_properties->SetValue(YOUNG_MODULUS, Young);
        p_properties->SetValue(POISSON_RATIO, Poisson);
        p_properties->SetValue(DENSITY, 1.0);
        p_properties->SetValue(CONSTITUTIVE_LAW, KratosComponents<ConstitutiveLaw>::Get("LinearElastic3DLaw").Clone());

        const double plane[6][2] = {{0.0, 0.0}, {1.0, 0.1}, {0.2, 0.9}, {1.1, 1.0}, {-0.8, 0.7}, {0.5, -0.8}};
        const Matrix rotation = RotationMatrix(rReferenceAxis, ReferenceAngle);
        for (std::size_t i = 0; i < 12; ++i) {
            const double slope = IsTapered ? 0.04 * plane[i % 6][0] - 0.02 * plane[i % 6][1] : 0.0;
            const array_1d<double, 3> x = prod(rotation, MakePoint(plane[i % 6][0], plane[i % 6][1], i < 6 ? -0.5 * slope : Thickness + slope));
            mrModelPart.CreateNewNode(i + 1, x[0], x[1], x[2]);
        }

        const std::size_t triangles[4][3] = {{0, 1, 2}, {1, 3, 2}, {2, 4, 0}, {0, 5, 1}};
        for (std::size_t e = 0; e < 4; ++e) {
            Element::NodesArrayType nodes;
            for (std::size_t i = 0; i < 6; ++i) {
                const std::size_t id = triangles[e][(i % 3 + CyclicShift) % 3] + (i < 3 ? 1 : 7);
                nodes.push_back(mrModelPart.pGetNode(id));
            }
            auto p_element = Kratos::make_intrusive<SprismShearProbe>(e + 1, Kratos::make_shared<Prism3D6<Node>>(nodes), p_properties);
            mrModelPart.AddElement(p_element);
        }

        PrismNeighboursProcess(mrModelPart).Execute();
        for (auto& r_element : mrModelPart.Elements()) {
            r_element.Initialize(mrModelPart.GetProcessInfo());
        }
    }

    SprismShearProbe& GetElement(const std::size_t Id = 1)
    {
        return dynamic_cast<SprismShearProbe&>(mrModelPart.GetElement(Id));
    }

    ModelPart& GetModelPart()
    {
        return mrModelPart;
    }

    void Deform(const Position& rPosition)
    {
        for (auto& r_node : mrModelPart.Nodes()) {
            const array_1d<double, 3> x = rPosition(r_node.GetInitialPosition().Coordinates());
            r_node.Coordinates() = x;
            r_node.FastGetSolutionStepValue(DISPLACEMENT) = x - r_node.GetInitialPosition().Coordinates();
        }
    }

    /// Rigid rotation of the current configuration
    void Rotate(const Matrix& rRotation)
    {
        for (auto& r_node : mrModelPart.Nodes()) {
            const array_1d<double, 3> x = prod(rRotation, r_node.Coordinates());
            r_node.Coordinates() = x;
            r_node.FastGetSolutionStepValue(DISPLACEMENT) = x - r_node.GetInitialPosition().Coordinates();
        }
    }

    /// Nodes in the order of the elemental system
    std::vector<Node*> SystemNodes(SprismShearProbe& rElement)
    {
        std::vector<Node*> nodes;
        auto& r_geometry = rElement.GetGeometry();
        for (auto& r_node : r_geometry) {
            nodes.push_back(&r_node);
        }
        auto& r_neighbours = rElement.GetValue(NEIGHBOUR_NODES);
        for (std::size_t i = 0; i < 6; ++i) {
            if (r_neighbours[i].Id() != r_geometry[i].Id()) {
                nodes.push_back(&r_neighbours[i]);
            }
        }
        return nodes;
    }

    /// Internal forces with the EAS parameter solved for the current nodal positions
    Vector InternalForces(SprismShearProbe& rElement)
    {
        Vector rhs;
        for (std::size_t i = 0; i < 12; ++i) { // Each call does a Newton update of the EAS parameter
            rElement.CalculateRightHandSide(rhs, mrModelPart.GetProcessInfo());
        }
        return -rhs;
    }

private:
    Model mModel;
    ModelPart& mrModelPart;
};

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

} // namespace

// T1: r = dW/du, for the shear operators only and for the complete element
KRATOS_TEST_CASE_IN_SUITE(SprismShear_EnergyConsistency, KratosStructuralMechanicsFastSuite)
{
    SprismPatch patch;
    patch.Deform(GeneralState);
    auto& r_element = patch.GetElement();
    const auto nodes = patch.SystemNodes(r_element);
    KRATOS_EXPECT_EQ(nodes.size(), 12);
    const double h = 1.0e-6;

    for (std::size_t face = 0; face < 2; ++face) {
        const Matrix b = r_element.ShearB(face);
        Matrix b_numerical(2, 18);
        for (std::size_t i = 0; i < 18; ++i) {
            double& r_x = nodes[i / 3]->Coordinates()[i % 3];
            const double x0 = r_x;
            r_x = x0 + h;
            const Vector c_plus = r_element.ShearC(face);
            r_x = x0 - h;
            const Vector c_minus = r_element.ShearC(face);
            r_x = x0;
            column(b_numerical, i) = (c_plus - c_minus) / (2.0 * h);
        }
        KRATOS_EXPECT_LT(RelativeError(b, b_numerical), 1.0e-6);
    }

    const Vector forces = patch.InternalForces(r_element);
    Vector forces_numerical(36);
    for (std::size_t i = 0; i < 36; ++i) {
        double& r_x = nodes[i / 3]->Coordinates()[i % 3];
        const double x0 = r_x;
        r_x = x0 + h;
        patch.InternalForces(r_element);
        const double w_plus = r_element.StrainEnergy();
        r_x = x0 - h;
        patch.InternalForces(r_element);
        const double w_minus = r_element.StrainEnergy();
        r_x = x0;
        forces_numerical[i] = (w_plus - w_minus) / (2.0 * h);
    }
    KRATOS_EXPECT_LT(RelativeError(forces, forces_numerical), 1.0e-6);
}

// T2: K = dr/du, for the shear geometric stiffness only
KRATOS_TEST_CASE_IN_SUITE(SprismShear_GeometricStiffness, KratosStructuralMechanicsFastSuite)
{
    SprismPatch patch;
    patch.Deform(GeneralState);
    auto& r_element = patch.GetElement();
    const auto nodes = patch.SystemNodes(r_element);
    const double h = 1.0e-5;
    array_1d<double, 2> s;
    s[0] = 1.3;
    s[1] = -0.7;

    for (std::size_t face = 0; face < 2; ++face) {
        Matrix k_numerical(18, 18);
        for (std::size_t i = 0; i < 18; ++i) {
            double& r_x = nodes[i / 3]->Coordinates()[i % 3];
            const double x0 = r_x;
            r_x = x0 + h;
            const Vector r_plus = prod(trans(r_element.ShearB(face)), s);
            r_x = x0 - h;
            const Vector r_minus = prod(trans(r_element.ShearB(face)), s);
            r_x = x0;
            column(k_numerical, i) = (r_plus - r_minus) / (2.0 * h);
        }
        KRATOS_EXPECT_LT(RelativeError(r_element.ShearKg(face, s), k_numerical), 1.0e-6);
    }
}

// T2: K = dr/du, for the complete element with the EAS parameter condensed
KRATOS_TEST_CASE_IN_SUITE(SprismShear_TangentConsistency, KratosStructuralMechanicsFastSuite)
{
    SprismPatch patch;
    patch.Deform(GeneralState);
    auto& r_element = patch.GetElement();
    const auto nodes = patch.SystemNodes(r_element);
    const double h = 1.0e-6;

    patch.InternalForces(r_element);
    Matrix k;
    r_element.CalculateLeftHandSide(k, patch.GetModelPart().GetProcessInfo());

    Matrix k_numerical(36, 36);
    for (std::size_t i = 0; i < 36; ++i) {
        double& r_x = nodes[i / 3]->Coordinates()[i % 3];
        const double x0 = r_x;
        r_x = x0 + h;
        const Vector r_plus = patch.InternalForces(r_element);
        r_x = x0 - h;
        const Vector r_minus = patch.InternalForces(r_element);
        r_x = x0;
        column(k_numerical, i) = (r_plus - r_minus) / (2.0 * h);
    }
    KRATOS_EXPECT_LT(RelativeError(k, k_numerical), 1.0e-5);
}

// The local system must use the same EAS parameter for the stiffness and for the residual, also when it is not converged
KRATOS_TEST_CASE_IN_SUITE(SprismShear_LocalSystemUsesOneEASParameter, KratosStructuralMechanicsFastSuite)
{
    SprismPatch patch;
    patch.Deform(GeneralState);
    auto& r_element = patch.GetElement();
    const auto& r_process_info = patch.GetModelPart().GetProcessInfo();

    const double alpha = 0.05;
    Matrix k, k_system;
    Vector r, r_system;
    r_element.SetValue(ALPHA_EAS, alpha);
    r_element.CalculateLeftHandSide(k, r_process_info);
    r_element.CalculateRightHandSide(r, r_process_info);
    r_element.SetValue(ALPHA_EAS, alpha);
    r_element.CalculateLocalSystem(k_system, r_system, r_process_info);

    KRATOS_EXPECT_LT(RelativeError(k_system, k), 1.0e-12);
    KRATOS_EXPECT_LT(RelativeError(r_system, r), 1.0e-12);
}

// T3: a rigid rotation does not change the strains and rotates the forces
KRATOS_TEST_CASE_IN_SUITE(SprismShear_RigidRotation, KratosStructuralMechanicsFastSuite)
{
    SprismPatch patch;
    patch.Deform(GeneralState);
    auto& r_element = patch.GetElement();
    const Vector forces = patch.InternalForces(r_element);
    const Vector c_lower = r_element.ShearC(0);
    const Vector c_upper = r_element.ShearC(1);

    const Matrix rotation = RotationMatrix(MakePoint(1.0, -0.5, 0.7), 1.1);
    patch.Rotate(rotation);

    KRATOS_EXPECT_LT(RelativeError(r_element.ShearC(0), c_lower), 1.0e-10);
    KRATOS_EXPECT_LT(RelativeError(r_element.ShearC(1), c_upper), 1.0e-10);

    Vector rotated_forces(36);
    for (std::size_t i = 0; i < 12; ++i) {
        const array_1d<double, 3> node_force = MakePoint(forces[3 * i], forces[3 * i + 1], forces[3 * i + 2]);
        const array_1d<double, 3> rotated = prod(rotation, node_force);
        for (std::size_t j = 0; j < 3; ++j) {
            rotated_forces[3 * i + j] = rotated[j];
        }
    }
    KRATOS_EXPECT_LT(RelativeError(patch.InternalForces(r_element), rotated_forces), 1.0e-10);
}

// T4: no transverse shear in bending (exact on a cylinder) and in twist (up to higher order terms in the curvature)
KRATOS_TEST_CASE_IN_SUITE(SprismShear_BendingAndTwist, KratosStructuralMechanicsFastSuite)
{
    SprismPatch patch;

    const double radius = 2.0;
    patch.Deform([radius](const array_1d<double, 3>& rX) {
        const double angle = rX[0] / radius;
        return MakePoint((radius + rX[2]) * std::sin(angle), rX[1], (radius + rX[2]) * std::cos(angle));
    });
    for (std::size_t id = 1; id < 5; ++id) {
        for (std::size_t face = 0; face < 2; ++face) {
            KRATOS_EXPECT_LT(norm_2(patch.GetElement(id).ShearC(face)), 1.0e-12);
        }
    }

    const double twist = 1.0e-4;
    patch.Deform([twist](const array_1d<double, 3>& rX) {
        array_1d<double, 3> director = MakePoint(-twist * rX[1], -twist * rX[0], 1.0);
        director /= norm_2(director);
        const array_1d<double, 3> x = MakePoint(rX[0], rX[1], twist * rX[0] * rX[1]) + rX[2] * director;
        return x;
    });
    for (std::size_t id = 1; id < 5; ++id) {
        for (std::size_t face = 0; face < 2; ++face) {
            KRATOS_EXPECT_LT(norm_2(patch.GetElement(id).ShearC(face)), 1.0e-12);
        }
    }
}

// T5: a constant transverse shear state is exact on a distorted mesh with parallel faces
KRATOS_TEST_CASE_IN_SUITE(SprismShear_ConstantShearPatch, KratosStructuralMechanicsFastSuite)
{
    SprismPatch patch;
    Matrix f = IdentityMatrix(3);
    f(0, 2) = 0.20;
    f(1, 2) = -0.12;
    f(2, 0) = 0.03;
    patch.Deform([&f](const array_1d<double, 3>& rX) {
        const array_1d<double, 3> x = prod(f, rX);
        return x;
    });
    const Matrix c = prod(trans(f), f); // The local axes are the global ones, as the patch is in the XY plane
    for (std::size_t id = 1; id < 5; ++id) {
        for (std::size_t face = 0; face < 2; ++face) {
            const Vector shear = patch.GetElement(id).ShearC(face);
            KRATOS_EXPECT_NEAR(shear[0], c(0, 2), 1.0e-13);
            KRATOS_EXPECT_NEAR(shear[1], c(1, 2), 1.0e-13);
        }
    }
}

// T5 with faces that are not parallel: the shear of each face is the one in the axes of the face, with t3 normal to it
KRATOS_TEST_CASE_IN_SUITE(SprismShear_ConstantShearTaperedPatch, KratosStructuralMechanicsFastSuite)
{
    SprismPatch patch(0, 0.0, true);
    Matrix f = IdentityMatrix(3);
    f(0, 0) = 1.3;
    f(0, 1) = 0.1;
    f(0, 2) = 0.20;
    f(1, 2) = -0.12;
    f(2, 0) = 0.03;
    patch.Deform([&f](const array_1d<double, 3>& rX) {
        const array_1d<double, 3> x = prod(f, rX);
        return x;
    });
    const Matrix c = prod(trans(f), f);
    for (std::size_t id = 1; id < 5; ++id) {
        auto& r_element = patch.GetElement(id);
        const auto& r_geometry = r_element.GetGeometry();
        const auto face_normal = [&r_geometry](const std::size_t First, const std::size_t Second) {
            // Average of the two layers of nodes that are given
            array_1d<double, 3> a = ZeroVector(3), b = ZeroVector(3), normal;
            for (const std::size_t layer : {First, Second}) {
                a += r_geometry[layer + 1].GetInitialPosition().Coordinates() - r_geometry[layer].GetInitialPosition().Coordinates();
                b += r_geometry[layer + 2].GetInitialPosition().Coordinates() - r_geometry[layer].GetInitialPosition().Coordinates();
            }
            MathUtils<double>::CrossProduct(normal, a, b);
            normal /= norm_2(normal);
            return normal;
        };
        const array_1d<double, 3> n = face_normal(0, 3);
        array_1d<double, 3> center_axis = MakePoint(-n[1], n[0], 0.0);

        for (std::size_t face = 0; face < 2; ++face) {
            const array_1d<double, 3> t3 = face_normal(3 * face, 3 * face);
            array_1d<double, 3> t1, t2;
            MathUtils<double>::CrossProduct(t2, t3, center_axis);
            t2 /= norm_2(t2);
            MathUtils<double>::CrossProduct(t1, t2, t3);
            const array_1d<double, 3> c_t3 = prod(c, t3);
            const Vector shear = r_element.ShearC(face);
            KRATOS_EXPECT_NEAR(shear[0], inner_prod(t1, c_t3), 1.0e-13);
            KRATOS_EXPECT_NEAR(shear[1], inner_prod(t2, c_t3), 1.0e-13);
        }
    }
}

// The constitutive law receives the deformation gradient, with its rotation, when the state is homogeneous
KRATOS_TEST_CASE_IN_SUITE(SprismShear_LawDeformationGradient, KratosStructuralMechanicsFastSuite)
{
    SprismPatch patch;
    Matrix stretch = IdentityMatrix(3);
    stretch(0, 0) = 1.2;
    stretch(0, 1) = 0.1;
    stretch(0, 2) = 0.05;
    const Matrix f = prod(RotationMatrix(MakePoint(0.3, 1.0, 0.4), 0.8), stretch);
    patch.Deform([&f](const array_1d<double, 3>& rX) {
        const array_1d<double, 3> x = prod(f, rX);
        return x;
    });
    KRATOS_EXPECT_LT(RelativeError(patch.GetElement().LawF(0), f), 1.0e-12);
    KRATOS_EXPECT_LT(RelativeError(patch.GetElement().LawF(1), f), 1.0e-12);
}

// The same in an inclined element and with ANG_ROT: the reference axes of the law are the local ones, and the current axes the global ones
KRATOS_TEST_CASE_IN_SUITE(SprismShear_LawDeformationGradientLocalAxes, KratosStructuralMechanicsFastSuite)
{
    const array_1d<double, 3> axis = MakePoint(1.0, 0.5, 0.2);
    const double inclination = 0.7;
    SprismPatch patch(0, inclination, false, axis);
    Matrix stretch = IdentityMatrix(3);
    stretch(0, 0) = 1.2;
    stretch(0, 1) = 0.1;
    stretch(0, 2) = 0.05;
    const Matrix f = prod(RotationMatrix(MakePoint(0.3, 1.0, 0.4), 0.8), stretch);
    patch.Deform([&f](const array_1d<double, 3>& rX) {
        const array_1d<double, 3> x = prod(f, rX);
        return x;
    });

    // Local axes: the third one is the normal, and the first one is in the XY plane
    const array_1d<double, 3> t3 = prod(RotationMatrix(axis, inclination), MakePoint(0.0, 0.0, 1.0));
    array_1d<double, 3> t1 = MakePoint(-t3[1], t3[0], 0.0), t2;
    t1 /= norm_2(t1);
    MathUtils<double>::CrossProduct(t2, t3, t1);

    for (const double angle : {0.0, 0.3, 1.0}) {
        patch.GetElement().GetProperties().SetValue(ANG_ROT, angle);
        Matrix f_local(3, 3);
        column(f_local, 0) = prod(f, std::cos(angle) * t1 + std::sin(angle) * t2);
        column(f_local, 1) = prod(f, std::cos(angle) * t2 - std::sin(angle) * t1);
        column(f_local, 2) = prod(f, t3);
        KRATOS_EXPECT_LT(RelativeError(patch.GetElement().LawF(0), f_local), 1.0e-12);
        KRATOS_EXPECT_LT(RelativeError(patch.GetElement().LawF(1), f_local), 1.0e-12);
    }
}

// ANG_ROT only rotates the material axes, so it does not change the forces of an isotropic material
KRATOS_TEST_CASE_IN_SUITE(SprismShear_MaterialAngle, KratosStructuralMechanicsFastSuite)
{
    const auto forces = [](const double Angle) {
        SprismPatch patch;
        patch.GetElement().GetProperties().SetValue(ANG_ROT, Angle);
        patch.Deform(GeneralState);
        return patch.InternalForces(patch.GetElement());
    };
    const Vector reference = forces(0.0);
    for (const double angle : {0.3, 1.0, -2.0}) {
        KRATOS_EXPECT_LT(RelativeError(forces(angle), reference), 1.0e-10);
    }
}

// The results are usually written after the end of the step, so they must be the same as during the step
KRATOS_TEST_CASE_IN_SUITE(SprismShear_OutputAfterFinalizeSolutionStep, KratosStructuralMechanicsFastSuite)
{
    SprismPatch patch;
    Matrix f = IdentityMatrix(3);
    f(0, 0) = 1.02;
    f(0, 1) = 0.01;
    f(0, 2) = 0.03;
    f(1, 2) = -0.02;
    patch.Deform([&f](const array_1d<double, 3>& rX) {
        const array_1d<double, 3> x = prod(f, rX);
        return x;
    });
    const Matrix e = 0.5 * (prod(trans(f), f) - IdentityMatrix(3)); // The local axes are the global ones
    const double mu = 0.5 * Young / (1.0 + Poisson);
    const double lambda = Young * Poisson / ((1.0 + Poisson) * (1.0 - 2.0 * Poisson));
    const double pressure = lambda * (e(0, 0) + e(1, 1) + e(2, 2));
    Vector strain(6), stress(6);
    strain[0] = e(0, 0); strain[1] = e(1, 1); strain[2] = e(2, 2);
    strain[3] = 2.0 * e(0, 1); strain[4] = 2.0 * e(1, 2); strain[5] = 2.0 * e(0, 2);
    for (std::size_t i = 0; i < 3; ++i) {
        stress[i] = pressure + 2.0 * mu * strain[i];
        stress[i + 3] = mu * strain[i + 3];
    }

    auto& r_element = patch.GetElement();
    const auto& r_process_info = patch.GetModelPart().GetProcessInfo();
    const auto check_output = [&]() {
        std::vector<Vector> output(2);
        r_element.CalculateOnIntegrationPoints(GREEN_LAGRANGE_STRAIN_VECTOR, output, r_process_info);
        for (const auto& r_value : output) {
            KRATOS_EXPECT_LT(RelativeError(r_value, strain), 1.0e-10);
        }
        output.assign(2, Vector());
        r_element.CalculateOnIntegrationPoints(PK2_STRESS_VECTOR, output, r_process_info);
        for (const auto& r_value : output) {
            KRATOS_EXPECT_LT(RelativeError(r_value, stress), 1.0e-10);
        }
        // The energy is per unit of volume, as in the other solid elements
        const double energy = 0.5 * inner_prod(strain, stress);
        std::vector<double> output_energy(2);
        r_element.CalculateOnIntegrationPoints(STRAIN_ENERGY, output_energy, r_process_info);
        for (const double value : output_energy) {
            KRATOS_EXPECT_NEAR(value, energy, 1.0e-10 * energy);
        }
    };
    r_element.InitializeSolutionStep(r_process_info);
    check_output();
    r_element.FinalizeSolutionStep(r_process_info);
    check_output();
}

// The updated Lagrangian formulation does not accumulate the strains, so it can not be used
KRATOS_TEST_CASE_IN_SUITE(SprismShear_UpdatedLagrangianIsRejected, KratosStructuralMechanicsFastSuite)
{
    SprismPatch patch;
    auto& r_element = patch.GetElement();
    const auto& r_process_info = patch.GetModelPart().GetProcessInfo();
    for (auto& r_node : patch.GetModelPart().Nodes()) {
        r_node.AddDof(DISPLACEMENT_X);
        r_node.AddDof(DISPLACEMENT_Y);
        r_node.AddDof(DISPLACEMENT_Z);
    }
    KRATOS_EXPECT_EQ(r_element.Check(r_process_info), 0);
    r_element.GetProperties().SetValue(CONSIDER_TOTAL_LAGRANGIAN_SPRISM_ELEMENT, true);
    KRATOS_EXPECT_EQ(r_element.Check(r_process_info), 0);
    r_element.GetProperties().SetValue(CONSIDER_TOTAL_LAGRANGIAN_SPRISM_ELEMENT, false);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(r_element.Check(r_process_info), "The updated Lagrangian formulation of SolidShellElementSprism3D6N does not work");
}

// There are integration rules for the orders from 0 to 4, the default one is used for the others
KRATOS_TEST_CASE_IN_SUITE(SprismShear_IntegrationOrder, KratosStructuralMechanicsFastSuite)
{
    SprismPatch patch;
    auto& r_element = patch.GetElement();
    const int expected_order[7] = {0, 0, 1, 2, 3, 4, 0}; // For the orders from -1 to 5
    for (int i = 0; i < 7; ++i) {
        r_element.GetProperties().SetValue(INTEGRATION_ORDER, i - 1);
        r_element.Initialize(patch.GetModelPart().GetProcessInfo());
        KRATOS_EXPECT_EQ(static_cast<int>(r_element.GetIntegrationMethod()), expected_order[i]);
    }
}

// All the integration rules are exact for a homogeneous state
KRATOS_TEST_CASE_IN_SUITE(SprismShear_IntegrationRules, KratosStructuralMechanicsFastSuite)
{
    const auto forces = [](const int IntegrationOrder) {
        SprismPatch patch;
        auto& r_element = patch.GetElement();
        r_element.GetProperties().SetValue(INTEGRATION_ORDER, IntegrationOrder);
        r_element.Initialize(patch.GetModelPart().GetProcessInfo());
        patch.Deform([](const array_1d<double, 3>& rX) {
            return MakePoint(1.02 * rX[0] + 0.01 * rX[1] + 0.03 * rX[2], rX[1] - 0.02 * rX[2], 0.99 * rX[2]);
        });
        return patch.InternalForces(r_element);
    };
    const Vector reference = forces(0);
    for (int i = 1; i < 5; ++i) {
        KRATOS_EXPECT_LT(RelativeError(forces(i), reference), 1.0e-10);
    }
}

// T6: same nodal forces after renumbering the nodes and after rotating the mesh in its plane
KRATOS_TEST_CASE_IN_SUITE(SprismShear_NumberingAndMeshRotation, KratosStructuralMechanicsFastSuite)
{
    // Forces by node, back in the axes of the original mesh
    const auto nodal_forces = [](const std::size_t CyclicShift, const double Angle) {
        SprismPatch patch(CyclicShift, Angle);
        const Matrix rotation = RotationMatrix(MakePoint(0.0, 0.0, 1.0), Angle);
        patch.Deform([&rotation](const array_1d<double, 3>& rX) {
            const array_1d<double, 3> x_original = prod(trans(rotation), rX);
            const array_1d<double, 3> x = prod(rotation, GeneralState(x_original));
            return x;
        });
        auto& r_element = patch.GetElement();
        const auto nodes = patch.SystemNodes(r_element);
        const Vector forces = patch.InternalForces(r_element);
        Vector result = ZeroVector(36);
        for (std::size_t i = 0; i < 12; ++i) {
            const array_1d<double, 3> force = prod(trans(rotation), MakePoint(forces[3 * i], forces[3 * i + 1], forces[3 * i + 2]));
            for (std::size_t j = 0; j < 3; ++j) {
                result[3 * (nodes[i]->Id() - 1) + j] = force[j];
            }
        }
        return result;
    };

    const Vector reference = nodal_forces(0, 0.0);
    KRATOS_EXPECT_LT(RelativeError(nodal_forces(1, 0.0), reference), 1.0e-10);
    KRATOS_EXPECT_LT(RelativeError(nodal_forces(2, 0.0), reference), 1.0e-10);
    KRATOS_EXPECT_LT(RelativeError(nodal_forces(0, 0.6), reference), 1.0e-10);
}

} // namespace Kratos::Testing
