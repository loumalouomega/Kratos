import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as KratosUtils

from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
    create_unit_cube_mesh,
    create_unit_square_mesh,
)

if KratosUtils.CheckIfApplicationsAvailable("StructuralMechanicsApplication"):
    import KratosMultiphysics.StructuralMechanicsApplication as SMA


def _has_fenicsx():
    try:
        import basix.ufl  # noqa: F401
        import ffcx  # noqa: F401
        import ufl  # noqa: F401
        return True
    except ImportError:
        return False


def _make_linear_elasticity_form(cell_name: str, degree: int, dim: int):
    import basix.ufl
    import ufl

    mesh = ufl.Mesh(basix.ufl.element("Lagrange", cell_name, degree, shape=(dim,)))
    V = ufl.FunctionSpace(mesh, basix.ufl.element("Lagrange", cell_name, degree, shape=(dim,)))
    u = ufl.Coefficient(V)
    v = ufl.TestFunction(V)
    E = ufl.Constant(mesh)
    nu = ufl.Constant(mesh)
    b = ufl.Constant(mesh, shape=(dim,))

    lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
    mu = E / (2.0 * (1.0 + nu))
    eps = ufl.sym(ufl.grad(u))
    sigma = lam * ufl.tr(eps) * ufl.Identity(dim) + 2.0 * mu * eps
    F = (ufl.inner(sigma, ufl.sym(ufl.grad(v))) - ufl.dot(b, v)) * ufl.dx

    return SandboxForm(
        F,
        unknown=u,
        variables={u: KM.DISPLACEMENT},
        constants={
            E: ("Properties", KM.YOUNG_MODULUS),
            nu: ("Properties", KM.POISSON_RATIO),
            b: ("Properties", KM.BODY_FORCE),
        },
        name=f"linear_elasticity_{cell_name}_P{degree}",
    )


class TestLinearElasticity(KratosUnittest.TestCase):

    @KratosUnittest.skipUnless(_has_fenicsx(), "FEniCSx packages not installed")
    def test_2d_and_3d_elasticity_patch_tests(self):
        E_val = 210e3
        nu_val = 0.3

        # 2D P2 quadratic displacement patch test: u = [0.01*x + 0.02*y^2, -0.01*x*y + 0.03*y]
        # Wait: linear patch test is exact with b=0; let's test both P1/P2 linear patch test (b=0)
        for kratos_name, cell, deg, dim in [
            ("Triangle2D3", "triangle", 1, 2),
            ("Triangle2D6", "triangle", 2, 2),
            ("Quadrilateral2D4", "quadrilateral", 1, 2),
            ("Tetrahedra3D4", "tetrahedron", 1, 3),
            ("Hexahedra3D8", "hexahedron", 1, 3),
        ]:
            with self.subTest(geometry=kratos_name):
                model = KM.Model()
                mp = model.CreateModelPart(f"Patch_{kratos_name}")
                mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
                props = mp.GetProperties()[1]
                props.SetValue(KM.YOUNG_MODULUS, E_val)
                props.SetValue(KM.POISSON_RATIO, nu_val)
                props.SetValue(KM.BODY_FORCE, KM.Array3([0.0, 0.0, 0.0]))

                form = _make_linear_elasticity_form(cell, deg, dim)
                form.register(mp, properties=props)

                if dim == 2:
                    create_unit_square_mesh(mp, 3, 3, kratos_name, form.element_name, props)
                else:
                    create_unit_cube_mesh(mp, 2, 2, 2, kratos_name, form.element_name, props)

                KM.VariableUtils().AddDof(KM.DISPLACEMENT_X, mp)
                KM.VariableUtils().AddDof(KM.DISPLACEMENT_Y, mp)
                if dim == 3:
                    KM.VariableUtils().AddDof(KM.DISPLACEMENT_Z, mp)

                def u_lin(node):
                    ux = 0.01 * node.X0 + 0.02 * node.Y0 + (0.005 * node.Z0 if dim == 3 else 0.0)
                    uy = -0.015 * node.X0 + 0.03 * node.Y0 - (0.01 * node.Z0 if dim == 3 else 0.0)
                    uz = 0.007 * node.X0 - 0.008 * node.Y0 + 0.02 * node.Z0 if dim == 3 else 0.0
                    return ux, uy, uz

                eps = 1e-12
                for node in mp.Nodes:
                    on_bdry = (
                        abs(node.X0) < eps or abs(node.X0 - 1.0) < eps
                        or abs(node.Y0) < eps or abs(node.Y0 - 1.0) < eps
                        or (dim == 3 and (abs(node.Z0) < eps or abs(node.Z0 - 1.0) < eps))
                    )
                    if on_bdry:
                        ux, uy, uz = u_lin(node)
                        node.Fix(KM.DISPLACEMENT_X)
                        node.Fix(KM.DISPLACEMENT_Y)
                        node.SetSolutionStepValue(KM.DISPLACEMENT_X, ux)
                        node.SetSolutionStepValue(KM.DISPLACEMENT_Y, uy)
                        if dim == 3:
                            node.Fix(KM.DISPLACEMENT_Z)
                            node.SetSolutionStepValue(KM.DISPLACEMENT_Z, uz)

                strategy = create_newton_raphson_strategy(mp, max_iterations=5)
                strategy.Solve()

                for node in mp.Nodes:
                    ux, uy, uz = u_lin(node)
                    self.assertAlmostEqual(node.GetSolutionStepValue(KM.DISPLACEMENT_X), ux, places=10)
                    self.assertAlmostEqual(node.GetSolutionStepValue(KM.DISPLACEMENT_Y), uy, places=10)
                    if dim == 3:
                        self.assertAlmostEqual(node.GetSolutionStepValue(KM.DISPLACEMENT_Z), uz, places=10)

    @KratosUnittest.skipUnless(_has_fenicsx(), "FEniCSx packages not installed")
    @KratosUnittest.skipIfApplicationsNotAvailable("StructuralMechanicsApplication")
    def test_elasticity_matches_structural_mechanics_small_displacement(self):
        E_val = 200e3
        nu_val = 0.25
        body = [0.0, -9.81, 0.0]

        # 1. StructuralMechanics SmallDisplacementElement2D3N (plane strain, thickness=1, density=1)
        ref_model = KM.Model()
        ref_mp = ref_model.CreateModelPart("RefElast")
        ref_mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
        ref_mp.AddNodalSolutionStepVariable(KM.REACTION)
        ref_mp.AddNodalSolutionStepVariable(KM.VOLUME_ACCELERATION)
        ref_mp.ProcessInfo[KM.DOMAIN_SIZE] = 2

        ref_props = ref_mp.GetProperties()[1]
        ref_props.SetValue(KM.YOUNG_MODULUS, E_val)
        ref_props.SetValue(KM.POISSON_RATIO, nu_val)
        ref_props.SetValue(KM.THICKNESS, 1.0)
        ref_props.SetValue(KM.DENSITY, 1.0)
        ref_props.SetValue(KM.CONSTITUTIVE_LAW, SMA.LinearElasticPlaneStrain2DLaw())

        create_unit_square_mesh(ref_mp, 6, 6, "Triangle2D3", "SmallDisplacementElement2D3N", ref_props)
        KM.VariableUtils().AddDof(KM.DISPLACEMENT_X, KM.REACTION_X, ref_mp)
        KM.VariableUtils().AddDof(KM.DISPLACEMENT_Y, KM.REACTION_Y, ref_mp)
        KM.VariableUtils().AddDof(KM.DISPLACEMENT_Z, KM.REACTION_Z, ref_mp)
        for node in ref_mp.Nodes:
            node.SetSolutionStepValue(KM.VOLUME_ACCELERATION, KM.Array3(body))
            if abs(node.X0) < 1e-12:
                node.Fix(KM.DISPLACEMENT_X)
                node.Fix(KM.DISPLACEMENT_Y)
            elif abs(node.X0 - 1.0) < 1e-12:
                node.Fix(KM.DISPLACEMENT_X)
                node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0.01)

        create_newton_raphson_strategy(ref_mp, max_iterations=5).Solve()

        # 2. SandboxApplication UFL linear elasticity
        sb_model = KM.Model()
        sb_mp = sb_model.CreateModelPart("SandboxElast")
        sb_mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
        sb_props = sb_mp.GetProperties()[1]
        sb_props.SetValue(KM.YOUNG_MODULUS, E_val)
        sb_props.SetValue(KM.POISSON_RATIO, nu_val)
        sb_props.SetValue(KM.BODY_FORCE, KM.Array3(body))

        form = _make_linear_elasticity_form("triangle", 1, 2)
        form.register(sb_mp, properties=sb_props, element_name="SandboxElasticity2D3N")
        create_unit_square_mesh(sb_mp, 6, 6, "Triangle2D3", "SandboxElasticity2D3N", sb_props)
        KM.VariableUtils().AddDof(KM.DISPLACEMENT_X, sb_mp)
        KM.VariableUtils().AddDof(KM.DISPLACEMENT_Y, sb_mp)
        for node in sb_mp.Nodes:
            if abs(node.X0) < 1e-12:
                node.Fix(KM.DISPLACEMENT_X)
                node.Fix(KM.DISPLACEMENT_Y)
            elif abs(node.X0 - 1.0) < 1e-12:
                node.Fix(KM.DISPLACEMENT_X)
                node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0.01)

        create_newton_raphson_strategy(sb_mp, max_iterations=5).Solve()

        max_diff = 0.0
        for rn, sn in zip(ref_mp.Nodes, sb_mp.Nodes):
            dx = abs(rn.GetSolutionStepValue(KM.DISPLACEMENT_X) - sn.GetSolutionStepValue(KM.DISPLACEMENT_X))
            dy = abs(rn.GetSolutionStepValue(KM.DISPLACEMENT_Y) - sn.GetSolutionStepValue(KM.DISPLACEMENT_Y))
            max_diff = max(max_diff, dx, dy)
        self.assertLess(max_diff, 1e-10)


if __name__ == "__main__":
    KratosUnittest.main()
