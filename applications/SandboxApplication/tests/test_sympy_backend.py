"""Phase 8 tests: BSD-only SymPy fallback backend for Poisson and 2D linear elasticity."""

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as KratosUtils

from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
    create_unit_square_mesh,
)
from KratosMultiphysics.SandboxApplication.sympy_backend import SymPyFormSpec

if KratosUtils.CheckIfApplicationsAvailable("ConvectionDiffusionApplication"):
    import KratosMultiphysics.ConvectionDiffusionApplication as CDA  # noqa: F401
if KratosUtils.CheckIfApplicationsAvailable("StructuralMechanicsApplication"):
    import KratosMultiphysics.StructuralMechanicsApplication as SMA


def _has_sympy():
    try:
        import sympy  # noqa: F401
        return True
    except ImportError:
        return False


class TestSymPyBackend(KratosUnittest.TestCase):

    @KratosUnittest.skipUnless(_has_sympy(), "sympy not installed")
    @KratosUnittest.skipIfApplicationsNotAvailable("ConvectionDiffusionApplication")
    def test_sympy_poisson_matches_laplacian_element(self):
        k_val = 2.5
        f_val = 4.0

        def poisson_integrand(u, grad_u, v, grad_v, c):
            return c["k"] * (grad_u.T * grad_v)[0] - c["f"] * v

        spec = SymPyFormSpec(
            geometry="Triangle2D3",
            unknown_var=KM.TEMPERATURE,
            value_size=1,
            residual_integrand=poisson_integrand,
            constants=[
                ("k", "Properties", KM.CONDUCTIVITY, 1),
                ("f", "Properties", KM.HEAT_FLUX, 1),
            ],
        )

        # 1. SymPy backend SandboxElement
        sb_model = KM.Model()
        sb_mp = sb_model.CreateModelPart("SymPyPoisson")
        sb_mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
        sb_props = sb_mp.GetProperties()[1]
        sb_props.SetValue(KM.CONDUCTIVITY, k_val)
        sb_props.SetValue(KM.HEAT_FLUX, f_val)

        form = SandboxForm(spec, backend="sympy", name="sympy_poisson_tri1")
        form.register(sb_mp, properties=sb_props, element_name="SandboxSymPyPoisson2D3N")
        create_unit_square_mesh(sb_mp, 6, 6, "Triangle2D3", "SandboxSymPyPoisson2D3N", sb_props)
        KM.VariableUtils().AddDof(KM.TEMPERATURE, sb_mp)
        for n in sb_mp.Nodes:
            if abs(n.X0) < 1e-12 or abs(n.X0 - 1.0) < 1e-12 or abs(n.Y0) < 1e-12 or abs(n.Y0 - 1.0) < 1e-12:
                n.Fix(KM.TEMPERATURE)
                n.SetSolutionStepValue(KM.TEMPERATURE, 0.0)
        create_newton_raphson_strategy(sb_mp, max_iterations=5).Solve()

        # 2. Native LaplacianElement2D3N
        ref_model = KM.Model()
        ref_mp = ref_model.CreateModelPart("RefPoisson")
        ref_mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
        ref_mp.AddNodalSolutionStepVariable(KM.HEAT_FLUX)
        ref_mp.AddNodalSolutionStepVariable(KM.CONDUCTIVITY)
        settings = KM.ConvectionDiffusionSettings()
        settings.SetUnknownVariable(KM.TEMPERATURE)
        settings.SetDiffusionVariable(KM.CONDUCTIVITY)
        settings.SetVolumeSourceVariable(KM.HEAT_FLUX)
        ref_mp.ProcessInfo[KM.CONVECTION_DIFFUSION_SETTINGS] = settings
        ref_props = ref_mp.GetProperties()[1]
        ref_props.SetValue(KM.CONDUCTIVITY, k_val)
        create_unit_square_mesh(ref_mp, 6, 6, "Triangle2D3", "LaplacianElement2D3N", ref_props)
        KM.VariableUtils().AddDof(KM.TEMPERATURE, ref_mp)
        for n in ref_mp.Nodes:
            n.SetSolutionStepValue(KM.CONDUCTIVITY, k_val)
            n.SetSolutionStepValue(KM.HEAT_FLUX, f_val)
            if abs(n.X0) < 1e-12 or abs(n.X0 - 1.0) < 1e-12 or abs(n.Y0) < 1e-12 or abs(n.Y0 - 1.0) < 1e-12:
                n.Fix(KM.TEMPERATURE)
                n.SetSolutionStepValue(KM.TEMPERATURE, 0.0)
        create_newton_raphson_strategy(ref_mp, max_iterations=5).Solve()

        max_diff = max(
            abs(n_sb.GetSolutionStepValue(KM.TEMPERATURE) - n_ref.GetSolutionStepValue(KM.TEMPERATURE))
            for n_sb, n_ref in zip(sb_mp.Nodes, ref_mp.Nodes)
        )
        self.assertLess(max_diff, 1e-10)

    @KratosUnittest.skipUnless(_has_sympy(), "sympy not installed")
    @KratosUnittest.skipIfApplicationsNotAvailable("StructuralMechanicsApplication")
    def test_sympy_elasticity_matches_structural_mechanics(self):
        import sympy as sp

        E_val = 200e3
        nu_val = 0.25
        body = [0.0, -9.81, 0.0]

        def elasticity_integrand(u, grad_u, v, grad_v, c):
            E, nu, b = c["E"], c["nu"], c["b"]
            lam = E * nu / ((1 + nu) * (1 - 2 * nu))
            mu = E / (2 * (1 + nu))
            eps_u = sp.Rational(1, 2) * (grad_u + grad_u.T)
            eps_v = sp.Rational(1, 2) * (grad_v + grad_v.T)
            sig = lam * eps_u.trace() * sp.eye(2) + 2 * mu * eps_u
            # double contraction sig : eps_v - b . v
            inner = sum(sig[i, j] * eps_v[i, j] for i in range(2) for j in range(2))
            return inner - (b[0] * v[0] + b[1] * v[1])

        spec = SymPyFormSpec(
            geometry="Triangle2D3",
            unknown_var=KM.DISPLACEMENT,
            value_size=2,
            residual_integrand=elasticity_integrand,
            constants=[
                ("E", "Properties", KM.YOUNG_MODULUS, 1),
                ("nu", "Properties", KM.POISSON_RATIO, 1),
                ("b", "Properties", KM.BODY_FORCE, 2),
            ],
        )

        # 1. SymPy backend SandboxElement
        sb_model = KM.Model()
        sb_mp = sb_model.CreateModelPart("SymPyElast")
        sb_mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
        sb_props = sb_mp.GetProperties()[1]
        sb_props.SetValue(KM.YOUNG_MODULUS, E_val)
        sb_props.SetValue(KM.POISSON_RATIO, nu_val)
        sb_props.SetValue(KM.BODY_FORCE, KM.Array3(body))

        form = SandboxForm(spec, backend="sympy", name="sympy_elasticity_tri1")
        form.register(sb_mp, properties=sb_props, element_name="SandboxSymPyElast2D3N")
        create_unit_square_mesh(sb_mp, 6, 6, "Triangle2D3", "SandboxSymPyElast2D3N", sb_props)
        KM.VariableUtils().AddDof(KM.DISPLACEMENT_X, sb_mp)
        KM.VariableUtils().AddDof(KM.DISPLACEMENT_Y, sb_mp)
        for n in sb_mp.Nodes:
            if abs(n.X0) < 1e-12:
                n.Fix(KM.DISPLACEMENT_X)
                n.Fix(KM.DISPLACEMENT_Y)
            elif abs(n.X0 - 1.0) < 1e-12:
                n.Fix(KM.DISPLACEMENT_X)
                n.SetSolutionStepValue(KM.DISPLACEMENT_X, 0.01)
        create_newton_raphson_strategy(sb_mp, max_iterations=5).Solve()

        # 2. Native SmallDisplacementElement2D3N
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
        for n in ref_mp.Nodes:
            n.SetSolutionStepValue(KM.VOLUME_ACCELERATION, KM.Array3(body))
            if abs(n.X0) < 1e-12:
                n.Fix(KM.DISPLACEMENT_X)
                n.Fix(KM.DISPLACEMENT_Y)
            elif abs(n.X0 - 1.0) < 1e-12:
                n.Fix(KM.DISPLACEMENT_X)
                n.SetSolutionStepValue(KM.DISPLACEMENT_X, 0.01)
        create_newton_raphson_strategy(ref_mp, max_iterations=5).Solve()

        max_diff = max(
            max(
                abs(n_sb.GetSolutionStepValue(KM.DISPLACEMENT_X) - n_ref.GetSolutionStepValue(KM.DISPLACEMENT_X)),
                abs(n_sb.GetSolutionStepValue(KM.DISPLACEMENT_Y) - n_ref.GetSolutionStepValue(KM.DISPLACEMENT_Y)),
            )
            for n_sb, n_ref in zip(sb_mp.Nodes, ref_mp.Nodes)
        )
        self.assertLess(max_diff, 1e-10)


if __name__ == "__main__":
    KratosUnittest.main()
