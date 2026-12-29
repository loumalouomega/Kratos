"""Phase 7 tests: equal-order P1-P1 stabilised Stokes (PSPG) and Navier-Stokes (SUPG/PSPG) cavity."""

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as KratosUtils

from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
    create_unit_square_mesh,
)

if KratosUtils.CheckIfApplicationsAvailable("FluidDynamicsApplication"):
    import KratosMultiphysics.FluidDynamicsApplication as FDA


def _has_fenicsx():
    try:
        import basix.ufl  # noqa: F401
        import ffcx  # noqa: F401
        import ufl  # noqa: F401
        return True
    except ImportError:
        return False


def _apply_cavity_bcs(mp, lid_u: float = 1.0):
    eps = 1e-12
    for n in mp.Nodes:
        if abs(n.Y0 - 1.0) < eps and abs(n.X0) > eps and abs(n.X0 - 1.0) > eps:
            n.Fix(KM.VELOCITY_X)
            n.Fix(KM.VELOCITY_Y)
            n.SetSolutionStepValue(KM.VELOCITY_X, lid_u)
            n.SetSolutionStepValue(KM.VELOCITY_Y, 0.0)
        elif abs(n.X0) < eps or abs(n.X0 - 1.0) < eps or abs(n.Y0) < eps:
            n.Fix(KM.VELOCITY_X)
            n.Fix(KM.VELOCITY_Y)
            n.SetSolutionStepValue(KM.VELOCITY_X, 0.0)
            n.SetSolutionStepValue(KM.VELOCITY_Y, 0.0)
        if abs(n.X0) < eps and abs(n.Y0) < eps:
            n.Fix(KM.PRESSURE)
            n.SetSolutionStepValue(KM.PRESSURE, 0.0)


class TestStabilisedFlow(KratosUnittest.TestCase):

    @KratosUnittest.skipUnless(_has_fenicsx(), "FEniCSx packages not installed")
    @KratosUnittest.skipIfApplicationsNotAvailable("FluidDynamicsApplication")
    def test_stokes_p1_p1_pspg_cavity_vs_fluid_dynamics(self):
        import basix.ufl
        import ufl

        n_div = 10
        mu_val = 1.0

        # 1. SandboxApplication P1-P1 PSPG Stokes
        mesh = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
        V_u = basix.ufl.element("Lagrange", "triangle", 1, shape=(2,))
        V_p = basix.ufl.element("Lagrange", "triangle", 1)
        W = ufl.FunctionSpace(mesh, basix.ufl.mixed_element([V_u, V_p]))
        up = ufl.Coefficient(W)
        vq = ufl.TestFunction(W)
        u, p = ufl.split(up)
        v, q = ufl.split(vq)
        mu_c = ufl.Constant(mesh)

        import math
        # Match Kratos SymbolicStokes2D3N equivalent-circle size h_eq = sqrt(4*Area/pi)
        tau_pspg = (ufl.CellVolume(mesh) / math.pi) / mu_c
        eps_u = ufl.sym(ufl.grad(u))
        eps_v = ufl.sym(ufl.grad(v))
        F_stokes = (
            2.0 * mu_c * ufl.inner(eps_u, eps_v)
            - p * ufl.div(v)
            + q * ufl.div(u)
            + tau_pspg * ufl.dot(ufl.grad(p), ufl.grad(q))
        ) * ufl.dx

        sb_model = KM.Model()
        sb_mp = sb_model.CreateModelPart("SandboxStokes")
        sb_mp.AddNodalSolutionStepVariable(KM.VELOCITY)
        sb_mp.AddNodalSolutionStepVariable(KM.PRESSURE)
        sb_props = sb_mp.GetProperties()[1]
        sb_props.SetValue(KM.DYNAMIC_VISCOSITY, mu_val)

        form = SandboxForm(
            F_stokes,
            unknown=up,
            variables={up: (KM.VELOCITY, KM.PRESSURE)},
            constants={mu_c: ("Properties", KM.DYNAMIC_VISCOSITY)},
            metadata={"quadrature_degree": 2},
            name="stokes_p1_p1_pspg",
        )
        form.register(sb_mp, properties=sb_props, element_name="SandboxStokes2D3N")
        create_unit_square_mesh(sb_mp, n_div, n_div, "Triangle2D3", "SandboxStokes2D3N", sb_props)
        KM.VariableUtils().AddDof(KM.VELOCITY_X, sb_mp)
        KM.VariableUtils().AddDof(KM.VELOCITY_Y, sb_mp)
        KM.VariableUtils().AddDof(KM.PRESSURE, sb_mp)
        _apply_cavity_bcs(sb_mp, lid_u=1.0)
        create_newton_raphson_strategy(sb_mp, max_iterations=5).Solve()

        # 2. FluidDynamicsApplication SymbolicStokes2D3N on identical mesh
        fd_model = KM.Model()
        fd_mp = fd_model.CreateModelPart("FluidStokes", 3)
        for var in (
            KM.VELOCITY,
            KM.ACCELERATION,
            KM.MESH_VELOCITY,
            KM.PRESSURE,
            KM.BODY_FORCE,
            KM.REACTION,
            KM.REACTION_WATER_PRESSURE,
        ):
            fd_mp.AddNodalSolutionStepVariable(var)
        fd_mp.ProcessInfo[KM.DYNAMIC_TAU] = 0.0
        fd_mp.ProcessInfo[KM.DELTA_TIME] = 1.0
        fd_mp.ProcessInfo[KM.BDF_COEFFICIENTS] = KM.Vector([0.0, 0.0, 0.0])
        fd_props = fd_mp.GetProperties()[1]
        fd_props.SetValue(KM.DENSITY, 1.0)
        fd_props.SetValue(KM.DYNAMIC_VISCOSITY, mu_val)
        fd_props.SetValue(KM.CONSTITUTIVE_LAW, FDA.Newtonian2DLaw())

        create_unit_square_mesh(fd_mp, n_div, n_div, "Triangle2D3", "SymbolicStokes2D3N", fd_props)
        KM.VariableUtils().AddDof(KM.VELOCITY_X, KM.REACTION_X, fd_mp)
        KM.VariableUtils().AddDof(KM.VELOCITY_Y, KM.REACTION_Y, fd_mp)
        KM.VariableUtils().AddDof(KM.VELOCITY_Z, KM.REACTION_Z, fd_mp)
        KM.VariableUtils().AddDof(KM.PRESSURE, KM.REACTION_WATER_PRESSURE, fd_mp)
        _apply_cavity_bcs(fd_mp, lid_u=1.0)
        create_newton_raphson_strategy(fd_mp, max_iterations=5).Solve()

        # Compare velocity fields across all nodes
        u_sb = np.array([
            [n.GetSolutionStepValue(KM.VELOCITY_X), n.GetSolutionStepValue(KM.VELOCITY_Y)]
            for n in sb_mp.Nodes
        ])
        u_fd = np.array([
            [n.GetSolutionStepValue(KM.VELOCITY_X), n.GetSolutionStepValue(KM.VELOCITY_Y)]
            for n in fd_mp.Nodes
        ])
        rel_vel_diff = np.linalg.norm(u_sb - u_fd) / np.linalg.norm(u_fd)
        self.assertLess(rel_vel_diff, 0.05)

        # Verify cavity center return flow signature
        mid_sb = [n for n in sb_mp.Nodes if abs(n.X0 - 0.5) < 1e-6 and abs(n.Y0 - 0.5) < 1e-6][0]
        self.assertLess(mid_sb.GetSolutionStepValue(KM.VELOCITY_X), -0.15)

    @KratosUnittest.skipUnless(_has_fenicsx(), "FEniCSx packages not installed")
    def test_navier_stokes_p1_p1_supg_pspg_cavity(self):
        import basix.ufl
        import ufl

        n_div = 10
        rho_val = 100.0  # Re = 100
        mu_val = 1.0

        mesh = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
        V_u = basix.ufl.element("Lagrange", "triangle", 1, shape=(2,))
        V_p = basix.ufl.element("Lagrange", "triangle", 1)
        W = ufl.FunctionSpace(mesh, basix.ufl.mixed_element([V_u, V_p]))
        up = ufl.Coefficient(W)
        vq = ufl.TestFunction(W)
        u, p = ufl.split(up)
        v, q = ufl.split(vq)
        rho_c = ufl.Constant(mesh)
        mu_c = ufl.Constant(mesh)

        h = ufl.CellDiameter(mesh)
        u_mag = ufl.sqrt(ufl.dot(u, u) + 1e-10)
        tau = 1.0 / ufl.sqrt((2.0 * rho_c * u_mag / h) ** 2 + (4.0 * mu_c / (h ** 2)) ** 2)

        conv = ufl.dot(ufl.grad(u), u)
        r_m = rho_c * conv + ufl.grad(p)
        eps_u = ufl.sym(ufl.grad(u))
        eps_v = ufl.sym(ufl.grad(v))
        F_ns = (
            rho_c * ufl.dot(conv, v)
            + 2.0 * mu_c * ufl.inner(eps_u, eps_v)
            - p * ufl.div(v)
            + q * ufl.div(u)
            + tau * ufl.dot(r_m, rho_c * ufl.dot(ufl.grad(v), u) + ufl.grad(q))
        ) * ufl.dx

        model = KM.Model()
        mp = model.CreateModelPart("SandboxNS")
        mp.AddNodalSolutionStepVariable(KM.VELOCITY)
        mp.AddNodalSolutionStepVariable(KM.PRESSURE)
        props = mp.GetProperties()[1]
        props.SetValue(KM.DENSITY, rho_val)
        props.SetValue(KM.DYNAMIC_VISCOSITY, mu_val)

        form = SandboxForm(
            F_ns,
            unknown=up,
            variables={up: (KM.VELOCITY, KM.PRESSURE)},
            constants={
                rho_c: ("Properties", KM.DENSITY),
                mu_c: ("Properties", KM.DYNAMIC_VISCOSITY),
            },
            metadata={"quadrature_degree": 3},
            name="navier_stokes_p1_p1_supg_pspg",
        )
        form.register(mp, properties=props, element_name="SandboxNS2D3N")
        create_unit_square_mesh(mp, n_div, n_div, "Triangle2D3", "SandboxNS2D3N", props)
        KM.VariableUtils().AddDof(KM.VELOCITY_X, mp)
        KM.VariableUtils().AddDof(KM.VELOCITY_Y, mp)
        KM.VariableUtils().AddDof(KM.PRESSURE, mp)
        _apply_cavity_bcs(mp, lid_u=1.0)

        strategy = create_newton_raphson_strategy(mp, max_iterations=20, abs_tol=1e-10)
        strategy.Solve()

        # Verify physical Re=100 lid-driven cavity return flow and finite pressure
        mid = [n for n in mp.Nodes if abs(n.X0 - 0.5) < 1e-6 and abs(n.Y0 - 0.5) < 1e-6][0]
        ux_mid = mid.GetSolutionStepValue(KM.VELOCITY_X)
        self.assertLess(ux_mid, -0.10)
        self.assertGreater(ux_mid, -0.40)
        for n in mp.Nodes:
            self.assertTrue(np.isfinite(n.GetSolutionStepValue(KM.VELOCITY_X)))
            self.assertTrue(np.isfinite(n.GetSolutionStepValue(KM.VELOCITY_Y)))
            self.assertTrue(np.isfinite(n.GetSolutionStepValue(KM.PRESSURE)))


if __name__ == "__main__":
    KratosUnittest.main()
