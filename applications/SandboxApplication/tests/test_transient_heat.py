"""Phase 5 tests: transient heat MMS (BDF1 order 1, BDF2 order 2) and non-historical nodal coefficients."""

import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
    create_unit_square_mesh,
)


def _has_fenicsx():
    try:
        import basix.ufl  # noqa: F401
        import ffcx  # noqa: F401
        import ufl  # noqa: F401
        return True
    except ImportError:
        return False


def _run_transient_heat(scheme_name: str, n_steps: int, t_end: float = 0.4) -> float:
    """Solve du/dt - Delta(u) = f with u_ex(x,y,t) = exp(t)*(1 + 0.5*x + 0.3*y) and return max nodal error."""
    import basix.ufl
    import ufl

    mesh = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    V = ufl.FunctionSpace(mesh, basix.ufl.element("Lagrange", "triangle", 1))
    u = ufl.Coefficient(V)
    u_n = ufl.Coefficient(V)
    v = ufl.TestFunction(V)
    x = ufl.SpatialCoordinate(mesh)
    dt_c = ufl.Constant(mesh)
    t_c = ufl.Constant(mesh)

    # Spatial part is linear -> Delta(u) = 0, so spatial FEM error is identically zero.
    # Therefore observed error is purely temporal discretization error!
    spatial_ufl = 1.0 + 0.5 * x[0] + 0.3 * x[1]
    f_ufl = ufl.exp(t_c) * spatial_ufl

    if scheme_name == "bdf1":
        F = (
            ((u - u_n) / dt_c) * v
            + ufl.inner(ufl.grad(u), ufl.grad(v))
            - f_ufl * v
        ) * ufl.dx
        var_map = {u: KM.TEMPERATURE, u_n: (KM.TEMPERATURE, 1)}
        buf_size = 2
    elif scheme_name == "bdf2":
        u_nm1 = ufl.Coefficient(V)
        F = (
            ((1.5 * u - 2.0 * u_n + 0.5 * u_nm1) / dt_c) * v
            + ufl.inner(ufl.grad(u), ufl.grad(v))
            - f_ufl * v
        ) * ufl.dx
        var_map = {
            u: KM.TEMPERATURE,
            u_n: (KM.TEMPERATURE, 1),
            u_nm1: (KM.TEMPERATURE, 2),
        }
        buf_size = 3
    else:
        raise ValueError(scheme_name)

    def u_exact(node, t_val):
        return math.exp(t_val) * (1.0 + 0.5 * node.X0 + 0.3 * node.Y0)

    model = KM.Model()
    mp = model.CreateModelPart(f"Heat_{scheme_name}_{n_steps}")
    mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
    props = mp.GetProperties()[1]

    form = SandboxForm(
        F,
        unknown=u,
        variables=var_map,
        constants={
            dt_c: ("ProcessInfo", KM.DELTA_TIME),
            t_c: ("ProcessInfo", KM.TIME),
        },
        metadata={"quadrature_degree": 3},
        name=f"transient_heat_{scheme_name}",
    )
    form.register(mp, properties=props)
    create_unit_square_mesh(mp, 4, 4, "Triangle2D3", form.element_name, props)
    mp.SetBufferSize(buf_size)
    KM.VariableUtils().AddDof(KM.TEMPERATURE, mp)

    dt = t_end / n_steps
    mp.ProcessInfo[KM.DELTA_TIME] = dt
    mp.ProcessInfo[KM.TIME] = 0.0

    # Mark boundary nodes
    bdry_nodes = [
        n
        for n in mp.Nodes
        if abs(n.X0) < 1e-12
        or abs(n.X0 - 1.0) < 1e-12
        or abs(n.Y0) < 1e-12
        or abs(n.Y0 - 1.0) < 1e-12
    ]
    for n in bdry_nodes:
        n.Fix(KM.TEMPERATURE)

    # Initialize t = 0
    for n in mp.Nodes:
        val0 = u_exact(n, 0.0)
        for step in range(buf_size):
            n.SetSolutionStepValue(KM.TEMPERATURE, step, val0)

    strategy = create_newton_raphson_strategy(mp, max_iterations=5)

    start_step = 1
    if scheme_name == "bdf2":
        # Seed step 1 with exact solution at t = dt so BDF2 starts cleanly at step 2
        mp.CloneTimeStep(dt)
        mp.ProcessInfo[KM.TIME] = dt
        for n in mp.Nodes:
            n.SetSolutionStepValue(KM.TEMPERATURE, 0, u_exact(n, dt))
        start_step = 2

    for k in range(start_step, n_steps + 1):
        t_k = k * dt
        mp.CloneTimeStep(t_k)
        mp.ProcessInfo[KM.TIME] = t_k
        mp.ProcessInfo[KM.DELTA_TIME] = dt
        for n in bdry_nodes:
            n.SetSolutionStepValue(KM.TEMPERATURE, 0, u_exact(n, t_k))
        strategy.Solve()

    max_err = max(
        abs(n.GetSolutionStepValue(KM.TEMPERATURE, 0) - u_exact(n, t_end))
        for n in mp.Nodes
    )
    return float(max_err)


class TestTransientHeatAndCoefficients(KratosUnittest.TestCase):

    @KratosUnittest.skipUnless(_has_fenicsx(), "FEniCSx packages not installed")
    def test_bdf1_and_bdf2_temporal_convergence(self):
        # BDF1: O(dt^1)
        e1_coarse = _run_transient_heat("bdf1", n_steps=8)
        e1_fine = _run_transient_heat("bdf1", n_steps=16)
        ord_bdf1 = math.log(e1_coarse / e1_fine) / math.log(2.0)
        self.assertAlmostEqual(ord_bdf1, 1.0, delta=0.1)

        # BDF2: O(dt^2)
        e2_coarse = _run_transient_heat("bdf2", n_steps=8)
        e2_fine = _run_transient_heat("bdf2", n_steps=16)
        ord_bdf2 = math.log(e2_coarse / e2_fine) / math.log(2.0)
        self.assertAlmostEqual(ord_bdf2, 2.0, delta=0.1)

    @KratosUnittest.skipUnless(_has_fenicsx(), "FEniCSx packages not installed")
    def test_nodal_non_historical_coefficient(self):
        import basix.ufl
        import ufl

        # Spatially varying diffusivity k(x) = 1 + x stored as nodal NON-historical CONDUCTIVITY
        # Exact solution: u(x) = ln(1 + x) -> -d/dx((1+x) * 1/(1+x)) = 0!
        # Even simpler: u(x,y) = x, k(x) = 1 + 2x -> -div(k grad u) = -d/dx(1 + 2x) = -2 -> f = -2
        mesh = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
        V = ufl.FunctionSpace(mesh, basix.ufl.element("Lagrange", "triangle", 1))
        u = ufl.Coefficient(V)
        k_field = ufl.Coefficient(V)
        v = ufl.TestFunction(V)
        F = (k_field * ufl.inner(ufl.grad(u), ufl.grad(v)) - (-2.0) * v) * ufl.dx

        model = KM.Model()
        mp = model.CreateModelPart("NonHistCoeff")
        mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
        props = mp.GetProperties()[1]

        form = SandboxForm(
            F,
            unknown=u,
            variables={
                u: KM.TEMPERATURE,
                k_field: ("non_historical", KM.CONDUCTIVITY),
            },
            metadata={"quadrature_degree": 3},
            name="non_historical_diffusion",
        )
        form.register(mp, properties=props)
        create_unit_square_mesh(mp, 4, 4, "Triangle2D3", form.element_name, props)
        KM.VariableUtils().AddDof(KM.TEMPERATURE, mp)

        for node in mp.Nodes:
            node.SetValue(KM.CONDUCTIVITY, 1.0 + 2.0 * node.X0)
            if (
                abs(node.X0) < 1e-12
                or abs(node.X0 - 1.0) < 1e-12
                or abs(node.Y0) < 1e-12
                or abs(node.Y0 - 1.0) < 1e-12
            ):
                node.Fix(KM.TEMPERATURE)
                node.SetSolutionStepValue(KM.TEMPERATURE, node.X0)

        strategy = create_newton_raphson_strategy(mp, max_iterations=5)
        strategy.Solve()

        for node in mp.Nodes:
            self.assertAlmostEqual(node.GetSolutionStepValue(KM.TEMPERATURE), node.X0, places=10)


if __name__ == "__main__":
    KratosUnittest.main()
