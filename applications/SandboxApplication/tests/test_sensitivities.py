"""Pure BSD-3-Clause tests for Section 7.4: Automatic Adjoint & Shape/Parameter Sensitivities.

Verifies (with ufl/ffcx/basix blocked):
  1. Non-symmetric 2D advection-diffusion (`K^T != K`) parameter & nodal shape sensitivities
     (including explicit spatial coordinate dependence and gradient-based objectives) vs full
     re-solve central finite differences (< 1e-6).
  2. Nonlinear diffusion around a converged Newton-Raphson state: exact parameter & shape
     sensitivities vs full nonlinear re-solve central FD (< 1e-6).
  3. 2D plane-strain elasticity on `Quadrilateral2D4`: exact compliance sensitivity
     `dC/dE == -C/E` (< 1e-10), `dC/dnu`, and nodal shape gradients vs central FD (< 1e-6),
     plus `assemble_transposed_lhs=True` verification.
"""

from __future__ import annotations

import contextlib
import sys
import tempfile
from pathlib import Path

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.SandboxApplication as Sandbox

from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
)
from KratosMultiphysics.SandboxApplication.sensitivities import SandboxAdjointSensitivity


@contextlib.contextmanager
def _block_fenics_imports():
    blocked = ("ufl", "ffcx", "basix", "basix.ufl")
    saved = {m: sys.modules.get(m) for m in blocked}
    for m in blocked:
        sys.modules[m] = None
    try:
        yield
    finally:
        for m, old in saved.items():
            if old is None:
                sys.modules.pop(m, None)
            else:
                sys.modules[m] = old


def _build_tri_grid(nx: int, ny: int, var, elem_name: str, props_setup, fix_boundary=True):
    model = KM.Model()
    mp = model.CreateModelPart("Domain", 2)
    mp.AddNodalSolutionStepVariable(var)
    props = mp.CreateNewProperties(1)
    props_setup(props)

    node_ids = {}
    nid = 1
    for iy in range(ny + 1):
        for ix in range(nx + 1):
            x = ix / nx
            y = iy / ny
            # Slightly perturb interior nodes to test non-uniform triangles
            if 0 < ix < nx and 0 < iy < ny:
                x += 0.03 * np.sin(np.pi * x) * np.sin(np.pi * y)
                y -= 0.02 * np.sin(np.pi * x) * np.sin(np.pi * y)
            node = mp.CreateNewNode(nid, x, y, 0.0)
            node.AddDof(var)
            node.SetSolutionStepValue(var, 0, 0.0)
            if fix_boundary and (ix == 0 or ix == nx or iy == 0 or iy == ny):
                node.Fix(var)
                node.SetSolutionStepValue(var, 0, 0.2 * x + 0.1 * y)
            node_ids[(ix, iy)] = nid
            nid += 1

    eid = 1
    for iy in range(ny):
        for ix in range(nx):
            n00 = node_ids[(ix, iy)]
            n10 = node_ids[(ix + 1, iy)]
            n11 = node_ids[(ix + 1, iy + 1)]
            n01 = node_ids[(ix, iy + 1)]
            mp.CreateNewElement(elem_name, eid, [n00, n10, n11], props)
            eid += 1
            mp.CreateNewElement(elem_name, eid, [n00, n11, n01], props)
            eid += 1

    return model, mp, props


def _build_quad_elasticity_grid(nx: int, ny: int, elem_name: str, E: float, nu: float, by: float):
    model = KM.Model()
    mp = model.CreateModelPart("Solid", 2)
    mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
    props = mp.CreateNewProperties(1)
    props[KM.YOUNG_MODULUS] = E
    props[KM.POISSON_RATIO] = nu
    props[KM.BODY_FORCE] = KM.Array3([0.0, by, 0.0])

    node_ids = {}
    nid = 1
    for iy in range(ny + 1):
        for ix in range(nx + 1):
            x = 2.0 * ix / nx
            y = 1.0 * iy / ny
            if 0 < ix < nx and 0 < iy < ny:
                y += 0.04 * x * (2.0 - x)
            node = mp.CreateNewNode(nid, x, y, 0.0)
            node.AddDof(KM.DISPLACEMENT_X)
            node.AddDof(KM.DISPLACEMENT_Y)
            node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0, 0.0)
            node.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0, 0.0)
            if ix == 0:
                node.Fix(KM.DISPLACEMENT_X)
                node.Fix(KM.DISPLACEMENT_Y)
            node_ids[(ix, iy)] = nid
            nid += 1

    eid = 1
    for iy in range(ny):
        for ix in range(nx):
            mp.CreateNewElement(
                elem_name,
                eid,
                [
                    node_ids[(ix, iy)],
                    node_ids[(ix + 1, iy)],
                    node_ids[(ix + 1, iy + 1)],
                    node_ids[(ix, iy + 1)],
                ],
                props,
            )
            eid += 1

    return model, mp, props


def _reset_and_solve(mp, strategy, var, is_vector=False):
    for node in mp.Nodes:
        if is_vector:
            if not node.IsFixed(KM.DISPLACEMENT_X):
                node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0, 0.0)
            if not node.IsFixed(KM.DISPLACEMENT_Y):
                node.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0, 0.0)
        else:
            if not node.IsFixed(var):
                node.SetSolutionStepValue(var, 0, 0.0)
    strategy.Solve()


class TestAdjointAndSensitivities(KratosUnittest.TestCase):
    def setUp(self):
        self._tmpdir = tempfile.TemporaryDirectory()
        self.cache_dir = Path(self._tmpdir.name)

    def tearDown(self):
        self._tmpdir.cleanup()

    def test_advection_diffusion_nonsymmetric_parameter_and_shape_sensitivities(self):
        """Non-symmetric 2D advection-diffusion: exact adjoint parameter & shape gradients vs central FD."""
        with _block_fenics_imports():
            mesh = dsl.Mesh("Triangle2D3")
            V = dsl.FunctionSpace(mesh, degree=1)
            u = dsl.Coefficient(V, name="u")
            v = dsl.TestFunction(V, name="v")
            k = dsl.Constant(mesh, name="k")
            q0 = dsl.Constant(mesh, name="q0")
            bx = dsl.Constant(mesh, name="bx")
            by = dsl.Constant(mesh, name="by")
            x = dsl.SpatialCoordinate(mesh)

            f_expr = q0 * (1.0 + 0.4 * x[0] + 0.3 * x[1])
            F = (
                k * dsl.inner(dsl.grad(u), dsl.grad(v))
                + (bx * dsl.grad(u)[0] + by * dsl.grad(u)[1]) * v
                - f_expr * v
            ) * dsl.dx

            # Objective depends explicitly on u, grad(u), k, and x
            J = (
                0.5 * u * u
                + 0.25 * dsl.inner(dsl.grad(u), dsl.grad(u))
                + 0.1 * k * u * (1.0 + 0.2 * x[0])
            ) * dsl.dx

            consts = {
                k: ("Properties", KM.CONDUCTIVITY),
                q0: ("Properties", KM.HEAT_FLUX),
                bx: 2.0,
                by: -1.5,
            }
            form = SandboxForm(
                F,
                unknown=u,
                variables={u: KM.TEMPERATURE},
                constants=consts,
                parameter_sensitivities=[k, q0],
                shape_sensitivity=True,
                cache_dir=self.cache_dir,
                name="adv_diff_sens",
            )

            _, mp, props = _build_tri_grid(
                3, 3, KM.TEMPERATURE, "SandboxElement2D3N",
                lambda p: (p.SetValue(KM.CONDUCTIVITY, 0.8), p.SetValue(KM.HEAT_FLUX, 3.5)),
            )
            form.register(mp)
            strategy = create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12)
            strategy.Check()
            strategy.Solve()

            # Verify non-symmetry and assemble_transposed_lhs consistency on first element
            elem0 = next(iter(mp.Elements))
            lhs0 = KM.Matrix()
            elem0.CalculateLeftHandSide(lhs0, mp.ProcessInfo)
            K0 = np.array(lhs0, dtype=np.float64)
            self.assertGreater(np.linalg.norm(K0 - K0.T), 1e-3, "Expected non-symmetric advection matrix")
            dlhs0 = np.array(
                Sandbox.calculate_element_first_derivatives_lhs(elem0, mp.ProcessInfo),
                dtype=np.float64,
            )
            self.assertLess(np.max(np.abs(dlhs0 - (-K0.T))), 1e-12)

            form_tr = SandboxForm(
                F,
                unknown=u,
                variables={u: KM.TEMPERATURE},
                constants=consts,
                assemble_transposed_lhs=True,
                cache_dir=self.cache_dir,
                name="adv_diff_tr",
            )
            form_tr.compile()
            props.SetValue(Sandbox.SANDBOX_KERNEL_ID, form_tr.kernel_id)
            props.SetValue(Sandbox.SANDBOX_KERNEL_KEY, form_tr.bundle.key)
            lhs_tr = KM.Matrix()
            elem0.CalculateLeftHandSide(lhs_tr, mp.ProcessInfo)
            self.assertLess(np.max(np.abs(np.array(lhs_tr, dtype=np.float64) - K0.T)), 1e-12)
            # Restore primal kernel
            props.SetValue(Sandbox.SANDBOX_KERNEL_ID, form.kernel_id)
            props.SetValue(Sandbox.SANDBOX_KERNEL_KEY, form.bundle.key)

            sens = SandboxAdjointSensitivity(form, J, shape_sensitivity=True, cache_dir=self.cache_dir)
            lam, dof_map = sens.solve_adjoint(mp)
            p_grads = sens.compute_parameter_sensitivities(mp, lam, dof_map)
            x_grads = sens.compute_shape_sensitivities(mp, lam, dof_map, store_on_nodes=True)

            # Check parameter sensitivities against central FD
            eps = 1e-6
            for kvar, base_val in ((KM.CONDUCTIVITY, 0.8), (KM.HEAT_FLUX, 3.5)):
                props.SetValue(kvar, base_val + eps)
                _reset_and_solve(mp, strategy, KM.TEMPERATURE)
                j_plus = sens.evaluate_objective(mp)
                props.SetValue(kvar, base_val - eps)
                _reset_and_solve(mp, strategy, KM.TEMPERATURE)
                j_minus = sens.evaluate_objective(mp)
                props.SetValue(kvar, base_val)
                fd = (j_plus - j_minus) / (2.0 * eps)
                adj = p_grads[kvar.Name()]
                rel_err = abs(adj - fd) / max(1.0, abs(fd))
                self.assertLess(rel_err, 1e-6, f"Param {kvar.Name()}: adj={adj} vs fd={fd}")

            # Check shape sensitivities on both interior and boundary nodes against central FD
            test_nodes = [mp.GetNode(6), mp.GetNode(11), mp.GetNode(2)]
            for node in test_nodes:
                saved_s = node.GetValue(KM.SHAPE_SENSITIVITY)
                self.assertLess(np.max(np.abs(np.array(saved_s) - x_grads[int(node.Id)])), 1e-14)
                x0, y0 = float(node.X0), float(node.Y0)
                for d in (0, 1):
                    for sign in (+1.0, -1.0):
                        if d == 0:
                            node.X0 = x0 + sign * eps
                            node.X = x0 + sign * eps
                        else:
                            node.Y0 = y0 + sign * eps
                            node.Y = y0 + sign * eps
                        _reset_and_solve(mp, strategy, KM.TEMPERATURE)
                        val = sens.evaluate_objective(mp)
                        if sign > 0:
                            j_p = val
                        else:
                            j_m = val
                    node.X0, node.X = x0, x0
                    node.Y0, node.Y = y0, y0
                    fd = (j_p - j_m) / (2.0 * eps)
                    adj = x_grads[int(node.Id)][d]
                    rel_err = abs(adj - fd) / max(1.0, abs(fd))
                    self.assertLess(
                        rel_err, 1e-6,
                        f"Node {node.Id} dir {d}: adj={adj} vs fd={fd}",
                    )

    def test_nonlinear_diffusion_parameter_and_shape_sensitivities(self):
        """Nonlinear diffusion `(1 + 2 u^2)` solved via Newton: exact parameter & shape sensitivities vs FD."""
        with _block_fenics_imports():
            mesh = dsl.Mesh("Triangle2D3")
            V = dsl.FunctionSpace(mesh, degree=1)
            u = dsl.Coefficient(V, name="u")
            v = dsl.TestFunction(V, name="v")
            k = dsl.Constant(mesh, name="k")
            f = dsl.Constant(mesh, name="f")

            F = (k * (1.0 + 2.0 * u * u) * dsl.inner(dsl.grad(u), dsl.grad(v)) - f * v) * dsl.dx
            J = (u * u * u + 0.5 * u * u) * dsl.dx

            form = SandboxForm(
                F,
                unknown=u,
                variables={u: KM.TEMPERATURE},
                constants={k: ("Properties", KM.CONDUCTIVITY), f: ("Properties", KM.HEAT_FLUX)},
                parameter_sensitivities=[k, f],
                shape_sensitivity=True,
                cache_dir=self.cache_dir,
                name="nl_diff_sens",
            )

            _, mp, props = _build_tri_grid(
                3, 3, KM.TEMPERATURE, "SandboxElement2D3N",
                lambda p: (p.SetValue(KM.CONDUCTIVITY, 1.2), p.SetValue(KM.HEAT_FLUX, 5.0)),
            )
            form.register(mp)
            strategy = create_newton_raphson_strategy(mp, max_iterations=20, rel_tol=1e-12, abs_tol=1e-12)
            strategy.Check()
            strategy.Solve()

            sens = SandboxAdjointSensitivity(form, J, shape_sensitivity=True, cache_dir=self.cache_dir)
            lam, dof_map = sens.solve_adjoint(mp)
            p_grads = sens.compute_parameter_sensitivities(mp, lam, dof_map)
            x_grads = sens.compute_shape_sensitivities(mp, lam, dof_map)

            eps = 1e-6
            for kvar, base_val in ((KM.CONDUCTIVITY, 1.2), (KM.HEAT_FLUX, 5.0)):
                props.SetValue(kvar, base_val + eps)
                _reset_and_solve(mp, strategy, KM.TEMPERATURE)
                j_p = sens.evaluate_objective(mp)
                props.SetValue(kvar, base_val - eps)
                _reset_and_solve(mp, strategy, KM.TEMPERATURE)
                j_m = sens.evaluate_objective(mp)
                props.SetValue(kvar, base_val)
                fd = (j_p - j_m) / (2.0 * eps)
                adj = p_grads[kvar.Name()]
                self.assertLess(abs(adj - fd) / max(1.0, abs(fd)), 1e-6)

            # Check shape gradient on an interior node
            node = mp.GetNode(6)
            x0, y0 = float(node.X0), float(node.Y0)
            for d in (0, 1):
                for sign in (+1.0, -1.0):
                    if d == 0:
                        node.X0 = x0 + sign * eps
                        node.X = x0 + sign * eps
                    else:
                        node.Y0 = y0 + sign * eps
                        node.Y = y0 + sign * eps
                    _reset_and_solve(mp, strategy, KM.TEMPERATURE)
                    val = sens.evaluate_objective(mp)
                    if sign > 0:
                        j_p = val
                    else:
                        j_m = val
                node.X0, node.X = x0, x0
                node.Y0, node.Y = y0, y0
                fd = (j_p - j_m) / (2.0 * eps)
                adj = x_grads[int(node.Id)][d]
                self.assertLess(abs(adj - fd) / max(1.0, abs(fd)), 1e-6)

    def test_elasticity_quad4_compliance_parameter_and_shape_sensitivities(self):
        """2D plane-strain Q1 elasticity: exact dC/dE == -C/E (<1e-10), dC/dnu & shape sensitivities vs FD."""
        with _block_fenics_imports():
            mesh = dsl.Mesh("Quadrilateral2D4")
            V = dsl.FunctionSpace(mesh, degree=1, shape=(2,))
            u = dsl.Coefficient(V, name="u")
            v = dsl.TestFunction(V, name="v")
            E = dsl.Constant(mesh, name="E")
            nu = dsl.Constant(mesh, name="nu")
            b = dsl.Constant(mesh, shape=(2,), name="b")

            lmbda = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
            mu = E / (2.0 * (1.0 + nu))
            eps_u = dsl.sym(dsl.grad(u))
            sigma = lmbda * dsl.tr(eps_u) * dsl.Identity(2) + 2.0 * mu * eps_u

            F = (dsl.inner(sigma, dsl.sym(dsl.grad(v))) - dsl.dot(b, v)) * dsl.dx
            # Compliance functional: C = int b . u dx
            J = dsl.dot(b, u) * dsl.dx

            E0, nu0, by0 = 1000.0, 0.28, -10.0
            form = SandboxForm(
                F,
                unknown=u,
                variables={u: KM.DISPLACEMENT},
                constants={
                    E: ("Properties", KM.YOUNG_MODULUS),
                    nu: ("Properties", KM.POISSON_RATIO),
                    b: ("Properties", KM.BODY_FORCE),
                },
                parameter_sensitivities=[E, nu],
                shape_sensitivity=True,
                cache_dir=self.cache_dir,
                name="elasticity_q4_sens",
            )

            _, mp, props = _build_quad_elasticity_grid(3, 2, "SandboxElement2D4N", E0, nu0, by0)
            form.register(mp)
            strategy = create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12)
            strategy.Check()
            strategy.Solve()

            sens = SandboxAdjointSensitivity(form, J, shape_sensitivity=True, cache_dir=self.cache_dir)
            C_val = sens.evaluate_objective(mp)
            lam, dof_map = sens.solve_adjoint(mp)
            p_grads = sens.compute_parameter_sensitivities(mp, lam, dof_map)
            x_grads = sens.compute_shape_sensitivities(mp, lam, dof_map)

            # Analytical identity for linear elasticity compliance: C ~ 1/E => dC/dE = -C / E
            dC_dE_exact = -C_val / E0
            self.assertLess(
                abs(p_grads["YOUNG_MODULUS"] - dC_dE_exact) / abs(dC_dE_exact),
                1e-10,
                f"dC/dE={p_grads['YOUNG_MODULUS']} vs exact -C/E={dC_dE_exact}",
            )

            # Central FD check for nu
            eps_nu = 1e-6
            props[KM.POISSON_RATIO] = nu0 + eps_nu
            _reset_and_solve(mp, strategy, KM.DISPLACEMENT, is_vector=True)
            j_p = sens.evaluate_objective(mp)
            props[KM.POISSON_RATIO] = nu0 - eps_nu
            _reset_and_solve(mp, strategy, KM.DISPLACEMENT, is_vector=True)
            j_m = sens.evaluate_objective(mp)
            props[KM.POISSON_RATIO] = nu0
            fd_nu = (j_p - j_m) / (2.0 * eps_nu)
            self.assertLess(abs(p_grads["POISSON_RATIO"] - fd_nu) / abs(fd_nu), 1e-6)

            # Central FD check for shape gradients on interior + free tip nodes
            eps_x = 1e-6
            for nid in (6, 8):
                node = mp.GetNode(nid)
                x0, y0 = float(node.X0), float(node.Y0)
                for d in (0, 1):
                    for sign in (+1.0, -1.0):
                        if d == 0:
                            node.X0 = x0 + sign * eps_x
                            node.X = x0 + sign * eps_x
                        else:
                            node.Y0 = y0 + sign * eps_x
                            node.Y = y0 + sign * eps_x
                        _reset_and_solve(mp, strategy, KM.DISPLACEMENT, is_vector=True)
                        val = sens.evaluate_objective(mp)
                        if sign > 0:
                            j_p = val
                        else:
                            j_m = val
                    node.X0, node.X = x0, x0
                    node.Y0, node.Y = y0, y0
                    fd = (j_p - j_m) / (2.0 * eps_x)
                    adj = x_grads[nid][d]
                    rel_err = abs(adj - fd) / max(1.0, abs(fd))
                    self.assertLess(
                        rel_err, 1e-6,
                        f"Quad4 node {nid} dir {d}: adj={adj} vs fd={fd}",
                    )


if __name__ == "__main__":
    KratosUnittest.main()
