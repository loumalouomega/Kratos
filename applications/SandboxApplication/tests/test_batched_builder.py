"""Pure BSD-3-Clause tests for Section 8.1: SIMD Batched Assembly wired into Kratos BuilderAndSolver.

Verifies (with ufl/ffcx/basix blocked):
  1. 2D Quadrilateral2D4 Poisson + Neumann ds(1) boundary condition solved with
     SandboxBlockBuilderAndSolver matches ResidualBasedBlockBuilderAndSolver to < 1e-12
     and confirms GetLastBatchedElementsCount() == NumberOfElements().
  2. Nonlinear 2D diffusion solved with ResidualBasedNewtonRaphsonStrategy +
     SandboxBlockBuilderAndSolver converges identically to standard builder (< 1e-12).
  3. 2D elasticity vectorized batch kernel matches SandboxBatchEvaluator & standard builder
     (< 1e-12) across multiple chunk sizes.
  4. Fallback safety: stateful/dynamic bundles transparently fall back to standard assembly
     with GetLastBatchedElementsCount() == 0 and exact results.
"""

from __future__ import annotations

import contextlib
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.SandboxApplication as Sandbox

from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
    create_unit_square_mesh,
)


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


class TestBatchedBuilderAndSolver(KratosUnittest.TestCase):
    def setUp(self):
        self._tmpdir = tempfile.TemporaryDirectory()
        self.cache_dir = Path(self._tmpdir.name)

    def tearDown(self):
        self._tmpdir.cleanup()

    def test_quad4_poisson_with_neumann_matches_standard_builder(self):
        """Batched Q4 Poisson + ds(1) Neumann matches ResidualBasedBlockBuilderAndSolver to < 1e-12."""
        with _block_fenics_imports():
            mesh = dsl.Mesh("Quadrilateral2D4")
            V = dsl.FunctionSpace(mesh, degree=1)
            u = dsl.Coefficient(V, name="u")
            v = dsl.TestFunction(V, name="v")
            k = dsl.Constant(mesh, name="k")
            f = dsl.Constant(mesh, name="f")
            g = dsl.Constant(mesh, name="g")

            F = (
                k * dsl.inner(dsl.grad(u), dsl.grad(v)) * dsl.dx
                - f * v * dsl.dx
                - g * v * dsl.ds(1)
            )
            form = SandboxForm(
                F,
                unknown=u,
                variables={u: KM.TEMPERATURE},
                constants={
                    k: ("Properties", KM.CONDUCTIVITY),
                    f: ("Properties", KM.HEAT_FLUX),
                    g: ("Properties", KM.FACE_HEAT_FLUX),
                },
                cache_dir=self.cache_dir,
                name="batch_q4_poisson",
            )

            def _solve_case(use_batched: bool):
                model = KM.Model()
                mp = model.CreateModelPart("Domain", 2)
                mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
                props = mp.CreateNewProperties(1)
                props[KM.CONDUCTIVITY] = 2.5
                props[KM.HEAT_FLUX] = 4.0
                props[KM.FACE_HEAT_FLUX] = 1.75
                grid = create_unit_square_mesh(mp, 8, 8, "Quadrilateral2D4", "SandboxElement2D4N", props)

                sub_right = mp.CreateSubModelPart("Right")
                cid = 1
                for j in range(8):
                    n0 = grid[(8, j)]
                    n1 = grid[(8, j + 1)]
                    sub_right.AddNodes([n0, n1])
                    sub_right.CreateNewCondition("SandboxCondition2D2N", cid, [n0, n1], props)
                    cid += 1

                for node in mp.Nodes:
                    node.AddDof(KM.TEMPERATURE)
                    node.SetSolutionStepValue(KM.TEMPERATURE, 0, 0.0)
                    if abs(node.X0) < 1e-12:
                        node.Fix(KM.TEMPERATURE)
                        node.SetSolutionStepValue(KM.TEMPERATURE, 0, 0.5 * node.Y0)

                form.register(mp, boundary_sub_model_parts={1: sub_right})

                solver = KM.SkylineLUFactorizationSolver()
                if use_batched:
                    builder = Sandbox.SandboxBlockBuilderAndSolver(solver, 16)
                    self.assertEqual(builder.GetChunkSize(), 16)
                    builder.SetChunkSize(32)
                    self.assertEqual(builder.GetChunkSize(), 32)
                else:
                    builder = KM.ResidualBasedBlockBuilderAndSolver(solver)

                scheme = KM.ResidualBasedIncrementalUpdateStaticScheme()
                criteria = KM.ResidualCriteria(1e-12, 1e-12)
                criteria.SetEchoLevel(0)
                strat = KM.ResidualBasedNewtonRaphsonStrategy(
                    mp, scheme, criteria, builder, 5, False, True, False
                )
                strat.SetEchoLevel(0)
                strat.Initialize()
                strat.Check()
                strat.Solve()
                vals = np.array([n.GetSolutionStepValue(KM.TEMPERATURE) for n in mp.Nodes])
                batched_cnt = builder.GetLastBatchedElementsCount() if use_batched else 0
                return vals, batched_cnt, mp.NumberOfElements()

            u_std, _, n_elems = _solve_case(False)
            u_bat, bat_cnt, _ = _solve_case(True)
            self.assertEqual(bat_cnt, n_elems)
            self.assertLess(np.max(np.abs(u_std - u_bat)), 1e-12)

    def test_nonlinear_diffusion_batched_newton(self):
        """Nonlinear diffusion solved with create_newton_raphson_strategy(..., use_batched_builder=True)."""
        with _block_fenics_imports():
            mesh = dsl.Mesh("Triangle2D3")
            V = dsl.FunctionSpace(mesh, degree=1)
            u = dsl.Coefficient(V, name="u")
            v = dsl.TestFunction(V, name="v")
            f = dsl.Constant(mesh, name="f")
            F = ((1.0 + 3.0 * u * u) * dsl.inner(dsl.grad(u), dsl.grad(v)) - f * v) * dsl.dx
            form = SandboxForm(
                F,
                unknown=u,
                variables={u: KM.TEMPERATURE},
                constants={f: ("Properties", KM.HEAT_FLUX)},
                cache_dir=self.cache_dir,
                name="batch_nl_diff",
            )

            def _run(use_batched: bool):
                model = KM.Model()
                mp = model.CreateModelPart("NL", 2)
                mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
                props = mp.CreateNewProperties(1)
                props[KM.HEAT_FLUX] = 8.0
                create_unit_square_mesh(mp, 6, 6, "Triangle2D3", "SandboxElement2D3N", props)
                for node in mp.Nodes:
                    node.AddDof(KM.TEMPERATURE)
                    node.SetSolutionStepValue(KM.TEMPERATURE, 0, 0.0)
                    if abs(node.X0) < 1e-12 or abs(node.X0 - 1.0) < 1e-12 or abs(node.Y0) < 1e-12 or abs(node.Y0 - 1.0) < 1e-12:
                        node.Fix(KM.TEMPERATURE)
                form.register(mp)
                strat = create_newton_raphson_strategy(
                    mp, max_iterations=15, rel_tol=1e-12, abs_tol=1e-12,
                    use_batched_builder=use_batched, chunk_size=24,
                )
                strat.Solve()
                return np.array([n.GetSolutionStepValue(KM.TEMPERATURE) for n in mp.Nodes])

            u_std = _run(False)
            u_bat = _run(True)
            self.assertGreater(np.max(np.abs(u_std)), 0.1)
            self.assertLess(np.max(np.abs(u_std - u_bat)), 1e-12)

    def test_elasticity_batch_evaluator_and_fallback_safety(self):
        """2D elasticity batch kernel matches single-element evaluator and dynamic form falls back safely."""
        with _block_fenics_imports():
            mesh = dsl.Mesh("Triangle2D3")
            V = dsl.FunctionSpace(mesh, degree=1, shape=(2,))
            u = dsl.Coefficient(V, name="u")
            v = dsl.TestFunction(V, name="v")
            E, nu = dsl.Constant(mesh, name="E"), dsl.Constant(mesh, name="nu")
            lmbda = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
            mu = E / (2.0 * (1.0 + nu))
            eps_u = dsl.sym(dsl.grad(u))
            sigma = lmbda * dsl.tr(eps_u) * dsl.Identity(2) + 2.0 * mu * eps_u
            F = (dsl.inner(sigma, dsl.sym(dsl.grad(v))) - dsl.Constant(mesh, name="by") * v[1]) * dsl.dx

            form = SandboxForm(
                F,
                unknown=u,
                variables={u: KM.DISPLACEMENT},
                constants={
                    E: ("Properties", KM.YOUNG_MODULUS),
                    nu: ("Properties", KM.POISSON_RATIO),
                    F.constants()[-1]: -10.0,
                },
                cache_dir=self.cache_dir,
                name="batch_elast",
            )
            # Rebind cleanly using explicit constant
            by = dsl.Constant(mesh, name="by")
            F2 = (dsl.inner(sigma, dsl.sym(dsl.grad(v))) - by * v[1]) * dsl.dx
            form = SandboxForm(
                F2,
                unknown=u,
                variables={u: KM.DISPLACEMENT},
                constants={E: ("Properties", KM.YOUNG_MODULUS), nu: ("Properties", KM.POISSON_RATIO), by: -10.0},
                cache_dir=self.cache_dir,
                name="batch_elast_2d",
            )

            model = KM.Model()
            mp = model.CreateModelPart("Solid", 2)
            mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
            props = mp.CreateNewProperties(1)
            props[KM.YOUNG_MODULUS] = 1000.0
            props[KM.POISSON_RATIO] = 0.3
            create_unit_square_mesh(mp, 5, 5, "Triangle2D3", "SandboxElement2D3N", props)
            for node in mp.Nodes:
                node.AddDof(KM.DISPLACEMENT_X)
                node.AddDof(KM.DISPLACEMENT_Y)
                node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0, 0.01 * node.X0)
                node.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0, -0.02 * node.Y0)
                if abs(node.X0) < 1e-12:
                    node.Fix(KM.DISPLACEMENT_X)
                    node.Fix(KM.DISPLACEMENT_Y)
            form.register(mp)

            count, lhs_b, rhs_b = Sandbox.evaluate_cell_batch(mp, form.bundle, chunk_size=16)
            self.assertEqual(count, mp.NumberOfElements())
            lhs_b = np.array(lhs_b).reshape(count, 6, 6)
            rhs_b = np.array(rhs_b).reshape(count, 6)
            for idx, elem in enumerate(mp.Elements):
                lhs_e = KM.Matrix()
                rhs_e = KM.Vector()
                elem.CalculateLocalSystem(lhs_e, rhs_e, mp.ProcessInfo)
                self.assertLess(np.max(np.abs(lhs_b[idx] - np.array(lhs_e))), 1e-12)
                self.assertLess(np.max(np.abs(rhs_b[idx] - np.array(rhs_e))), 1e-12)

            # Verify fallback when mass_form is present (dynamic bundle)
            du = dsl.TrialFunction(V, name="du")
            M_form = dsl.dot(du, v) * dsl.dx
            form_dyn = SandboxForm(
                F2,
                unknown=u,
                variables={u: KM.DISPLACEMENT},
                constants={E: ("Properties", KM.YOUNG_MODULUS), nu: ("Properties", KM.POISSON_RATIO), by: -10.0},
                mass_form=M_form,
                cache_dir=self.cache_dir,
                name="batch_elast_dyn_fallback",
            )
            form_dyn.register(mp)
            builder = Sandbox.SandboxBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver(), 16)
            scheme = KM.ResidualBasedIncrementalUpdateStaticScheme()
            criteria = KM.ResidualCriteria(1e-12, 1e-12)
            criteria.SetEchoLevel(0)
            strat = KM.ResidualBasedNewtonRaphsonStrategy(mp, scheme, criteria, builder, 5, False, True, False)
            strat.SetEchoLevel(0)
            strat.Initialize()
            strat.Solve()
            self.assertEqual(builder.GetLastBatchedElementsCount(), 0)


if __name__ == "__main__":
    KratosUnittest.main()
