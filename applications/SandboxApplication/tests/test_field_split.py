"""Pure BSD-3-Clause tests for Section 8.4: Field-Split DOF Index Sets & Block/Schur Preconditioners.

Verifies (with ufl/ffcx/basix blocked):
  1. Unstabilized Taylor-Hood P2-P1 (`Triangle2D6`) Stokes cavity: `form.get_field_split_indices(mp)`
     produces exact disjoint velocity/pressure EquationId partitions (velocity on all P2 nodes,
     pressure strictly on P1 corner vertices), extracts exact `[A_uu, A_up; A_pu, 0]` saddle-point
     blocks, and solves via block-triangular Schur-preconditioned GMRES matching Kratos's monolithic
     solve to < 1e-10.
  2. Stabilized P1-P1 PSPG/SUPG Stokes (`Triangle2D3`): verifies field-split index sets, non-zero
     PSPG pressure block `A_pp`, Schur-preconditioned GMRES matching monolithic solve (< 1e-10),
     and valid `KM.Parameters` generation for both `linear_solvers` and `trilinos`.
"""

from __future__ import annotations

import contextlib
import json
import sys
import tempfile
from pathlib import Path

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.field_split import (
    assemble_block_system,
    generate_block_solver_parameters,
    solve_schur_preconditioned_gmres,
)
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


class TestFieldSplitAndSchur(KratosUnittest.TestCase):
    def setUp(self):
        self._tmpdir = tempfile.TemporaryDirectory()
        self.cache_dir = Path(self._tmpdir.name)

    def tearDown(self):
        self._tmpdir.cleanup()

    def test_taylor_hood_p2_p1_stokes_field_split_and_schur_gmres(self):
        """Taylor-Hood P2-P1 Stokes: disjoint EquationId splits + Schur GMRES == monolithic (< 1e-10)."""
        with _block_fenics_imports():
            mesh = dsl.Mesh("Triangle2D6")
            V_u = dsl.FunctionSpace(mesh, degree=2, shape=(2,))
            V_p = dsl.FunctionSpace(mesh, degree=1)
            W = dsl.MixedFunctionSpace(mesh, [V_u, V_p])

            U = dsl.Coefficient(W, name="U")
            V_t = dsl.TestFunction(W, name="V_t")
            u, p = dsl.split(U)
            v, q = dsl.split(V_t)
            mu = dsl.Constant(mesh, name="mu")

            F = (
                2.0 * mu * dsl.inner(dsl.sym(dsl.grad(u)), dsl.sym(dsl.grad(v)))
                - p * dsl.div(v)
                - q * dsl.div(u)
            ) * dsl.dx

            form = SandboxForm(
                F,
                unknown=U,
                variables={U: (KM.VELOCITY, KM.PRESSURE)},
                constants={mu: ("Properties", KM.VISCOSITY)},
                cache_dir=self.cache_dir,
                name="field_split_th_stokes",
            )

            model = KM.Model()
            mp = model.CreateModelPart("StokesTH", 2)
            mp.AddNodalSolutionStepVariable(KM.VELOCITY)
            mp.AddNodalSolutionStepVariable(KM.PRESSURE)
            props = mp.CreateNewProperties(1)
            props[KM.VISCOSITY] = 1.0
            grid = create_unit_square_mesh(mp, 3, 3, "Triangle2D6", "SandboxElement2D6N", props)

            corner_ids = {grid[(2 * i, 2 * j)] for i in range(4) for j in range(4)}
            for node in mp.Nodes:
                node.AddDof(KM.VELOCITY_X)
                node.AddDof(KM.VELOCITY_Y)
                if int(node.Id) in corner_ids:
                    node.AddDof(KM.PRESSURE)
                if abs(node.Y0 - 1.0) < 1e-12 and 1e-12 < node.X0 < 1.0 - 1e-12:
                    node.Fix(KM.VELOCITY_X)
                    node.Fix(KM.VELOCITY_Y)
                    node.SetSolutionStepValue(KM.VELOCITY_X, 0, 1.0)
                elif abs(node.X0) < 1e-12 or abs(node.X0 - 1.0) < 1e-12 or abs(node.Y0) < 1e-12 or abs(node.Y0 - 1.0) < 1e-12:
                    node.Fix(KM.VELOCITY_X)
                    node.Fix(KM.VELOCITY_Y)
            # Pin one corner pressure to remove nullspace
            mp.GetNode(grid[(0, 0)]).Fix(KM.PRESSURE)

            form.register(mp)

            # Extract field split BEFORE strategy runs (contiguous_dof_order)
            split_pre = form.get_field_split_indices(mp, block_names=["velocity", "pressure"])
            self.assertEqual(len(split_pre["blocks"]), 2)
            u_blk, p_blk = split_pre["blocks"]
            self.assertEqual(u_blk["name"], "velocity")
            self.assertEqual(p_blk["name"], "pressure")
            self.assertEqual(len(u_blk["node_ids"]), mp.NumberOfNodes())
            self.assertEqual(set(p_blk["node_ids"]), corner_ids)
            self.assertEqual(len(set(u_blk["all_ids"]) & set(p_blk["all_ids"])), 0)
            self.assertEqual(len(u_blk["all_ids"]) + len(p_blk["all_ids"]), split_pre["total_dofs"])

            # Assemble block system at zero initial guess and solve with Schur-preconditioned GMRES
            blk_sys = assemble_block_system(form, mp, split_pre)
            A_blocks = blk_sys["A_blocks"]
            b_blocks = blk_sys["b_blocks"]
            # Unstabilized Taylor-Hood has exact zero pressure-pressure block!
            self.assertEqual(A_blocks[1][1].nnz, 0)

            sol_blocks, gmres_info = solve_schur_preconditioned_gmres(
                A_blocks, b_blocks, tol=1e-12, schur_approx="diag_lumped"
            )
            self.assertTrue(gmres_info["converged"], f"Schur GMRES failed: {gmres_info}")
            self.assertLess(gmres_info["relative_residual"], 1e-11)

            # Compare against monolithic Kratos ResidualBasedNewtonRaphsonStrategy solve
            # (unstabilized Taylor-Hood has a zero pressure diagonal block, so elimination + pivoting LU is used)
            import KratosMultiphysics.LinearSolversApplication as LSA
            lin_solver = LSA.SparseLUSolver()
            bns = KM.ResidualBasedEliminationBuilderAndSolver(lin_solver)
            scheme = KM.ResidualBasedIncrementalUpdateStaticScheme()
            conv = KM.ResidualCriteria(1e-12, 1e-12)
            conv.SetEchoLevel(0)
            strat = KM.ResidualBasedNewtonRaphsonStrategy(
                mp, scheme, conv, bns, 5, False, True, False
            )
            strat.SetEchoLevel(0)
            strat.Initialize()
            strat.Check()
            strat.Solve()

            # Verify post-solve Kratos EquationId() export works and partitions [0..N-1]
            split_eq = form.get_field_split_indices(mp, block_names=["velocity", "pressure"], use_equation_ids=True)
            self.assertEqual(split_eq["id_source"], "equation_id")
            all_eq = sorted(np.concatenate([split_eq["blocks"][0]["all_ids"], split_eq["blocks"][1]["all_ids"]]).tolist())
            self.assertEqual(all_eq, list(range(split_eq["total_dofs"])))

            # Build reference monolithic free vector in split_pre ordering
            ref_full = np.zeros(split_pre["total_dofs"], dtype=np.float64)
            for (nid, vname), gid in split_pre["index_map"].items():
                kvar = KM.KratosGlobals.GetVariable(vname)
                ref_full[gid] = mp.GetNode(nid).GetSolutionStepValue(kvar, 0)

            u_ref = ref_full[u_blk["free_ids"]]
            p_ref = ref_full[p_blk["free_ids"]]
            self.assertLess(np.max(np.abs(sol_blocks[0] - u_ref)), 1e-10)
            self.assertLess(np.max(np.abs(sol_blocks[1] - p_ref)), 1e-10)

    def test_stabilized_p1_p1_stokes_field_split_and_solver_params(self):
        """Stabilized P1-P1 Stokes: non-zero PSPG block, Schur GMRES == monolithic, valid Kratos solver JSON."""
        with _block_fenics_imports():
            mesh = dsl.Mesh("Triangle2D3")
            V_u = dsl.FunctionSpace(mesh, degree=1, shape=(2,))
            V_p = dsl.FunctionSpace(mesh, degree=1)
            W = dsl.MixedFunctionSpace(mesh, [V_u, V_p])

            U = dsl.Coefficient(W, name="U")
            V_t = dsl.TestFunction(W, name="V_t")
            u, p = dsl.split(U)
            v, q = dsl.split(V_t)
            mu = dsl.Constant(mesh, name="mu")
            h = dsl.CellDiameter(mesh)
            tau = (h * h) / (12.0 * mu)

            F = (
                2.0 * mu * dsl.inner(dsl.sym(dsl.grad(u)), dsl.sym(dsl.grad(v)))
                - p * dsl.div(v)
                + q * dsl.div(u)
                + tau * dsl.inner(dsl.grad(p), dsl.grad(q))
            ) * dsl.dx

            form = SandboxForm(
                F,
                unknown=U,
                variables={U: (KM.VELOCITY, KM.PRESSURE)},
                constants={mu: ("Properties", KM.VISCOSITY)},
                cache_dir=self.cache_dir,
                name="field_split_p1p1_stokes",
            )

            model = KM.Model()
            mp = model.CreateModelPart("StokesP1P1", 2)
            mp.AddNodalSolutionStepVariable(KM.VELOCITY)
            mp.AddNodalSolutionStepVariable(KM.PRESSURE)
            props = mp.CreateNewProperties(1)
            props[KM.VISCOSITY] = 1.0
            grid = create_unit_square_mesh(mp, 5, 5, "Triangle2D3", "SandboxElement2D3N", props)

            for node in mp.Nodes:
                node.AddDof(KM.VELOCITY_X)
                node.AddDof(KM.VELOCITY_Y)
                node.AddDof(KM.PRESSURE)
                if abs(node.Y0 - 1.0) < 1e-12 and 1e-12 < node.X0 < 1.0 - 1e-12:
                    node.Fix(KM.VELOCITY_X)
                    node.Fix(KM.VELOCITY_Y)
                    node.SetSolutionStepValue(KM.VELOCITY_X, 0, 1.0)
                elif abs(node.X0) < 1e-12 or abs(node.X0 - 1.0) < 1e-12 or abs(node.Y0) < 1e-12 or abs(node.Y0 - 1.0) < 1e-12:
                    node.Fix(KM.VELOCITY_X)
                    node.Fix(KM.VELOCITY_Y)
            mp.GetNode(grid[(0, 0)]).Fix(KM.PRESSURE)

            form.register(mp)
            split_info = form.get_field_split_indices(mp, block_names=["velocity", "pressure"])
            blk_sys = assemble_block_system(form, mp, split_info)
            self.assertGreater(blk_sys["A_blocks"][1][1].nnz, 0, "Expected non-zero PSPG pressure block")

            sol_blocks, gmres_info = solve_schur_preconditioned_gmres(
                blk_sys["A_blocks"], blk_sys["b_blocks"], tol=1e-12, schur_approx="diag_lumped"
            )
            self.assertTrue(gmres_info["converged"])

            strat = create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12)
            strat.Solve()

            ref_full = np.zeros(split_info["total_dofs"], dtype=np.float64)
            for (nid, vname), gid in split_info["index_map"].items():
                ref_full[gid] = mp.GetNode(nid).GetSolutionStepValue(KM.KratosGlobals.GetVariable(vname), 0)

            self.assertLess(np.max(np.abs(sol_blocks[0] - ref_full[split_info["blocks"][0]["free_ids"]])), 1e-10)
            self.assertLess(np.max(np.abs(sol_blocks[1] - ref_full[split_info["blocks"][1]["free_ids"]])), 1e-10)

            # Verify Kratos LinearSolversApplication & TrilinosApplication parameter generation
            ls_params = KM.Parameters(json.dumps(generate_block_solver_parameters(split_info, backend="linear_solvers")))
            tr_params = KM.Parameters(json.dumps(generate_block_solver_parameters(split_info, backend="trilinos")))
            self.assertEqual(ls_params["block_size"].GetInt(), 3)
            self.assertEqual(tr_params["preconditioner_type"].GetString(), "block_schur")
            self.assertEqual(tr_params["field_splits"].size(), 2)


if __name__ == "__main__":
    KratosUnittest.main()
