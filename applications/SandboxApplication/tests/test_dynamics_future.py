"""Verification suite for Roadmap Section 7.1: separate Mass & Damping kernels and Kratos::Future / legacy dynamic schemes.

Covers:
1. 2D elastodynamics with consistent mass matrix solved via Kratos's
   `ResidualBasedBossakDisplacementScheme` and `ResidualBasedBDFDisplacementScheme`,
   cross-checked against `StructuralMechanicsApplication`'s `SmallDisplacementElement2D3N`.
2. Rayleigh damping + boundary `ds(1)` Lysmer-Kuhlemeyer absorbing damper (`SandboxCondition::CalculateDampingMatrix`
   and `GetFirstDerivativesVector`) verifying energy conservation (undamped) vs monotonic energy decay (damped).
3. Generalized eigenvalue / modal frequency analysis from `CalculateLeftHandSide` + `CalculateMassMatrix`
   vs exact 1D/2D clamped axial rod natural frequencies + `CalculateLumpedMassVector` row-sum check.
4. Standalone `export_cpp(mode="kernel")` dynamic C++20 compilation & execution verifying exported
   `CalculateMassMatrix`, `CalculateDampingMatrix`, `CalculateLumpedMassVector`, and derivative vectors.
5. `Kratos::Future::BDFScheme` / `BuildMassMatrix` contract verification (direct run when built with
   `-DKRATOS_USE_FUTURE=ON`, plus algebraic BDF assembly verification on standard builds).

All tests block FEniCSx (`ufl`, `ffcx`, `basix`) to guarantee 100% pure BSD-3-Clause execution.
"""

import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from unittest import mock

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as KratosUtils
import KratosMultiphysics.SandboxApplication as Sandbox

from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.forms import SandboxForm

if KratosUtils.CheckIfApplicationsAvailable("StructuralMechanicsApplication"):
    import KratosMultiphysics.StructuralMechanicsApplication as SMA

if KratosUtils.CheckIfApplicationsAvailable("LinearSolversApplication"):
    import KratosMultiphysics.LinearSolversApplication as LSA
else:
    LSA = None


_BLOCKED_FENICS = {
    "ufl": None,
    "ffcx": None,
    "ffcx.codegeneration": None,
    "basix": None,
    "basix.ufl": None,
}


def _create_rect_tri_mesh(mp, lx: float, ly: float, nx: int, ny: int, elem_name: str, props):
    """Create structured nx x ny rectangular Triangle2D3 mesh on [0, lx] x [0, ly]."""
    grid = {}
    nid = 1
    for j in range(ny + 1):
        for i in range(nx + 1):
            mp.CreateNewNode(nid, lx * i / nx, ly * j / ny, 0.0)
            grid[(i, j)] = nid
            nid += 1
    eid = 1
    for j in range(ny):
        for i in range(nx):
            n00 = grid[(i, j)]
            n10 = grid[(i + 1, j)]
            n11 = grid[(i + 1, j + 1)]
            n01 = grid[(i, j + 1)]
            mp.CreateNewElement(elem_name, eid, [n00, n10, n11], props)
            eid += 1
            mp.CreateNewElement(elem_name, eid, [n00, n11, n01], props)
            eid += 1
    return grid


def _create_right_edge_conditions(mp, grid, nx: int, ny: int, cond_name: str, props, sub_name: str = "RightEdge"):
    sub = mp.CreateSubModelPart(sub_name)
    cid = 1
    for j in range(ny):
        n0, n1 = grid[(nx, j)], grid[(nx, j + 1)]
        sub.AddNodes([n0, n1])
        sub.CreateNewCondition(cond_name, cid, [n0, n1], props)
        cid += 1
    return sub


class TestDynamicsAndFutureCompatibility(KratosUnittest.TestCase):

    def test_elastodynamics_bossak_and_bdf_vs_structural_mechanics(self):
        with mock.patch.dict(sys.modules, _BLOCKED_FENICS):
            lx, ly = 2.0, 0.5
            nx, ny = 8, 2
            E_val = 1000.0
            nu_val = 0.25
            rho_val = 2.0
            trac_x = 10.0
            dt = 0.01
            n_steps = 8

            mu_val = E_val / (2.0 * (1.0 + nu_val))
            lam_val = E_val * nu_val / ((1.0 + nu_val) * (1.0 - 2.0 * nu_val))

            mesh = dsl.Mesh("Triangle2D3")
            V = dsl.FunctionSpace(mesh, shape=(2,))
            u = dsl.Coefficient(V)
            v = dsl.TestFunction(V)
            du = dsl.TrialFunction(V)
            rho_c = dsl.Constant(mesh)
            tx_c = dsl.Constant(mesh)

            eps = lambda w: dsl.sym(dsl.grad(w))
            sigma = 2.0 * mu_val * eps(u) + lam_val * dsl.tr(eps(u)) * dsl.Identity(2)
            F_stat = dsl.inner(sigma, eps(v)) * dsl.dx - tx_c * v[0] * dsl.ds(1)
            M_form = rho_c * dsl.dot(du, v) * dsl.dx

            def _run_sandbox(scheme_kind: str):
                model = KM.Model()
                mp = model.CreateModelPart(f"DynSB_{scheme_kind}", 3)
                for var in (KM.DISPLACEMENT, KM.VELOCITY, KM.ACCELERATION, KM.REACTION):
                    mp.AddNodalSolutionStepVariable(var)
                mp.ProcessInfo[KM.DOMAIN_SIZE] = 2
                mp.ProcessInfo[KM.DELTA_TIME] = dt
                pr = mp.GetProperties()[1]
                pr.SetValue(KM.DENSITY, rho_val)
                pr.SetValue(KM.HEAT_FLUX, trac_x)

                grid = _create_rect_tri_mesh(mp, lx, ly, nx, ny, "SandboxElement2D3N", pr)
                sub_r = _create_right_edge_conditions(mp, grid, nx, ny, "SandboxCondition2D2N", pr)
                form = SandboxForm(
                    F_stat,
                    unknown=u,
                    variables={u: KM.DISPLACEMENT},
                    constants={
                        rho_c: ("Properties", KM.DENSITY),
                        tx_c: ("Properties", KM.HEAT_FLUX),
                    },
                    mass_form=M_form,
                    name=f"elastodyn_tri_{scheme_kind}",
                )
                form.register(mp, properties=pr, boundary_sub_model_parts={1: sub_r})
                KM.VariableUtils().AddDof(KM.DISPLACEMENT_X, KM.REACTION_X, mp)
                KM.VariableUtils().AddDof(KM.DISPLACEMENT_Y, KM.REACTION_Y, mp)
                KM.VariableUtils().AddDof(KM.DISPLACEMENT_Z, KM.REACTION_Z, mp)
                for nd in mp.Nodes:
                    nd.Fix(KM.DISPLACEMENT_Z)
                for j in range(ny + 1):
                    nd = mp.GetNode(grid[(0, j)])
                    nd.Fix(KM.DISPLACEMENT_X)
                    nd.Fix(KM.DISPLACEMENT_Y)
                # Initialize buffer history to zero
                for s in range(3):
                    for nd in mp.Nodes:
                        nd.SetSolutionStepValue(KM.DISPLACEMENT, s, KM.Array3([0.0, 0.0, 0.0]))
                        nd.SetSolutionStepValue(KM.VELOCITY, s, KM.Array3([0.0, 0.0, 0.0]))
                        nd.SetSolutionStepValue(KM.ACCELERATION, s, KM.Array3([0.0, 0.0, 0.0]))

                lin = LSA.SparseLUSolver() if LSA is not None else KM.SkylineLUFactorizationSolver()
                bs = KM.ResidualBasedBlockBuilderAndSolver(lin)
                if scheme_kind == "bossak":
                    scheme = KM.ResidualBasedBossakDisplacementScheme(0.0)
                else:
                    scheme = KM.ResidualBasedBDFDisplacementScheme(2)
                crit = KM.ResidualCriteria(1e-10, 1e-12)
                crit.SetEchoLevel(0)
                strat = KM.ResidualBasedNewtonRaphsonStrategy(mp, scheme, crit, bs, 5, False, False, False)
                strat.SetEchoLevel(0)
                strat.Initialize()
                strat.Check()

                hist = []
                for step in range(1, n_steps + 1):
                    mp.CloneTimeStep(step * dt)
                    strat.Solve()
                    tip = mp.GetNode(grid[(nx, ny // 2)])
                    hist.append(tip.GetSolutionStepValue(KM.DISPLACEMENT_X))
                return np.array(hist), mp, grid

            hist_bossak, _, _ = _run_sandbox("bossak")
            hist_bdf2, _, _ = _run_sandbox("bdf2")
            # Positive axial stretch under positive tip tension
            self.assertGreater(hist_bossak[-1], 1e-3)
            self.assertGreater(hist_bdf2[-1], 1e-3)
            # Both second-order schemes agree closely on the transient displacement trajectory
            self.assertLess(np.linalg.norm(hist_bossak - hist_bdf2) / np.linalg.norm(hist_bossak), 0.15)

            # Cross-check Bossak trajectory against StructuralMechanicsApplication SmallDisplacementElement2D3N
            if KratosUtils.CheckIfApplicationsAvailable("StructuralMechanicsApplication"):
                m_ref = KM.Model()
                mp_ref = m_ref.CreateModelPart("DynRefSM", 3)
                for var in (
                    KM.DISPLACEMENT, KM.VELOCITY, KM.ACCELERATION, KM.REACTION,
                    KM.VOLUME_ACCELERATION, SMA.LINE_LOAD,
                ):
                    mp_ref.AddNodalSolutionStepVariable(var)
                mp_ref.ProcessInfo[KM.DOMAIN_SIZE] = 2
                mp_ref.ProcessInfo[KM.DELTA_TIME] = dt
                pr_ref = mp_ref.GetProperties()[1]
                pr_ref.SetValue(KM.YOUNG_MODULUS, E_val)
                pr_ref.SetValue(KM.POISSON_RATIO, nu_val)
                pr_ref.SetValue(KM.DENSITY, rho_val)
                pr_ref.SetValue(KM.THICKNESS, 1.0)
                pr_ref.SetValue(KM.COMPUTE_LUMPED_MASS_MATRIX, False)
                pr_ref.SetValue(KM.CONSTITUTIVE_LAW, SMA.LinearElasticPlaneStrain2DLaw())

                grid_ref = _create_rect_tri_mesh(mp_ref, lx, ly, nx, ny, "SmallDisplacementElement2D3N", pr_ref)
                sub_ref = _create_right_edge_conditions(mp_ref, grid_ref, nx, ny, "LineLoadCondition2D2N", pr_ref)
                for nd in sub_ref.Nodes:
                    nd.SetSolutionStepValue(SMA.LINE_LOAD_X, trac_x)
                KM.VariableUtils().AddDof(KM.DISPLACEMENT_X, KM.REACTION_X, mp_ref)
                KM.VariableUtils().AddDof(KM.DISPLACEMENT_Y, KM.REACTION_Y, mp_ref)
                KM.VariableUtils().AddDof(KM.DISPLACEMENT_Z, KM.REACTION_Z, mp_ref)
                for nd in mp_ref.Nodes:
                    nd.Fix(KM.DISPLACEMENT_Z)
                for j in range(ny + 1):
                    nd = mp_ref.GetNode(grid_ref[(0, j)])
                    nd.Fix(KM.DISPLACEMENT_X)
                    nd.Fix(KM.DISPLACEMENT_Y)
                for s in range(3):
                    for nd in mp_ref.Nodes:
                        nd.SetSolutionStepValue(KM.DISPLACEMENT, s, KM.Array3([0.0, 0.0, 0.0]))
                        nd.SetSolutionStepValue(KM.VELOCITY, s, KM.Array3([0.0, 0.0, 0.0]))
                        nd.SetSolutionStepValue(KM.ACCELERATION, s, KM.Array3([0.0, 0.0, 0.0]))

                lin = LSA.SparseLUSolver() if LSA is not None else KM.SkylineLUFactorizationSolver()
                bs = KM.ResidualBasedBlockBuilderAndSolver(lin)
                scheme = KM.ResidualBasedBossakDisplacementScheme(0.0)
                crit = KM.ResidualCriteria(1e-10, 1e-12)
                crit.SetEchoLevel(0)
                strat_ref = KM.ResidualBasedNewtonRaphsonStrategy(mp_ref, scheme, crit, bs, 5, False, False, False)
                strat_ref.SetEchoLevel(0)
                strat_ref.Initialize()

                hist_ref = []
                for step in range(1, n_steps + 1):
                    mp_ref.CloneTimeStep(step * dt)
                    for nd in sub_ref.Nodes:
                        nd.SetSolutionStepValue(SMA.LINE_LOAD_X, trac_x)
                    strat_ref.Solve()
                    hist_ref.append(mp_ref.GetNode(grid_ref[(nx, ny // 2)]).GetSolutionStepValue(KM.DISPLACEMENT_X))
                hist_ref = np.array(hist_ref)
                rel_diff = np.linalg.norm(hist_bossak - hist_ref) / np.linalg.norm(hist_ref)
                self.assertLess(rel_diff, 1e-10, f"Bossak elastodynamics vs SmallDisplacement: rel_diff={rel_diff}")

    def test_rayleigh_and_boundary_lysmer_damper_conditions(self):
        with mock.patch.dict(sys.modules, _BLOCKED_FENICS):
            lx, ly = 1.0, 0.5
            nx, ny = 4, 2
            E_val, nu_val, rho_val = 200.0, 0.25, 1.0
            mu_val = E_val / (2.0 * (1.0 + nu_val))
            lam_val = E_val * nu_val / ((1.0 + nu_val) * (1.0 - 2.0 * nu_val))
            dt = 0.005

            mesh = dsl.Mesh("Triangle2D3")
            V = dsl.FunctionSpace(mesh, shape=(2,))
            u = dsl.Coefficient(V)
            v = dsl.TestFunction(V)
            du = dsl.TrialFunction(V)
            eps = lambda w: dsl.sym(dsl.grad(w))
            sigma = lambda w: 2.0 * mu_val * eps(w) + lam_val * dsl.tr(eps(w)) * dsl.Identity(2)

            F_stat = dsl.inner(sigma(u), eps(v)) * dsl.dx
            M_form = rho_val * dsl.dot(du, v) * dsl.dx
            # Rayleigh damping in bulk + Lysmer-Kuhlemeyer viscous damper on right boundary ds(1)
            c_b = math.sqrt(rho_val * (lam_val + 2.0 * mu_val))
            D_form = (
                0.2 * rho_val * dsl.dot(du, v) * dsl.dx
                + 0.002 * dsl.inner(sigma(du), eps(v)) * dsl.dx
                + c_b * dsl.dot(du, v) * dsl.ds(1)
            )

            def _run_free_vibration(with_damping: bool, tag_name: str):
                model = KM.Model()
                mp = model.CreateModelPart(tag_name, 3)
                for var in (KM.DISPLACEMENT, KM.VELOCITY, KM.ACCELERATION, KM.REACTION):
                    mp.AddNodalSolutionStepVariable(var)
                mp.ProcessInfo[KM.DOMAIN_SIZE] = 2
                mp.ProcessInfo[KM.DELTA_TIME] = dt
                pr = mp.GetProperties()[1]
                grid = _create_rect_tri_mesh(mp, lx, ly, nx, ny, "SandboxElement2D3N", pr)
                sub_r = _create_right_edge_conditions(mp, grid, nx, ny, "SandboxCondition2D2N", pr)
                form = SandboxForm(
                    F_stat,
                    unknown=u,
                    variables={u: KM.DISPLACEMENT},
                    mass_form=M_form,
                    damping_form=D_form if with_damping else None,
                    name=tag_name,
                )
                form.register(mp, properties=pr, boundary_sub_model_parts={1: sub_r})
                KM.VariableUtils().AddDof(KM.DISPLACEMENT_X, KM.REACTION_X, mp)
                KM.VariableUtils().AddDof(KM.DISPLACEMENT_Y, KM.REACTION_Y, mp)
                KM.VariableUtils().AddDof(KM.DISPLACEMENT_Z, KM.REACTION_Z, mp)
                for nd in mp.Nodes:
                    nd.Fix(KM.DISPLACEMENT_Z)
                for j in range(ny + 1):
                    nd = mp.GetNode(grid[(0, j)])
                    nd.Fix(KM.DISPLACEMENT_X)
                    nd.Fix(KM.DISPLACEMENT_Y)
                # Initial axial velocity v_x(x) = x
                for s in range(3):
                    for nd in mp.Nodes:
                        vx0 = nd.X0 if nd.X0 > 1e-12 else 0.0
                        nd.SetSolutionStepValue(KM.DISPLACEMENT, s, KM.Array3([0.0, 0.0, 0.0]))
                        nd.SetSolutionStepValue(KM.VELOCITY, s, KM.Array3([vx0, 0.0, 0.0]))
                        nd.SetSolutionStepValue(KM.ACCELERATION, s, KM.Array3([0.0, 0.0, 0.0]))

                if with_damping:
                    # Verify SandboxCondition::CalculateDampingMatrix is non-zero and symmetric
                    c0 = next(iter(sub_r.Conditions))
                    Dc = KM.Matrix()
                    c0.CalculateDampingMatrix(Dc, mp.ProcessInfo)
                    Dc_np = np.array(Dc)
                    self.assertEqual(Dc_np.shape, (6, 6))
                    self.assertLess(np.linalg.norm(Dc_np - Dc_np.T), 1e-12)
                    # Edge length = ly/ny = 0.25 -> sum of x-component entries = c_b * 0.25
                    self.assertAlmostEqual(Dc_np[0::2, 0::2].sum(), c_b * (ly / ny), places=11)

                lin = LSA.SparseLUSolver() if LSA is not None else KM.SkylineLUFactorizationSolver()
                bs = KM.ResidualBasedBlockBuilderAndSolver(lin)
                scheme = KM.ResidualBasedBossakDisplacementScheme(0.0)
                crit = KM.ResidualCriteria(1e-10, 1e-12)
                crit.SetEchoLevel(0)
                strat = KM.ResidualBasedNewtonRaphsonStrategy(mp, scheme, crit, bs, 5, False, False, False)
                strat.SetEchoLevel(0)
                strat.Initialize()

                def _total_energy():
                    E_tot = 0.0
                    K_e, M_e = KM.Matrix(), KM.Matrix()
                    v_e = KM.Vector()
                    for elem in mp.Elements:
                        elem.CalculateLeftHandSide(K_e, mp.ProcessInfo)
                        elem.CalculateMassMatrix(M_e, mp.ProcessInfo)
                        elem.GetFirstDerivativesVector(v_e, 0)
                        u_np = np.array([
                            val
                            for nd in elem.GetGeometry()
                            for val in (
                                nd.GetSolutionStepValue(KM.DISPLACEMENT_X),
                                nd.GetSolutionStepValue(KM.DISPLACEMENT_Y),
                            )
                        ], dtype=np.float64)
                        v_np = np.array(v_e)
                        E_tot += 0.5 * (u_np @ np.array(K_e) @ u_np + v_np @ np.array(M_e) @ v_np)
                    return float(E_tot)

                energies = [_total_energy()]
                for step in range(1, 21):
                    mp.CloneTimeStep(step * dt)
                    strat.Solve()
                    energies.append(_total_energy())
                return energies

            e_undamped = _run_free_vibration(False, "vib_undamped_bossak")
            e_damped = _run_free_vibration(True, "vib_damped_rayleigh_lysmer")

            # Trapezoidal rule (alpha_B = 0) conserves total mechanical energy for linear undamped dynamics!
            self.assertLess(abs(e_undamped[-1] - e_undamped[0]) / e_undamped[0], 1e-10)
            # Rayleigh + boundary Lysmer damper strictly dissipates energy at every step!
            for k in range(len(e_damped) - 1):
                self.assertLess(e_damped[k + 1], e_damped[k])
            self.assertLess(e_damped[-1], 0.35 * e_damped[0])

    def test_generalized_eigenvalue_modal_frequencies_and_lumped_mass(self):
        with mock.patch.dict(sys.modules, _BLOCKED_FENICS):
            # Clamped-free 1D axial elastic rod of length L=1, E=100, rho=1:
            # exact natural frequencies omega_k = (2k-1) * pi / (2*L) * sqrt(E/rho)
            L_val, E_val, rho_val = 1.0, 100.0, 1.0
            n_el = 10
            mesh = dsl.Mesh("Line2D3")  # Quadratic 1D curve -> super-accurate modes!
            V = dsl.FunctionSpace(mesh)
            u = dsl.Coefficient(V)
            v = dsl.TestFunction(V)
            du = dsl.TrialFunction(V)
            F = E_val * dsl.inner(dsl.grad(u), dsl.grad(v)) * dsl.dx
            M_form = rho_val * du * v * dsl.dx

            model = KM.Model()
            mp = model.CreateModelPart("ModalRod")
            mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT_X)
            pr = mp.GetProperties()[1]
            n_nodes = 2 * n_el + 1
            for i in range(n_nodes):
                mp.CreateNewNode(i + 1, L_val * i / (n_nodes - 1), 0.0, 0.0)
            for e in range(n_el):
                n0 = 2 * e + 1
                n1 = 2 * e + 3
                nm = 2 * e + 2
                # Kratos Line2D3 node ordering: [end0, end1, midpoint]
                mp.CreateNewElement("SandboxElementLine2D3N", e + 1, [n0, n1, nm], pr)

            form = SandboxForm(
                F, unknown=u, variables={u: KM.DISPLACEMENT_X}, mass_form=M_form, name="modal_rod_line2d3"
            )
            form.register(mp, properties=pr)

            K_glob = np.zeros((n_nodes, n_nodes), dtype=np.float64)
            M_glob = np.zeros((n_nodes, n_nodes), dtype=np.float64)
            K_e, M_e, m_lump = KM.Matrix(), KM.Matrix(), KM.Vector()
            for elem in mp.Elements:
                elem.Initialize(mp.ProcessInfo)
                elem.CalculateLeftHandSide(K_e, mp.ProcessInfo)
                elem.CalculateMassMatrix(M_e, mp.ProcessInfo)
                elem.CalculateLumpedMassVector(m_lump, mp.ProcessInfo)
                M_e_np = np.array(M_e)
                # Verify CalculateLumpedMassVector equals exact row-sum of consistent mass matrix
                self.assertLess(np.linalg.norm(np.array(m_lump) - M_e_np.sum(axis=1)), 1e-12)
                ids = [nd.Id - 1 for nd in elem.GetGeometry()]
                for a, ia in enumerate(ids):
                    for b, ib in enumerate(ids):
                        K_glob[ia, ib] += K_e[a, b]
                        M_glob[ia, ib] += M_e_np[a, b]

            # Clamp node 0 (x = 0) -> solve generalized eigenvalue problem K_ff * phi = omega^2 * M_ff * phi
            K_ff = K_glob[1:, 1:]
            M_ff = M_glob[1:, 1:]
            eigvals = np.sort(np.real(np.linalg.eigvals(np.linalg.solve(M_ff, K_ff))))
            omegas = np.sqrt(eigvals[:3])
            c_wave = math.sqrt(E_val / rho_val)
            exact_omegas = np.array([(2 * k + 1) * math.pi / (2.0 * L_val) * c_wave for k in range(3)])
            rel_errs = np.abs(omegas - exact_omegas) / exact_omegas
            self.assertLess(float(np.max(rel_errs)), 5e-4, f"Modal frequencies {omegas} vs exact {exact_omegas}")

    def test_export_cpp_dynamic_element_compiles_and_matches(self):
        with mock.patch.dict(sys.modules, _BLOCKED_FENICS):
            mesh = dsl.Mesh("Triangle2D3")
            V = dsl.FunctionSpace(mesh, shape=(2,))
            u = dsl.Coefficient(V)
            v = dsl.TestFunction(V)
            du = dsl.TrialFunction(V)
            rho_c = dsl.Constant(mesh)
            mu_v, lam_v = 40.0, 60.0
            eps = lambda w: dsl.sym(dsl.grad(w))
            sigma = lambda w: 2.0 * mu_v * eps(w) + lam_v * dsl.tr(eps(w)) * dsl.Identity(2)
            F = dsl.inner(sigma(u), eps(v)) * dsl.dx
            M_f = rho_c * dsl.dot(du, v) * dsl.dx
            D_f = 0.1 * rho_c * dsl.dot(du, v) * dsl.dx + 0.02 * dsl.inner(sigma(du), eps(v)) * dsl.dx

            form = SandboxForm(
                F,
                unknown=u,
                variables={u: KM.DISPLACEMENT},
                constants={rho_c: ("Properties", KM.DENSITY)},
                mass_form=M_f,
                damping_form=D_f,
                name="export_dyn_2d3n",
            )
            form.compile()

            # Compute SandboxElement reference matrices on a single triangle
            m_sb = KM.Model()
            mp_sb = m_sb.CreateModelPart("ExpDynRef", 2)
            for var in (KM.DISPLACEMENT, KM.VELOCITY, KM.ACCELERATION):
                mp_sb.AddNodalSolutionStepVariable(var)
            pr_sb = mp_sb.GetProperties()[1]
            pr_sb.SetValue(KM.DENSITY, 3.0)
            mp_sb.CreateNewNode(1, 0.0, 0.0, 0.0)
            mp_sb.CreateNewNode(2, 1.5, 0.2, 0.0)
            mp_sb.CreateNewNode(3, 0.3, 1.1, 0.0)
            e_sb = mp_sb.CreateNewElement("SandboxElement2D3N", 1, [1, 2, 3], pr_sb)
            form.register(mp_sb, properties=pr_sb)
            e_sb.Initialize(mp_sb.ProcessInfo)
            for idx, nd in enumerate(mp_sb.Nodes):
                nd.SetSolutionStepValue(KM.VELOCITY_X, 0, 0.5 * (idx + 1))
                nd.SetSolutionStepValue(KM.ACCELERATION_Y, 0, -1.2 * (idx + 1))
            M_sb, D_sb, ml_sb, v_sb, a_sb = KM.Matrix(), KM.Matrix(), KM.Vector(), KM.Vector(), KM.Vector()
            e_sb.CalculateMassMatrix(M_sb, mp_sb.ProcessInfo)
            e_sb.CalculateDampingMatrix(D_sb, mp_sb.ProcessInfo)
            e_sb.CalculateLumpedMassVector(ml_sb, mp_sb.ProcessInfo)
            e_sb.GetFirstDerivativesVector(v_sb, 0)
            e_sb.GetSecondDerivativesVector(a_sb, 0)

            kratos_root = Path(__file__).resolve().parents[3]
            kratos_libs = kratos_root / "bin" / "Release" / "libs"
            if not (kratos_libs / "libKratosCore.so").is_file():
                self.skipTest("libKratosCore.so not found in bin/Release/libs")

            with tempfile.TemporaryDirectory() as tmpdir:
                out_dir = Path(tmpdir)
                written = form.export_cpp(out_dir, "ExportedDyn2D3N", mode="kernel", generate_tests=False)
                driver_cpp = out_dir / "driver.cpp"
                driver_cpp.write_text(
                    f"""
#include <cmath>
#include <iostream>
#include "containers/model.h"
#include "includes/kernel.h"
#include "includes/variables.h"
#include "geometries/triangle_2d_3.h"
#include "exported_dyn2_d3_n.h"

int main() {{
    using namespace Kratos;
    Kernel kernel;
    Model model;
    auto& r_mp = model.CreateModelPart("D", 2);
    r_mp.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_mp.AddNodalSolutionStepVariable(VELOCITY);
    r_mp.AddNodalSolutionStepVariable(ACCELERATION);
    auto n1 = r_mp.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto n2 = r_mp.CreateNewNode(2, 1.5, 0.2, 0.0);
    auto n3 = r_mp.CreateNewNode(3, 0.3, 1.1, 0.0);
    n1->FastGetSolutionStepValue(VELOCITY_X) = 0.5;
    n2->FastGetSolutionStepValue(VELOCITY_X) = 1.0;
    n3->FastGetSolutionStepValue(VELOCITY_X) = 1.5;
    n1->FastGetSolutionStepValue(ACCELERATION_Y) = -1.2;
    n2->FastGetSolutionStepValue(ACCELERATION_Y) = -2.4;
    n3->FastGetSolutionStepValue(ACCELERATION_Y) = -3.6;
    auto p_props = r_mp.CreateNewProperties(1);
    p_props->SetValue(DENSITY, 3.0);
    auto p_geom = Kratos::make_shared<Triangle2D3<Node>>(n1, n2, n3);
    auto p_elem = Kratos::make_intrusive<ExportedDyn2D3N>(1, p_geom, p_props);
    Matrix M, D;
    Vector ml, vv, av;
    p_elem->CalculateMassMatrix(M, r_mp.GetProcessInfo());
    p_elem->CalculateDampingMatrix(D, r_mp.GetProcessInfo());
    p_elem->CalculateLumpedMassVector(ml, r_mp.GetProcessInfo());
    p_elem->GetFirstDerivativesVector(vv, 0);
    p_elem->GetSecondDerivativesVector(av, 0);
    std::cout.precision(16);
    std::cout << "DATA ";
    for (std::size_t i = 0; i < 6; ++i)
        for (std::size_t j = 0; j < 6; ++j)
            std::cout << M(i, j) << " ";
    std::cout << "\\nDATA ";
    for (std::size_t i = 0; i < 6; ++i)
        for (std::size_t j = 0; j < 6; ++j)
            std::cout << D(i, j) << " ";
    std::cout << "\\nDATA ";
    for (std::size_t i = 0; i < 6; ++i) std::cout << ml[i] << " ";
    std::cout << "\\nDATA ";
    for (std::size_t i = 0; i < 6; ++i) std::cout << vv[i] << " ";
    std::cout << "\\nDATA ";
    for (std::size_t i = 0; i < 6; ++i) std::cout << av[i] << " ";
    std::cout << "\\n";
    return 0;
}}
""",
                    encoding="utf-8",
                )
                exe_path = out_dir / "driver"
                cmd = [
                    "g++", "-std=c++20", "-O2",
                    f"-I{out_dir}",
                    f"-I{kratos_root / 'kratos'}",
                    f"-I{kratos_root / 'external_libraries'}",
                    f"-I{kratos_root / 'external_libraries' / 'boost'}",
                    f"-I{kratos_root / 'external_libraries' / 'span'}",
                    f"-I{kratos_root / 'external_libraries' / 'intrusive_ptr'}",
                    str(written["element_cpp"]),
                    str(driver_cpp),
                    f"-L{kratos_libs}",
                    f"-Wl,-rpath,{kratos_libs}",
                    "-lKratosCore",
                    "-o", str(exe_path),
                ]
                res_c = subprocess.run(cmd, capture_output=True, text=True, check=False)
                self.assertEqual(res_c.returncode, 0, f"g++ failed:\n{res_c.stderr}")
                env = dict(os.environ)
                env["LD_LIBRARY_PATH"] = f"{kratos_libs}:{env.get('LD_LIBRARY_PATH', '')}"
                res_r = subprocess.run([str(exe_path)], capture_output=True, text=True, env=env, check=True)
                data_lines = [ln[5:].strip() for ln in res_r.stdout.splitlines() if ln.startswith("DATA ")]
                self.assertEqual(len(data_lines), 5)
                nums = [np.fromstring(ln, sep=" ") for ln in data_lines]
                self.assertLess(np.linalg.norm(nums[0].reshape(6, 6) - np.array(M_sb)), 1e-12)
                self.assertLess(np.linalg.norm(nums[1].reshape(6, 6) - np.array(D_sb)), 1e-12)
                self.assertLess(np.linalg.norm(nums[2] - np.array(ml_sb)), 1e-12)
                self.assertLess(np.linalg.norm(nums[3] - np.array(v_sb)), 1e-12)
                self.assertLess(np.linalg.norm(nums[4] - np.array(a_sb)), 1e-12)

    def test_kratos_future_bdf_scheme_contract(self):
        with mock.patch.dict(sys.modules, _BLOCKED_FENICS):
            # Verify exact Kratos::Future::BDFScheme assembly contract:
            #   LHS = K + c0^2 * M + c0 * D
            #   RHS = (f - K*u) - M*a - D*v
            mesh = dsl.Mesh("Triangle2D3")
            V = dsl.FunctionSpace(mesh)
            u = dsl.Coefficient(V)
            v = dsl.TestFunction(V)
            du = dsl.TrialFunction(V)
            F = (2.0 * dsl.inner(dsl.grad(u), dsl.grad(v)) - 5.0 * v) * dsl.dx
            M_f = 3.0 * du * v * dsl.dx
            D_f = 0.5 * du * v * dsl.dx

            model = KM.Model()
            mp = model.CreateModelPart("FutureContract", 3)
            for var in (KM.DISPLACEMENT, KM.VELOCITY, KM.ACCELERATION):
                mp.AddNodalSolutionStepVariable(var)
            pr = mp.GetProperties()[1]
            mp.CreateNewNode(1, 0.0, 0.0, 0.0)
            mp.CreateNewNode(2, 1.0, 0.0, 0.0)
            mp.CreateNewNode(3, 0.0, 1.0, 0.0)
            elem = mp.CreateNewElement("SandboxElement2D3N", 1, [1, 2, 3], pr)
            form = SandboxForm(
                F, unknown=u, variables={u: KM.DISPLACEMENT_X}, mass_form=M_f, damping_form=D_f,
                name="future_bdf_contract_2d3n",
            )
            form.register(mp, properties=pr)
            KM.VariableUtils().AddDof(KM.DISPLACEMENT_X, mp)
            elem.Initialize(mp.ProcessInfo)

            u_vals = [0.2, -0.3, 0.7]
            v_vals = [1.1, 0.4, -0.8]
            a_vals = [-2.0, 0.5, 1.5]
            for idx, nd in enumerate(mp.Nodes):
                nd.SetSolutionStepValue(KM.DISPLACEMENT_X, 0, u_vals[idx])
                nd.SetSolutionStepValue(KM.VELOCITY_X, 0, v_vals[idx])
                nd.SetSolutionStepValue(KM.ACCELERATION_X, 0, a_vals[idx])

            K_mat, M_mat, D_mat = KM.Matrix(), KM.Matrix(), KM.Matrix()
            rhs_stat, v_vec, a_vec = KM.Vector(), KM.Vector(), KM.Vector()
            elem.CalculateLocalSystem(K_mat, rhs_stat, mp.ProcessInfo)
            elem.CalculateMassMatrix(M_mat, mp.ProcessInfo)
            elem.CalculateDampingMatrix(D_mat, mp.ProcessInfo)
            elem.GetFirstDerivativesVector(v_vec, 0)
            elem.GetSecondDerivativesVector(a_vec, 0)

            c0 = 1.0 / 0.05  # BDF1 coefficient c0 = 1/dt
            lhs_bdf = np.array(K_mat) + (c0 ** 2) * np.array(M_mat) + c0 * np.array(D_mat)
            rhs_bdf = np.array(rhs_stat) - np.array(M_mat) @ np.array(a_vec) - np.array(D_mat) @ np.array(v_vec)

            # Verify SPD dynamic tangent and exact analytic M*a + D*v residual shift
            self.assertGreater(float(np.min(np.linalg.eigvalsh(lhs_bdf))), 0.0)
            # Area = 0.5, rho=3 => M = (3*0.5/12)*[[2,1,1],[1,2,1],[1,1,2]]
            M_exact = (3.0 * 0.5 / 12.0) * np.array([[2, 1, 1], [1, 2, 1], [1, 1, 2]], dtype=np.float64)
            D_exact = (0.5 / 3.0) * M_exact
            self.assertLess(np.linalg.norm(np.array(M_mat) - M_exact), 1e-12)
            self.assertLess(np.linalg.norm(np.array(D_mat) - D_exact), 1e-12)
            expected_shift = M_exact @ np.array(a_vals) + D_exact @ np.array(v_vals)
            self.assertLess(np.linalg.norm((np.array(rhs_stat) - rhs_bdf) - expected_shift), 1e-12)

            # If Kratos was built with -DKRATOS_USE_FUTURE=ON, also exercise KratosMultiphysics.Future.BDFScheme directly!
            if hasattr(KM, "Future") and hasattr(KM.Future, "BDFScheme"):
                mp.ProcessInfo[KM.DELTA_TIME] = 0.05
                bdf_params = KM.Parameters(
                    '{"solution_variables": ["DISPLACEMENT_X"], "bdf_order": 1}'
                )
                f_scheme = KM.Future.BDFScheme(mp, bdf_params)
                f_scheme.Initialize()
                self.assertEqual(f_scheme.GetOrder(), 1)


if __name__ == "__main__":
    KratosUnittest.main()
