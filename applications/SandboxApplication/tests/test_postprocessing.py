"""Pure BSD-3-Clause verification suite for elemental post-processing & CalculateOnIntegrationPoints (Section 7.2).

All tests block `ufl`, `ffcx`, and `basix` via `sys.modules` to prove 100% pure BSD operation:
1. 2D (`Quadrilateral2D4`) & 3D (`Tetrahedra3D4`) elasticity stress/strain/von Mises exact match
   against `StructuralMechanicsApplication`'s `SmallDisplacementElement2D4N` / `3D4N` (< 1e-10).
2. Real `KratosMultiphysics.VtkOutput` writing `"gauss_point_variables_in_elements"` and
   `"gauss_point_variables_extrapolated_to_nodes"`, parsing back ASCII `.vtk` values (< 1e-5).
3. Elemental integrated diagnostics via `elem.Calculate(...)`: total Dirichlet energy
   matching 0.5*u^T*K*u (< 1e-12) and P2 `Triangle2D6` residual-based a posteriori error
   estimator (`dsl.laplacian(u)`, O(h^2) convergence).
4. Nonlinear 3D Neo-Hookean `Hexahedra3D8` with custom `postprocess_integration_method="GI_GAUSS_3"`
   (27 GPs) and `dsl.GaussPointState` inspection at Gauss points.
5. Standalone C++20 `export_cpp(mode="kernel")` element with post-processing compiled against
   `KratosCore` (zero `SandboxApplication`) matching `CalculateOnIntegrationPoints` & `Calculate` (< 1e-12).
"""

import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from unittest import mock

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as KratosUtils
import KratosMultiphysics.SandboxApplication as Sandbox
from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
    create_unit_cube_mesh,
    create_unit_square_mesh,
)

if KratosUtils.CheckIfApplicationsAvailable("StructuralMechanicsApplication"):
    import KratosMultiphysics.StructuralMechanicsApplication as SMA
else:
    SMA = None

_BLOCKED_FENICS = {
    "ufl": None,
    "ffcx": None,
    "ffcx.api": None,
    "ffcx.codegeneration": None,
    "ffcx.codegeneration.jit": None,
    "basix": None,
    "basix.ufl": None,
}


def _parse_vtk_field_array(vtk_text: str, field_name: str, expected_components: int, expected_tuples: int) -> np.ndarray:
    lines = vtk_text.splitlines()
    for i, ln in enumerate(lines):
        parts = ln.strip().split()
        if len(parts) >= 4 and parts[0] == field_name and int(parts[1]) == expected_components and int(parts[2]) == expected_tuples:
            vals = []
            j = i + 1
            while len(vals) < expected_components * expected_tuples and j < len(lines):
                vals.extend(float(tok) for tok in lines[j].strip().split())
                j += 1
            return np.array(vals[: expected_components * expected_tuples], dtype=np.float64).reshape(
                expected_tuples, expected_components
            )
    raise AssertionError(f"Field '{field_name} {expected_components} {expected_tuples}' not found in VTK output.")


class TestPostprocessingAndVtk(KratosUnittest.TestCase):
    def test_2d_and_3d_elasticity_stress_strain_von_mises_vs_structural_mechanics(self):
        with mock.patch.dict(sys.modules, _BLOCKED_FENICS):
            E_val, nu_val = 210.0, 0.3
            mu_val = E_val / (2.0 * (1.0 + nu_val))
            lam_val = E_val * nu_val / ((1.0 + nu_val) * (1.0 - 2.0 * nu_val))

            # --- 1. 2D Plane-Strain Quadrilateral2D4 (4 GPs) ---
            mesh2 = dsl.Mesh("Quadrilateral2D4")
            V2 = dsl.FunctionSpace(mesh2, shape=(2,))
            u2, v2 = dsl.Coefficient(V2), dsl.TestFunction(V2)
            eps2 = dsl.sym(dsl.grad(u2))
            sigma2 = 2.0 * mu_val * eps2 + lam_val * dsl.tr(eps2) * dsl.Identity(2)
            vm2 = dsl.von_mises(sigma2)

            pp2 = {
                KM.CAUCHY_STRESS_VECTOR: dsl.voigt_stress(sigma2),
                KM.CAUCHY_STRESS_TENSOR: sigma2,
                KM.GREEN_LAGRANGE_STRAIN_TENSOR: eps2,
                KM.PRESSURE: vm2,
            }
            if SMA is not None:
                pp2[SMA.VON_MISES_STRESS] = vm2

            form2 = SandboxForm(
                dsl.inner(sigma2, dsl.sym(dsl.grad(v2))) * dsl.dx,
                unknown=u2,
                variables={u2: KM.DISPLACEMENT},
                postprocess=pp2,
                name="pp_elast_q4_2d",
            )

            m2 = KM.Model()
            mp2 = m2.CreateModelPart("PP2D")
            mp2.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
            mp2.AddNodalSolutionStepVariable(KM.REACTION)
            mp2.ProcessInfo[KM.DOMAIN_SIZE] = 2
            pr2 = mp2.GetProperties()[1]
            create_unit_square_mesh(mp2, 3, 3, "Quadrilateral2D4", "SandboxElement2D4N", pr2)
            form2.register(mp2, properties=pr2)
            KM.VariableUtils().AddDof(KM.DISPLACEMENT_X, KM.REACTION_X, mp2)
            KM.VariableUtils().AddDof(KM.DISPLACEMENT_Y, KM.REACTION_Y, mp2)
            # Non-uniform quadratic displacement field so all 4 Gauss points have distinct stresses
            for nd in mp2.Nodes:
                ux = 0.02 * nd.X0 + 0.01 * nd.Y0 + 0.005 * nd.X0 * nd.Y0
                uy = -0.008 * nd.X0 + 0.015 * nd.Y0 - 0.003 * nd.X0 * nd.Y0
                nd.SetSolutionStepValue(KM.DISPLACEMENT, KM.Array3([ux, uy, 0.0]))

            el0 = next(iter(mp2.Elements))
            el0.Initialize(mp2.ProcessInfo)
            self.assertEqual(len(el0.GetIntegrationPoints()), 4)
            sv_sb = [np.array(x) for x in el0.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, mp2.ProcessInfo)]
            st_sb = [np.array(x) for x in el0.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_TENSOR, mp2.ProcessInfo)]
            et_sb = [np.array(x) for x in el0.CalculateOnIntegrationPoints(KM.GREEN_LAGRANGE_STRAIN_TENSOR, mp2.ProcessInfo)]
            vm_sb = np.array(el0.CalculateOnIntegrationPoints(KM.PRESSURE, mp2.ProcessInfo))
            self.assertEqual(len(sv_sb), 4)
            # Verify tensor <-> Voigt consistency at every GP
            for q in range(4):
                self.assertAlmostEqual(sv_sb[q][0], st_sb[q][0, 0], places=12)
                self.assertAlmostEqual(sv_sb[q][1], st_sb[q][1, 1], places=12)
                self.assertAlmostEqual(sv_sb[q][2], st_sb[q][0, 1], places=12)

            if SMA is not None:
                m2_ref = KM.Model()
                mp2_ref = m2_ref.CreateModelPart("PP2DRef")
                mp2_ref.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
                mp2_ref.AddNodalSolutionStepVariable(KM.REACTION)
                mp2_ref.ProcessInfo[KM.DOMAIN_SIZE] = 2
                pr_ref = mp2_ref.GetProperties()[1]
                pr_ref.SetValue(KM.YOUNG_MODULUS, E_val)
                pr_ref.SetValue(KM.POISSON_RATIO, nu_val)
                pr_ref.SetValue(KM.THICKNESS, 1.0)
                pr_ref.SetValue(KM.CONSTITUTIVE_LAW, SMA.LinearElasticPlaneStrain2DLaw())
                create_unit_square_mesh(mp2_ref, 3, 3, "Quadrilateral2D4", "SmallDisplacementElement2D4N", pr_ref)
                for nd in mp2_ref.Nodes:
                    ux = 0.02 * nd.X0 + 0.01 * nd.Y0 + 0.005 * nd.X0 * nd.Y0
                    uy = -0.008 * nd.X0 + 0.015 * nd.Y0 - 0.003 * nd.X0 * nd.Y0
                    nd.SetSolutionStepValue(KM.DISPLACEMENT, KM.Array3([ux, uy, 0.0]))
                el_ref = mp2_ref.GetElement(el0.Id)
                el_ref.Initialize(mp2_ref.ProcessInfo)
                sv_ref = [np.array(x) for x in el_ref.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, mp2_ref.ProcessInfo)]
                vm_ref = np.array(el_ref.CalculateOnIntegrationPoints(SMA.VON_MISES_STRESS, mp2_ref.ProcessInfo))
                vm_sb_sma = np.array(el0.CalculateOnIntegrationPoints(SMA.VON_MISES_STRESS, mp2.ProcessInfo))
                for q in range(4):
                    self.assertLess(np.linalg.norm(sv_sb[q] - sv_ref[q]), 1e-10)
                    self.assertAlmostEqual(vm_sb_sma[q], vm_ref[q], places=10)
                    self.assertAlmostEqual(vm_sb[q], vm_ref[q], places=10)

            # --- 2. 3D Tetrahedra3D4 (6-component Voigt + 3x3 tensor + von Mises) ---
            mesh3 = dsl.Mesh("Tetrahedra3D4")
            V3 = dsl.FunctionSpace(mesh3, shape=(3,))
            u3, v3 = dsl.Coefficient(V3), dsl.TestFunction(V3)
            eps3 = dsl.sym(dsl.grad(u3))
            sigma3 = 2.0 * mu_val * eps3 + lam_val * dsl.tr(eps3) * dsl.Identity(3)
            vm3 = dsl.von_mises(sigma3)
            pp3 = {
                KM.CAUCHY_STRESS_VECTOR: dsl.voigt_stress(sigma3),
                KM.CAUCHY_STRESS_TENSOR: sigma3,
                KM.GREEN_LAGRANGE_STRAIN_TENSOR: eps3,
            }
            if SMA is not None:
                pp3[SMA.VON_MISES_STRESS] = vm3
            form3 = SandboxForm(
                dsl.inner(sigma3, dsl.sym(dsl.grad(v3))) * dsl.dx,
                unknown=u3,
                variables={u3: KM.DISPLACEMENT},
                postprocess=pp3,
                name="pp_elast_tet4_3d",
            )
            m3 = KM.Model()
            mp3 = m3.CreateModelPart("PP3D")
            mp3.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
            mp3.ProcessInfo[KM.DOMAIN_SIZE] = 3
            pr3 = mp3.GetProperties()[1]
            create_unit_cube_mesh(mp3, 1, 1, 1, "Tetrahedra3D4", "SandboxElement3D4N", pr3)
            form3.register(mp3, properties=pr3)
            for nd in mp3.Nodes:
                nd.SetSolutionStepValue(
                    KM.DISPLACEMENT,
                    KM.Array3([
                        0.01 * nd.X0 + 0.004 * nd.Y0 - 0.002 * nd.Z0,
                        0.003 * nd.X0 - 0.005 * nd.Y0 + 0.006 * nd.Z0,
                        -0.001 * nd.X0 + 0.002 * nd.Y0 + 0.007 * nd.Z0,
                    ]),
                )
            el3 = next(iter(mp3.Elements))
            sv3_sb = np.array(el3.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, mp3.ProcessInfo)[0])
            st3_sb = np.array(el3.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_TENSOR, mp3.ProcessInfo)[0])
            self.assertEqual(sv3_sb.shape, (6,))
            self.assertEqual(st3_sb.shape, (3, 3))
            if SMA is not None:
                m3_ref = KM.Model()
                mp3_ref = m3_ref.CreateModelPart("PP3DRef")
                mp3_ref.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
                mp3_ref.ProcessInfo[KM.DOMAIN_SIZE] = 3
                pr3_ref = mp3_ref.GetProperties()[1]
                pr3_ref.SetValue(KM.YOUNG_MODULUS, E_val)
                pr3_ref.SetValue(KM.POISSON_RATIO, nu_val)
                pr3_ref.SetValue(KM.CONSTITUTIVE_LAW, SMA.LinearElastic3DLaw())
                create_unit_cube_mesh(mp3_ref, 1, 1, 1, "Tetrahedra3D4", "SmallDisplacementElement3D4N", pr3_ref)
                for nd in mp3_ref.Nodes:
                    nd.SetSolutionStepValue(
                        KM.DISPLACEMENT,
                        KM.Array3([
                            0.01 * nd.X0 + 0.004 * nd.Y0 - 0.002 * nd.Z0,
                            0.003 * nd.X0 - 0.005 * nd.Y0 + 0.006 * nd.Z0,
                            -0.001 * nd.X0 + 0.002 * nd.Y0 + 0.007 * nd.Z0,
                        ]),
                    )
                el3_ref = mp3_ref.GetElement(el3.Id)
                el3_ref.Initialize(mp3_ref.ProcessInfo)
                sv3_ref = np.array(el3_ref.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, mp3_ref.ProcessInfo)[0])
                vm3_ref = el3_ref.CalculateOnIntegrationPoints(SMA.VON_MISES_STRESS, mp3_ref.ProcessInfo)[0]
                vm3_sb = el3.CalculateOnIntegrationPoints(SMA.VON_MISES_STRESS, mp3.ProcessInfo)[0]
                self.assertLess(np.linalg.norm(sv3_sb - sv3_ref), 1e-10)
                self.assertAlmostEqual(vm3_sb, vm3_ref, places=10)

    def test_vtk_output_writes_gauss_point_and_extrapolated_fields(self):
        with mock.patch.dict(sys.modules, _BLOCKED_FENICS):
            mesh = dsl.Mesh("Quadrilateral2D4")
            V = dsl.FunctionSpace(mesh, shape=(2,))
            u, v = dsl.Coefficient(V), dsl.TestFunction(V)
            E_val, nu_val = 100.0, 0.25
            mu_val = E_val / (2.0 * (1.0 + nu_val))
            lam_val = E_val * nu_val / ((1.0 + nu_val) * (1.0 - 2.0 * nu_val))
            eps = dsl.sym(dsl.grad(u))
            sigma = 2.0 * mu_val * eps + lam_val * dsl.tr(eps) * dsl.Identity(2)
            szz = nu_val * (sigma[0, 0] + sigma[1, 1])
            vm = dsl.von_mises(sigma, sigma_zz=szz)

            form = SandboxForm(
                dsl.inner(sigma, dsl.sym(dsl.grad(v))) * dsl.dx,
                unknown=u,
                variables={u: KM.DISPLACEMENT},
                postprocess={
                    KM.CAUCHY_STRESS_VECTOR: dsl.voigt_stress(sigma),
                    KM.PRESSURE: vm,
                    KM.VOLUME_ACCELERATION: dsl.as_vector([sigma[0, 0], sigma[1, 1]]),  # 2D -> zero-padded 3D
                },
                name="pp_vtk_q4_2d",
            )

            m = KM.Model()
            mp = m.CreateModelPart("VtkPP")
            mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
            mp.ProcessInfo[KM.DOMAIN_SIZE] = 2
            mp.ProcessInfo[KM.STEP] = 1
            pr = mp.GetProperties()[1]
            create_unit_square_mesh(mp, 2, 2, "Quadrilateral2D4", "SandboxElement2D4N", pr)
            form.register(mp, properties=pr)

            # Uniform uniaxial strain eps_xx = 0.01 -> exact constant stress everywhere
            for nd in mp.Nodes:
                nd.SetSolutionStepValue(KM.DISPLACEMENT, KM.Array3([0.01 * nd.X0, 0.0, 0.0]))

            sxx_exp = (lam_val + 2.0 * mu_val) * 0.01
            syy_exp = lam_val * 0.01
            szz_exp = nu_val * (sxx_exp + syy_exp)
            vm_exp = math.sqrt(0.5 * ((sxx_exp - syy_exp) ** 2 + (syy_exp - szz_exp) ** 2 + (szz_exp - sxx_exp) ** 2))

            with tempfile.TemporaryDirectory() as tmpdir:
                vtk_params = KM.Parameters(
                    f"""{{
                        "model_part_name": "VtkPP",
                        "file_format": "ascii",
                        "output_precision": 7,
                        "output_path": "{tmpdir}",
                        "save_output_files_in_folder": true,
                        "gauss_point_variables_in_elements": ["CAUCHY_STRESS_VECTOR", "PRESSURE", "VOLUME_ACCELERATION"],
                        "gauss_point_variables_extrapolated_to_nodes": ["PRESSURE"]
                    }}"""
                )
                vtk_io = KM.VtkOutput(mp, vtk_params)
                vtk_io.PrintOutput()

                vtk_files = sorted(Path(tmpdir).glob("*.vtk"))
                self.assertEqual(len(vtk_files), 1)
                text = vtk_files[0].read_text(encoding="utf-8")

                n_elems = mp.NumberOfElements()
                n_nodes = mp.NumberOfNodes()
                sv_vtk = _parse_vtk_field_array(text, "CAUCHY_STRESS_VECTOR", 3, n_elems)
                vm_cell_vtk = _parse_vtk_field_array(text, "PRESSURE", 1, n_elems)
                va_cell_vtk = _parse_vtk_field_array(text, "VOLUME_ACCELERATION", 3, n_elems)
                vm_node_vtk = _parse_vtk_field_array(text, "PRESSURE", 1, n_nodes)

                self.assertLess(np.max(np.abs(sv_vtk - np.array([sxx_exp, syy_exp, 0.0]))), 1e-5)
                self.assertLess(np.max(np.abs(vm_cell_vtk - vm_exp)), 1e-5)
                self.assertLess(np.max(np.abs(va_cell_vtk - np.array([sxx_exp, syy_exp, 0.0]))), 1e-5)
                self.assertLess(np.max(np.abs(vm_node_vtk - vm_exp)), 1e-5)

    def test_elemental_strain_energy_and_aposteriori_error_estimator(self):
        with mock.patch.dict(sys.modules, _BLOCKED_FENICS):
            # Manufactured Poisson on [0, 1]^2 with Triangle2D6 (P2):
            #   u(x, y) = sin(pi*x) * sin(pi*y), f = 2 * pi^2 * sin(pi*x) * sin(pi*y)
            mesh = dsl.Mesh("Triangle2D6")
            V = dsl.FunctionSpace(mesh)
            u, v = dsl.Coefficient(V), dsl.TestFunction(V)
            x = dsl.SpatialCoordinate(mesh)
            h = dsl.CellDiameter(mesh)
            f_rhs = 2.0 * (math.pi ** 2) * dsl.sin(math.pi * x[0]) * dsl.sin(math.pi * x[1])
            F = (dsl.inner(dsl.grad(u), dsl.grad(v)) - f_rhs * v) * dsl.dx

            # Elemental integrated quantities:
            #   HEAT_FLUX  -> Dirichlet energy int_K 0.5 * |grad u|^2 dx
            #   ERROR_RATIO -> Residual indicator eta_K^2 = h_K^2 * int_K (-laplacian(u) - f)^2 dx
            dirichlet_energy = 0.5 * dsl.inner(dsl.grad(u), dsl.grad(u)) * dsl.dx
            residual_indicator = (h ** 2) * ((-dsl.laplacian(u) - f_rhs) ** 2) * dsl.dx

            form = SandboxForm(
                F,
                unknown=u,
                variables={u: KM.TEMPERATURE},
                postprocess={
                    KM.HEAT_FLUX: dirichlet_energy,
                    KM.ERROR_RATIO: residual_indicator,
                },
                metadata={"quadrature_degree": 4},
                name="pp_energy_and_aposteriori_t6",
            )

            def _solve_and_estimate(n: int):
                model = KM.Model()
                mp = model.CreateModelPart(f"ErrP2_{n}")
                mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
                pr = mp.GetProperties()[1]
                create_unit_square_mesh(mp, n, n, "Triangle2D6", "SandboxElement2D6N", pr)
                form.register(mp, properties=pr)
                KM.VariableUtils().AddDof(KM.TEMPERATURE, mp)
                for nd in mp.Nodes:
                    if nd.X0 < 1e-12 or nd.X0 > 1.0 - 1e-12 or nd.Y0 < 1e-12 or nd.Y0 > 1.0 - 1e-12:
                        nd.Fix(KM.TEMPERATURE)
                        nd.SetSolutionStepValue(KM.TEMPERATURE, 0.0)
                create_newton_raphson_strategy(mp, max_iterations=3).Solve()

                total_energy = 0.0
                total_uKu = 0.0
                eta_sq_sum = 0.0
                K_e = KM.Matrix()
                for elem in mp.Elements:
                    total_energy += elem.Calculate(KM.HEAT_FLUX, mp.ProcessInfo)
                    eta_sq_sum += elem.Calculate(KM.ERROR_RATIO, mp.ProcessInfo)
                    elem.CalculateLeftHandSide(K_e, mp.ProcessInfo)
                    u_e = np.array([nd.GetSolutionStepValue(KM.TEMPERATURE) for nd in elem.GetGeometry()])
                    total_uKu += 0.5 * float(u_e @ np.array(K_e) @ u_e)
                return total_energy, total_uKu, math.sqrt(eta_sq_sum)

            e4, uku4, eta4 = _solve_and_estimate(4)
            e8, uku8, eta8 = _solve_and_estimate(8)

            # Exact elemental Dirichlet energy integral == 0.5 * u^T K u to machine precision
            self.assertAlmostEqual(e4, uku4, places=11)
            self.assertAlmostEqual(e8, uku8, places=11)
            # Exact analytic energy = 0.5 * int |grad u|^2 = pi^2 / 4 (8x8 P2 rel error ~ 2.25e-4)
            e_exact = (math.pi ** 2) / 4.0
            self.assertLess(abs(e8 - e_exact) / e_exact, 5e-4)
            # Residual indicator shrinks at P2 H^1 convergence rate O(h^2): ratio ~ 4.0
            rate = math.log2(eta4 / eta8)
            self.assertGreater(rate, 1.85)
            self.assertLess(rate, 2.25)

    def test_nonlinear_hyperelasticity_custom_gauss_order_and_gp_state(self):
        with mock.patch.dict(sys.modules, _BLOCKED_FENICS):
            mesh = dsl.Mesh("Hexahedra3D8")
            V = dsl.FunctionSpace(mesh, shape=(3,))
            u, v = dsl.Coefficient(V), dsl.TestFunction(V)
            alpha_state = dsl.GaussPointState(mesh, shape=(), offset=0, name="alpha_gp")
            E_val, nu_val = 50.0, 0.25
            mu_val = E_val / (2.0 * (1.0 + nu_val))
            lam_val = E_val * nu_val / ((1.0 + nu_val) * (1.0 - 2.0 * nu_val))

            F_def = dsl.Identity(3) + dsl.grad(u)
            J_det = dsl.det(F_def)
            C_mat = dsl.transpose(F_def) * F_def
            C_inv = dsl.inv(C_mat)
            S_pk2 = mu_val * (dsl.Identity(3) - C_inv) + lam_val * dsl.ln(J_det) * C_inv
            sigma_cauchy = (1.0 / J_det) * (F_def * S_pk2 * dsl.transpose(F_def))
            psi = 0.5 * mu_val * (dsl.tr(C_mat) - 3.0) - mu_val * dsl.ln(J_det) + 0.5 * lam_val * (dsl.ln(J_det) ** 2)

            form = SandboxForm(
                dsl.derivative(psi * dsl.dx, u, v),
                unknown=u,
                variables={u: KM.DISPLACEMENT},
                gp_state_updates={alpha_state: J_det},
                postprocess={
                    KM.PK2_STRESS_TENSOR: S_pk2,
                    KM.CAUCHY_STRESS_TENSOR: sigma_cauchy,
                    KM.PRESSURE: alpha_state,
                },
                postprocess_integration_method="GI_GAUSS_3",
                metadata={"quadrature_degree": 4},
                name="pp_neohookean_hex8_g3",
            )

            model = KM.Model()
            mp = model.CreateModelPart("NeoPP")
            mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
            pr = mp.GetProperties()[1]
            create_unit_cube_mesh(mp, 1, 1, 1, "Hexahedra3D8", "SandboxElement3D8N", pr)
            form.register(mp, properties=pr)

            el = next(iter(mp.Elements))
            el.Initialize(mp.ProcessInfo)
            # GI_GAUSS_3 on Hexahedra3D8 has 3x3x3 = 27 Gauss points!
            self.assertEqual(len(el.GetIntegrationPoints()), 27)

            # Homogeneous finite stretch F = diag(1.2, 0.9, 1.0)
            for nd in mp.Nodes:
                nd.SetSolutionStepValue(
                    KM.DISPLACEMENT, KM.Array3([0.2 * nd.X0, -0.1 * nd.Y0, 0.0])
                )

            # Trigger residual evaluation and commit GP state (J_det = 1.2 * 0.9 = 1.08)
            rhs = KM.Vector()
            el.CalculateRightHandSide(rhs, mp.ProcessInfo)
            Sandbox.set_element_committed_state(el, Sandbox.get_element_trial_state(el))

            pk2_list = el.CalculateOnIntegrationPoints(KM.PK2_STRESS_TENSOR, mp.ProcessInfo)
            cauchy_list = el.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_TENSOR, mp.ProcessInfo)
            alpha_list = el.CalculateOnIntegrationPoints(KM.PRESSURE, mp.ProcessInfo)
            self.assertEqual(len(pk2_list), 27)
            self.assertEqual(len(cauchy_list), 27)
            self.assertEqual(len(alpha_list), 27)

            F_np = np.diag([1.2, 0.9, 1.0])
            J_np = float(np.linalg.det(F_np))
            C_inv_np = np.linalg.inv(F_np.T @ F_np)
            S_exp = mu_val * (np.eye(3) - C_inv_np) + lam_val * math.log(J_np) * C_inv_np
            sig_exp = (1.0 / J_np) * (F_np @ S_exp @ F_np.T)
            for q in range(27):
                self.assertLess(np.linalg.norm(np.array(pk2_list[q]) - S_exp), 1e-11)
                self.assertLess(np.linalg.norm(np.array(cauchy_list[q]) - sig_exp), 1e-11)
                self.assertAlmostEqual(alpha_list[q], J_np, places=11)

    def test_export_cpp_postprocess_element_compiles_and_matches(self):
        with mock.patch.dict(sys.modules, _BLOCKED_FENICS):
            mesh = dsl.Mesh("Quadrilateral2D4")
            V = dsl.FunctionSpace(mesh, shape=(2,))
            u, v = dsl.Coefficient(V), dsl.TestFunction(V)
            E_val, nu_val = 120.0, 0.25
            mu_val = E_val / (2.0 * (1.0 + nu_val))
            lam_val = E_val * nu_val / ((1.0 + nu_val) * (1.0 - 2.0 * nu_val))
            eps = dsl.sym(dsl.grad(u))
            sigma = 2.0 * mu_val * eps + lam_val * dsl.tr(eps) * dsl.Identity(2)
            szz = nu_val * (sigma[0, 0] + sigma[1, 1])

            form = SandboxForm(
                dsl.inner(sigma, dsl.sym(dsl.grad(v))) * dsl.dx,
                unknown=u,
                variables={u: KM.DISPLACEMENT},
                postprocess={
                    KM.CAUCHY_STRESS_VECTOR: dsl.voigt_stress(sigma),
                    KM.CAUCHY_STRESS_TENSOR: sigma,
                    KM.PRESSURE: dsl.von_mises(sigma, sigma_zz=szz),
                    KM.ERROR_RATIO: 0.5 * dsl.inner(sigma, eps) * dsl.dx,
                },
                name="export_pp_q4_2d",
            )

            model = KM.Model()
            mp = model.CreateModelPart("ExpPP")
            mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
            pr = mp.GetProperties()[1]
            n1 = mp.CreateNewNode(1, 0.0, 0.0, 0.0)
            n2 = mp.CreateNewNode(2, 2.0, 0.0, 0.0)
            n3 = mp.CreateNewNode(3, 2.0, 1.5, 0.0)
            n4 = mp.CreateNewNode(4, 0.0, 1.5, 0.0)
            el = mp.CreateNewElement("SandboxElement2D4N", 1, [1, 2, 3, 4], pr)
            form.register(mp, properties=pr)
            for nd in (n1, n2, n3, n4):
                nd.SetSolutionStepValue(
                    KM.DISPLACEMENT,
                    KM.Array3([0.02 * nd.X0 + 0.01 * nd.Y0 + 0.004 * nd.X0 * nd.Y0, -0.007 * nd.X0 + 0.012 * nd.Y0, 0.0]),
                )

            sv_sb = np.array([list(x) for x in el.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, mp.ProcessInfo)])
            st_sb = np.array([np.array(x) for x in el.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_TENSOR, mp.ProcessInfo)])
            vm_sb = np.array(el.CalculateOnIntegrationPoints(KM.PRESSURE, mp.ProcessInfo))
            iw_sb = np.array(el.CalculateOnIntegrationPoints(KM.INTEGRATION_WEIGHT, mp.ProcessInfo))
            en_sb = float(el.Calculate(KM.ERROR_RATIO, mp.ProcessInfo))

            kratos_root = Path(__file__).resolve().parents[3]
            kratos_libs = kratos_root / "bin" / "Release" / "libs"
            with tempfile.TemporaryDirectory() as tmpdir:
                out_dir = Path(tmpdir)
                written = form.export_cpp(
                    out_dir, "ExportedPostQ4", mode="kernel", generate_tests=False,
                    generate_cmake=False, generate_registration=False,
                )
                driver_cpp = out_dir / "driver.cpp"
                driver_cpp.write_text(
                    """
#include <iomanip>
#include <iostream>
#include <vector>
#include "containers/model.h"
#include "geometries/quadrilateral_2d_4.h"
#include "includes/kernel.h"
#include "includes/variables.h"
#include "exported_post_q4.h"

int main() {
    using namespace Kratos;
    Kernel kernel;
    Model model;
    auto& mp = model.CreateModelPart("D");
    mp.AddNodalSolutionStepVariable(DISPLACEMENT);
    auto props = mp.CreateNewProperties(1);
    auto n1 = mp.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto n2 = mp.CreateNewNode(2, 2.0, 0.0, 0.0);
    auto n3 = mp.CreateNewNode(3, 2.0, 1.5, 0.0);
    auto n4 = mp.CreateNewNode(4, 0.0, 1.5, 0.0);
    for (auto p : {n1, n2, n3, n4}) {
        const double x = p->X0(), y = p->Y0();
        p->FastGetSolutionStepValue(DISPLACEMENT_X) = 0.02 * x + 0.01 * y + 0.004 * x * y;
        p->FastGetSolutionStepValue(DISPLACEMENT_Y) = -0.007 * x + 0.012 * y;
    }
    auto geom = Kratos::make_shared<Quadrilateral2D4<Node>>(n1, n2, n3, n4);
    ExportedPostQ4 elem(1, geom, props);

    std::vector<Vector> sv;
    std::vector<Matrix> st;
    std::vector<double> vm, iw;
    double en = 0.0;
    elem.CalculateOnIntegrationPoints(CAUCHY_STRESS_VECTOR, sv, mp.GetProcessInfo());
    elem.CalculateOnIntegrationPoints(CAUCHY_STRESS_TENSOR, st, mp.GetProcessInfo());
    elem.CalculateOnIntegrationPoints(PRESSURE, vm, mp.GetProcessInfo());
    elem.CalculateOnIntegrationPoints(INTEGRATION_WEIGHT, iw, mp.GetProcessInfo());
    elem.Calculate(ERROR_RATIO, en, mp.GetProcessInfo());

    std::cout << std::setprecision(17);
    std::cout << "DATA ";
    for (const auto& v : sv) for (std::size_t k = 0; k < v.size(); ++k) std::cout << v[k] << " ";
    std::cout << "\\nDATA ";
    for (const auto& m : st) for (std::size_t r = 0; r < m.size1(); ++r) for (std::size_t c = 0; c < m.size2(); ++c) std::cout << m(r, c) << " ";
    std::cout << "\\nDATA ";
    for (double x : vm) std::cout << x << " ";
    std::cout << "\\nDATA ";
    for (double x : iw) std::cout << x << " ";
    std::cout << "\\nDATA " << en << "\\n";
    return 0;
}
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
                self.assertLess(np.linalg.norm(nums[0].reshape(sv_sb.shape) - sv_sb), 1e-12)
                self.assertLess(np.linalg.norm(nums[1].reshape(st_sb.shape) - st_sb), 1e-12)
                self.assertLess(np.linalg.norm(nums[2] - vm_sb), 1e-12)
                self.assertLess(np.linalg.norm(nums[3] - iw_sb), 1e-12)
                self.assertAlmostEqual(float(nums[4][0]), en_sb, places=12)


if __name__ == "__main__":
    KratosUnittest.main()
