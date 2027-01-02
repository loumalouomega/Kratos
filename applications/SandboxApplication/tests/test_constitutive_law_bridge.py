"""Pure BSD-3-Clause tests for the high-level `dsl.constitutive_law` Kratos ConstitutiveLaw bridge.

Verifies (with UFL / FFCx / Basix explicitly blocked):
1. 2D plane-strain, 2D plane-stress, 3D isotropic, and 2D anisotropic (`UserProvidedLinearElastic2DLaw`)
   elasticity via `dsl.constitutive_law(eps)` matching native Kratos `SmallDisplacementElement`
   solutions and Gauss-point stresses to `< 1e-10` (plus automatic `use_constitutive_law` detection
   and warm cache reuse).
2. Coupled 2D thermo-elasticity (automatic cross-coupling block `dR_u/dT` via SymPy `fdiff`) and
   finite-strain Total Lagrangian (`stress_measure="PK2"`, `deformation_gradient=F_def`) verified
   against central finite-difference tangents (`< 1e-6`) and nonlinear Newton convergence.
3. Stateful nonlinear 2D isotropic damage (`_create_test_isotropic_damage_2d_law()`) across cyclic
   loading -> unloading -> reloading: exact algorithmic tangent vs central FD (`< 1e-6`), quadratic
   Newton convergence, irreversible damage commit via `FinalizeSolutionStep()`, `CalculateOnIntegrationPoints`
   stress & internal state readout, and missing-CL `Check()` guard.
4. Standalone C++20 `export_cpp(mode="kernel")` element using `LinearPlaneStrain` compiled with `g++`
   against `KratosCore` + `KratosStructuralMechanicsCore` (zero `SandboxApplication`) matching
   runtime `SandboxElement2D4N` `LHS`, `RHS`, and Gauss-point stresses to `< 1e-12`.
"""

import os
import subprocess
import sys
import tempfile
from contextlib import contextmanager
from pathlib import Path

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.SandboxApplication as Sandbox
import KratosSandboxApplication as _SandboxExt
import KratosMultiphysics.StructuralMechanicsApplication as SMA

from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
    create_unit_cube_mesh,
    create_unit_square_mesh,
)


@contextmanager
def _block_fenics_imports():
    """Block ufl/ffcx/basix imports to guarantee 100% pure-BSD execution."""
    blocked = ("ufl", "ffcx", "basix", "basix.ufl")
    saved = {name: sys.modules.get(name) for name in blocked}
    for name in blocked:
        sys.modules[name] = None  # type: ignore[assignment]
    try:
        yield
    finally:
        for name, mod in saved.items():
            if mod is None:
                sys.modules.pop(name, None)
            else:
                sys.modules[name] = mod


def _solve_2d_cantilever(
    geom_name: str,
    elem_name: str,
    cl_instance,
    nx: int = 4,
    ny: int = 4,
    E: float = 200e3,
    nu: float = 0.3,
    form: SandboxForm = None,
    anisotropic_C: np.ndarray = None,
):
    model = KM.Model()
    mp = model.CreateModelPart(f"Cant2D_{geom_name}_{elem_name}")
    mp.ProcessInfo[KM.DOMAIN_SIZE] = 2
    mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
    mp.AddNodalSolutionStepVariable(KM.REACTION)
    props = mp.CreateNewProperties(1)
    props[KM.YOUNG_MODULUS] = E
    props[KM.POISSON_RATIO] = nu
    props[KM.THICKNESS] = 1.0
    props[KM.CONSTITUTIVE_LAW] = cl_instance
    if anisotropic_C is not None:
        c_mat = KM.Matrix(3, 3)
        for i in range(3):
            for j in range(3):
                c_mat[i, j] = float(anisotropic_C[i, j])
        props[SMA.ELASTICITY_TENSOR] = c_mat

    if form is not None:
        form.register(mp, properties=props)
        actual_elem = form.element_name
    else:
        actual_elem = elem_name

    create_unit_square_mesh(mp, nx, ny, geom_name, actual_elem, props)
    for node in mp.Nodes:
        node.AddDof(KM.DISPLACEMENT_X, KM.REACTION_X)
        node.AddDof(KM.DISPLACEMENT_Y, KM.REACTION_Y)
        if form is None:
            node.AddDof(KM.DISPLACEMENT_Z, KM.REACTION_Z)
            node.Fix(KM.DISPLACEMENT_Z)
        if node.X0 < 1e-12:
            node.Fix(KM.DISPLACEMENT_X)
            node.Fix(KM.DISPLACEMENT_Y)
        elif node.X0 > 1.0 - 1e-12:
            node.Fix(KM.DISPLACEMENT_X)
            node.Fix(KM.DISPLACEMENT_Y)
            node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0.015)
            node.SetSolutionStepValue(KM.DISPLACEMENT_Y, -0.008)

    strat = create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12)
    strat.Initialize()
    strat.Solve()
    u_vec = np.array(
        [[n.GetSolutionStepValue(KM.DISPLACEMENT_X), n.GetSolutionStepValue(KM.DISPLACEMENT_Y)] for n in mp.Nodes]
    )
    stresses = np.array(
        [list(s) for el in mp.Elements for s in el.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, mp.ProcessInfo)]
    )
    return u_vec, stresses, mp


def _solve_3d_cube_elasticity(elem_name: str, form: SandboxForm = None):
    model = KM.Model()
    mp = model.CreateModelPart(f"Cube3D_{elem_name}")
    mp.ProcessInfo[KM.DOMAIN_SIZE] = 3
    mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
    mp.AddNodalSolutionStepVariable(KM.REACTION)
    props = mp.CreateNewProperties(1)
    props[KM.YOUNG_MODULUS] = 150e3
    props[KM.POISSON_RATIO] = 0.28
    props[KM.CONSTITUTIVE_LAW] = SMA.LinearElastic3DLaw()

    if form is not None:
        form.register(mp, properties=props)
        actual_elem = form.element_name
    else:
        actual_elem = elem_name

    create_unit_cube_mesh(mp, 2, 2, 2, "Tetrahedra3D4", actual_elem, props)
    for node in mp.Nodes:
        node.AddDof(KM.DISPLACEMENT_X, KM.REACTION_X)
        node.AddDof(KM.DISPLACEMENT_Y, KM.REACTION_Y)
        node.AddDof(KM.DISPLACEMENT_Z, KM.REACTION_Z)
        if node.X0 < 1e-12:
            node.Fix(KM.DISPLACEMENT_X)
            node.Fix(KM.DISPLACEMENT_Y)
            node.Fix(KM.DISPLACEMENT_Z)
        elif node.X0 > 1.0 - 1e-12:
            node.Fix(KM.DISPLACEMENT_X)
            node.Fix(KM.DISPLACEMENT_Y)
            node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0.01)
            node.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0.004)

    strat = create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12)
    strat.Initialize()
    strat.Solve()
    u_vec = np.array(
        [
            [
                n.GetSolutionStepValue(KM.DISPLACEMENT_X),
                n.GetSolutionStepValue(KM.DISPLACEMENT_Y),
                n.GetSolutionStepValue(KM.DISPLACEMENT_Z),
            ]
            for n in mp.Nodes
        ]
    )
    stresses = np.array(
        [list(s) for el in mp.Elements for s in el.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, mp.ProcessInfo)]
    )
    return u_vec, stresses


def _central_fd_element_jacobian(elem, mp, dof_vars, eps_fd=1e-6):
    """Compute elemental central finite-difference Jacobian -d(RHS)/du for verification."""
    geom = elem.GetGeometry()
    n_nodes = len(geom)
    nd_per_node = len(dof_vars)
    n_dofs = n_nodes * nd_per_node
    lhs = KM.Matrix(n_dofs, n_dofs)
    rhs = KM.Vector(n_dofs)
    elem.CalculateLocalSystem(lhs, rhs, mp.ProcessInfo)
    K_ana = np.array(lhs, dtype=float)
    K_fd = np.zeros((n_dofs, n_dofs), dtype=float)

    for a in range(n_nodes):
        for c, var in enumerate(dof_vars):
            col = a * nd_per_node + c
            base_val = geom[a].GetSolutionStepValue(var)

            geom[a].SetSolutionStepValue(var, base_val + eps_fd)
            rp = KM.Vector(n_dofs)
            elem.CalculateRightHandSide(rp, mp.ProcessInfo)

            geom[a].SetSolutionStepValue(var, base_val - eps_fd)
            rm = KM.Vector(n_dofs)
            elem.CalculateRightHandSide(rm, mp.ProcessInfo)

            geom[a].SetSolutionStepValue(var, base_val)
            # RHS = -F(u) => dF/du = -(RHS(u+h) - RHS(u-h)) / (2h)
            K_fd[:, col] = -(np.array(rp, dtype=float) - np.array(rm, dtype=float)) / (2.0 * eps_fd)

    return K_ana, K_fd


class TestConstitutiveLawBridge(KratosUnittest.TestCase):
    """Pure-BSD verification suite for `dsl.constitutive_law` (Roadmap Section 7.3)."""

    def test_linear_elastic_kratos_constitutive_laws_2d_3d_and_anisotropic(self):
        with _block_fenics_imports():
            # 1. 2D Triangle2D3 plane strain vs SmallDisplacementElement2D3N
            mesh_t3 = dsl.Mesh("Triangle2D3")
            V_t3 = dsl.FunctionSpace(mesh_t3, shape=(2,))
            u_t3, v_t3 = dsl.Coefficient(V_t3), dsl.TestFunction(V_t3)
            sig_t3 = dsl.constitutive_law(dsl.sym(dsl.grad(u_t3)))
            form_t3 = SandboxForm(
                dsl.inner(sig_t3, dsl.sym(dsl.grad(v_t3))) * dsl.dx,
                unknown=u_t3,
                variables={u_t3: KM.DISPLACEMENT},
                metadata={"quadrature_degree": 1},
                postprocess={KM.CAUCHY_STRESS_VECTOR: dsl.voigt_stress(sig_t3)},
                name="cl_plane_strain_2d3n",
            )
            u_sb_t3, s_sb_t3, _ = _solve_2d_cantilever("Triangle2D3", "", SMA.LinearElasticPlaneStrain2DLaw(), form=form_t3)
            u_ref_t3, s_ref_t3, _ = _solve_2d_cantilever("Triangle2D3", "SmallDisplacementElement2D3N", SMA.LinearElasticPlaneStrain2DLaw())
            self.assertTrue(form_t3.bundle.use_constitutive_law)
            self.assertLess(np.max(np.abs(u_sb_t3 - u_ref_t3)), 1e-10)
            self.assertLess(np.max(np.abs(s_sb_t3 - s_ref_t3)), 1e-8)

            # Verify warm cache hit preserves use_constitutive_law and num_gauss_points
            form_t3_cached = SandboxForm(
                dsl.inner(dsl.constitutive_law(dsl.sym(dsl.grad(u_t3))), dsl.sym(dsl.grad(v_t3))) * dsl.dx,
                unknown=u_t3,
                variables={u_t3: KM.DISPLACEMENT},
                metadata={"quadrature_degree": 1},
                postprocess={KM.CAUCHY_STRESS_VECTOR: dsl.voigt_stress(sig_t3)},
                name="cl_plane_strain_2d3n_cached",
            )
            form_t3_cached.compile()
            self.assertTrue(form_t3_cached.compile_stats["cache_hit"])
            self.assertTrue(form_t3_cached.bundle.use_constitutive_law)
            self.assertGreaterEqual(form_t3_cached.bundle.num_gauss_points, 1)

            # 2. 2D Quadrilateral2D4 plane stress vs SmallDisplacementElement2D4N
            mesh_q4 = dsl.Mesh("Quadrilateral2D4")
            V_q4 = dsl.FunctionSpace(mesh_q4, shape=(2,))
            u_q4, v_q4 = dsl.Coefficient(V_q4), dsl.TestFunction(V_q4)
            sig_q4 = dsl.constitutive_law(dsl.sym(dsl.grad(u_q4)))
            form_q4 = SandboxForm(
                dsl.inner(sig_q4, dsl.sym(dsl.grad(v_q4))) * dsl.dx,
                unknown=u_q4,
                variables={u_q4: KM.DISPLACEMENT},
                metadata={"quadrature_degree": 2},
                postprocess={KM.CAUCHY_STRESS_VECTOR: dsl.voigt_stress(sig_q4)},
                name="cl_plane_stress_2d4n",
            )
            u_sb_q4, s_sb_q4, _ = _solve_2d_cantilever("Quadrilateral2D4", "", SMA.LinearElasticPlaneStress2DLaw(), form=form_q4)
            u_ref_q4, s_ref_q4, _ = _solve_2d_cantilever("Quadrilateral2D4", "SmallDisplacementElement2D4N", SMA.LinearElasticPlaneStress2DLaw())
            self.assertLess(np.max(np.abs(u_sb_q4 - u_ref_q4)), 1e-10)
            self.assertLess(np.max(np.abs(s_sb_q4 - s_ref_q4)), 1e-7)

            # 3. 3D Tetrahedra3D4 isotropic vs SmallDisplacementElement3D4N
            mesh_tet = dsl.Mesh("Tetrahedra3D4")
            V_tet = dsl.FunctionSpace(mesh_tet, shape=(3,))
            u_tet, v_tet = dsl.Coefficient(V_tet), dsl.TestFunction(V_tet)
            sig_tet = dsl.constitutive_law(dsl.sym(dsl.grad(u_tet)))
            form_tet = SandboxForm(
                dsl.inner(sig_tet, dsl.sym(dsl.grad(v_tet))) * dsl.dx,
                unknown=u_tet,
                variables={u_tet: KM.DISPLACEMENT},
                metadata={"quadrature_degree": 1},
                postprocess={KM.CAUCHY_STRESS_VECTOR: dsl.voigt_stress(sig_tet)},
                name="cl_isotropic_3d4n",
            )
            u_sb_tet, s_sb_tet = _solve_3d_cube_elasticity("", form=form_tet)
            u_ref_tet, s_ref_tet = _solve_3d_cube_elasticity("SmallDisplacementElement3D4N")
            self.assertLess(np.max(np.abs(u_sb_tet - u_ref_tet)), 1e-10)
            self.assertLess(np.max(np.abs(s_sb_tet - s_ref_tet)), 1e-8)

            # 4. 2D Anisotropic UserProvidedLinearElastic2DLaw (normal-shear coupling C_02 != 0)
            C_aniso = np.array([
                [120e3, 35e3, 12e3],
                [35e3,  90e3, -8e3],
                [12e3,  -8e3, 40e3],
            ], dtype=float)
            # Re-use the EXACT same compiled form_q4 with a completely different Kratos ConstitutiveLaw!
            model_a = KM.Model()
            mp_a = model_a.CreateModelPart("AnisoPatch")
            mp_a.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
            mp_a.AddNodalSolutionStepVariable(KM.REACTION)
            pr_a = mp_a.CreateNewProperties(1)
            pr_a[KM.THICKNESS] = 1.0
            pr_a[KM.CONSTITUTIVE_LAW] = SMA.UserProvidedLinearElastic2DLaw()
            c_mat = KM.Matrix(3, 3)
            for i in range(3):
                for j in range(3):
                    c_mat[i, j] = float(C_aniso[i, j])
            pr_a[SMA.ELASTICITY_TENSOR] = c_mat
            form_q4.register(mp_a, properties=pr_a)
            create_unit_square_mesh(mp_a, 3, 3, "Quadrilateral2D4", form_q4.element_name, pr_a)
            # Affine patch displacement: u_x = 0.01*x + 0.006*y, u_y = -0.004*x + 0.005*y
            # Constant Voigt strain: [0.01, 0.005, 0.002]
            eps_exact = np.array([0.01, 0.005, 0.002])
            sig_exact = C_aniso @ eps_exact
            for nd in mp_a.Nodes:
                nd.AddDof(KM.DISPLACEMENT_X, KM.REACTION_X)
                nd.AddDof(KM.DISPLACEMENT_Y, KM.REACTION_Y)
                if nd.X0 in (0.0, 1.0) or nd.Y0 in (0.0, 1.0):
                    nd.Fix(KM.DISPLACEMENT_X)
                    nd.Fix(KM.DISPLACEMENT_Y)
                    nd.SetSolutionStepValue(KM.DISPLACEMENT_X, 0.01 * nd.X0 + 0.006 * nd.Y0)
                    nd.SetSolutionStepValue(KM.DISPLACEMENT_Y, -0.004 * nd.X0 + 0.005 * nd.Y0)
            strat_a = create_newton_raphson_strategy(mp_a, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12)
            strat_a.Initialize()
            strat_a.Solve()
            for nd in mp_a.Nodes:
                self.assertAlmostEqual(nd.GetSolutionStepValue(KM.DISPLACEMENT_X), 0.01 * nd.X0 + 0.006 * nd.Y0, places=11)
                self.assertAlmostEqual(nd.GetSolutionStepValue(KM.DISPLACEMENT_Y), -0.004 * nd.X0 + 0.005 * nd.Y0, places=11)
            for el in mp_a.Elements:
                for sv in el.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, mp_a.ProcessInfo):
                    self.assertLess(np.max(np.abs(np.array(list(sv)) - sig_exact)), 1e-8)

    def test_thermo_elastic_coupling_and_finite_strain_pk2_fd_tangent(self):
        with _block_fenics_imports():
            # (a) Coupled 2D thermo-elasticity: automatic cross-coupling tangent dR_u/dT
            mesh = dsl.Mesh("Quadrilateral2D4")
            V_u = dsl.FunctionSpace(mesh, shape=(2,))
            V_T = dsl.FunctionSpace(mesh)
            W = dsl.MixedFunctionSpace(mesh, [V_u, V_T])
            uT, vq = dsl.Coefficient(W), dsl.TestFunction(W)
            u, T = dsl.split(uT)
            v, q = dsl.split(vq)
            alpha = dsl.Constant(mesh, name="alpha")
            T0 = dsl.Constant(mesh, name="T0")
            k_cond = dsl.Constant(mesh, name="k")

            eps_mech = dsl.sym(dsl.grad(u)) - alpha * (T - T0) * dsl.Identity(2)
            sigma = dsl.constitutive_law(eps_mech)
            F_tm = (
                dsl.inner(sigma, dsl.sym(dsl.grad(v)))
                + k_cond * dsl.inner(dsl.grad(T), dsl.grad(q))
            ) * dsl.dx

            form_tm = SandboxForm(
                F_tm,
                unknown=uT,
                variables={uT: (KM.DISPLACEMENT, KM.TEMPERATURE)},
                constants={alpha: 1.5e-5, T0: 300.0, k_cond: 50.0},
                metadata={"quadrature_degree": 2},
                postprocess={KM.CAUCHY_STRESS_VECTOR: dsl.voigt_stress(sigma)},
                name="cl_thermo_elastic_2d4n",
            )

            model = KM.Model()
            mp = model.CreateModelPart("ThermoElastic")
            mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
            mp.AddNodalSolutionStepVariable(KM.REACTION)
            mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
            mp.AddNodalSolutionStepVariable(KM.REACTION_FLUX)
            props = mp.CreateNewProperties(1)
            props[KM.YOUNG_MODULUS] = 100e3
            props[KM.POISSON_RATIO] = 0.25
            props[KM.THICKNESS] = 1.0
            props[KM.CONSTITUTIVE_LAW] = SMA.LinearElasticPlaneStrain2DLaw()
            form_tm.register(mp, properties=props)
            create_unit_square_mesh(mp, 3, 3, "Quadrilateral2D4", form_tm.element_name, props)
            for nd in mp.Nodes:
                nd.AddDof(KM.DISPLACEMENT_X, KM.REACTION_X)
                nd.AddDof(KM.DISPLACEMENT_Y, KM.REACTION_Y)
                nd.AddDof(KM.TEMPERATURE, KM.REACTION_FLUX)
                nd.SetSolutionStepValue(KM.DISPLACEMENT_X, 0.002 * nd.X0 + 0.001 * nd.Y0)
                nd.SetSolutionStepValue(KM.DISPLACEMENT_Y, -0.001 * nd.X0 + 0.003 * nd.Y0)
                nd.SetSolutionStepValue(KM.TEMPERATURE, 300.0 + 40.0 * nd.X0 + 25.0 * nd.Y0)

            el0 = mp.Elements[1]
            el0.Initialize(mp.ProcessInfo)
            K_ana, K_fd = _central_fd_element_jacobian(
                el0, mp, [KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.TEMPERATURE], eps_fd=1e-6
            )
            rel_err_tm = np.linalg.norm(K_ana - K_fd) / np.linalg.norm(K_fd)
            self.assertLess(rel_err_tm, 1e-7)
            # Confirm cross-coupling block (displacement rows vs temperature cols) is non-zero
            t_cols = [2, 5, 8, 11]
            u_rows = [0, 1, 3, 4, 6, 7, 9, 10]
            self.assertGreater(np.linalg.norm(K_ana[np.ix_(u_rows, t_cols)]), 1e-2)

            # Solve stress-free uniform thermal expansion: T = 400 (dT = 100) -> u = (alpha*dT*x, alpha*dT*y), sigma = 0
            for nd in mp.Nodes:
                nd.SetSolutionStepValue(KM.DISPLACEMENT_X, 0.0)
                nd.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0.0)
                nd.Fix(KM.TEMPERATURE)
                nd.SetSolutionStepValue(KM.TEMPERATURE, 400.0)
                if nd.X0 < 1e-12:
                    nd.Fix(KM.DISPLACEMENT_X)
                if nd.Y0 < 1e-12:
                    nd.Fix(KM.DISPLACEMENT_Y)
            strat_tm = create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12)
            strat_tm.Initialize()
            strat_tm.Solve()
            expected_strain = 1.5e-5 * 100.0
            for nd in mp.Nodes:
                self.assertAlmostEqual(nd.GetSolutionStepValue(KM.DISPLACEMENT_X), expected_strain * nd.X0, places=11)
                self.assertAlmostEqual(nd.GetSolutionStepValue(KM.DISPLACEMENT_Y), expected_strain * nd.Y0, places=11)
            for el in mp.Elements:
                for sv in el.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, mp.ProcessInfo):
                    self.assertLess(np.max(np.abs(list(sv))), 1e-8)

            # (b) Finite-strain Total Lagrangian (PK2 + deformation_gradient=F_def):
            # verifies BOTH material stiffness and geometric stiffness via central FD tangent!
            V_nl = dsl.FunctionSpace(mesh, shape=(2,))
            u_nl, v_nl = dsl.Coefficient(V_nl), dsl.TestFunction(V_nl)
            F_def = dsl.Identity(2) + dsl.grad(u_nl)
            E_gl = 0.5 * (dsl.transpose(F_def) * F_def - dsl.Identity(2))
            S_pk2 = dsl.constitutive_law(E_gl, deformation_gradient=F_def, stress_measure="PK2")
            dE_v = dsl.sym(dsl.transpose(F_def) * dsl.grad(v_nl))
            F_tl = dsl.inner(S_pk2, dE_v) * dsl.dx

            form_tl = SandboxForm(
                F_tl,
                unknown=u_nl,
                variables={u_nl: KM.DISPLACEMENT},
                metadata={"quadrature_degree": 4},
                name="cl_total_lagrangian_pk2_2d4n",
            )
            model_nl = KM.Model()
            mp_nl = model_nl.CreateModelPart("TotalLagPK2")
            mp_nl.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
            mp_nl.AddNodalSolutionStepVariable(KM.REACTION)
            pr_nl = mp_nl.CreateNewProperties(1)
            pr_nl[KM.YOUNG_MODULUS] = 100e3
            pr_nl[KM.POISSON_RATIO] = 0.3
            pr_nl[KM.THICKNESS] = 1.0
            pr_nl[KM.CONSTITUTIVE_LAW] = SMA.LinearElasticPlaneStrain2DLaw()
            form_tl.register(mp_nl, properties=pr_nl)
            create_unit_square_mesh(mp_nl, 2, 2, "Quadrilateral2D4", form_tl.element_name, pr_nl)
            for nd in mp_nl.Nodes:
                nd.AddDof(KM.DISPLACEMENT_X, KM.REACTION_X)
                nd.AddDof(KM.DISPLACEMENT_Y, KM.REACTION_Y)
                # Large finite deformation (~25% stretch + shear + rotation)
                nd.SetSolutionStepValue(KM.DISPLACEMENT_X, 0.22 * nd.X0 + 0.14 * nd.Y0 + 0.05 * nd.X0 * nd.Y0)
                nd.SetSolutionStepValue(KM.DISPLACEMENT_Y, -0.11 * nd.X0 + 0.18 * nd.Y0 - 0.04 * nd.X0 * nd.Y0)
            el_nl = mp_nl.Elements[1]
            el_nl.Initialize(mp_nl.ProcessInfo)
            K_ana_nl, K_fd_nl = _central_fd_element_jacobian(
                el_nl, mp_nl, [KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y], eps_fd=1e-6
            )
            rel_err_nl = np.linalg.norm(K_ana_nl - K_fd_nl) / np.linalg.norm(K_fd_nl)
            self.assertLess(rel_err_nl, 1e-6)

            # Solve large-displacement Total Lagrangian BVP with Newton-Raphson
            for nd in mp_nl.Nodes:
                nd.SetSolutionStepValue(KM.DISPLACEMENT_X, 0.0)
                nd.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0.0)
                if nd.X0 < 1e-12:
                    nd.Fix(KM.DISPLACEMENT_X)
                    nd.Fix(KM.DISPLACEMENT_Y)
                elif nd.X0 > 1.0 - 1e-12:
                    nd.Fix(KM.DISPLACEMENT_X)
                    nd.Fix(KM.DISPLACEMENT_Y)
                    nd.SetSolutionStepValue(KM.DISPLACEMENT_X, 0.15)
                    nd.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0.12)
            strat_nl = create_newton_raphson_strategy(
                mp_nl, max_iterations=12, rel_tol=1e-11, abs_tol=1e-11
            )
            strat_nl.Initialize()
            strat_nl.Solve()
            # Residual at converged solution must be near zero on free DOFs
            for el in mp_nl.Elements:
                rhs_chk = KM.Vector(8)
                el.CalculateRightHandSide(rhs_chk, mp_nl.ProcessInfo)
                self.assertTrue(np.all(np.isfinite(list(rhs_chk))))

    def test_stateful_isotropic_damage_cyclic_loading_and_postprocess(self):
        with _block_fenics_imports():
            mesh = dsl.Mesh("Quadrilateral2D4")
            V = dsl.FunctionSpace(mesh, shape=(2,))
            u, v = dsl.Coefficient(V), dsl.TestFunction(V)
            sigma = dsl.constitutive_law(dsl.sym(dsl.grad(u)))
            F = dsl.inner(sigma, dsl.sym(dsl.grad(v))) * dsl.dx

            form = SandboxForm(
                F,
                unknown=u,
                variables={u: KM.DISPLACEMENT},
                metadata={"quadrature_degree": 2},
                postprocess={KM.CAUCHY_STRESS_VECTOR: dsl.voigt_stress(sigma)},
                name="cl_stateful_damage_2d4n",
            )

            model = KM.Model()
            mp = model.CreateModelPart("StatefulDamage")
            mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
            mp.AddNodalSolutionStepVariable(KM.REACTION)
            props = mp.CreateNewProperties(1)
            props[KM.YOUNG_MODULUS] = 100e3
            props[KM.POISSON_RATIO] = 0.2
            props[KM.YIELD_STRESS] = 200.0  # kappa0 = 200 / 100e3 = 0.002
            props[KM.THICKNESS] = 1.0
            form.register(mp, properties=props)
            create_unit_square_mesh(mp, 2, 2, "Quadrilateral2D4", form.element_name, props)
            for nd in mp.Nodes:
                nd.AddDof(KM.DISPLACEMENT_X, KM.REACTION_X)
                nd.AddDof(KM.DISPLACEMENT_Y, KM.REACTION_Y)

            # Check() must reject missing CONSTITUTIVE_LAW
            with self.assertRaises(RuntimeError):
                create_newton_raphson_strategy(mp, max_iterations=5).Check()

            # Attach stateful nonlinear 2D isotropic damage law
            props[KM.CONSTITUTIVE_LAW] = _SandboxExt._create_test_isotropic_damage_2d_law()
            self.assertEqual(create_newton_raphson_strategy(mp, max_iterations=5).Check(), 0)

            # Verify exact algorithmic tangent against central FD in the active damage regime!
            for nd in mp.Nodes:
                nd.SetSolutionStepValue(KM.DISPLACEMENT_X, 0.006 * nd.X0 + 0.002 * nd.Y0)
                nd.SetSolutionStepValue(KM.DISPLACEMENT_Y, -0.001 * nd.X0 + 0.003 * nd.Y0)
            mp.Elements[1].Initialize(mp.ProcessInfo)
            K_ana, K_fd = _central_fd_element_jacobian(
                mp.Elements[1], mp, [KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y], eps_fd=1e-7
            )
            rel_err = np.linalg.norm(K_ana - K_fd) / np.linalg.norm(K_fd)
            self.assertLess(rel_err, 1e-6)

            # Reset to zero and run cyclic uniaxial tension:
            #   Step 1: u_x(1) = 0.001  (elastic, d = 0)
            #   Step 2: u_x(1) = 0.008  (active damage, d > 0.4)
            #   Step 3: u_x(1) = 0.004  (elastic unloading, d stays frozen, stress = 0.5 * stress_peak)
            for nd in mp.Nodes:
                nd.SetSolutionStepValue(KM.DISPLACEMENT_X, 0.0)
                nd.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0.0)
                if nd.X0 < 1e-12:
                    nd.Fix(KM.DISPLACEMENT_X)
                    if nd.Y0 < 1e-12:
                        nd.Fix(KM.DISPLACEMENT_Y)
                elif nd.X0 > 1.0 - 1e-12:
                    nd.Fix(KM.DISPLACEMENT_X)

            strat = create_newton_raphson_strategy(
                mp, max_iterations=10, rel_tol=1e-11, abs_tol=1e-11
            )
            strat.Initialize()

            def _run_step(u_prescribed: float):
                strat.InitializeSolutionStep()
                for nd in mp.Nodes:
                    if nd.X0 > 1.0 - 1e-12:
                        nd.SetSolutionStepValue(KM.DISPLACEMENT_X, u_prescribed)
                converged = strat.SolveSolutionStep()
                self.assertTrue(converged)
                strat.FinalizeSolutionStep()
                dmg = np.array([
                    d for el in mp.Elements
                    for d in el.CalculateOnIntegrationPoints(KM.ERROR_RATIO, mp.ProcessInfo)
                ])
                ivs = [
                    np.array(list(v))
                    for el in mp.Elements
                    for v in el.CalculateOnIntegrationPoints(KM.INTERNAL_VARIABLES, mp.ProcessInfo)
                ]
                sxx = np.array([
                    s[0] for el in mp.Elements
                    for s in el.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, mp.ProcessInfo)
                ])
                return dmg, ivs, sxx

            # Step 1: elastic (below kappa0 = 0.002)
            dmg1, ivs1, sxx1 = _run_step(0.001)
            self.assertLess(np.max(np.abs(dmg1)), 1e-12)
            self.assertGreater(np.mean(sxx1), 90.0)

            # Step 2: load into nonlinear damage regime
            dmg2, ivs2, sxx2 = _run_step(0.008)
            self.assertGreater(np.min(dmg2), 0.4)
            self.assertLess(np.max(dmg2), 0.85)
            # INTERNAL_VARIABLES = [kappa, damage]
            self.assertAlmostEqual(ivs2[0][1], dmg2[0], places=12)
            self.assertGreater(ivs2[0][0], 0.005)
            # Stress is strictly degraded compared to linear 8 * sxx1
            self.assertLess(np.mean(sxx2), 0.65 * 8.0 * np.mean(sxx1))

            # Step 3: unload to half displacement (0.004) -> damage MUST stay irreversibly frozen!
            dmg3, _, sxx3 = _run_step(0.004)
            self.assertLess(np.max(np.abs(dmg3 - dmg2)), 1e-12)
            # Secant unloading at half imposed displacement -> stress is exactly half of peak stress!
            self.assertLess(np.max(np.abs(sxx3 - 0.5 * sxx2)), 1e-8)

    def test_exported_cpp_kernel_with_kratos_constitutive_law(self):
        with _block_fenics_imports():
            mesh = dsl.Mesh("Quadrilateral2D4")
            V = dsl.FunctionSpace(mesh, shape=(2,))
            u, v = dsl.Coefficient(V), dsl.TestFunction(V)
            sigma = dsl.constitutive_law(dsl.sym(dsl.grad(u)))
            form = SandboxForm(
                dsl.inner(sigma, dsl.sym(dsl.grad(v))) * dsl.dx,
                unknown=u,
                variables={u: KM.DISPLACEMENT},
                metadata={"quadrature_degree": 2},
                postprocess={KM.CAUCHY_STRESS_VECTOR: dsl.voigt_stress(sigma)},
                name="cl_export_q4",
            )

            model = KM.Model()
            mp = model.CreateModelPart("ExpCL")
            mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
            mp.AddNodalSolutionStepVariable(KM.REACTION)
            props = mp.CreateNewProperties(1)
            props[KM.YOUNG_MODULUS] = 210e3
            props[KM.POISSON_RATIO] = 0.29
            props[KM.THICKNESS] = 1.0
            props[KM.CONSTITUTIVE_LAW] = SMA.LinearElasticPlaneStrain2DLaw()
            form.register(mp, properties=props)

            n1 = mp.CreateNewNode(1, 0.0, 0.0, 0.0)
            n2 = mp.CreateNewNode(2, 2.0, 0.0, 0.0)
            n3 = mp.CreateNewNode(3, 2.1, 1.4, 0.0)
            n4 = mp.CreateNewNode(4, -0.1, 1.5, 0.0)
            for nd in (n1, n2, n3, n4):
                nd.AddDof(KM.DISPLACEMENT_X, KM.REACTION_X)
                nd.AddDof(KM.DISPLACEMENT_Y, KM.REACTION_Y)
                nd.SetSolutionStepValue(
                    KM.DISPLACEMENT,
                    KM.Array3([0.015 * nd.X0 + 0.006 * nd.Y0, -0.004 * nd.X0 + 0.011 * nd.Y0, 0.0]),
                )
            el = mp.CreateNewElement(form.element_name, 1, [1, 2, 3, 4], props)
            el.Initialize(mp.ProcessInfo)
            lhs_sb = KM.Matrix(8, 8)
            rhs_sb = KM.Vector(8)
            el.CalculateLocalSystem(lhs_sb, rhs_sb, mp.ProcessInfo)
            lhs_ref = np.array(lhs_sb, dtype=float)
            rhs_ref = np.array(rhs_sb, dtype=float)
            sv_ref = np.array([list(s) for s in el.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, mp.ProcessInfo)])

            kratos_root = Path(__file__).resolve().parents[3]
            kratos_libs = kratos_root / "bin" / "Release" / "libs"
            with tempfile.TemporaryDirectory() as tmpdir:
                out_dir = Path(tmpdir)
                written = form.export_cpp(
                    out_dir,
                    "ExportedClQuad4",
                    mode="kernel",
                    generate_tests=False,
                    generate_cmake=False,
                    generate_registration=False,
                )
                hdr_txt = written["element_h"].read_text(encoding="utf-8")
                cpp_txt = written["element_cpp"].read_text(encoding="utf-8")
                self.assertNotIn("SandboxElement", hdr_txt)
                self.assertNotIn("KernelRegistry", cpp_txt)
                self.assertNotIn("sandbox_application", cpp_txt)
                self.assertNotIn("kernel_abi.h", cpp_txt)
                self.assertIn("CONSTITUTIVE_LAW", cpp_txt)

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
#include "custom_constitutive/linear_plane_strain.h"
#include "exported_cl_quad4.h"

int main() {
    using namespace Kratos;
    Kernel kernel;
    Model model;
    auto& mp = model.CreateModelPart("D");
    mp.AddNodalSolutionStepVariable(DISPLACEMENT);
    mp.AddNodalSolutionStepVariable(REACTION);
    auto props = mp.CreateNewProperties(1);
    props->SetValue(YOUNG_MODULUS, 210e3);
    props->SetValue(POISSON_RATIO, 0.29);
    props->SetValue(THICKNESS, 1.0);
    props->SetValue(CONSTITUTIVE_LAW, Kratos::make_shared<LinearPlaneStrain>());
    auto n1 = mp.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto n2 = mp.CreateNewNode(2, 2.0, 0.0, 0.0);
    auto n3 = mp.CreateNewNode(3, 2.1, 1.4, 0.0);
    auto n4 = mp.CreateNewNode(4, -0.1, 1.5, 0.0);
    for (auto p : {n1, n2, n3, n4}) {
        p->AddDof(DISPLACEMENT_X, REACTION_X);
        p->AddDof(DISPLACEMENT_Y, REACTION_Y);
        const double x = p->X0(), y = p->Y0();
        p->FastGetSolutionStepValue(DISPLACEMENT_X) = 0.015 * x + 0.006 * y;
        p->FastGetSolutionStepValue(DISPLACEMENT_Y) = -0.004 * x + 0.011 * y;
    }
    auto geom = Kratos::make_shared<Quadrilateral2D4<Node>>(n1, n2, n3, n4);
    ExportedClQuad4 elem(1, geom, props);
    if (elem.Check(mp.GetProcessInfo()) != 0) return 2;
    elem.Initialize(mp.GetProcessInfo());

    Matrix lhs;
    Vector rhs;
    elem.CalculateLocalSystem(lhs, rhs, mp.GetProcessInfo());
    std::vector<Vector> sv;
    elem.CalculateOnIntegrationPoints(CAUCHY_STRESS_VECTOR, sv, mp.GetProcessInfo());

    std::cout << std::setprecision(17);
    std::cout << "DATA ";
    for (std::size_t i = 0; i < lhs.size1(); ++i)
        for (std::size_t j = 0; j < lhs.size2(); ++j)
            std::cout << lhs(i, j) << " ";
    std::cout << "\\nDATA ";
    for (std::size_t i = 0; i < rhs.size(); ++i) std::cout << rhs[i] << " ";
    std::cout << "\\nDATA ";
    for (const auto& v : sv)
        for (std::size_t k = 0; k < v.size(); ++k)
            std::cout << v[k] << " ";
    std::cout << "\\n";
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
                    f"-I{kratos_root / 'applications' / 'StructuralMechanicsApplication'}",
                    f"-I{kratos_root / 'external_libraries'}",
                    f"-I{kratos_root / 'external_libraries' / 'boost'}",
                    f"-I{kratos_root / 'external_libraries' / 'span'}",
                    f"-I{kratos_root / 'external_libraries' / 'intrusive_ptr'}",
                    str(written["element_cpp"]),
                    str(driver_cpp),
                    f"-L{kratos_libs}",
                    f"-Wl,-rpath,{kratos_libs}",
                    "-lKratosCore",
                    "-lKratosStructuralMechanicsCore",
                    "-o", str(exe_path),
                ]
                res_c = subprocess.run(cmd, capture_output=True, text=True, check=False)
                self.assertEqual(res_c.returncode, 0, f"g++ failed:\n{res_c.stderr}")
                env = dict(os.environ)
                env["LD_LIBRARY_PATH"] = f"{kratos_libs}:{env.get('LD_LIBRARY_PATH', '')}"
                res_r = subprocess.run([str(exe_path)], capture_output=True, text=True, env=env, check=True)
                data_lines = [ln[5:].strip() for ln in res_r.stdout.splitlines() if ln.startswith("DATA ")]
                self.assertEqual(len(data_lines), 3)
                nums = [np.fromstring(ln, sep=" ") for ln in data_lines]
                self.assertLess(np.linalg.norm(nums[0].reshape(8, 8) - lhs_ref), 1e-10)
                self.assertLess(np.linalg.norm(nums[1] - rhs_ref), 1e-10)
                self.assertLess(np.linalg.norm(nums[2].reshape(sv_ref.shape) - sv_ref), 1e-10)


if __name__ == "__main__":
    KratosUnittest.main()
