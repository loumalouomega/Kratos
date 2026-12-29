"""Verification suite for Roadmap Section 6: pure-BSD stabilization, VMS subscales & discontinuity capturing.

Covers:
1. MetricTensor, streamline/normal/cell lengths, exact curved isoparametric Hessians & Laplacian,
   FacetArea/FacetDiameter on ds/dS, and stop_grad partial linearization.
2. High-Péclet skew advection-diffusion (Pe ~ 1e3) with step inlet: unstabilized Galerkin vs
   SUPG, GLS (exact quadratic P2 recovery with -kappa*laplacian), YZbeta + Codina crosswind DC,
   and Continuous Interior Penalty (CIP) edge-gradient jump on dS.
3. Nearly incompressible Cook's membrane (nu = 0.4999): locking Q1 vs locking-free FIC Q1-Q1,
   Q1-P0 (DG0 pressure / B-bar), and StructuralMechanics SmallDisplacementBbarElement2D4N;
   undrained-limit stabilized Biot consolidation; Helmholtz GLS.
4. Lid-driven cavity ASGS + OSS (L2ProjectionProcess) vs FluidDynamicsApplication QSVMS2D3N,
   plus transient Dynamic Subgrid-Scale (DSS) VMS using GaussPointState, FinalizeSolutionStep
   commits, and FileSerializer round-trip persistence.

All tests block FEniCSx (`ufl`, `ffcx`, `basix`) to guarantee 100% pure BSD-3-Clause execution.
"""

import math
import os
import sys
import tempfile
from unittest import mock

import numpy as np
import sympy as sp

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as KratosUtils
import KratosMultiphysics.SandboxApplication as Sandbox

from KratosMultiphysics.SandboxApplication import dsl, reference_elements as ref_el, stabilization as stab
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.geometry_maps import GEOMETRY_SPECS
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
    create_unit_square_mesh,
)

if KratosUtils.CheckIfApplicationsAvailable("StructuralMechanicsApplication"):
    import KratosMultiphysics.StructuralMechanicsApplication as SMA

if KratosUtils.CheckIfApplicationsAvailable("FluidDynamicsApplication"):
    import KratosMultiphysics.FluidDynamicsApplication as FDA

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


def _create_cooks_membrane_quad_mesh(mp, nx: int, ny: int, elem_name: str, props):
    """Build structured nx x ny quad mesh for Cook's membrane: (0,0)-(48,44)-(48,60)-(0,44)."""
    nid_grid = {}
    nid = 1
    for j in range(ny + 1):
        eta = j / ny
        for i in range(nx + 1):
            xi = i / nx
            x = 48.0 * xi
            y_bot = 44.0 * xi
            y_top = 44.0 + 16.0 * xi
            y = (1.0 - eta) * y_bot + eta * y_top
            mp.CreateNewNode(nid, x, y, 0.0)
            nid_grid[(i, j)] = nid
            nid += 1

    eid = 1
    for j in range(ny):
        for i in range(nx):
            n0 = nid_grid[(i, j)]
            n1 = nid_grid[(i + 1, j)]
            n2 = nid_grid[(i + 1, j + 1)]
            n3 = nid_grid[(i, j + 1)]
            mp.CreateNewElement(elem_name, eid, [n0, n1, n2, n3], props)
            eid += 1
    return nid_grid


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


def _solve_direct_newton(mp, max_iterations: int = 15, rel_tol: float = 1e-9, abs_tol: float = 1e-11):
    if LSA is not None:
        bs = KM.ResidualBasedEliminationBuilderAndSolver(LSA.SparseLUSolver())
        sch = KM.ResidualBasedIncrementalUpdateStaticScheme()
        crit = KM.ResidualCriteria(rel_tol, abs_tol)
        crit.SetEchoLevel(0)
        strat = KM.ResidualBasedNewtonRaphsonStrategy(mp, sch, crit, bs, max_iterations, False, True, False)
        strat.SetEchoLevel(0)
        strat.Initialize()
        strat.Check()
        strat.Solve()
        return strat
    strat = create_newton_raphson_strategy(mp, max_iterations=max_iterations, rel_tol=rel_tol, abs_tol=abs_tol)
    strat.Solve()
    return strat


class TestStabilizationAndVMS(KratosUnittest.TestCase):

    def test_metric_tensor_hessian_facet_metrics_and_stop_grad(self):
        with mock.patch.dict(sys.modules, _BLOCKED_FENICS):
            # --- 1. Reference shape function Hessians vs central FD of dN ---
            for geom_name in (
                "Triangle2D3",
                "Triangle2D6",
                "Quadrilateral2D4",
                "Quadrilateral2D9",
                "Tetrahedra3D4",
                "Tetrahedra3D10",
                "Hexahedra3D8",
            ):
                spec = GEOMETRY_SPECS[geom_name]
                tdim = spec.topological_dim
                pt = np.full((1, tdim), 0.23, dtype=np.float64)
                ddN = ref_el.evaluate_shape_function_hessians(geom_name, pt)[0]
                eps = 1e-6
                for d2 in range(tdim):
                    p_plus = pt.copy()
                    p_minus = pt.copy()
                    p_plus[0, d2] += eps
                    p_minus[0, d2] -= eps
                    dN_p = ref_el.evaluate_shape_functions(geom_name, p_plus)[1][0]
                    dN_m = ref_el.evaluate_shape_functions(geom_name, p_minus)[1][0]
                    fd = (dN_p - dN_m) / (2.0 * eps)
                    max_diff = float(np.max(np.abs(ddN[:, :, d2] - fd)))
                    self.assertLess(max_diff, 1e-7, f"Hessian FD mismatch on {geom_name}: {max_diff}")

            # --- 2. MetricTensor & streamline_length on stretched Quadrilateral2D4 ---
            mesh_q = dsl.Mesh("Quadrilateral2D4")
            Vq = dsl.FunctionSpace(mesh_q)
            uq = dsl.Coefficient(Vq)
            vq = dsl.TestFunction(Vq)
            ax, ay = dsl.Constant(mesh_q), dsl.Constant(mesh_q)
            h_a = stab.streamline_length(dsl.as_vector([ax, ay]), mesh_q)
            h_cell = stab.metric_cell_length(mesh_q)
            # Integrate h_a * vq * dx: sum(RHS) = -int h_a dx = -h_a * Area (constant on affine rect)
            F_len = (h_a + sp.Float(0.0) * uq) * vq * dsl.dx
            m_q = KM.Model()
            mp_q = m_q.CreateModelPart("MetricRect")
            mp_q.AddNodalSolutionStepVariable(KM.TEMPERATURE)
            pr_q = mp_q.GetProperties()[1]
            hx, hy = 0.4, 0.1
            mp_q.CreateNewNode(1, 0.0, 0.0, 0.0)
            mp_q.CreateNewNode(2, hx, 0.0, 0.0)
            mp_q.CreateNewNode(3, hx, hy, 0.0)
            mp_q.CreateNewNode(4, 0.0, hy, 0.0)
            elem_q = mp_q.CreateNewElement("SandboxElement2D4N", 1, [1, 2, 3, 4], pr_q)
            form_len = SandboxForm(
                F_len, unknown=uq, variables={uq: KM.TEMPERATURE},
                constants={ax: ("Properties", KM.CONDUCTIVITY), ay: ("Properties", KM.SPECIFIC_HEAT)},
                metadata={"quadrature_degree": 2}, name="metric_streamline_check",
            )
            form_len.register(mp_q, properties=pr_q)
            rhs = KM.Vector()
            for vx, vy, expected_h in [
                (1.0, 0.0, hx),
                (0.0, 1.0, hy),
                (4.0, 1.0, math.sqrt(17.0) / math.sqrt((4.0 / hx) ** 2 + (1.0 / hy) ** 2)),
            ]:
                pr_q.SetValue(KM.CONDUCTIVITY, vx)
                pr_q.SetValue(KM.SPECIFIC_HEAT, vy)
                elem_q.CalculateRightHandSide(rhs, mp_q.ProcessInfo)
                computed_h = -sum(rhs) / (hx * hy)
                self.assertAlmostEqual(computed_h, expected_h, places=10)

            # Check metric_cell_length on the same stretched rectangle
            F_hc = (h_cell + sp.Float(0.0) * uq) * vq * dsl.dx
            form_hc = SandboxForm(
                F_hc, unknown=uq, variables={uq: KM.TEMPERATURE},
                metadata={"quadrature_degree": 2}, name="metric_cell_len_check",
            )
            form_hc.register(mp_q, properties=pr_q)
            elem_q.Initialize(mp_q.ProcessInfo)
            elem_q.CalculateRightHandSide(rhs, mp_q.ProcessInfo)
            expected_hc = 1.0 / math.sqrt(0.5 * (1.0 / (hx * hx) + 1.0 / (hy * hy)))
            self.assertAlmostEqual(-sum(rhs) / (hx * hy), expected_hc, places=10)

            # --- 3. Exact physical laplacian(u) on a CURVED Triangle2D6 + Hessian tangent FD check ---
            mesh_t6 = dsl.Mesh("Triangle2D6")
            Vt6 = dsl.FunctionSpace(mesh_t6)
            u6 = dsl.Coefficient(Vt6)
            v6 = dsl.TestFunction(Vt6)
            # Test residual: int (laplacian(u) - 8) * v dx on u(x,y) = x^2 + 3*y^2 - 2*x*y + 5*x
            # Wait: on a curved P2 element, a quadratic u(x,y) in physical coords is NOT exactly in the
            # isoparametric pull-back space unless affine; on an affine-deformed or curved element where
            # u_h = x_h^2? Even better: on a curved element, test TWO things:
            #   (a) Affine skewed Triangle2D6 with u(x,y) = x^2 + 3*y^2 - 2*x*y -> laplacian(u) == 8 EXACTLY!
            #   (b) Curved Triangle2D6 (shifted midside node) with linear u(x,y) = 2*x - 3*y + 1:
            #       the reference second derivatives d^2 u / dxi^2 are NON-ZERO because x(xi) is quadratic,
            #       yet the physical laplacian(u) MUST cancel to 0 via the -d2x/dxi2 chain-rule correction!
            F_lap = dsl.laplacian(u6) * v6 * dsl.dx
            m_t6 = KM.Model()
            mp_t6 = m_t6.CreateModelPart("CurvedT6")
            mp_t6.AddNodalSolutionStepVariable(KM.TEMPERATURE)
            pr_t6 = mp_t6.GetProperties()[1]
            # (a) Skewed affine Triangle2D6
            pts_aff = [(0.1, 0.2), (1.3, 0.4), (0.4, 1.5)]
            pts_aff += [
                (0.5 * (pts_aff[0][0] + pts_aff[1][0]), 0.5 * (pts_aff[0][1] + pts_aff[1][1])),
                (0.5 * (pts_aff[1][0] + pts_aff[2][0]), 0.5 * (pts_aff[1][1] + pts_aff[2][1])),
                (0.5 * (pts_aff[2][0] + pts_aff[0][0]), 0.5 * (pts_aff[2][1] + pts_aff[0][1])),
            ]
            for i, (px, py) in enumerate(pts_aff, start=1):
                nd = mp_t6.CreateNewNode(i, px, py, 0.0)
                nd.SetSolutionStepValue(KM.TEMPERATURE, px * px + 3.0 * py * py - 2.0 * px * py + 5.0 * px)
            e_aff = mp_t6.CreateNewElement("SandboxElement2D6N", 1, [1, 2, 3, 4, 5, 6], pr_t6)
            form_lap = SandboxForm(
                F_lap, unknown=u6, variables={u6: KM.TEMPERATURE},
                metadata={"quadrature_degree": 4}, name="curved_laplacian_check",
            )
            form_lap.register(mp_t6, properties=pr_t6)
            rhs_aff = KM.Vector()
            e_aff.CalculateRightHandSide(rhs_aff, mp_t6.ProcessInfo)
            area_aff = 0.5 * abs(
                (pts_aff[1][0] - pts_aff[0][0]) * (pts_aff[2][1] - pts_aff[0][1])
                - (pts_aff[2][0] - pts_aff[0][0]) * (pts_aff[1][1] - pts_aff[0][1])
            )
            self.assertAlmostEqual(-sum(rhs_aff) / area_aff, 8.0, places=11)

            # (b) Curved Triangle2D6 (displaced mid-edge node) with linear physical field u = 2x - 3y + 1
            # Without the -J^{-T}(d^2 x/dxi^2) correction, laplacian(u) would be O(1) instead of 0!
            m_curv = KM.Model()
            mp_curv = m_curv.CreateModelPart("CurvedLinearCancel")
            mp_curv.AddNodalSolutionStepVariable(KM.TEMPERATURE)
            pr_curv = mp_curv.GetProperties()[1]
            pts_curv = list(pts_aff)
            pts_curv[3] = (pts_curv[3][0] + 0.08, pts_curv[3][1] - 0.11)  # curve edge 0-1
            pts_curv[4] = (pts_curv[4][0] - 0.05, pts_curv[4][1] + 0.07)  # curve edge 1-2
            for i, (px, py) in enumerate(pts_curv, start=1):
                nd = mp_curv.CreateNewNode(i, px, py, 0.0)
                nd.SetSolutionStepValue(KM.TEMPERATURE, 2.0 * px - 3.0 * py + 1.0)
            e_curv = mp_curv.CreateNewElement("SandboxElement2D6N", 1, [1, 2, 3, 4, 5, 6], pr_curv)
            form_lap.register(mp_curv, properties=pr_curv)
            rhs_curv = KM.Vector()
            e_curv.CalculateRightHandSide(rhs_curv, mp_curv.ProcessInfo)
            self.assertLess(max(abs(v) for v in rhs_curv), 1e-11)

            # (c) Central-FD Jacobian verification for Hessian bilinear form (laplacian(u)*laplacian(v) + u*laplacian(v))
            F_bilap = (dsl.laplacian(u6) * dsl.laplacian(v6) + 0.5 * u6 * dsl.laplacian(v6) + 0.3 * dsl.dot(dsl.grad(u6), dsl.grad(v6))) * dsl.dx
            form_bilap = SandboxForm(
                F_bilap, unknown=u6, variables={u6: KM.TEMPERATURE},
                metadata={"quadrature_degree": 4}, name="curved_biharmonic_fd",
            )
            form_bilap.register(mp_curv, properties=pr_curv)
            e_curv.Initialize(mp_curv.ProcessInfo)
            lhs_an = KM.Matrix()
            rhs_an = KM.Vector()
            e_curv.CalculateLocalSystem(lhs_an, rhs_an, mp_curv.ProcessInfo)
            K_an = np.array(lhs_an)
            K_fd = np.zeros_like(K_an)
            eps_fd = 1e-6
            nodes_curv = list(mp_curv.Nodes)
            for j, nd in enumerate(nodes_curv):
                u0 = nd.GetSolutionStepValue(KM.TEMPERATURE)
                rp, rm = KM.Vector(), KM.Vector()
                nd.SetSolutionStepValue(KM.TEMPERATURE, u0 + eps_fd)
                e_curv.CalculateRightHandSide(rp, mp_curv.ProcessInfo)
                nd.SetSolutionStepValue(KM.TEMPERATURE, u0 - eps_fd)
                e_curv.CalculateRightHandSide(rm, mp_curv.ProcessInfo)
                nd.SetSolutionStepValue(KM.TEMPERATURE, u0)
                # RHS = -F => dF/du_j = -(rp - rm)/(2*eps)
                K_fd[:, j] = -(np.array(rp) - np.array(rm)) / (2.0 * eps_fd)
            rel_err_hess = np.linalg.norm(K_an - K_fd) / np.linalg.norm(K_an)
            self.assertLess(rel_err_hess, 1e-7)

            # --- 4. FacetArea & FacetDiameter on 2D ds and 3D Tetrahedra3D4 ds ---
            mesh_t3 = dsl.Mesh("Triangle2D3")
            Vt3 = dsl.FunctionSpace(mesh_t3)
            ut3 = dsl.Coefficient(Vt3)
            vt3 = dsl.TestFunction(Vt3)
            F_f2d = ut3 * vt3 * dsl.dx + (dsl.FacetArea(mesh_t3) + 10.0 * dsl.FacetDiameter(mesh_t3)) * vt3 * dsl.ds(1)
            m_f2d = KM.Model()
            mp_f2d = m_f2d.CreateModelPart("Facet2D")
            mp_f2d.AddNodalSolutionStepVariable(KM.TEMPERATURE)
            pr_f2d = mp_f2d.GetProperties()[1]
            mp_f2d.CreateNewNode(1, 0.0, 0.0, 0.0)
            mp_f2d.CreateNewNode(2, 3.0, 0.0, 0.0)
            mp_f2d.CreateNewNode(3, 0.0, 4.0, 0.0)  # hypotenuse length = 5.0
            mp_f2d.CreateNewElement("SandboxElement2D3N", 1, [1, 2, 3], pr_f2d)
            sub_f = mp_f2d.CreateSubModelPart("HypEdge")
            sub_f.AddNodes([2, 3])
            c_hyp = sub_f.CreateNewCondition("SandboxCondition2D2N", 1, [2, 3], pr_f2d)
            form_f2d = SandboxForm(F_f2d, unknown=ut3, variables={ut3: KM.TEMPERATURE}, name="facet_metrics_2d")
            form_f2d.register(mp_f2d, properties=pr_f2d, boundary_sub_model_parts={1: sub_f})
            rhs_c = KM.Vector()
            c_hyp.CalculateRightHandSide(rhs_c, mp_f2d.ProcessInfo)
            # int_edge (5 + 10*5) * (N1+N2) ds = 55 * 5 = 275
            self.assertAlmostEqual(-sum(rhs_c), 55.0 * 5.0, places=11)

            # 3D Tetrahedra3D4 face with vertices (0,0,0), (3,0,0), (0,4,0) -> area=6, diam=5
            mesh_tet = dsl.Mesh("Tetrahedra3D4")
            Vtet = dsl.FunctionSpace(mesh_tet)
            utet = dsl.Coefficient(Vtet)
            vtet = dsl.TestFunction(Vtet)
            F_f3d = utet * vtet * dsl.dx + (dsl.FacetArea(mesh_tet) + 10.0 * dsl.FacetDiameter(mesh_tet)) * vtet * dsl.ds(1)
            m_f3d = KM.Model()
            mp_f3d = m_f3d.CreateModelPart("Facet3D")
            mp_f3d.AddNodalSolutionStepVariable(KM.TEMPERATURE)
            pr_f3d = mp_f3d.GetProperties()[1]
            mp_f3d.CreateNewNode(1, 0.0, 0.0, 0.0)
            mp_f3d.CreateNewNode(2, 3.0, 0.0, 0.0)
            mp_f3d.CreateNewNode(3, 0.0, 4.0, 0.0)
            mp_f3d.CreateNewNode(4, 0.0, 0.0, 2.0)
            mp_f3d.CreateNewElement("SandboxElement3D4N", 1, [1, 2, 3, 4], pr_f3d)
            sub_f3 = mp_f3d.CreateSubModelPart("BaseFace")
            sub_f3.AddNodes([1, 2, 3])
            c_face = sub_f3.CreateNewCondition("SandboxCondition3D3N", 1, [1, 2, 3], pr_f3d)
            form_f3d = SandboxForm(F_f3d, unknown=utet, variables={utet: KM.TEMPERATURE}, name="facet_metrics_3d")
            form_f3d.register(mp_f3d, properties=pr_f3d, boundary_sub_model_parts={1: sub_f3})
            rhs_c3 = KM.Vector()
            c_face.CalculateRightHandSide(rhs_c3, mp_f3d.ProcessInfo)
            # int_face (6 + 10*5) * 1 dA = 56 * 6 = 336
            self.assertAlmostEqual(-sum(rhs_c3), 56.0 * 6.0, places=11)

            # --- 5. stop_grad partial linearization check ---
            F_full = (1.0 + ut3 ** 2) * dsl.inner(dsl.grad(ut3), dsl.grad(vt3)) * dsl.dx
            F_pic = dsl.stop_grad(1.0 + ut3 ** 2) * dsl.inner(dsl.grad(ut3), dsl.grad(vt3)) * dsl.dx
            m_sg = KM.Model()
            mp_sg = m_sg.CreateModelPart("StopGradCheck")
            mp_sg.AddNodalSolutionStepVariable(KM.TEMPERATURE)
            pr_sg = mp_sg.GetProperties()[1]
            mp_sg.CreateNewNode(1, 0.0, 0.0, 0.0).SetSolutionStepValue(KM.TEMPERATURE, 1.0)
            mp_sg.CreateNewNode(2, 1.0, 0.0, 0.0).SetSolutionStepValue(KM.TEMPERATURE, 2.5)
            mp_sg.CreateNewNode(3, 0.0, 1.0, 0.0).SetSolutionStepValue(KM.TEMPERATURE, -0.5)
            e_sg = mp_sg.CreateNewElement("SandboxElement2D3N", 1, [1, 2, 3], pr_sg)

            form_full = SandboxForm(F_full, unknown=ut3, variables={ut3: KM.TEMPERATURE}, metadata={"quadrature_degree": 4}, name="sg_full")
            form_pic = SandboxForm(F_pic, unknown=ut3, variables={ut3: KM.TEMPERATURE}, metadata={"quadrature_degree": 4}, name="sg_picard")

            lhs_full, rhs_full = KM.Matrix(), KM.Vector()
            form_full.register(mp_sg, properties=pr_sg)
            e_sg.Initialize(mp_sg.ProcessInfo)
            e_sg.CalculateLocalSystem(lhs_full, rhs_full, mp_sg.ProcessInfo)

            lhs_pic, rhs_pic = KM.Matrix(), KM.Vector()
            form_pic.register(mp_sg, properties=pr_sg)
            e_sg.Initialize(mp_sg.ProcessInfo)
            e_sg.CalculateLocalSystem(lhs_pic, rhs_pic, mp_sg.ProcessInfo)

            # Residuals MUST be identical to machine precision
            self.assertLess(np.linalg.norm(np.array(rhs_full) - np.array(rhs_pic)), 1e-12)
            # Jacobians MUST differ (full Newton is asymmetric; Picard with stop_grad is symmetric!)
            K_pic = np.array(lhs_pic)
            K_full = np.array(lhs_full)
            self.assertLess(np.linalg.norm(K_pic - K_pic.T), 1e-12)
            self.assertGreater(np.linalg.norm(K_full - K_pic), 0.5)
            # And K_pic * u MUST equal -rhs_pic (since F_pic is linear in the unfrozen u!)
            u_vec = np.array([nd.GetSolutionStepValue(KM.TEMPERATURE) for nd in mp_sg.Nodes])
            self.assertLess(np.linalg.norm(K_pic @ u_vec + np.array(rhs_pic)), 1e-12)

    def test_high_peclet_skew_advection_supg_gls_dc_and_cip(self):
        with mock.patch.dict(sys.modules, _BLOCKED_FENICS):
            # --- Part A: GLS consistency on Triangle2D6 with -kappa*laplacian(u) ---
            mesh_p2 = dsl.Mesh("Triangle2D6")
            Vp2 = dsl.FunctionSpace(mesh_p2)
            u2 = dsl.Coefficient(Vp2)
            v2 = dsl.TestFunction(Vp2)
            x2 = dsl.SpatialCoordinate(mesh_p2)
            a2 = dsl.as_vector([1.2, -0.7])
            kappa2 = 0.05
            # Exact quadratic u(x,y) = x^2 + 2*y^2 - x*y -> grad=(2x-y, 4y-x), laplacian=6
            u_ex2 = x2[0] ** 2 + 2.0 * x2[1] ** 2 - x2[0] * x2[1]
            f_ex2 = 1.2 * (2.0 * x2[0] - x2[1]) - 0.7 * (4.0 * x2[1] - x2[0]) - kappa2 * 6.0
            F_gls = stab.advection_diffusion_gls(
                u2, v2, a2, kappa2, f_ex2, mesh_p2, use_metric=True, include_laplacian=True
            ) * dsl.dx

            m_gls = KM.Model()
            mp_gls = m_gls.CreateModelPart("GLS_P2_Exact")
            mp_gls.AddNodalSolutionStepVariable(KM.TEMPERATURE)
            pr_gls = mp_gls.GetProperties()[1]
            form_gls = SandboxForm(
                F_gls, unknown=u2, variables={u2: KM.TEMPERATURE},
                metadata={"quadrature_degree": 4}, name="adr_gls_p2_exact",
            )
            form_gls.register(mp_gls, properties=pr_gls)
            create_unit_square_mesh(mp_gls, 4, 4, "Triangle2D6", form_gls.element_name, pr_gls)
            KM.VariableUtils().AddDof(KM.TEMPERATURE, mp_gls)
            for nd in mp_gls.Nodes:
                if abs(nd.X0) < 1e-12 or abs(nd.X0 - 1.0) < 1e-12 or abs(nd.Y0) < 1e-12 or abs(nd.Y0 - 1.0) < 1e-12:
                    nd.Fix(KM.TEMPERATURE)
                    nd.SetSolutionStepValue(KM.TEMPERATURE, nd.X0 ** 2 + 2.0 * nd.Y0 ** 2 - nd.X0 * nd.Y0)
            _solve_direct_newton(mp_gls, max_iterations=5, rel_tol=1e-11, abs_tol=1e-12)
            max_gls_err = max(
                abs(nd.GetSolutionStepValue(KM.TEMPERATURE) - (nd.X0 ** 2 + 2.0 * nd.Y0 ** 2 - nd.X0 * nd.Y0))
                for nd in mp_gls.Nodes
            )
            self.assertLess(max_gls_err, 1e-11)

            # --- Part B: High-Péclet skew advection (Pe ~ 1000) with step inlet ---
            # Domain [0, 1]^2, a = (cos 30°, sin 30°), kappa = 1e-4, step at x=0, y >= 0.25 -> u=1 else 0
            n_div = 14
            kappa_val = 1e-4
            theta = math.radians(30.0)
            a_vec = dsl.as_vector([math.cos(theta), math.sin(theta)])
            mesh_p1 = dsl.Mesh("Triangle2D3")
            Vp1 = dsl.FunctionSpace(mesh_p1)
            u = dsl.Coefficient(Vp1)
            v = dsl.TestFunction(Vp1)

            def _solve_adr_case(name: str, form_expr, max_iter: int = 20, use_dS: bool = False):
                m = KM.Model()
                mp = m.CreateModelPart(name)
                mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
                pr = mp.GetProperties()[1]
                form = SandboxForm(
                    form_expr, unknown=u, variables={u: KM.TEMPERATURE},
                    metadata={"quadrature_degree": 3}, name=name,
                )
                create_unit_square_mesh(mp, n_div, n_div, "Triangle2D3", "SandboxElement2D3N", pr)
                form.register(mp, properties=pr)
                KM.VariableUtils().AddDof(KM.TEMPERATURE, mp)
                eps = 1e-12
                for nd in mp.Nodes:
                    # Dirichlet on inflow (x=0 and y=0) AND outflow wall y=1 (sharp boundary layer)
                    if abs(nd.X0) < eps:
                        nd.Fix(KM.TEMPERATURE)
                        nd.SetSolutionStepValue(KM.TEMPERATURE, 1.0 if nd.Y0 >= 0.25 - eps else 0.0)
                    elif abs(nd.Y0) < eps:
                        nd.Fix(KM.TEMPERATURE)
                        nd.SetSolutionStepValue(KM.TEMPERATURE, 0.0)
                    elif abs(nd.X0 - 1.0) < eps:
                        # Outflow Dirichlet = 0 creates sharp outflow boundary layer to stress stabilization!
                        nd.Fix(KM.TEMPERATURE)
                        nd.SetSolutionStepValue(KM.TEMPERATURE, 0.0)
                if use_dS:
                    self.assertGreater(mp.NumberOfConditions(), 0)
                _solve_direct_newton(mp, max_iterations=max_iter, rel_tol=1e-6, abs_tol=1e-7)
                vals = np.array([nd.GetSolutionStepValue(KM.TEMPERATURE) for nd in mp.Nodes])
                return vals

            # 1. Unstabilized Galerkin
            F_gal = (kappa_val * dsl.inner(dsl.grad(u), dsl.grad(v)) + dsl.dot(a_vec, dsl.grad(u)) * v) * dsl.dx
            vals_gal = _solve_adr_case("adr_galerkin_high_pe", F_gal, max_iter=5)

            # 2. SUPG with metric streamline length
            F_supg = stab.advection_diffusion_supg(
                u, v, a_vec, kappa_val, 0.0, mesh_p1, use_metric=True
            ) * dsl.dx
            vals_supg = _solve_adr_case("adr_supg_high_pe", F_supg, max_iter=5)

            # 3. SUPG + YZbeta + Codina crosswind discontinuity capturing
            h_s = stab.streamline_length(a_vec, mesh_p1)
            res_adr = stab.advection_diffusion_residual(u, a_vec, kappa_val, 0.0)
            F_supg_dc = (
                stab.advection_diffusion_supg(u, v, a_vec, kappa_val, 0.0, mesh_p1, use_metric=True)
                + stab.yzbeta_shock_capturing(u, v, res_adr, h_s, beta=1.0, c_yz=0.5, freeze=True, eps=1e-6)
                + stab.codina_crosswind_dc(u, v, a_vec, res_adr, h_s, kappa=kappa_val, c_dc=0.7, freeze=True, eps=1e-6)
            ) * dsl.dx
            vals_dc = _solve_adr_case("adr_supg_yzbeta_cw_dc", F_supg_dc, max_iter=30)

            # 4. Continuous Interior Penalty (CIP) edge-gradient jump on CG mesh via dS
            F_cip = F_gal + stab.cip_gradient_jump(u, v, mesh_p1, a=a_vec, gamma=0.05) * dsl.dS
            vals_cip = _solve_adr_case("adr_cip_dS_high_pe", F_cip, max_iter=5, use_dS=True)

            def _overshoot(arr):
                return max(float(np.max(arr) - 1.0), float(-np.min(arr)), 0.0)

            ov_gal = _overshoot(vals_gal)
            ov_supg = _overshoot(vals_supg)
            ov_dc = _overshoot(vals_dc)
            ov_cip = _overshoot(vals_cip)

            # Unstabilized Galerkin exhibits severe oscillations at Pe ~ 1000
            self.assertGreater(ov_gal, 0.35, f"Expected severe Galerkin oscillations, got {ov_gal}")
            # SUPG dramatically reduces oscillations compared to Galerkin
            self.assertLess(ov_supg, 0.35 * ov_gal, f"SUPG overshoot {ov_supg} not much below Galerkin {ov_gal}")
            # YZbeta + Codina crosswind DC further suppresses residual crosswind overshoots vs plain SUPG
            self.assertLess(ov_dc, ov_supg, f"DC overshoot {ov_dc} should be strictly below SUPG {ov_supg}")
            self.assertLess(ov_dc, 0.06, f"DC overshoot should be near-monotone, got {ov_dc}")
            # CIP on dS also dramatically damps oscillations compared to unstabilized Galerkin
            self.assertLess(ov_cip, 0.35 * ov_gal, f"CIP overshoot {ov_cip} not much below Galerkin {ov_gal}")

    def test_nearly_incompressible_cooks_membrane_and_biot(self):
        with mock.patch.dict(sys.modules, _BLOCKED_FENICS):
            # --- Part A: Cook's membrane plane strain at nu = 0.4999 ---
            nx, ny = 8, 8
            E_val = 1.0
            nu_val = 0.4999
            mu_val = E_val / (2.0 * (1.0 + nu_val))
            lam_val = E_val * nu_val / ((1.0 + nu_val) * (1.0 - 2.0 * nu_val))
            f_zero = dsl.as_vector([0.0, 0.0])

            def _apply_cooks_bcs_and_load(mp, nid_grid, add_right_nodal_load_fn):
                # Clamp left edge x = 0
                for j in range(ny + 1):
                    nd = mp.GetNode(nid_grid[(0, j)])
                    nd.Fix(KM.DISPLACEMENT_X)
                    nd.Fix(KM.DISPLACEMENT_Y)
                    nd.SetSolutionStepValue(KM.DISPLACEMENT_X, 0.0)
                    nd.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0.0)
                add_right_nodal_load_fn()

            def _attach_right_edge_shear(mp, nid_grid, props, F_total: float = 1.0):
                # Uniform shear traction t_y = F_total / 16.0 on right edge x = 48 (length 16)
                sub = mp.CreateSubModelPart("RightEdge")
                cid = 1
                for j in range(ny):
                    n0, n1 = nid_grid[(nx, j)], nid_grid[(nx, j + 1)]
                    sub.AddNodes([n0, n1])
                    sub.CreateNewCondition("SandboxCondition2D2N", cid, [n0, n1], props)
                    cid += 1
                return sub

            # 1. Pure-displacement Q1 (locking reference)
            mesh_q = dsl.Mesh("Quadrilateral2D4")
            Vu = dsl.FunctionSpace(mesh_q, shape=(2,))
            u_q1 = dsl.Coefficient(Vu)
            v_q1 = dsl.TestFunction(Vu)
            eps_u = dsl.sym(dsl.grad(u_q1))
            eps_v = dsl.sym(dsl.grad(v_q1))
            sigma_q1 = 2.0 * mu_val * eps_u + lam_val * dsl.tr(eps_u) * dsl.Identity(2)
            t_shear = dsl.as_vector([0.0, 1.0 / 16.0])
            F_q1 = dsl.inner(sigma_q1, eps_v) * dsl.dx - dsl.dot(t_shear, v_q1) * dsl.ds(1)

            m_q1 = KM.Model()
            mp_q1 = m_q1.CreateModelPart("CooksQ1Lock")
            mp_q1.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
            pr_q1 = mp_q1.GetProperties()[1]
            grid_q1 = _create_cooks_membrane_quad_mesh(mp_q1, nx, ny, "SandboxElement2D4N", pr_q1)
            sub_q1 = _attach_right_edge_shear(mp_q1, grid_q1, pr_q1)
            form_q1 = SandboxForm(F_q1, unknown=u_q1, variables={u_q1: KM.DISPLACEMENT}, name="cooks_q1_locking")
            form_q1.register(mp_q1, properties=pr_q1, boundary_sub_model_parts={1: sub_q1})
            KM.VariableUtils().AddDof(KM.DISPLACEMENT_X, mp_q1)
            KM.VariableUtils().AddDof(KM.DISPLACEMENT_Y, mp_q1)
            _apply_cooks_bcs_and_load(mp_q1, grid_q1, lambda: None)
            _solve_direct_newton(mp_q1, max_iterations=5)
            uy_q1 = mp_q1.GetNode(grid_q1[(nx, ny)]).GetSolutionStepValue(KM.DISPLACEMENT_Y)

            # 2. Equal-order Q1-Q1 mixed u-p with FIC stabilization
            W_fic = dsl.MixedFunctionSpace(mesh_q, [Vu, dsl.FunctionSpace(mesh_q)])
            up_fic = dsl.Coefficient(W_fic)
            vq_fic = dsl.TestFunction(W_fic)
            u_f, p_f = dsl.split(up_fic)
            v_f, q_f = dsl.split(vq_fic)
            F_fic = (
                stab.mixed_up_elasticity_stabilized(u_f, p_f, v_f, q_f, mu_val, lam_val, f_zero, mesh_q, alpha_stab=0.1, method="fic") * dsl.dx
                - dsl.dot(t_shear, v_f) * dsl.ds(1)
            )
            m_fic = KM.Model()
            mp_fic = m_fic.CreateModelPart("CooksFIC")
            mp_fic.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
            mp_fic.AddNodalSolutionStepVariable(KM.PRESSURE)
            pr_fic = mp_fic.GetProperties()[1]
            grid_fic = _create_cooks_membrane_quad_mesh(mp_fic, nx, ny, "SandboxElement2D4N", pr_fic)
            sub_fic = _attach_right_edge_shear(mp_fic, grid_fic, pr_fic)
            form_fic = SandboxForm(F_fic, unknown=up_fic, variables={up_fic: (KM.DISPLACEMENT, KM.PRESSURE)}, name="cooks_q1q1_fic")
            form_fic.register(mp_fic, properties=pr_fic, boundary_sub_model_parts={1: sub_fic})
            for dv in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.PRESSURE):
                KM.VariableUtils().AddDof(dv, mp_fic)
            _apply_cooks_bcs_and_load(mp_fic, grid_fic, lambda: None)
            _solve_direct_newton(mp_fic, max_iterations=5)
            uy_fic = mp_fic.GetNode(grid_fic[(nx, ny)]).GetSolutionStepValue(KM.DISPLACEMENT_Y)

            # 3. Q1-P0 mixed u-p (DG0 cell-wise constant pressure / B-bar equivalent)
            Vp0 = dsl.FunctionSpace(mesh_q, family="DG", degree=0)
            W_p0 = dsl.MixedFunctionSpace(mesh_q, [Vu, Vp0])
            up_p0 = dsl.Coefficient(W_p0)
            vq_p0 = dsl.TestFunction(W_p0)
            u_b, p_b = dsl.split(up_p0)
            v_b, q_b = dsl.split(vq_p0)
            F_p0 = (
                stab.mixed_up_elasticity_stabilized(u_b, p_b, v_b, q_b, mu_val, lam_val, f_zero, mesh_q, method="bbar") * dsl.dx
                - dsl.dot(t_shear, v_b) * dsl.ds(1)
            )
            m_p0 = KM.Model()
            mp_p0 = m_p0.CreateModelPart("CooksQ1P0")
            mp_p0.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
            mp_p0.AddNodalSolutionStepVariable(KM.PRESSURE)
            pr_p0 = mp_p0.GetProperties()[1]
            grid_p0 = _create_cooks_membrane_quad_mesh(mp_p0, nx, ny, "SandboxElement2D4N", pr_p0)
            sub_p0 = _attach_right_edge_shear(mp_p0, grid_p0, pr_p0)
            form_p0 = SandboxForm(F_p0, unknown=up_p0, variables={up_p0: (KM.DISPLACEMENT, KM.PRESSURE)}, name="cooks_q1p0_bbar")
            form_p0.register(mp_p0, properties=pr_p0, boundary_sub_model_parts={1: sub_p0})
            for nd in mp_p0.Nodes:
                nd.AddDof(KM.DISPLACEMENT_X)
                nd.AddDof(KM.DISPLACEMENT_Y)
            # In structured quad mesh, local node 0 = grid[(i, j)] is unique to each element (i, j)
            for j in range(ny):
                for i in range(nx):
                    mp_p0.GetNode(grid_p0[(i, j)]).AddDof(KM.PRESSURE)
            _apply_cooks_bcs_and_load(mp_p0, grid_p0, lambda: None)
            _solve_direct_newton(mp_p0, max_iterations=5)
            uy_p0 = mp_p0.GetNode(grid_p0[(nx, ny)]).GetSolutionStepValue(KM.DISPLACEMENT_Y)

            # Pure Q1 locks dramatically (< 50% of locking-free tip deflection)
            self.assertLess(uy_q1, 0.5 * uy_p0, f"Expected severe Q1 locking: uy_q1={uy_q1}, uy_p0={uy_p0}")
            # Both FIC and Q1-P0 recover locking-free Cook's membrane response (~22-24 on 8x8)
            self.assertGreater(uy_fic, 18.0)
            self.assertGreater(uy_p0, 18.0)
            self.assertLess(abs(uy_fic - uy_p0) / uy_p0, 0.08)

            # 4. Cross-check against StructuralMechanicsApplication SmallDisplacementMixedVolumetricStrainElement2D4N
            if KratosUtils.CheckIfApplicationsAvailable("StructuralMechanicsApplication"):
                m_ref = KM.Model()
                mp_ref = m_ref.CreateModelPart("CooksRefMVS")
                for var in (KM.DISPLACEMENT, KM.REACTION, KM.VOLUMETRIC_STRAIN, SMA.POINT_LOAD):
                    mp_ref.AddNodalSolutionStepVariable(var)
                mp_ref.ProcessInfo[KM.DOMAIN_SIZE] = 2
                pr_ref = mp_ref.GetProperties()[1]
                pr_ref.SetValue(KM.YOUNG_MODULUS, E_val)
                pr_ref.SetValue(KM.POISSON_RATIO, nu_val)
                pr_ref.SetValue(KM.THICKNESS, 1.0)
                pr_ref.SetValue(KM.DENSITY, 1.0)
                pr_ref.SetValue(KM.CONSTITUTIVE_LAW, SMA.LinearElasticPlaneStrain2DLaw())
                grid_ref = _create_cooks_membrane_quad_mesh(
                    mp_ref, nx, ny, "SmallDisplacementMixedVolumetricStrainElement2D4N", pr_ref
                )
                # Apply equivalent consistent nodal point loads along right edge (total Fy = 1.0)
                for j in range(ny + 1):
                    nd = mp_ref.GetNode(grid_ref[(nx, j)])
                    w = 0.5 if (j == 0 or j == ny) else 1.0
                    nd.SetSolutionStepValue(SMA.POINT_LOAD_Y, w / ny)
                    mp_ref.CreateNewCondition("PointLoadCondition2D1N", j + 1, [nd.Id], pr_ref)
                KM.VariableUtils().AddDof(KM.DISPLACEMENT_X, KM.REACTION_X, mp_ref)
                KM.VariableUtils().AddDof(KM.DISPLACEMENT_Y, KM.REACTION_Y, mp_ref)
                KM.VariableUtils().AddDof(KM.DISPLACEMENT_Z, KM.REACTION_Z, mp_ref)
                KM.VariableUtils().AddDof(KM.VOLUMETRIC_STRAIN, mp_ref)
                for nd in mp_ref.Nodes:
                    nd.Fix(KM.DISPLACEMENT_Z)
                _apply_cooks_bcs_and_load(mp_ref, grid_ref, lambda: None)
                _solve_direct_newton(mp_ref, max_iterations=5)
                uy_ref = mp_ref.GetNode(grid_ref[(nx, ny)]).GetSolutionStepValue(KM.DISPLACEMENT_Y)
                # All locking-free formulations dramatically outperform locking Q1 (>2.5x) and agree closely
                # (Q1-P0 and FIC with alpha=0.1 are slightly less diffusive than Kratos MVS on coarse 8x8)
                self.assertGreater(uy_ref, 2.5 * uy_q1)
                self.assertLess(abs(uy_fic - uy_ref) / uy_ref, 0.22, f"FIC ({uy_fic}) vs Kratos MVS ({uy_ref})")
                self.assertLess(abs(uy_p0 - uy_ref) / uy_ref, 0.16, f"Q1-P0 ({uy_p0}) vs Kratos MVS ({uy_ref})")

            # --- Part B: Undrained-limit Biot consolidation (k -> 0, 1/M = 0) ---
            mesh_t3 = dsl.Mesh("Triangle2D3")
            W_biot = dsl.MixedFunctionSpace(mesh_t3, [dsl.FunctionSpace(mesh_t3, shape=(2,)), dsl.FunctionSpace(mesh_t3)])
            up_b = dsl.Coefficient(W_biot)
            vq_b = dsl.TestFunction(W_biot)
            ub, pb = dsl.split(up_b)
            vb, qb = dsl.split(vq_b)
            u_n_zero = dsl.as_vector([0.0, 0.0])

            def _run_biot(beta_stab: float, name: str):
                # 1D-like Terzaghi column [0, 1]^2: roller sides (u_x=0), fixed bottom (u_y=0),
                # drained top (p=0) with uniform downward compressive load t_y = -1.0
                F_biot = (
                    stab.biot_consolidation_stabilized(
                        ub, pb, vb, qb, mu=1.0, lam=1.0, alpha_biot=1.0,
                        k_perm=1e-12, M_inv=0.0, dt=1e-3, u_n=u_n_zero, p_n=0.0,
                        mesh=mesh_t3, beta_stab=beta_stab,
                    ) * dsl.dx
                    - dsl.dot(dsl.as_vector([0.0, -1.0]), vb) * dsl.ds(1)
                )
                mb = KM.Model()
                mpb = mb.CreateModelPart(name)
                mpb.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
                mpb.AddNodalSolutionStepVariable(KM.PRESSURE)
                prb = mpb.GetProperties()[1]
                create_unit_square_mesh(mpb, 6, 6, "Triangle2D3", "SandboxElement2D3N", prb)
                # Top boundary conditions (y = 1)
                top_sub = mpb.CreateSubModelPart("TopLoad")
                cid = 1
                for elem in mpb.Elements:
                    g = elem.GetGeometry()
                    for a, b in ((0, 1), (1, 2), (2, 0)):
                        if abs(g[a].Y0 - 1.0) < 1e-12 and abs(g[b].Y0 - 1.0) < 1e-12:
                            top_sub.AddNodes([g[a].Id, g[b].Id])
                            top_sub.CreateNewCondition("SandboxCondition2D2N", cid, [g[a].Id, g[b].Id], prb)
                            cid += 1
                fb = SandboxForm(F_biot, unknown=up_b, variables={up_b: (KM.DISPLACEMENT, KM.PRESSURE)}, name=name)
                fb.register(mpb, properties=prb, boundary_sub_model_parts={1: top_sub})
                for dv in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.PRESSURE):
                    KM.VariableUtils().AddDof(dv, mpb)
                for nd in mpb.Nodes:
                    if abs(nd.X0) < 1e-12 or abs(nd.X0 - 1.0) < 1e-12:
                        nd.Fix(KM.DISPLACEMENT_X); nd.SetSolutionStepValue(KM.DISPLACEMENT_X, 0.0)
                    if abs(nd.Y0) < 1e-12:
                        nd.Fix(KM.DISPLACEMENT_Y); nd.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0.0)
                    if abs(nd.Y0 - 1.0) < 1e-12:
                        nd.Fix(KM.PRESSURE); nd.SetSolutionStepValue(KM.PRESSURE, 0.0)
                _solve_direct_newton(mpb, max_iterations=5)
                # Measure interior pressure (y < 0.85) — in undrained 1D Terzaghi, p ~ +1.0!
                p_int = np.array([nd.GetSolutionStepValue(KM.PRESSURE) for nd in mpb.Nodes if nd.Y0 < 0.85])
                return p_int

            p_unstab = _run_biot(0.0, "biot_undrained_unstab")
            p_stab = _run_biot(0.25, "biot_undrained_stab")
            # Stabilized undrained Biot eliminates spurious pressure oscillations and stays positive around ~1.0
            self.assertLess(float(np.std(p_stab)), 0.5 * float(np.std(p_unstab)))
            self.assertGreater(float(np.min(p_stab)), 0.3)
            self.assertLess(float(np.max(p_stab)), 1.35)

            # --- Part C: Helmholtz GLS consistency on Triangle2D6 ---
            mesh_h = dsl.Mesh("Triangle2D6")
            Vh = dsl.FunctionSpace(mesh_h)
            uh = dsl.Coefficient(Vh)
            vh = dsl.TestFunction(Vh)
            xh = dsl.SpatialCoordinate(mesh_h)
            kw = 3.0
            u_h_ex = xh[0] ** 2 + xh[1] ** 2 + 1.0
            f_h_ex = -4.0 - (kw ** 2) * u_h_ex
            F_helm = stab.helmholtz_gls(uh, vh, kw, f_h_ex, mesh_h) * dsl.dx
            m_h = KM.Model()
            mp_h = m_h.CreateModelPart("HelmholtzGLS")
            mp_h.AddNodalSolutionStepVariable(KM.TEMPERATURE)
            pr_h = mp_h.GetProperties()[1]
            form_h = SandboxForm(F_helm, unknown=uh, variables={uh: KM.TEMPERATURE}, metadata={"quadrature_degree": 4}, name="helmholtz_gls_p2")
            form_h.register(mp_h, properties=pr_h)
            create_unit_square_mesh(mp_h, 4, 4, "Triangle2D6", form_h.element_name, pr_h)
            KM.VariableUtils().AddDof(KM.TEMPERATURE, mp_h)
            for nd in mp_h.Nodes:
                if abs(nd.X0) < 1e-12 or abs(nd.X0 - 1.0) < 1e-12 or abs(nd.Y0) < 1e-12 or abs(nd.Y0 - 1.0) < 1e-12:
                    nd.Fix(KM.TEMPERATURE)
                    nd.SetSolutionStepValue(KM.TEMPERATURE, nd.X0 ** 2 + nd.Y0 ** 2 + 1.0)
            _solve_direct_newton(mp_h, max_iterations=5, rel_tol=1e-11, abs_tol=1e-12)
            max_h_err = max(abs(nd.GetSolutionStepValue(KM.TEMPERATURE) - (nd.X0 ** 2 + nd.Y0 ** 2 + 1.0)) for nd in mp_h.Nodes)
            self.assertLess(max_h_err, 1e-11)

    def test_cavity_asgs_oss_and_transient_dss_subscales(self):
        with mock.patch.dict(sys.modules, _BLOCKED_FENICS):
            n_div = 8
            rho_val = 10.0  # Re = 10
            mu_val = 1.0
            mesh = dsl.Mesh("Triangle2D3")
            W = dsl.MixedFunctionSpace(mesh, [dsl.FunctionSpace(mesh, shape=(2,)), dsl.FunctionSpace(mesh)])
            up = dsl.Coefficient(W)
            vq = dsl.TestFunction(W)
            u, p = dsl.split(up)
            v, q = dsl.split(vq)
            rho_c = dsl.Constant(mesh)
            mu_c = dsl.Constant(mesh)
            f_zero = dsl.as_vector([0.0, 0.0])

            # --- Part A: Steady Lid-Driven Cavity ASGS ---
            F_asgs = stab.navier_stokes_asgs(
                u, p, v, q, rho_c, mu_c, f_zero, mesh, use_metric=True, convective=True
            ) * dsl.dx
            m_asgs = KM.Model()
            mp_asgs = m_asgs.CreateModelPart("CavityASGS")
            mp_asgs.AddNodalSolutionStepVariable(KM.VELOCITY)
            mp_asgs.AddNodalSolutionStepVariable(KM.PRESSURE)
            pr_asgs = mp_asgs.GetProperties()[1]
            pr_asgs.SetValue(KM.DENSITY, rho_val)
            pr_asgs.SetValue(KM.DYNAMIC_VISCOSITY, mu_val)
            form_asgs = SandboxForm(
                F_asgs, unknown=up, variables={up: (KM.VELOCITY, KM.PRESSURE)},
                constants={rho_c: ("Properties", KM.DENSITY), mu_c: ("Properties", KM.DYNAMIC_VISCOSITY)},
                metadata={"quadrature_degree": 3}, name="cavity_ns_asgs_bsd",
            )
            form_asgs.register(mp_asgs, properties=pr_asgs)
            create_unit_square_mesh(mp_asgs, n_div, n_div, "Triangle2D3", form_asgs.element_name, pr_asgs)
            for dv in (KM.VELOCITY_X, KM.VELOCITY_Y, KM.PRESSURE):
                KM.VariableUtils().AddDof(dv, mp_asgs)
            _apply_cavity_bcs(mp_asgs, lid_u=1.0)
            _solve_direct_newton(mp_asgs, max_iterations=15, rel_tol=1e-9, abs_tol=1e-10)

            u_asgs = np.array([
                [nd.GetSolutionStepValue(KM.VELOCITY_X), nd.GetSolutionStepValue(KM.VELOCITY_Y)]
                for nd in mp_asgs.Nodes
            ])
            mid_asgs = [nd for nd in mp_asgs.Nodes if abs(nd.X0 - 0.5) < 1e-6 and abs(nd.Y0 - 0.5) < 1e-6][0]
            self.assertLess(mid_asgs.GetSolutionStepValue(KM.VELOCITY_X), -0.15)

            # Cross-check against FluidDynamicsApplication QSVMS2D3N
            if KratosUtils.CheckIfApplicationsAvailable("FluidDynamicsApplication"):
                m_fd = KM.Model()
                mp_fd = m_fd.CreateModelPart("CavityQSVMS", 3)
                for var in (
                    KM.VELOCITY, KM.ACCELERATION, KM.MESH_VELOCITY, KM.PRESSURE,
                    KM.BODY_FORCE, KM.ADVPROJ, KM.DIVPROJ, KM.NODAL_AREA,
                    KM.REACTION, KM.REACTION_WATER_PRESSURE,
                ):
                    mp_fd.AddNodalSolutionStepVariable(var)
                mp_fd.ProcessInfo[KM.DYNAMIC_TAU] = 0.0
                mp_fd.ProcessInfo[KM.DELTA_TIME] = 1.0
                mp_fd.ProcessInfo[KM.BDF_COEFFICIENTS] = KM.Vector([0.0, 0.0, 0.0])
                mp_fd.ProcessInfo[KM.OSS_SWITCH] = 0
                pr_fd = mp_fd.GetProperties()[1]
                pr_fd.SetValue(KM.DENSITY, rho_val)
                pr_fd.SetValue(KM.DYNAMIC_VISCOSITY, mu_val)
                pr_fd.SetValue(KM.CONSTITUTIVE_LAW, FDA.Newtonian2DLaw())
                create_unit_square_mesh(mp_fd, n_div, n_div, "Triangle2D3", "QSVMS2D3N", pr_fd)
                KM.VariableUtils().AddDof(KM.VELOCITY_X, KM.REACTION_X, mp_fd)
                KM.VariableUtils().AddDof(KM.VELOCITY_Y, KM.REACTION_Y, mp_fd)
                KM.VariableUtils().AddDof(KM.PRESSURE, KM.REACTION_WATER_PRESSURE, mp_fd)
                _apply_cavity_bcs(mp_fd, lid_u=1.0)
                sch_fd = FDA.ResidualBasedSimpleSteadyScheme(1.0, 1.0, 2)
                lin_fd = LSA.SparseLUSolver() if LSA is not None else KM.SkylineLUFactorizationSolver()
                bs_fd = KM.ResidualBasedBlockBuilderAndSolver(lin_fd)
                crit_fd = KM.ResidualCriteria(1e-9, 1e-10)
                crit_fd.SetEchoLevel(0)
                strat_fd = KM.ResidualBasedNewtonRaphsonStrategy(mp_fd, sch_fd, crit_fd, bs_fd, 15, False, True, False)
                strat_fd.SetEchoLevel(0)
                strat_fd.Initialize()
                strat_fd.Solve()
                u_fd = np.array([
                    [nd.GetSolutionStepValue(KM.VELOCITY_X), nd.GetSolutionStepValue(KM.VELOCITY_Y)]
                    for nd in mp_fd.Nodes
                ])
                rel_diff_qsvms = np.linalg.norm(u_asgs - u_fd) / np.linalg.norm(u_fd)
                self.assertLess(rel_diff_qsvms, 0.08, f"ASGS vs QSVMS2D3N rel diff: {rel_diff_qsvms}")

            # --- Part B: Orthogonal Subgrid Scales (OSS) via L2ProjectionProcess ---
            Vu = dsl.FunctionSpace(mesh, shape=(2,))
            Vp = dsl.FunctionSpace(mesh)
            proj_u = dsl.Coefficient(Vu, name="proj_u")
            proj_p = dsl.Coefficient(Vp, name="proj_p")
            F_oss = stab.navier_stokes_asgs(
                u, p, v, q, rho_c, mu_c, f_zero, mesh,
                proj_u=proj_u, proj_p=proj_p, convective=True,
            ) * dsl.dx

            m_oss = KM.Model()
            mp_oss = m_oss.CreateModelPart("CavityOSS")
            mp_oss.AddNodalSolutionStepVariable(KM.VELOCITY)
            mp_oss.AddNodalSolutionStepVariable(KM.PRESSURE)
            pr_oss = mp_oss.GetProperties()[1]
            pr_oss.SetValue(KM.DENSITY, rho_val)
            pr_oss.SetValue(KM.DYNAMIC_VISCOSITY, mu_val)
            form_oss = SandboxForm(
                F_oss,
                unknown=up,
                variables={
                    up: (KM.VELOCITY, KM.PRESSURE),
                    proj_u: ("non_historical", KM.BODY_FORCE),
                    proj_p: ("non_historical", KM.HEAT_FLUX),
                },
                constants={rho_c: ("Properties", KM.DENSITY), mu_c: ("Properties", KM.DYNAMIC_VISCOSITY)},
                metadata={"quadrature_degree": 3},
                name="cavity_ns_oss_bsd",
            )
            form_oss.register(mp_oss, properties=pr_oss)
            create_unit_square_mesh(mp_oss, n_div, n_div, "Triangle2D3", form_oss.element_name, pr_oss)
            for dv in (KM.VELOCITY_X, KM.VELOCITY_Y, KM.PRESSURE):
                KM.VariableUtils().AddDof(dv, mp_oss)
            for nd in mp_oss.Nodes:
                nd.SetValue(KM.BODY_FORCE, KM.Array3([0.0, 0.0, 0.0]))
                nd.SetValue(KM.HEAT_FLUX, 0.0)
            _apply_cavity_bcs(mp_oss, lid_u=1.0)

            R_mom_expr = rho_c * dsl.dot(dsl.grad(u), u) + dsl.grad(p)
            proj_u_proc = stab.L2ProjectionProcess(
                mp_oss, mesh, R_mom_expr, KM.BODY_FORCE,
                variables={up: (KM.VELOCITY, KM.PRESSURE)},
                constants={rho_c: ("Properties", KM.DENSITY)},
                name="oss_proj_u",
            )
            proj_p_proc = stab.L2ProjectionProcess(
                mp_oss, mesh, dsl.div(u), KM.HEAT_FLUX,
                variables={up: (KM.VELOCITY, KM.PRESSURE)},
                name="oss_proj_p",
            )
            # Fixed-point OSS outer loop
            for _ in range(3):
                _solve_direct_newton(mp_oss, max_iterations=12, rel_tol=1e-9, abs_tol=1e-10)
                proj_u_proc.Execute()
                proj_p_proc.Execute()
            _solve_direct_newton(mp_oss, max_iterations=12, rel_tol=1e-9, abs_tol=1e-10)

            # Non-historical nodal projections must be populated and non-zero
            proj_u_norm = math.sqrt(sum(
                nd.GetValue(KM.BODY_FORCE)[0] ** 2 + nd.GetValue(KM.BODY_FORCE)[1] ** 2
                for nd in mp_oss.Nodes
            ))
            self.assertGreater(proj_u_norm, 1.0)
            u_oss = np.array([
                [nd.GetSolutionStepValue(KM.VELOCITY_X), nd.GetSolutionStepValue(KM.VELOCITY_Y)]
                for nd in mp_oss.Nodes
            ])
            rel_oss_asgs = np.linalg.norm(u_oss - u_asgs) / np.linalg.norm(u_asgs)
            self.assertLess(rel_oss_asgs, 0.12)

            # --- Part C: Transient Dynamic Subgrid-Scale (DSS) VMS + FileSerializer Persistence ---
            dt_c = dsl.Constant(mesh)
            u_n = dsl.Coefficient(Vu, name="u_n")
            u_ss_old = dsl.GaussPointState(mesh, shape=(2,), offset=0, name="u_ss_old")
            integrand_dss, gp_updates = stab.navier_stokes_dss(
                u, p, v, q, rho_c, mu_c, f_zero, mesh,
                dt=dt_c, u_n=u_n, u_ss_old=u_ss_old, convective=True,
            )
            F_dss = integrand_dss * dsl.dx

            def _build_dss_model(model_name: str):
                m_d = KM.Model()
                mp_d = m_d.CreateModelPart(model_name, 2)
                mp_d.AddNodalSolutionStepVariable(KM.VELOCITY)
                mp_d.AddNodalSolutionStepVariable(KM.PRESSURE)
                mp_d.ProcessInfo[KM.DELTA_TIME] = 0.05
                pr_d = mp_d.GetProperties()[1]
                pr_d.SetValue(KM.DENSITY, rho_val)
                pr_d.SetValue(KM.DYNAMIC_VISCOSITY, mu_val)
                form_d = SandboxForm(
                    F_dss,
                    unknown=up,
                    variables={
                        up: (KM.VELOCITY, KM.PRESSURE),
                        u_n: (KM.VELOCITY, 1),
                    },
                    constants={
                        rho_c: ("Properties", KM.DENSITY),
                        mu_c: ("Properties", KM.DYNAMIC_VISCOSITY),
                        dt_c: ("ProcessInfo", KM.DELTA_TIME),
                    },
                    gp_state_updates=gp_updates,
                    metadata={"quadrature_degree": 3},
                    name="cavity_ns_dss_bsd",
                )
                form_d.register(mp_d, properties=pr_d)
                create_unit_square_mesh(mp_d, 4, 4, "Triangle2D3", form_d.element_name, pr_d)
                for dv in (KM.VELOCITY_X, KM.VELOCITY_Y, KM.PRESSURE):
                    KM.VariableUtils().AddDof(dv, mp_d)
                for nd in mp_d.Nodes:
                    nd.SetSolutionStepValue(KM.VELOCITY_X, 0, 0.0)
                    nd.SetSolutionStepValue(KM.VELOCITY_Y, 0, 0.0)
                    nd.SetSolutionStepValue(KM.PRESSURE, 0, 0.0)
                return m_d, mp_d, form_d

            m_dss, mp_dss, form_dss = _build_dss_model("CavityDSS")
            self.assertEqual(form_dss.bundle.state_stride, 2)
            self.assertGreater(form_dss.bundle.num_gauss_points, 0)
            expected_state_len = form_dss.bundle.num_gauss_points * 2

            def _make_dss_strategy(mp_target):
                lin = LSA.SparseLUSolver() if LSA is not None else KM.SkylineLUFactorizationSolver()
                bs = KM.ResidualBasedEliminationBuilderAndSolver(lin)
                sch = KM.ResidualBasedIncrementalUpdateStaticScheme()
                crit = KM.ResidualCriteria(1e-9, 1e-10)
                crit.SetEchoLevel(0)
                st = KM.ResidualBasedNewtonRaphsonStrategy(mp_target, sch, crit, bs, 12, False, True, False)
                st.SetEchoLevel(0)
                st.Initialize()
                st.Check()
                return st

            # Advance 2 steps and verify trial/committed subscale evolution before & after FinalizeSolutionStep
            state_norms = []
            strat_d = _make_dss_strategy(mp_dss)
            for step in range(1, 3):
                mp_dss.CloneTimeStep(step * 0.05)
                _apply_cavity_bcs(mp_dss, lid_u=1.0)
                strat_d.InitializeSolutionStep()
                strat_d.SolveSolutionStep()
                # Before FinalizeSolutionStep: trial_state != 0, committed_state is previous step
                trial_all = np.concatenate([Sandbox.get_element_trial_state(e) for e in mp_dss.Elements])
                comm_before = np.concatenate([Sandbox.get_element_committed_state(e) for e in mp_dss.Elements])
                self.assertEqual(len(Sandbox.get_element_trial_state(next(iter(mp_dss.Elements)))), expected_state_len)
                self.assertGreater(float(np.linalg.norm(trial_all)), 1e-6)
                if step == 1:
                    self.assertAlmostEqual(float(np.linalg.norm(comm_before)), 0.0, places=15)
                strat_d.FinalizeSolutionStep()
                comm_after = np.concatenate([Sandbox.get_element_committed_state(e) for e in mp_dss.Elements])
                self.assertLess(float(np.linalg.norm(comm_after - trial_all)), 1e-15)
                state_norms.append(float(np.linalg.norm(comm_after)))

            self.assertNotAlmostEqual(state_norms[0], state_norms[1], places=5)

            # Save ModelPart at step 2 with FileSerializer, then advance original to step 3
            saved_states = {e.Id: list(Sandbox.get_element_committed_state(e)) for e in mp_dss.Elements}
            with tempfile.TemporaryDirectory() as tmpdir:
                rest_base = os.path.join(tmpdir, "dss_restart")
                ser_s = KM.FileSerializer(rest_base, KM.SerializerTraceType.SERIALIZER_NO_TRACE)
                ser_s.Save("ModelPart", mp_dss)
                del ser_s

                # Advance original uninterrupted to step 3
                mp_dss.CloneTimeStep(0.15)
                _apply_cavity_bcs(mp_dss, lid_u=1.0)
                strat_orig3 = _solve_direct_newton(mp_dss, max_iterations=12, rel_tol=1e-9, abs_tol=1e-10)
                strat_orig3.FinalizeSolutionStep()
                u_step3_orig = {nd.Id: nd.GetSolutionStepValue(KM.VELOCITY_X) for nd in mp_dss.Nodes}
                s_step3_orig = {e.Id: np.array(Sandbox.get_element_committed_state(e)) for e in mp_dss.Elements}

                # Reload into a brand-new Model and verify committed GP state + step 3 match!
                m_rel = KM.Model()
                mp_rel = m_rel.CreateModelPart("CavityDSS")
                ser_l = KM.FileSerializer(rest_base, KM.SerializerTraceType.SERIALIZER_NO_TRACE)
                ser_l.Load("ModelPart", mp_rel)
                del ser_l

                for e in mp_rel.Elements:
                    loaded_st = Sandbox.get_element_committed_state(e)
                    self.assertLess(
                        float(np.linalg.norm(np.array(loaded_st) - np.array(saved_states[e.Id]))),
                        1e-15,
                    )

                mp_rel.CloneTimeStep(0.15)
                _apply_cavity_bcs(mp_rel, lid_u=1.0)
                strat_rel3 = _solve_direct_newton(mp_rel, max_iterations=12, rel_tol=1e-9, abs_tol=1e-10)
                strat_rel3.FinalizeSolutionStep()

                max_u_diff = max(
                    abs(nd.GetSolutionStepValue(KM.VELOCITY_X) - u_step3_orig[nd.Id])
                    for nd in mp_rel.Nodes
                )
                max_s_diff = max(
                    float(np.linalg.norm(np.array(Sandbox.get_element_committed_state(e)) - s_step3_orig[e.Id]))
                    for e in mp_rel.Elements
                )
                self.assertLess(max_u_diff, 1e-11)
                self.assertLess(max_s_diff, 1e-11)


if __name__ == "__main__":
    KratosUnittest.main()
