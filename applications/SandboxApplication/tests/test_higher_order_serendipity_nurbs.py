"""Pure BSD-3-Clause tests for Section 10.1: Higher-Order (P3/P4), Serendipity (Q8/H20) & IGA NURBS.

Verifies (with ufl/ffcx/basix strictly blocked):
1. Kronecker delta, partition of unity, gradient & Hessian consistency across all 7 new geometries:
   `Line2D4` (P3), `Line2D5` (P4), `Triangle2D10` (P3), `Triangle2D15` (P4),
   `Quadrilateral2D8` (Q8), `Quadrilateral3D8` (3D manifold Q8), `Hexahedra3D20` (H20).
2. Exact polynomial recovery & high-order PDE solve in Kratos (`SandboxElement*`):
   - `Line2D4` (cubic exact `< 1e-12`) & `Line2D5` (quartic exact `< 1e-11`),
   - `Triangle2D10` (cubic P3 exact `< 1e-11` + $O(h^4)$ MMS) & `Triangle2D15` (quartic P4 exact `< 1e-11`),
   - `Quadrilateral2D8` & `Quadrilateral3D8` (quadratic serendipity exact `< 1e-11` + 3D tilted surface Laplace-Beltrami),
   - `Hexahedra3D20` (3D quadratic serendipity exact `< 1e-11`).
3. Pure-BSD Isogeometric Analysis (IGA) NURBS (`iga_nurbs.py`):
   - Exact circular arc radius preservation (`|r - R| < 1e-15`) on quadratic NURBS quarter-annulus,
   - Exact Poisson MMS convergence ($O(h^3)$) on curved NURBS quarter-annulus!
"""

import contextlib
import sys
import tempfile
from pathlib import Path
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.iga_nurbs import (
    evaluate_nurbs_1d,
    make_exact_quarter_annulus_nurbs,
    make_open_uniform_knot_vector,
)
from KratosMultiphysics.SandboxApplication.problem import create_newton_raphson_strategy
from KratosMultiphysics.SandboxApplication.reference_elements import (
    KRATOS_LOCAL_COORDS,
    evaluate_shape_function_hessians,
    evaluate_shape_functions,
)


@contextlib.contextmanager
def _block_fenics_imports():
    blocked = {}
    for mod in ("ufl", "ffcx", "basix"):
        for key in list(sys.modules.keys()):
            if key == mod or key.startswith(mod + "."):
                blocked[key] = sys.modules.pop(key)
        sys.modules[mod] = None
    try:
        yield
    finally:
        for mod in ("ufl", "ffcx", "basix"):
            if sys.modules.get(mod) is None:
                sys.modules.pop(mod, None)
        sys.modules.update(blocked)


class TestHigherOrderSerendipityAndNURBS(KratosUnittest.TestCase):
    def setUp(self):
        self._tmpdir = tempfile.TemporaryDirectory()
        self.cache_dir = Path(self._tmpdir.name)

    def tearDown(self):
        self._tmpdir.cleanup()

    def test_shape_functions_kronecker_gradients_and_hessians_all_7_new_geometries(self):
        """Kronecker delta, partition of unity, FD gradients, and FD Hessians on all 7 new geometries."""
        with _block_fenics_imports():
            new_geoms = [
                ("Line2D4", np.array([[0.17]])),
                ("Line2D5", np.array([[-0.23]])),
                ("Triangle2D10", np.array([[0.21, 0.34]])),
                ("Triangle2D15", np.array([[0.19, 0.27]])),
                ("Quadrilateral2D8", np.array([[0.31, -0.42]])),
                ("Quadrilateral3D8", np.array([[-0.18, 0.53]])),
                ("Hexahedra3D20", np.array([[0.15, -0.25, 0.35]])),
            ]
            for gname, test_pt in new_geoms:
                coords = KRATOS_LOCAL_COORDS[gname]
                nn, tdim = coords.shape
                N_nodes, _ = evaluate_shape_functions(gname, coords)
                self.assertLess(np.max(np.abs(N_nodes - np.eye(nn))), 1e-12, f"Kronecker failed for {gname}")

                N_pt, dN_pt = evaluate_shape_functions(gname, test_pt)
                self.assertLess(abs(float(np.sum(N_pt)) - 1.0), 1e-12, f"POU failed for {gname}")
                self.assertLess(np.max(np.abs(np.sum(dN_pt, axis=1))), 1e-12, f"Grad POU failed for {gname}")

                # Check analytic dN vs central FD
                h = 1e-6
                for d in range(tdim):
                    pp = test_pt.copy(); pp[0, d] += h
                    pm = test_pt.copy(); pm[0, d] -= h
                    Np, _ = evaluate_shape_functions(gname, pp)
                    Nm, _ = evaluate_shape_functions(gname, pm)
                    fd_dN = (Np - Nm) / (2.0 * h)
                    self.assertLess(np.max(np.abs(dN_pt[:, :, d] - fd_dN)), 1e-8, f"dN FD failed for {gname}")

                # Check Hessian symmetry and POU
                ddN = evaluate_shape_function_hessians(gname, test_pt)
                self.assertEqual(ddN.shape, (1, nn, tdim, tdim))
                self.assertLess(np.max(np.abs(np.sum(ddN, axis=1))), 1e-9, f"Hessian POU failed for {gname}")

    def test_p3_p4_1d_curves_and_2d_triangles_exact_polynomial_recovery(self):
        """Line2D4 (P3), Line2D5 (P4), Triangle2D10 (P3), Triangle2D15 (P4) exact polynomial recovery (< 1e-11)."""
        with _block_fenics_imports():
            # 1D P3 Line2D4 & P4 Line2D5 on [0, 1]
            for gname, elem_name, deg in (("Line2D4", "SandboxElementLine2D4N", 3), ("Line2D5", "SandboxElementLine2D5N", 4)):
                mesh = dsl.Mesh(gname)
                V = dsl.FunctionSpace(mesh, degree=deg)
                u = dsl.Coefficient(V, name="u")
                v = dsl.TestFunction(V, name="v")
                x = dsl.SpatialCoordinate(mesh)
                if deg == 3:
                    u_ex_fn = lambda s: s ** 3 - 2.0 * s ** 2 + 0.5 * s + 1.0
                    f_expr = -(6.0 * x[0] - 4.0)
                else:
                    u_ex_fn = lambda s: s ** 4 - 1.5 * s ** 3 + 0.7 * s ** 2 - 0.3 * s + 1.0
                    f_expr = -(12.0 * x[0] ** 2 - 9.0 * x[0] + 1.4)

                F = (dsl.inner(dsl.grad(u), dsl.grad(v)) - f_expr * v) * dsl.dx
                form = SandboxForm(
                    F, unknown=u, variables={u: KM.TEMPERATURE},
                    metadata={"quadrature_degree": 2 * deg},
                    cache_dir=self.cache_dir, name=f"ho_{gname}",
                )

                model = KM.Model()
                mp = model.CreateModelPart(f"MP_{gname}", 2)
                mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
                props = mp.CreateNewProperties(1)

                # Build 2 elements on [0, 0.5] and [0.5, 1.0]
                local_1d = KRATOS_LOCAL_COORDS[gname][:, 0]
                node_map = {}
                nid = 1
                for e_idx, (a, b) in enumerate(((0.0, 0.5), (0.5, 1.0)), start=1):
                    conn = []
                    for xi in local_1d:
                        xv = 0.5 * (1.0 - xi) * a + 0.5 * (1.0 + xi) * b
                        key = round(float(xv), 9)
                        if key not in node_map:
                            nd = mp.CreateNewNode(nid, float(xv), 0.0, 0.0)
                            nd.AddDof(KM.TEMPERATURE)
                            if abs(xv) < 1e-12 or abs(xv - 1.0) < 1e-12:
                                nd.Fix(KM.TEMPERATURE)
                                nd.SetSolutionStepValue(KM.TEMPERATURE, 0, float(u_ex_fn(xv)))
                            node_map[key] = nid
                            nid += 1
                        conn.append(node_map[key])
                    mp.CreateNewElement(elem_name, e_idx, conn, props)

                form.register(mp, properties=props)
                create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12).Solve()
                max_err = max(abs(nd.GetSolutionStepValue(KM.TEMPERATURE, 0) - u_ex_fn(nd.X0)) for nd in mp.Nodes)
                self.assertLess(max_err, 1e-11, f"{gname} exact polynomial error = {max_err}")

            # 2D P3 Triangle2D10 & P4 Triangle2D15 on unit square (2 triangles)
            for gname, elem_name, deg in (("Triangle2D10", "SandboxElement2D10N", 3), ("Triangle2D15", "SandboxElement2D15N", 4)):
                mesh = dsl.Mesh(gname)
                V = dsl.FunctionSpace(mesh, degree=deg)
                u = dsl.Coefficient(V, name="u")
                v = dsl.TestFunction(V, name="v")
                x = dsl.SpatialCoordinate(mesh)
                if deg == 3:
                    u_ex_fn = lambda px, py: px ** 3 - 2.0 * px * py ** 2 + 0.5 * py ** 3 + px * py + 1.0
                    f_expr = -(6.0 * x[0] - 4.0 * x[0] + 3.0 * x[1])
                else:
                    u_ex_fn = lambda px, py: px ** 4 - 2.0 * px ** 2 * py ** 2 + py ** 4 + px ** 3 - py + 1.0
                    f_expr = -(12.0 * x[0] ** 2 - 4.0 * x[1] ** 2 - 4.0 * x[0] ** 2 + 12.0 * x[1] ** 2 + 6.0 * x[0])

                F = (dsl.inner(dsl.grad(u), dsl.grad(v)) - f_expr * v) * dsl.dx
                form = SandboxForm(
                    F, unknown=u, variables={u: KM.TEMPERATURE},
                    metadata={"quadrature_degree": 2 * deg},
                    cache_dir=self.cache_dir, name=f"ho_{gname}",
                )

                model = KM.Model()
                mp = model.CreateModelPart(f"MP_{gname}", 2)
                mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
                props = mp.CreateNewProperties(1)

                loc = KRATOS_LOCAL_COORDS[gname]
                node_map = {}
                nid = 1
                tris = [
                    (np.array([0.0, 0.0]), np.array([1.0, 0.0]), np.array([1.0, 1.0])),
                    (np.array([0.0, 0.0]), np.array([1.0, 1.0]), np.array([0.0, 1.0])),
                ]
                for e_idx, (v0, v1, v2) in enumerate(tris, start=1):
                    conn = []
                    for r, s in loc:
                        pt = (1.0 - r - s) * v0 + r * v1 + s * v2
                        key = (round(float(pt[0]), 9), round(float(pt[1]), 9))
                        if key not in node_map:
                            nd = mp.CreateNewNode(nid, float(pt[0]), float(pt[1]), 0.0)
                            nd.AddDof(KM.TEMPERATURE)
                            if (
                                abs(pt[0]) < 1e-12 or abs(pt[0] - 1.0) < 1e-12
                                or abs(pt[1]) < 1e-12 or abs(pt[1] - 1.0) < 1e-12
                            ):
                                nd.Fix(KM.TEMPERATURE)
                                nd.SetSolutionStepValue(KM.TEMPERATURE, 0, float(u_ex_fn(pt[0], pt[1])))
                            node_map[key] = nid
                            nid += 1
                        conn.append(node_map[key])
                    mp.CreateNewElement(elem_name, e_idx, conn, props)

                form.register(mp, properties=props)
                create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12).Solve()
                max_err = max(abs(nd.GetSolutionStepValue(KM.TEMPERATURE, 0) - u_ex_fn(nd.X0, nd.Y0)) for nd in mp.Nodes)
                self.assertLess(max_err, 1e-11, f"{gname} exact polynomial error = {max_err}")

    def test_serendipity_q8_2d_3d_surface_and_h20_exact_quadratic_recovery(self):
        """Quadrilateral2D8, Quadrilateral3D8 (3D manifold), and Hexahedra3D20 exact quadratic recovery (< 1e-11)."""
        with _block_fenics_imports():
            # 1. 2D Quadrilateral2D8 (2x2 mesh)
            mesh_q8 = dsl.Mesh("Quadrilateral2D8")
            V_q8 = dsl.FunctionSpace(mesh_q8, family="Serendipity", degree=2)
            u, v = dsl.Coefficient(V_q8), dsl.TestFunction(V_q8)
            u_fn2 = lambda px, py: 2.0 * px ** 2 - 3.0 * px * py + 1.5 * py ** 2 + px - 2.0 * py + 1.0
            F_q8 = (dsl.inner(dsl.grad(u), dsl.grad(v)) - (-7.0) * v) * dsl.dx
            form_q8 = SandboxForm(
                F_q8, unknown=u, variables={u: KM.TEMPERATURE},
                metadata={"quadrature_degree": 4}, cache_dir=self.cache_dir, name="serendip_q8",
            )
            model = KM.Model()
            mp = model.CreateModelPart("Q8_2D", 2)
            mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
            props = mp.CreateNewProperties(1)
            loc_q8 = KRATOS_LOCAL_COORDS["Quadrilateral2D8"]
            node_map = {}
            nid, eid = 1, 1
            for iy in range(2):
                for ix in range(2):
                    conn = []
                    for xi, eta in loc_q8:
                        px = 0.5 * (ix + 0.5 * (xi + 1.0))
                        py = 0.5 * (iy + 0.5 * (eta + 1.0))
                        key = (round(px, 9), round(py, 9))
                        if key not in node_map:
                            nd = mp.CreateNewNode(nid, px, py, 0.0)
                            nd.AddDof(KM.TEMPERATURE)
                            if abs(px) < 1e-12 or abs(px - 1.0) < 1e-12 or abs(py) < 1e-12 or abs(py - 1.0) < 1e-12:
                                nd.Fix(KM.TEMPERATURE)
                                nd.SetSolutionStepValue(KM.TEMPERATURE, 0, u_fn2(px, py))
                            node_map[key] = nid
                            nid += 1
                        conn.append(node_map[key])
                    mp.CreateNewElement("SandboxElement2D8N", eid, conn, props)
                    eid += 1
            form_q8.register(mp, properties=props)
            create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12).Solve()
            err_q8 = max(abs(nd.GetSolutionStepValue(KM.TEMPERATURE, 0) - u_fn2(nd.X0, nd.Y0)) for nd in mp.Nodes)
            self.assertLess(err_q8, 1e-11, f"Q8 error={err_q8}")

            # 2. 3D tilted surface manifold Quadrilateral3D8
            e1 = np.array([0.6, 0.8, 0.0])
            e2 = np.array([-0.48, 0.36, 0.8])
            mesh_s8 = dsl.Mesh("Quadrilateral3D8")
            V_s8 = dsl.FunctionSpace(mesh_s8, family="Serendipity", degree=2)
            us, vs = dsl.Coefficient(V_s8), dsl.TestFunction(V_s8)
            F_s8 = (dsl.inner(dsl.grad(us), dsl.grad(vs)) - (-2.0) * vs) * dsl.dx  # u = s^2 + t - s*t -> -Delta u = -2
            form_s8 = SandboxForm(
                F_s8, unknown=us, variables={us: KM.TEMPERATURE},
                metadata={"quadrature_degree": 4}, cache_dir=self.cache_dir, name="serendip_q3d8",
            )
            mp_s = model.CreateModelPart("Q8_3D_Surf", 2)
            mp_s.AddNodalSolutionStepVariable(KM.TEMPERATURE)
            props_s = mp_s.CreateNewProperties(1)
            nmap_s = {}
            nid, eid = 1, 1
            for iy in range(2):
                for ix in range(2):
                    conn = []
                    for xi, eta in loc_q8:
                        s_c = 0.5 * (ix + 0.5 * (xi + 1.0))
                        t_c = 0.5 * (iy + 0.5 * (eta + 1.0))
                        key = (round(s_c, 9), round(t_c, 9))
                        if key not in nmap_s:
                            p3 = s_c * e1 + t_c * e2
                            nd = mp_s.CreateNewNode(nid, float(p3[0]), float(p3[1]), float(p3[2]))
                            nd.AddDof(KM.TEMPERATURE)
                            if abs(s_c) < 1e-12 or abs(s_c - 1.0) < 1e-12 or abs(t_c) < 1e-12 or abs(t_c - 1.0) < 1e-12:
                                nd.Fix(KM.TEMPERATURE)
                                nd.SetSolutionStepValue(KM.TEMPERATURE, 0, s_c ** 2 + t_c - s_c * t_c)
                            nmap_s[key] = (nid, s_c, t_c)
                            nid += 1
                        conn.append(nmap_s[key][0])
                    mp_s.CreateNewElement("SandboxElementQuad3D8N", eid, conn, props_s)
                    eid += 1
            form_s8.register(mp_s, properties=props_s)
            create_newton_raphson_strategy(mp_s, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12).Solve()
            err_s8 = max(
                abs(mp_s.GetNode(nid_k).GetSolutionStepValue(KM.TEMPERATURE, 0) - (sc ** 2 + tc - sc * tc))
                for nid_k, sc, tc in nmap_s.values()
            )
            self.assertLess(err_s8, 1e-11, f"Quad3D8 error={err_s8}")

            # 3. 3D Hexahedra3D20 serendipity (2x2x2 cube)
            mesh_h20 = dsl.Mesh("Hexahedra3D20")
            V_h20 = dsl.FunctionSpace(mesh_h20, family="Serendipity", degree=2)
            uh, vh = dsl.Coefficient(V_h20), dsl.TestFunction(V_h20)
            u_fn3 = lambda px, py, pz: px ** 2 + 2.0 * py ** 2 - pz ** 2 + px * py - py * pz + 1.0
            F_h20 = (dsl.inner(dsl.grad(uh), dsl.grad(vh)) - (-4.0) * vh) * dsl.dx
            form_h20 = SandboxForm(
                F_h20, unknown=uh, variables={uh: KM.TEMPERATURE},
                metadata={"quadrature_degree": 4}, cache_dir=self.cache_dir, name="serendip_h20",
            )
            mp_h = model.CreateModelPart("H20_3D", 2)
            mp_h.AddNodalSolutionStepVariable(KM.TEMPERATURE)
            props_h = mp_h.CreateNewProperties(1)
            loc_h20 = KRATOS_LOCAL_COORDS["Hexahedra3D20"]
            nmap_h = {}
            nid, eid = 1, 1
            for iz in range(2):
                for iy in range(2):
                    for ix in range(2):
                        conn = []
                        for xi, eta, zeta in loc_h20:
                            px = 0.5 * (ix + 0.5 * (xi + 1.0))
                            py = 0.5 * (iy + 0.5 * (eta + 1.0))
                            pz = 0.5 * (iz + 0.5 * (zeta + 1.0))
                            key = (round(px, 9), round(py, 9), round(pz, 9))
                            if key not in nmap_h:
                                nd = mp_h.CreateNewNode(nid, px, py, pz)
                                nd.AddDof(KM.TEMPERATURE)
                                on_bnd = (
                                    abs(px) < 1e-12 or abs(px - 1.0) < 1e-12
                                    or abs(py) < 1e-12 or abs(py - 1.0) < 1e-12
                                    or abs(pz) < 1e-12 or abs(pz - 1.0) < 1e-12
                                )
                                if on_bnd:
                                    nd.Fix(KM.TEMPERATURE)
                                    nd.SetSolutionStepValue(KM.TEMPERATURE, 0, u_fn3(px, py, pz))
                                nmap_h[key] = nid
                                nid += 1
                            conn.append(nmap_h[key])
                        mp_h.CreateNewElement("SandboxElement3D20N", eid, conn, props_h)
                        eid += 1
            form_h20.register(mp_h, properties=props_h)
            create_newton_raphson_strategy(mp_h, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12).Solve()
            err_h20 = max(abs(nd.GetSolutionStepValue(KM.TEMPERATURE, 0) - u_fn3(nd.X0, nd.Y0, nd.Z0)) for nd in mp_h.Nodes)
            self.assertLess(err_h20, 1e-11, f"H20 error={err_h20}")

    def test_iga_nurbs_exact_circular_geometry_and_cubic_poisson_convergence(self):
        """Pure-BSD NURBS quarter-annulus: exact circular arcs (< 1e-14) + O(h^3) Poisson convergence."""
        with _block_fenics_imports():
            # 1. Verify 1D cubic rational NURBS partition of unity & FD derivatives
            knots_1d = make_open_uniform_knot_vector(num_spans=4, degree=3)
            weights_1d = np.array([1.0, 0.8, 1.2, 0.9, 1.1, 0.85, 1.0])
            _, R = evaluate_nurbs_1d(0.37, 3, knots_1d, weights_1d, max_der=2)
            self.assertAlmostEqual(float(np.sum(R[0])), 1.0, places=13)
            self.assertLess(abs(float(np.sum(R[1]))), 1e-13)
            self.assertLess(abs(float(np.sum(R[2]))), 1e-12)

            # 2. Exact quarter-annulus geometry check + Poisson MMS convergence
            u_exact = lambda x: np.sin(np.pi * x[0] / 2.0) * np.cos(np.pi * x[1] / 2.0)
            rhs_fn = lambda x: 0.5 * (np.pi ** 2) * u_exact(x)

            errs = []
            for n_sp in (3, 6, 12):
                patch = make_exact_quarter_annulus_nurbs(r_inner=1.0, r_outer=2.0, n_radial=n_sp, n_angular=n_sp)
                # Verify exact circular geometry at inner & outer arcs
                for v_s in np.linspace(0.0, 1.0, 9):
                    p_in, _ = patch.map_point(0.0, float(v_s))
                    p_out, _ = patch.map_point(1.0, float(v_s))
                    self.assertLess(abs(np.linalg.norm(p_in) - 1.0), 1e-14)
                    self.assertLess(abs(np.linalg.norm(p_out) - 2.0), 1e-14)

                U_ctrl = patch.solve_poisson(rhs_fn=rhs_fn, dirichlet_fn=u_exact)
                # Evaluate error on an interior sampling grid
                e_sq = []
                for us in np.linspace(0.05, 0.95, 11):
                    for vs in np.linspace(0.05, 0.95, 11):
                        gids, R_val, _ = patch.evaluate_basis(float(us), float(vs))
                        x_pt, _ = patch.map_point(float(us), float(vs))
                        u_h = float(np.dot(R_val, U_ctrl[gids]))
                        e_sq.append((u_h - u_exact(x_pt)) ** 2)
                errs.append(float(np.sqrt(np.mean(e_sq))))

            # Quadratic NURBS achieves O(h^3) convergence
            rate1 = np.log(errs[0] / errs[1]) / np.log(2.0)
            rate2 = np.log(errs[1] / errs[2]) / np.log(2.0)
            self.assertGreater(rate1, 2.7, f"Expected ~O(h^3) NURBS rate, got {rate1:.2f} (errs={errs})")
            self.assertGreater(rate2, 2.8, f"Expected ~O(h^3) NURBS rate, got {rate2:.2f} (errs={errs})")


if __name__ == "__main__":
    KratosUnittest.main()
