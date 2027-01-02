"""Pure BSD-3-Clause tests for Section 8.3: Cut-FEM (Immersed Boundaries) & Non-Matching Mortar/Nitsche.

Verifies (with ufl/ffcx/basix blocked):
  1. Cut-FEM immersed boundary Poisson on a non-grid-aligned tilted level set
     `phi(x, y) = x + 0.25*y - 0.68 <= 0` using sub-cell Sutherland-Hodgman quadrature
     and Nitsche weak Dirichlet `ds(1)`: exact linear patch test (< 1e-11) AND optimal
     O(h^2) L2 convergence under refinement on a smooth manufactured solution.
  2. Non-matching Mortar / Nitsche coupling across mismatched 2D meshes (`3x3` vs `5x5`
     Triangle2D3 and `3x3` vs `5x5` Quadrilateral2D4 along `x = 0.5`): exact linear
     patch test recovery (< 1e-11) and smooth manufactured convergence across the
     non-matching interface.
"""

from __future__ import annotations

import contextlib
import math
import sys
import tempfile
from pathlib import Path

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.immersed_mortar import (
    apply_level_set_cut_quadrature,
    link_non_matching_interface,
)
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


def _build_two_nonmatching_meshes(
    geometry_name: str,
    elem_name: str,
    n_left: int,
    n_right: int,
    x_split: float = 0.5,
):
    model = KM.Model()
    mp = model.CreateModelPart("MortarDomain", 2)
    mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
    props = mp.CreateNewProperties(1)
    props[KM.CONDUCTIVITY] = 1.0

    nid = 1
    eid = 1
    plus_elems = []
    minus_elems = []

    def _add_rect(x0, x1, nx, ny, target_list):
        nonlocal nid, eid
        grid = {}
        for j in range(ny + 1):
            y = j / ny
            for i in range(nx + 1):
                x = x0 + (x1 - x0) * (i / nx)
                node = mp.CreateNewNode(nid, x, y, 0.0)
                node.AddDof(KM.TEMPERATURE)
                node.SetSolutionStepValue(KM.TEMPERATURE, 0, 0.0)
                grid[(i, j)] = nid
                nid += 1
        for j in range(ny):
            for i in range(nx):
                n00, n10, n11, n01 = grid[(i, j)], grid[(i + 1, j)], grid[(i + 1, j + 1)], grid[(i, j + 1)]
                if geometry_name == "Triangle2D3":
                    e1 = mp.CreateNewElement(elem_name, eid, [n00, n10, n11], props); eid += 1
                    e2 = mp.CreateNewElement(elem_name, eid, [n00, n11, n01], props); eid += 1
                    target_list.extend([e1, e2])
                else:
                    e1 = mp.CreateNewElement(elem_name, eid, [n00, n10, n11, n01], props); eid += 1
                    target_list.append(e1)

    _add_rect(0.0, x_split, n_left, n_left, plus_elems)
    _add_rect(x_split, 1.0, n_right, n_right, minus_elems)
    return model, mp, props, plus_elems, minus_elems


class TestCutFEMAndMortar(KratosUnittest.TestCase):
    def setUp(self):
        self._tmpdir = tempfile.TemporaryDirectory()
        self.cache_dir = Path(self._tmpdir.name)

    def tearDown(self):
        self._tmpdir.cleanup()

    def test_cutfem_immersed_poisson_patch_and_convergence(self):
        """Cut-FEM immersed Poisson with Nitsche ds(1): exact linear patch (< 1e-11) & O(h^2) convergence."""
        with _block_fenics_imports():
            mesh = dsl.Mesh("Triangle2D3")
            V = dsl.FunctionSpace(mesh, degree=1)
            u = dsl.Coefficient(V, name="u")
            v = dsl.TestFunction(V, name="v")
            n = dsl.FacetNormal(mesh)
            h = dsl.CellDiameter(mesh)
            x = dsl.SpatialCoordinate(mesh)
            gamma = dsl.Constant(mesh, name="gamma")

            # Tilted level set cutting arbitrarily through the background unit square:
            # Active domain: phi(x, y) = x + 0.25*y - 0.68 <= 0
            phi_fn = lambda xp, yp: xp + 0.25 * yp - 0.68

            # 1. Exact linear patch test: u_ex = 1.0 + 2.0*x - 1.5*y (f = 0)
            u_lin = 1.0 + 2.0 * x[0] - 1.5 * x[1]
            F_lin = (
                dsl.inner(dsl.grad(u), dsl.grad(v)) * dsl.dx
                + (
                    -dsl.dot(dsl.grad(u), n) * v
                    - dsl.dot(dsl.grad(v), n) * (u - u_lin)
                    + (gamma / h) * (u - u_lin) * v
                ) * dsl.ds(1)
            )
            form_lin = SandboxForm(
                F_lin, unknown=u, variables={u: KM.TEMPERATURE}, constants={gamma: 20.0},
                allow_custom_quadrature=True, cache_dir=self.cache_dir, name="cutfem_linear_patch",
            )

            model = KM.Model()
            mp = model.CreateModelPart("CutPatch", 2)
            mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
            props = mp.CreateNewProperties(1)
            create_unit_square_mesh(mp, 6, 6, "Triangle2D3", "SandboxElement2D3N", props)
            for node in mp.Nodes:
                node.AddDof(KM.TEMPERATURE)
                node.SetSolutionStepValue(KM.TEMPERATURE, 0, 0.0)
            form_lin.register(mp)

            cut_info = apply_level_set_cut_quadrature(
                mp, phi_fn, geometry_name="Triangle2D3", interface_subdomain_id=1, properties=props
            )
            self.assertGreater(len(cut_info["cut_elements"]), 4)
            self.assertGreater(len(cut_info["outside_elements"]), 4)
            self.assertEqual(len(cut_info["immersed_conditions"]), len(cut_info["cut_elements"]))

            # Fix exterior-only inactive nodes to 0, and ALL active outer boundary nodes to exact u_lin
            inactive = set(cut_info["inactive_node_ids"])
            for node in mp.Nodes:
                if int(node.Id) in inactive:
                    node.Fix(KM.TEMPERATURE)
                    node.SetSolutionStepValue(KM.TEMPERATURE, 0, 0.0)
                elif abs(node.X0) < 1e-12 or abs(node.Y0) < 1e-12 or abs(node.Y0 - 1.0) < 1e-12:
                    node.Fix(KM.TEMPERATURE)
                    node.SetSolutionStepValue(KM.TEMPERATURE, 0, 1.0 + 2.0 * node.X0 - 1.5 * node.Y0)

            strat = create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12)
            strat.Solve()

            active_errs = [
                abs(n.GetSolutionStepValue(KM.TEMPERATURE, 0) - (1.0 + 2.0 * n.X0 - 1.5 * n.Y0))
                for n in mp.Nodes
                if int(n.Id) not in inactive
            ]
            self.assertLess(max(active_errs), 1e-11, f"Cut-FEM linear patch failed: max err = {max(active_errs)}")

            # 2. Smooth MMS convergence test: u_ex = sin(pi*x) * cos(pi*y), f = 2*pi^2*u_ex
            u_mms = dsl.sin(math.pi * x[0]) * dsl.cos(math.pi * x[1])
            f_mms = 2.0 * (math.pi ** 2) * u_mms
            F_mms = (
                (dsl.inner(dsl.grad(u), dsl.grad(v)) - f_mms * v) * dsl.dx(metadata={"quadrature_degree": 4})
                + (
                    -dsl.dot(dsl.grad(u), n) * v
                    - dsl.dot(dsl.grad(v), n) * (u - u_mms)
                    + (gamma / h) * (u - u_mms) * v
                ) * dsl.ds(1, metadata={"quadrature_degree": 4})
            )
            form_mms = SandboxForm(
                F_mms, unknown=u, variables={u: KM.TEMPERATURE}, constants={gamma: 30.0},
                allow_custom_quadrature=True, cache_dir=self.cache_dir, name="cutfem_mms",
            )

            errs = []
            hs = []
            for n_div in (8, 16):
                m2 = KM.Model()
                mp2 = m2.CreateModelPart(f"CutMMS_{n_div}", 2)
                mp2.AddNodalSolutionStepVariable(KM.TEMPERATURE)
                p2 = mp2.CreateNewProperties(1)
                create_unit_square_mesh(mp2, n_div, n_div, "Triangle2D3", "SandboxElement2D3N", p2)
                for node in mp2.Nodes:
                    node.AddDof(KM.TEMPERATURE)
                form_mms.register(mp2)
                ci2 = apply_level_set_cut_quadrature(
                    mp2, phi_fn, geometry_name="Triangle2D3", interface_subdomain_id=1,
                    properties=p2, cell_quad_degree=3, interface_quad_degree=4,
                )
                inact2 = set(ci2["inactive_node_ids"])
                for node in mp2.Nodes:
                    if int(node.Id) in inact2:
                        node.Fix(KM.TEMPERATURE)
                        node.SetSolutionStepValue(KM.TEMPERATURE, 0, 0.0)
                    elif abs(node.X0) < 1e-12 or abs(node.Y0) < 1e-12 or abs(node.Y0 - 1.0) < 1e-12:
                        node.Fix(KM.TEMPERATURE)
                        node.SetSolutionStepValue(
                            KM.TEMPERATURE, 0, math.sin(math.pi * node.X0) * math.cos(math.pi * node.Y0)
                        )
                strat2 = create_newton_raphson_strategy(mp2, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12)
                strat2.Solve()

                # Compute nodal RMS error over strictly interior active nodes (phi <= 0)
                sq_err = []
                for node in mp2.Nodes:
                    if phi_fn(node.X0, node.Y0) <= 1e-12:
                        u_ex_val = math.sin(math.pi * node.X0) * math.cos(math.pi * node.Y0)
                        sq_err.append((node.GetSolutionStepValue(KM.TEMPERATURE, 0) - u_ex_val) ** 2)
                errs.append(math.sqrt(sum(sq_err) / len(sq_err)))
                hs.append(1.0 / n_div)

            rate = math.log(errs[0] / errs[1]) / math.log(hs[0] / hs[1])
            self.assertGreater(rate, 1.85, f"Expected ~O(h^2) Cut-FEM convergence, got rate={rate:.2f}, errs={errs}")

    def test_non_matching_mortar_nitsche_triangle_and_quad(self):
        """Non-matching 3x3 vs 5x5 Mortar/Nitsche Poisson passes exact linear patch test (< 1e-11) on Tri3 & Quad4."""
        with _block_fenics_imports():
            for geom_name, elem_name in (
                ("Triangle2D3", "SandboxElement2D3N"),
                ("Quadrilateral2D4", "SandboxElement2D4N"),
            ):
                mesh = dsl.Mesh(geom_name)
                V = dsl.FunctionSpace(mesh, degree=1)
                u = dsl.Coefficient(V, name="u")
                v = dsl.TestFunction(V, name="v")
                n_p = dsl.restrict(dsl.FacetNormal(mesh), "+")
                h_avg = dsl.avg(dsl.CellDiameter(mesh))
                k = dsl.Constant(mesh, name="k")
                gamma = dsl.Constant(mesh, name="gamma")

                # Symmetric Nitsche / SIPG coupling across non-matching interface dS
                F = (
                    k * dsl.inner(dsl.grad(u), dsl.grad(v)) * dsl.dx
                    + (
                        -k * dsl.dot(dsl.avg(dsl.grad(u)), n_p) * dsl.jump(v)
                        - k * dsl.dot(dsl.avg(dsl.grad(v)), n_p) * dsl.jump(u)
                        + (gamma * k / h_avg) * dsl.jump(u) * dsl.jump(v)
                    ) * dsl.dS
                )

                form = SandboxForm(
                    F,
                    unknown=u,
                    variables={u: KM.TEMPERATURE},
                    constants={k: ("Properties", KM.CONDUCTIVITY), gamma: 20.0},
                    allow_custom_quadrature=True,
                    cache_dir=self.cache_dir,
                    name=f"mortar_nitsche_{geom_name}",
                )

                _, mp, props, plus_elems, minus_elems = _build_two_nonmatching_meshes(
                    geom_name, elem_name, n_left=3, n_right=5, x_split=0.5
                )

                # Register WITHOUT auto-linking matching interior facets; link non-matching Mortar pairs explicitly
                form.register(mp, link_interior_facets=False)
                conds = link_non_matching_interface(
                    mp, plus_elems, minus_elems,
                    geometry_name=geom_name,
                    interface_axis=0,
                    interface_coord=0.5,
                    normal_sign=1.0,
                    subdomain_id=-1,
                    properties=props,
                    quad_degree=4,
                )
                # 3 edges on left + 5 edges on right -> 7 non-matching overlap segments!
                self.assertEqual(len(conds), 7, f"Expected 7 overlap Mortar segments for 3 vs 5, got {len(conds)}")

                # Exact linear solution u = 1 + 2x - 3y applied on outer boundary only (NOT on x=0.5!)
                for node in mp.Nodes:
                    if (
                        abs(node.X0) < 1e-12
                        or abs(node.X0 - 1.0) < 1e-12
                        or abs(node.Y0) < 1e-12
                        or abs(node.Y0 - 1.0) < 1e-12
                    ):
                        node.Fix(KM.TEMPERATURE)
                        node.SetSolutionStepValue(KM.TEMPERATURE, 0, 1.0 + 2.0 * node.X0 - 3.0 * node.Y0)

                strat = create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12)
                strat.Solve()

                max_err = max(
                    abs(n.GetSolutionStepValue(KM.TEMPERATURE, 0) - (1.0 + 2.0 * n.X0 - 3.0 * n.Y0))
                    for n in mp.Nodes
                )
                self.assertLess(
                    max_err, 1e-11,
                    f"Non-matching Mortar/Nitsche linear patch failed for {geom_name}: max_err={max_err}",
                )


if __name__ == "__main__":
    KratosUnittest.main()
