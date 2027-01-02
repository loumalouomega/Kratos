"""Pure BSD-3-Clause tests for Section 10.2: 3D Cut-FEM (Marching Tetrahedra) & 3D Surface Mortar.

Verifies (with ufl/ffcx/basix strictly blocked):
1. 3D tilted-plane level-set Cut-FEM Poisson with Nitsche immersed surface `ds(1)` on BOTH
   `Tetrahedra3D4` and `Hexahedra3D8`: exact linear patch recovery `< 1e-11`.
2. 3D non-matching surface Mortar / Nitsche Poisson coupling a `2×2×2` left cube `[0, 0.5] × [0, 1]^2`
   to a non-matching `3×3×3` right cube `[0.5, 1] × [0, 1]^2` across `x = 0.5` for BOTH
   `Hexahedra3D8` and `Tetrahedra3D4`: exact linear patch recovery `< 1e-11`.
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
from KratosMultiphysics.SandboxApplication.immersed_mortar import (
    apply_level_set_cut_quadrature_3d,
    link_non_matching_interface_3d,
)
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
    create_unit_cube_mesh,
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


def _build_box_3d(mp: KM.ModelPart, sub: KM.ModelPart, x0: float, x1: float, nx: int, ny: int, nz: int, geom_name: str, props, nid_start: int, eid_start: int):
    grid = {}
    nid = nid_start
    for k in range(nz + 1):
        z = k / nz
        for j in range(ny + 1):
            y = j / ny
            for i in range(nx + 1):
                x = x0 + (x1 - x0) * (i / nx)
                nd = mp.CreateNewNode(nid, x, y, z)
                nd.AddDof(KM.TEMPERATURE)
                sub.AddNode(nd, 0)
                grid[(i, j, k)] = nid
                nid += 1

    eid = eid_start
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                c0 = grid[(i, j, k)]
                c1 = grid[(i + 1, j, k)]
                c2 = grid[(i + 1, j + 1, k)]
                c3 = grid[(i, j + 1, k)]
                c4 = grid[(i, j, k + 1)]
                c5 = grid[(i + 1, j, k + 1)]
                c6 = grid[(i + 1, j + 1, k + 1)]
                c7 = grid[(i, j + 1, k + 1)]
                if geom_name == "Hexahedra3D8":
                    el = mp.CreateNewElement("SandboxElement3D8N", eid, [c0, c1, c2, c3, c4, c5, c6, c7], props)
                    sub.AddElement(el, 0)
                    eid += 1
                else:
                    # 6 Kuhn tetrahedra per hex cell
                    for conn in (
                        [c0, c1, c2, c6], [c0, c2, c3, c6], [c0, c3, c7, c6],
                        [c0, c7, c4, c6], [c0, c4, c5, c6], [c0, c5, c1, c6],
                    ):
                        el = mp.CreateNewElement("SandboxElement3D4N", eid, conn, props)
                        sub.AddElement(el, 0)
                        eid += 1
    return nid, eid


class TestCutFEMAndMortar3D(KratosUnittest.TestCase):
    def setUp(self):
        self._tmpdir = tempfile.TemporaryDirectory()
        self.cache_dir = Path(self._tmpdir.name)

    def tearDown(self):
        self._tmpdir.cleanup()

    def test_3d_cutfem_tilted_plane_tet4_and_hex8_linear_patch(self):
        """3D Marching-Tetrahedra Cut-FEM Nitsche linear patch (< 1e-11) on Tetrahedra3D4 & Hexahedra3D8."""
        with _block_fenics_imports():
            for gname, elem_name in (("Tetrahedra3D4", "SandboxElement3D4N"), ("Hexahedra3D8", "SandboxElement3D8N")):
                mesh = dsl.Mesh(gname)
                V = dsl.FunctionSpace(mesh, degree=1)
                u = dsl.Coefficient(V, name="u")
                v = dsl.TestFunction(V, name="v")
                k = dsl.Constant(mesh, name="k")
                gamma = dsl.Constant(mesh, name="gamma")
                x = dsl.SpatialCoordinate(mesh)
                n = dsl.FacetNormal(mesh)
                h = dsl.CellDiameter(mesh)
                u_ex_expr = 2.0 * x[0] - 3.0 * x[1] + 1.5 * x[2] + 0.5

                F = (
                    k * dsl.inner(dsl.grad(u), dsl.grad(v)) * dsl.dx
                    + (
                        -k * dsl.inner(dsl.grad(u), n) * v
                        - k * dsl.inner(dsl.grad(v), n) * (u - u_ex_expr)
                        + (gamma * k / h) * (u - u_ex_expr) * v
                    ) * dsl.ds(1)
                )
                form = SandboxForm(
                    F, unknown=u, variables={u: KM.TEMPERATURE},
                    constants={k: ("Properties", KM.CONDUCTIVITY), gamma: ("Properties", KM.PENALTY_COEFFICIENT)},
                    allow_custom_quadrature=True,
                    cache_dir=self.cache_dir,
                    name=f"cutfem3d_{gname}",
                )

                model = KM.Model()
                mp = model.CreateModelPart(f"Cut3D_{gname}", 2)
                mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
                props = mp.CreateNewProperties(1)
                props[KM.CONDUCTIVITY] = 1.0
                props[KM.PENALTY_COEFFICIENT] = 50.0
                create_unit_cube_mesh(mp, 3, 3, 3, gname, elem_name, props)
                for nd in mp.Nodes:
                    nd.AddDof(KM.TEMPERATURE)

                # Tilted 3D plane phi(x,y,z) = x + 0.25*y + 0.2*z - 0.72 <= 0
                phi_fn = lambda px, py, pz: px + 0.25 * py + 0.2 * pz - 0.72
                info = apply_level_set_cut_quadrature_3d(
                    mp, phi_fn, geometry_name=gname, interface_subdomain_id=1, properties=props
                )
                self.assertGreater(len(info["inside_elements"]), 0)
                self.assertGreater(len(info["cut_elements"]), 0)
                self.assertGreater(len(info["outside_elements"]), 0)
                self.assertGreater(len(info["immersed_conditions"]), 0)

                inactive = set(info["inactive_node_ids"])
                for nd in mp.Nodes:
                    is_inact = (int(nd.Id) in inactive)
                    on_outer = (
                        abs(nd.X0) < 1e-12
                        or abs(nd.Y0) < 1e-12 or abs(nd.Y0 - 1.0) < 1e-12
                        or abs(nd.Z0) < 1e-12 or abs(nd.Z0 - 1.0) < 1e-12
                    )
                    if is_inact or on_outer:
                        nd.Fix(KM.TEMPERATURE)
                        val = 0.0 if is_inact else (2.0 * nd.X0 - 3.0 * nd.Y0 + 1.5 * nd.Z0 + 0.5)
                        nd.SetSolutionStepValue(KM.TEMPERATURE, 0, val)

                form.register(mp, properties=props)
                create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12).Solve()

                active_errs = [
                    abs(nd.GetSolutionStepValue(KM.TEMPERATURE, 0) - (2.0 * nd.X0 - 3.0 * nd.Y0 + 1.5 * nd.Z0 + 0.5))
                    for nd in mp.Nodes
                    if int(nd.Id) not in inactive
                ]
                self.assertLess(max(active_errs), 1e-11, f"3D Cut-FEM {gname} patch err={max(active_errs)}")

    def test_3d_non_matching_surface_mortar_hex8_and_tet4_linear_patch(self):
        """3D non-matching 2x2x2 vs 3x3x3 planar Mortar/Nitsche interface (< 1e-11) on Hex8 & Tet4."""
        with _block_fenics_imports():
            for gname in ("Hexahedra3D8", "Tetrahedra3D4"):
                mesh = dsl.Mesh(gname)
                V = dsl.FunctionSpace(mesh, degree=1)
                u = dsl.Coefficient(V, name="u")
                v = dsl.TestFunction(V, name="v")
                k = dsl.Constant(mesh, name="k")
                gamma = dsl.Constant(mesh, name="gamma")
                n_p = dsl.restrict(dsl.FacetNormal(mesh), "+")
                h_avg = dsl.avg(dsl.CellDiameter(mesh))

                F = (
                    k * dsl.inner(dsl.grad(u), dsl.grad(v)) * dsl.dx
                    + (
                        -k * dsl.inner(dsl.avg(dsl.grad(u)), n_p) * dsl.jump(v)
                        - k * dsl.inner(dsl.avg(dsl.grad(v)), n_p) * dsl.jump(u)
                        + (gamma * k / h_avg) * dsl.jump(u) * dsl.jump(v)
                    ) * dsl.dS(1)
                )
                form = SandboxForm(
                    F, unknown=u, variables={u: KM.TEMPERATURE},
                    constants={k: ("Properties", KM.CONDUCTIVITY), gamma: ("Properties", KM.PENALTY_COEFFICIENT)},
                    allow_custom_quadrature=True,
                    cache_dir=self.cache_dir,
                    name=f"mortar3d_{gname}",
                )

                model = KM.Model()
                mp = model.CreateModelPart(f"Mortar3D_{gname}", 2)
                mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
                props = mp.CreateNewProperties(1)
                props[KM.CONDUCTIVITY] = 1.0
                props[KM.PENALTY_COEFFICIENT] = 30.0

                left_sub = mp.CreateSubModelPart("Left3D")
                right_sub = mp.CreateSubModelPart("Right3D")
                nid, eid = _build_box_3d(mp, left_sub, 0.0, 0.5, 2, 2, 2, gname, props, 1, 1)
                _build_box_3d(mp, right_sub, 0.5, 1.0, 2, 3, 3, gname, props, nid, eid)

                u_ex_fn = lambda px, py, pz: 3.0 * px - 2.0 * py + 1.5 * pz + 1.0
                for nd in mp.Nodes:
                    if (
                        abs(nd.X0) < 1e-12 or abs(nd.X0 - 1.0) < 1e-12
                        or abs(nd.Y0) < 1e-12 or abs(nd.Y0 - 1.0) < 1e-12
                        or abs(nd.Z0) < 1e-12 or abs(nd.Z0 - 1.0) < 1e-12
                    ):
                        nd.Fix(KM.TEMPERATURE)
                        nd.SetSolutionStepValue(KM.TEMPERATURE, 0, u_ex_fn(nd.X0, nd.Y0, nd.Z0))

                mortar_conds = link_non_matching_interface_3d(
                    mp,
                    list(left_sub.Elements),
                    list(right_sub.Elements),
                    geometry_name=gname,
                    interface_axis=0,
                    interface_coord=0.5,
                    subdomain_id=1,
                    properties=props,
                )
                self.assertGreater(len(mortar_conds), 0)

                form.register(mp, properties=props, link_interior_facets=False)
                create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12).Solve()

                max_err = max(abs(nd.GetSolutionStepValue(KM.TEMPERATURE, 0) - u_ex_fn(nd.X0, nd.Y0, nd.Z0)) for nd in mp.Nodes)
                self.assertLess(max_err, 1e-11, f"3D Mortar {gname} patch err={max_err}")


if __name__ == "__main__":
    KratosUnittest.main()
