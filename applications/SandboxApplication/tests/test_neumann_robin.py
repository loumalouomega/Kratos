"""Phase 5 tests: exterior facet (ds) integrals as SandboxCondition (Neumann, Robin, FacetNormal)."""

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.geometry_maps import GEOMETRY_SPECS
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
    create_unit_cube_mesh,
    create_unit_square_mesh,
)


def _has_fenicsx():
    try:
        import basix.ufl  # noqa: F401
        import ffcx  # noqa: F401
        import ufl  # noqa: F401
        return True
    except ImportError:
        return False


def _create_boundary_conditions_on_plane(
    model_part, sub_mp_name: str, spec, props, predicate
):
    """Create SandboxCondition entities on all exterior facets whose vertices satisfy `predicate`."""
    sub_mp = model_part.CreateSubModelPart(sub_mp_name)
    cond_name = spec.kratos_condition_name
    cond_id = len(model_part.Conditions) + 1
    created = set()

    for elem in model_part.Elements:
        geom = elem.GetGeometry()
        for facet_k_verts in spec.basix_facets_kratos_verts:
            nodes = [geom[k] for k in facet_k_verts]
            if all(predicate(n) for n in nodes):
                key = frozenset(n.Id for n in nodes)
                if key in created:
                    continue
                created.add(key)
                # Ensure Kratos condition node order matches geometry (for 2D2N/3D3N/3D4N)
                if spec.boundary_geometry_name == "Quadrilateral3D4":
                    # Reorder 4 coplanar vertices counter-clockwise around their centroid
                    cx = sum(n.X0 for n in nodes) / 4.0
                    cy = sum(n.Y0 for n in nodes) / 4.0
                    cz = sum(n.Z0 for n in nodes) / 4.0
                    # Pick two in-plane axes from first two distinct directions
                    import numpy as np
                    pts = np.array([[n.X0 - cx, n.Y0 - cy, n.Z0 - cz] for n in nodes])
                    e1 = pts[0] / np.linalg.norm(pts[0])
                    normal = np.cross(pts[0], pts[1])
                    if np.linalg.norm(normal) < 1e-12:
                        normal = np.cross(pts[0], pts[2])
                    normal = normal / np.linalg.norm(normal)
                    e2 = np.cross(normal, e1)
                    angles = [float(np.arctan2(np.dot(p, e2), np.dot(p, e1))) for p in pts]
                    order = sorted(range(4), key=lambda i: angles[i])
                    nodes = [nodes[i] for i in order]

                cond = model_part.CreateNewCondition(
                    cond_name, cond_id, [n.Id for n in nodes], props
                )
                sub_mp.AddCondition(cond)
                for n in nodes:
                    sub_mp.AddNode(n, 0)
                cond_id += 1
    return sub_mp


class TestNeumannAndRobinConditions(KratosUnittest.TestCase):

    @KratosUnittest.skipUnless(_has_fenicsx(), "FEniCSx packages not installed")
    def test_2d_neumann_robin_tagged_ds(self):
        import basix.ufl
        import ufl

        # Exact solution: u(x, y) = 2x + 3y + 1, grad(u) = (2, 3), -Delta(u) = 0
        # x=0, y=0: Dirichlet u = 2x + 3y + 1
        # x=1 (tag 1): Neumann du/dn = 2
        # y=1 (tag 2): Robin du/dn + alpha*(u - u_inf) = 0, alpha=4, u_inf = (2x+4) + 3/4
        alpha_val = 4.0

        for kratos_name, cell_name in [
            ("Triangle2D3", "triangle"),
            ("Quadrilateral2D4", "quadrilateral"),
        ]:
            with self.subTest(geometry=kratos_name):
                spec = GEOMETRY_SPECS[kratos_name]
                mesh = ufl.Mesh(basix.ufl.element("Lagrange", cell_name, 1, shape=(2,)))
                V = ufl.FunctionSpace(mesh, basix.ufl.element("Lagrange", cell_name, 1))
                u = ufl.Coefficient(V)
                v = ufl.TestFunction(V)
                x = ufl.SpatialCoordinate(mesh)
                g_neumann = ufl.Constant(mesh)
                alpha_c = ufl.Constant(mesh)

                u_inf = (2.0 * x[0] + 4.0) + 3.0 / alpha_c
                F = (
                    ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx
                    - g_neumann * v * ufl.ds(1)
                    + alpha_c * (u - u_inf) * v * ufl.ds(2)
                )

                model = KM.Model()
                mp = model.CreateModelPart(f"NR2D_{kratos_name}")
                mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
                props = mp.GetProperties()[1]
                props.SetValue(KM.HEAT_FLUX, 2.0)
                props.SetValue(KM.CONVECTION_COEFFICIENT, alpha_val)

                form = SandboxForm(
                    F,
                    unknown=u,
                    variables={u: KM.TEMPERATURE},
                    constants={
                        g_neumann: ("Properties", KM.HEAT_FLUX),
                        alpha_c: ("Properties", KM.CONVECTION_COEFFICIENT),
                    },
                    metadata={"quadrature_degree": 3},
                    name=f"neumann_robin_2d_{kratos_name}",
                )
                form.compile()
                create_unit_square_mesh(mp, 5, 5, kratos_name, form.element_name, props)

                sub_neumann = _create_boundary_conditions_on_plane(
                    mp, "NeumannRight", spec, props, lambda n: abs(n.X0 - 1.0) < 1e-12
                )
                sub_robin = _create_boundary_conditions_on_plane(
                    mp, "RobinTop", spec, props, lambda n: abs(n.Y0 - 1.0) < 1e-12
                )
                self.assertGreater(len(sub_neumann.Conditions), 0)
                self.assertGreater(len(sub_robin.Conditions), 0)

                form.register(
                    mp,
                    properties=props,
                    boundary_sub_model_parts={1: sub_neumann, 2: sub_robin},
                )

                KM.VariableUtils().AddDof(KM.TEMPERATURE, mp)
                for node in mp.Nodes:
                    if abs(node.X0) < 1e-12 or abs(node.Y0) < 1e-12:
                        node.Fix(KM.TEMPERATURE)
                        node.SetSolutionStepValue(KM.TEMPERATURE, 2.0 * node.X0 + 3.0 * node.Y0 + 1.0)

                strategy = create_newton_raphson_strategy(mp, max_iterations=5)
                strategy.Solve()

                for node in mp.Nodes:
                    u_ex = 2.0 * node.X0 + 3.0 * node.Y0 + 1.0
                    self.assertAlmostEqual(
                        node.GetSolutionStepValue(KM.TEMPERATURE), u_ex, places=10
                    )

    @KratosUnittest.skipUnless(_has_fenicsx(), "FEniCSx packages not installed")
    def test_3d_neumann_and_facet_normal(self):
        import basix.ufl
        import ufl

        # Exact solution: u(x,y,z) = x + 2y + 3z + 1, grad(u) = (1, 2, 3)
        # Dirichlet on x=0, y=0, z=0; Neumann g = dot(grad_u, FacetNormal) on x=1, y=1, z=1
        for kratos_name, cell_name in [
            ("Tetrahedra3D4", "tetrahedron"),
            ("Hexahedra3D8", "hexahedron"),
        ]:
            with self.subTest(geometry=kratos_name):
                spec = GEOMETRY_SPECS[kratos_name]
                mesh = ufl.Mesh(basix.ufl.element("Lagrange", cell_name, 1, shape=(3,)))
                V = ufl.FunctionSpace(mesh, basix.ufl.element("Lagrange", cell_name, 1))
                u = ufl.Coefficient(V)
                v = ufl.TestFunction(V)
                n_vec = ufl.FacetNormal(mesh)
                grad_ex = ufl.as_vector([1.0, 2.0, 3.0])

                F = (
                    ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx
                    - ufl.dot(grad_ex, n_vec) * v * ufl.ds(1)
                )

                model = KM.Model()
                mp = model.CreateModelPart(f"Neumann3D_{kratos_name}")
                mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
                props = mp.GetProperties()[1]

                form = SandboxForm(
                    F,
                    unknown=u,
                    variables={u: KM.TEMPERATURE},
                    metadata={"quadrature_degree": 3},
                    name=f"neumann_3d_normal_{kratos_name}",
                )
                form.compile()
                create_unit_cube_mesh(mp, 2, 2, 2, kratos_name, form.element_name, props)

                sub_neu = _create_boundary_conditions_on_plane(
                    mp,
                    "Neumann3D",
                    spec,
                    props,
                    lambda n: (
                        abs(n.X0 - 1.0) < 1e-12
                        or abs(n.Y0 - 1.0) < 1e-12
                        or abs(n.Z0 - 1.0) < 1e-12
                    ),
                )
                self.assertGreater(len(sub_neu.Conditions), 0)

                form.register(mp, properties=props, boundary_sub_model_parts={1: sub_neu})

                KM.VariableUtils().AddDof(KM.TEMPERATURE, mp)
                for node in mp.Nodes:
                    if abs(node.X0) < 1e-12 or abs(node.Y0) < 1e-12 or abs(node.Z0) < 1e-12:
                        node.Fix(KM.TEMPERATURE)
                        node.SetSolutionStepValue(
                            KM.TEMPERATURE, node.X0 + 2.0 * node.Y0 + 3.0 * node.Z0 + 1.0
                        )

                strategy = create_newton_raphson_strategy(mp, max_iterations=5)
                strategy.Solve()

                for node in mp.Nodes:
                    u_ex = node.X0 + 2.0 * node.Y0 + 3.0 * node.Z0 + 1.0
                    self.assertAlmostEqual(
                        node.GetSolutionStepValue(KM.TEMPERATURE), u_ex, places=10
                    )


if __name__ == "__main__":
    KratosUnittest.main()
