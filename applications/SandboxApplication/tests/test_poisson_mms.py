import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.SandboxApplication as Sandbox
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.geometry_maps import GEOMETRY_SPECS
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
    create_unit_cube_mesh,
    create_unit_square_mesh,
)
from KratosMultiphysics.SandboxApplication.reference_backend import (
    evaluate_poisson_element_reference,
)


def _has_fenicsx():
    try:
        import basix.ufl  # noqa: F401
        import ffcx  # noqa: F401
        import ufl  # noqa: F401
        return True
    except ImportError:
        return False


def _compute_l2_h1_errors(model_part, spec, u_exact, grad_u_exact, quad_deg=6):
    """Compute exact L2 and H1-seminorm errors via Basix quadrature on all elements."""
    import basix

    ct = getattr(basix.CellType, spec.basix_cell)
    el = basix.create_element(
        basix.ElementFamily.P, ct, spec.degree, basix.LagrangeVariant.equispaced
    )
    qpts, qwts = basix.make_quadrature(ct, quad_deg)
    tab = el.tabulate(1, qpts)
    N = tab[0, :, :, 0]        # (nq, n_nodes)
    dN_dxi = tab[1:, :, :, 0]  # (tdim, nq, n_nodes)
    tdim = spec.dim
    b2k = list(spec.basix_to_kratos)

    l2_sq = 0.0
    h1_sq = 0.0
    for elem in model_part.Elements:
        geom = elem.GetGeometry()
        coords_b = np.array(
            [[geom[k].X0, geom[k].Y0, geom[k].Z0][:tdim] for k in b2k], dtype=float
        )
        u_b = np.array(
            [geom[k].GetSolutionStepValue(KM.TEMPERATURE) for k in b2k], dtype=float
        )
        for q in range(len(qwts)):
            x_q = N[q] @ coords_b
            dN_q = dN_dxi[:, q, :]
            J = coords_b.T @ dN_q.T
            detJ = abs(np.linalg.det(J))
            gradN = np.linalg.inv(J).T @ dN_q
            uh = float(N[q] @ u_b)
            guh = gradN @ u_b
            w = qwts[q] * detJ
            l2_sq += w * (uh - u_exact(x_q)) ** 2
            diff_g = guh - grad_u_exact(x_q)
            h1_sq += w * float(np.dot(diff_g, diff_g))
    return math.sqrt(l2_sq), math.sqrt(h1_sq)


def _solve_poisson_mms(kratos_name: str, n_div: int):
    import basix.ufl
    import ufl

    spec = GEOMETRY_SPECS[kratos_name]
    dim = spec.dim

    mesh = ufl.Mesh(
        basix.ufl.element("Lagrange", spec.basix_cell, spec.degree, shape=(dim,))
    )
    V = ufl.FunctionSpace(
        mesh, basix.ufl.element("Lagrange", spec.basix_cell, spec.degree)
    )
    u = ufl.Coefficient(V)
    v = ufl.TestFunction(V)
    x = ufl.SpatialCoordinate(mesh)

    if dim == 2:
        u_ex_ufl = ufl.sin(math.pi * x[0]) * ufl.sin(math.pi * x[1])
        f_ufl = 2.0 * (math.pi ** 2) * u_ex_ufl
        u_exact = lambda p: math.sin(math.pi * p[0]) * math.sin(math.pi * p[1])
        grad_u_exact = lambda p: np.array([
            math.pi * math.cos(math.pi * p[0]) * math.sin(math.pi * p[1]),
            math.pi * math.sin(math.pi * p[0]) * math.cos(math.pi * p[1]),
        ])
    else:
        ax, ay, az = 0.5, 0.4, 0.3
        u_ex_ufl = ufl.exp(ax * x[0] + ay * x[1] + az * x[2])
        f_ufl = -(ax ** 2 + ay ** 2 + az ** 2) * u_ex_ufl
        u_exact = lambda p: math.exp(ax * p[0] + ay * p[1] + az * p[2])
        grad_u_exact = lambda p: np.array([
            ax * math.exp(ax * p[0] + ay * p[1] + az * p[2]),
            ay * math.exp(ax * p[0] + ay * p[1] + az * p[2]),
            az * math.exp(ax * p[0] + ay * p[1] + az * p[2]),
        ])

    F = (ufl.inner(ufl.grad(u), ufl.grad(v)) - f_ufl * v) * ufl.dx

    model = KM.Model()
    mp = model.CreateModelPart(f"MMS_{kratos_name}_{n_div}")
    mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
    props = mp.GetProperties()[1]

    form = SandboxForm(
        F,
        unknown=u,
        variables={u: KM.TEMPERATURE},
        metadata={"quadrature_degree": 2 * spec.degree + 2},
        name=f"poisson_mms_{kratos_name}",
    )
    form.register(mp, properties=props)

    if dim == 2:
        create_unit_square_mesh(mp, n_div, n_div, kratos_name, form.element_name, props)
    else:
        create_unit_cube_mesh(mp, n_div, n_div, n_div, kratos_name, form.element_name, props)

    KM.VariableUtils().AddDof(KM.TEMPERATURE, mp)
    eps = 1e-12
    for node in mp.Nodes:
        on_bdry = (
            abs(node.X0) < eps or abs(node.X0 - 1.0) < eps
            or abs(node.Y0) < eps or abs(node.Y0 - 1.0) < eps
            or (dim == 3 and (abs(node.Z0) < eps or abs(node.Z0 - 1.0) < eps))
        )
        if on_bdry:
            node.Fix(KM.TEMPERATURE)
            pt = [node.X0, node.Y0] if dim == 2 else [node.X0, node.Y0, node.Z0]
            node.SetSolutionStepValue(KM.TEMPERATURE, u_exact(pt))

    lin_solver = KM.AMGCLSolver() if dim == 3 else KM.SkylineLUFactorizationSolver()
    strategy = create_newton_raphson_strategy(mp, max_iterations=5, linear_solver=lin_solver)
    strategy.Solve()

    return _compute_l2_h1_errors(mp, spec, u_exact, grad_u_exact)


class TestPoissonMMS(KratosUnittest.TestCase):

    @KratosUnittest.skipUnless(_has_fenicsx(), "FEniCSx packages not installed")
    def test_single_element_tensors_match_reference_all_geometries(self):
        import basix
        import basix.ufl
        import ufl

        k_val = 2.3
        f_val = -1.7

        for kratos_name, spec in GEOMETRY_SPECS.items():
            with self.subTest(geometry=kratos_name):
                dim = spec.dim
                mesh = ufl.Mesh(
                    basix.ufl.element("Lagrange", spec.basix_cell, spec.degree, shape=(dim,))
                )
                V = ufl.FunctionSpace(
                    mesh, basix.ufl.element("Lagrange", spec.basix_cell, spec.degree)
                )
                u, v = ufl.Coefficient(V), ufl.TestFunction(V)
                k_c = ufl.Constant(mesh)
                f_c = ufl.Constant(mesh)
                F = (k_c * ufl.inner(ufl.grad(u), ufl.grad(v)) - f_c * v) * ufl.dx

                model = KM.Model()
                mp = model.CreateModelPart(f"Ref_{kratos_name}")
                mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
                props = mp.GetProperties()[1]
                props.SetValue(KM.CONDUCTIVITY, k_val)
                props.SetValue(KM.HEAT_FLUX, f_val)

                form = SandboxForm(
                    F,
                    unknown=u,
                    variables={u: KM.TEMPERATURE},
                    constants={
                        k_c: ("Properties", KM.CONDUCTIVITY),
                        f_c: ("Properties", KM.HEAT_FLUX),
                    },
                    metadata={"quadrature_degree": 4},
                )
                form.register(mp, properties=props)

                # Build a non-trivial skewed single element from Basix reference points
                ct = getattr(basix.CellType, spec.basix_cell)
                el = basix.create_element(
                    basix.ElementFamily.P, ct, spec.degree, basix.LagrangeVariant.equispaced
                )
                bpts = el.points
                A_skew = (
                    np.array([[1.2, 0.15], [0.1, 0.9]])
                    if dim == 2
                    else np.array([[1.2, 0.15, 0.05], [0.1, 0.9, 0.08], [0.05, 0.04, 1.1]])
                )
                coords_k = np.zeros((spec.num_nodes, 3), dtype=float)
                for k in range(spec.num_nodes):
                    p = A_skew @ bpts[spec.kratos_to_basix[k]]
                    coords_k[k, :dim] = p
                    mp.CreateNewNode(k + 1, float(coords_k[k, 0]), float(coords_k[k, 1]), float(coords_k[k, 2]))

                elem = mp.CreateNewElement(
                    form.element_name, 1, list(range(1, spec.num_nodes + 1)), props
                )
                KM.VariableUtils().AddDof(KM.TEMPERATURE, mp)
                u_vec = np.linspace(0.5, 2.0, spec.num_nodes)
                for k, node in enumerate(elem.GetGeometry()):
                    node.SetSolutionStepValue(KM.TEMPERATURE, float(u_vec[k]))

                elem.Initialize(mp.ProcessInfo)
                lhs = KM.Matrix()
                rhs = KM.Vector()
                elem.CalculateLocalSystem(lhs, rhs, mp.ProcessInfo)

                K_ref, b_ref = evaluate_poisson_element_reference(
                    coords_k, spec, k_val=k_val, f_val=f_val, quadrature_degree=4
                )
                rhs_ref = b_ref - K_ref @ u_vec

                np.testing.assert_allclose(np.array(lhs), K_ref, atol=1e-12, rtol=1e-12)
                np.testing.assert_allclose(np.array(rhs), rhs_ref, atol=1e-12, rtol=1e-12)

    @KratosUnittest.skipUnless(_has_fenicsx(), "FEniCSx packages not installed")
    def test_poisson_mms_convergence_2d(self):
        cases = [
            ("Triangle2D3", 4, 8, 1),
            ("Triangle2D6", 3, 6, 2),
            ("Quadrilateral2D4", 4, 8, 1),
            ("Quadrilateral2D9", 3, 6, 2),
        ]
        for kratos_name, n1, n2, p in cases:
            with self.subTest(geometry=kratos_name):
                l2_1, h1_1 = _solve_poisson_mms(kratos_name, n1)
                l2_2, h1_2 = _solve_poisson_mms(kratos_name, n2)
                ratio = n2 / n1
                ord_l2 = math.log(l2_1 / l2_2) / math.log(ratio)
                ord_h1 = math.log(h1_1 / h1_2) / math.log(ratio)
                self.assertAlmostEqual(ord_l2, p + 1, delta=0.1)
                self.assertAlmostEqual(ord_h1, p, delta=0.1)

    @KratosUnittest.skipUnless(_has_fenicsx(), "FEniCSx packages not installed")
    def test_poisson_mms_convergence_3d(self):
        cases = [
            ("Tetrahedra3D4", 3, 6, 1),
            ("Tetrahedra3D10", 2, 4, 2),
            ("Hexahedra3D8", 3, 6, 1),
            ("Hexahedra3D27", 2, 4, 2),
        ]
        for kratos_name, n1, n2, p in cases:
            with self.subTest(geometry=kratos_name):
                l2_1, h1_1 = _solve_poisson_mms(kratos_name, n1)
                l2_2, h1_2 = _solve_poisson_mms(kratos_name, n2)
                ratio = n2 / n1
                ord_l2 = math.log(l2_1 / l2_2) / math.log(ratio)
                ord_h1 = math.log(h1_1 / h1_2) / math.log(ratio)
                self.assertAlmostEqual(ord_l2, p + 1, delta=0.1)
                self.assertAlmostEqual(ord_h1, p, delta=0.1)


if __name__ == "__main__":
    KratosUnittest.main()
