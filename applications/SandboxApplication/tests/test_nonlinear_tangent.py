"""Phase 4 tests: nonlinear PDEs, central FD tangent verification, quadratic Newton convergence."""

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.SandboxApplication.forms import SandboxForm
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


def _fd_tangent_relative_error(elem, process_info, dof_vars, eps=1e-7):
    """Compare elemental LHS against central finite difference of -RHS."""
    geom = elem.GetGeometry()
    n_nodes = len(geom)
    n_comp = len(dof_vars)
    ndof = n_nodes * n_comp

    lhs_exact = KM.Matrix()
    rhs_base = KM.Vector()
    elem.CalculateLocalSystem(lhs_exact, rhs_base, process_info)
    J_exact = np.array(lhs_exact, dtype=float)

    J_fd = np.zeros((ndof, ndof), dtype=float)
    lhs_tmp = KM.Matrix()
    rhs_p = KM.Vector()
    rhs_m = KM.Vector()

    for k in range(n_nodes):
        node = geom[k]
        for c, var in enumerate(dof_vars):
            col = k * n_comp + c
            orig = node.GetSolutionStepValue(var)

            node.SetSolutionStepValue(var, orig + eps)
            elem.CalculateLocalSystem(lhs_tmp, rhs_p, process_info)
            rp = np.array(rhs_p, dtype=float)

            node.SetSolutionStepValue(var, orig - eps)
            elem.CalculateLocalSystem(lhs_tmp, rhs_m, process_info)
            rm = np.array(rhs_m, dtype=float)

            node.SetSolutionStepValue(var, orig)
            # Kratos convention: RHS = -F(u), so dF/du = -d(RHS)/du
            J_fd[:, col] = -(rp - rm) / (2.0 * eps)

    norm_ref = np.linalg.norm(J_exact)
    return float(np.linalg.norm(J_exact - J_fd) / max(norm_ref, 1e-15))


def _assemble_free_residual_and_tangent(model_part, dof_vars):
    """Assemble global free-DOF tangent and residual directly from elements (for Newton rate check)."""
    nodes = list(model_part.Nodes)
    id_to_idx = {n.Id: i for i, n in enumerate(nodes)}
    n_comp = len(dof_vars)
    n_total = len(nodes) * n_comp

    free_mask = np.zeros(n_total, dtype=bool)
    for i, node in enumerate(nodes):
        for c, var in enumerate(dof_vars):
            free_mask[i * n_comp + c] = not node.IsFixed(var)

    K = np.zeros((n_total, n_total), dtype=float)
    r = np.zeros(n_total, dtype=float)
    lhs = KM.Matrix()
    rhs = KM.Vector()
    pi = model_part.ProcessInfo

    for elem in model_part.Elements:
        elem.CalculateLocalSystem(lhs, rhs, pi)
        Ke = np.array(lhs, dtype=float)
        re = np.array(rhs, dtype=float)
        geom = elem.GetGeometry()
        edofs = [
            id_to_idx[geom[k].Id] * n_comp + c
            for k in range(len(geom))
            for c in range(n_comp)
        ]
        for a, ga in enumerate(edofs):
            r[ga] += re[a]
            for b, gb in enumerate(edofs):
                K[ga, gb] += Ke[a, b]

    free_idx = np.where(free_mask)[0]
    return K[np.ix_(free_idx, free_idx)], r[free_idx], free_idx, nodes


class TestNonlinearTangentAndNewton(KratosUnittest.TestCase):

    @KratosUnittest.skipUnless(_has_fenicsx(), "FEniCSx packages not installed")
    def test_nonlinear_diffusion_fd_tangent_and_quadratic_newton(self):
        import basix.ufl
        import ufl

        mesh = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
        V = ufl.FunctionSpace(mesh, basix.ufl.element("Lagrange", "triangle", 1))
        u = ufl.Coefficient(V)
        v = ufl.TestFunction(V)
        f = ufl.Constant(mesh)
        F = ((1.0 + u ** 2) * ufl.inner(ufl.grad(u), ufl.grad(v)) - f * v) * ufl.dx

        model = KM.Model()
        mp = model.CreateModelPart("NonlinearDiffusion")
        mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
        props = mp.GetProperties()[1]
        props.SetValue(KM.HEAT_FLUX, 8.0)

        form = SandboxForm(
            F,
            unknown=u,
            variables={u: KM.TEMPERATURE},
            constants={f: ("Properties", KM.HEAT_FLUX)},
            metadata={"quadrature_degree": 4},
            name="nonlinear_diffusion_tri1",
        )
        form.register(mp, properties=props, element_name="SandboxNLDiff2D3N")
        create_unit_square_mesh(mp, 6, 6, "Triangle2D3", "SandboxNLDiff2D3N", props)
        KM.VariableUtils().AddDof(KM.TEMPERATURE, mp)

        # 1. Central finite-difference tangent check at a non-trivial state
        elem0 = next(iter(mp.Elements))
        for k, node in enumerate(elem0.GetGeometry()):
            node.SetSolutionStepValue(KM.TEMPERATURE, 0.4 + 0.35 * k)
        elem0.Initialize(mp.ProcessInfo)
        rel_err = _fd_tangent_relative_error(elem0, mp.ProcessInfo, [KM.TEMPERATURE])
        self.assertLess(rel_err, 1e-6)

        # Reset nodal values & apply Dirichlet BCs
        for node in mp.Nodes:
            node.SetSolutionStepValue(KM.TEMPERATURE, 0.0)
            if (
                abs(node.X0) < 1e-12
                or abs(node.X0 - 1.0) < 1e-12
                or abs(node.Y0) < 1e-12
                or abs(node.Y0 - 1.0) < 1e-12
            ):
                node.Fix(KM.TEMPERATURE)
                node.SetSolutionStepValue(KM.TEMPERATURE, 0.5 * node.X0)

        # 2. Observe quadratic Newton convergence via residual norm sequence
        residuals = []
        for _ in range(8):
            Kf, rf, free_idx, nodes = _assemble_free_residual_and_tangent(mp, [KM.TEMPERATURE])
            rn = float(np.linalg.norm(rf))
            residuals.append(rn)
            if rn < 1e-12:
                break
            du = np.linalg.solve(Kf, rf)
            for local_i, global_i in enumerate(free_idx):
                n = nodes[global_i]
                n.SetSolutionStepValue(
                    KM.TEMPERATURE, n.GetSolutionStepValue(KM.TEMPERATURE) + float(du[local_i])
                )

        self.assertLess(residuals[-1], 1e-12)
        self.assertLessEqual(len(residuals), 7)
        # Verify quadratic convergence on active pre-floor steps:
        # log(r_{k+1}/r_k) / log(r_k/r_{k-1}) > 1.7 (or rapid drop > 1e3x on final step)
        active = [r for r in residuals if r > 1e-13]
        self.assertGreaterEqual(len(active), 3)
        import math
        r0, r1, r2 = active[-3], active[-2], active[-1]
        order = math.log(r2 / r1) / math.log(r1 / r0)
        self.assertGreater(order, 1.7)

        # 3. Reset and verify Kratos ResidualBasedNewtonRaphsonStrategy produces the same solution
        ref_sol = {n.Id: n.GetSolutionStepValue(KM.TEMPERATURE) for n in mp.Nodes}
        for node in mp.Nodes:
            if not node.IsFixed(KM.TEMPERATURE):
                node.SetSolutionStepValue(KM.TEMPERATURE, 0.0)
        strategy = create_newton_raphson_strategy(mp, max_iterations=15, abs_tol=1e-12)
        strategy.Solve()
        for node in mp.Nodes:
            self.assertAlmostEqual(
                node.GetSolutionStepValue(KM.TEMPERATURE), ref_sol[node.Id], places=10
            )

    @KratosUnittest.skipUnless(_has_fenicsx(), "FEniCSx packages not installed")
    def test_neohookean_hyperelasticity_fd_tangent_and_newton(self):
        import basix.ufl
        import ufl

        for kratos_name, cell_name, dim in [
            ("Triangle2D3", "triangle", 2),
            ("Tetrahedra3D4", "tetrahedron", 3),
        ]:
            with self.subTest(geometry=kratos_name):
                mesh = ufl.Mesh(basix.ufl.element("Lagrange", cell_name, 1, shape=(dim,)))
                V = ufl.FunctionSpace(
                    mesh, basix.ufl.element("Lagrange", cell_name, 1, shape=(dim,))
                )
                u = ufl.Coefficient(V)
                v = ufl.TestFunction(V)
                E_c = ufl.Constant(mesh)
                nu_c = ufl.Constant(mesh)

                mu = E_c / (2.0 * (1.0 + nu_c))
                lam = E_c * nu_c / ((1.0 + nu_c) * (1.0 - 2.0 * nu_c))
                I = ufl.Identity(dim)
                F_def = I + ufl.grad(u)
                J_det = ufl.det(F_def)
                I_c = ufl.tr(F_def.T * F_def)
                psi = 0.5 * mu * (I_c - dim) - mu * ufl.ln(J_det) + 0.5 * lam * (ufl.ln(J_det) ** 2)
                Pi = psi * ufl.dx
                F_res = ufl.derivative(Pi, u, v)

                model = KM.Model()
                mp = model.CreateModelPart(f"NeoHookean_{kratos_name}")
                mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
                props = mp.GetProperties()[1]
                props.SetValue(KM.YOUNG_MODULUS, 100.0)
                props.SetValue(KM.POISSON_RATIO, 0.3)

                form = SandboxForm(
                    F_res,
                    unknown=u,
                    variables={u: KM.DISPLACEMENT},
                    constants={
                        E_c: ("Properties", KM.YOUNG_MODULUS),
                        nu_c: ("Properties", KM.POISSON_RATIO),
                    },
                    metadata={"quadrature_degree": 4},
                    name=f"neohookean_{kratos_name}",
                )
                form.register(mp, properties=props)

                if dim == 2:
                    create_unit_square_mesh(mp, 4, 4, kratos_name, form.element_name, props)
                    dof_vars = [KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y]
                else:
                    create_unit_cube_mesh(mp, 2, 2, 2, kratos_name, form.element_name, props)
                    dof_vars = [KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z]

                for dv in dof_vars:
                    KM.VariableUtils().AddDof(dv, mp)

                # 1. Central FD tangent check at a finite-strain state (det(F) > 0)
                elem0 = next(iter(mp.Elements))
                for node in elem0.GetGeometry():
                    node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0.15 * node.X0 + 0.05 * node.Y0)
                    node.SetSolutionStepValue(KM.DISPLACEMENT_Y, -0.04 * node.X0 + 0.10 * node.Y0)
                    if dim == 3:
                        node.SetSolutionStepValue(KM.DISPLACEMENT_Z, 0.06 * node.Z0)
                elem0.Initialize(mp.ProcessInfo)
                rel_err = _fd_tangent_relative_error(elem0, mp.ProcessInfo, dof_vars)
                self.assertLess(rel_err, 1e-6)

                # 2. Large-deformation stretch + shear solved with Kratos Newton-Raphson
                for node in mp.Nodes:
                    for dv in dof_vars:
                        node.SetSolutionStepValue(dv, 0.0)
                    if abs(node.X0) < 1e-12:
                        for dv in dof_vars:
                            node.Fix(dv)
                    elif abs(node.X0 - 1.0) < 1e-12:
                        node.Fix(KM.DISPLACEMENT_X)
                        node.Fix(KM.DISPLACEMENT_Y)
                        node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0.25)
                        node.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0.10)
                        if dim == 3:
                            node.Fix(KM.DISPLACEMENT_Z)
                            node.SetSolutionStepValue(KM.DISPLACEMENT_Z, 0.0)

                strategy = create_newton_raphson_strategy(
                    mp, max_iterations=15, abs_tol=1e-11
                )
                strategy.Solve()

                # Verify equilibrium residual on all free DOFs is ~0
                _, rf_final, _, _ = _assemble_free_residual_and_tangent(mp, dof_vars)
                self.assertLess(float(np.linalg.norm(rf_final)), 1e-10)


if __name__ == "__main__":
    KratosUnittest.main()
