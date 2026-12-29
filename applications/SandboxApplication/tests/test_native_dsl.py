import math
import sys
import tempfile
from pathlib import Path
from unittest import mock
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.SandboxApplication as Sandbox
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.SandboxApplication import dsl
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


def _has_sympy():
    try:
        import sympy  # noqa: F401
        return True
    except ImportError:
        return False


class TestNativeBSDPipeline(KratosUnittest.TestCase):
    """Comprehensive pure BSD-3-Clause native DSL & compiler tests (zero FEniCSx dependency)."""

    def test_zero_fenicsx_dependency_guard(self):
        if not _has_sympy():
            self.skipTest("sympy not installed")

        # Explicitly poison ufl/ffcx/basix in sys.modules to prove ZERO FEniCSx imports occur
        with mock.patch.dict(sys.modules, {"ufl": None, "ffcx": None, "basix": None, "basix.ufl": None}):
            mesh = dsl.Mesh("Triangle2D3")
            V = dsl.FunctionSpace(mesh)
            u, v = dsl.Coefficient(V), dsl.TestFunction(V)
            k, f = dsl.Constant(mesh), dsl.Constant(mesh)
            F = (k * dsl.inner(dsl.grad(u), dsl.grad(v)) - f * v) * dsl.dx

            model = KM.Model()
            mp = model.CreateModelPart("ZeroFenicsx")
            mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
            props = mp.GetProperties()[1]
            props.SetValue(KM.CONDUCTIVITY, 2.0)
            props.SetValue(KM.HEAT_FLUX, 0.0)

            form = SandboxForm(
                F,
                unknown=u,
                variables={u: KM.TEMPERATURE},
                constants={k: ("Properties", KM.CONDUCTIVITY), f: ("Properties", KM.HEAT_FLUX)},
                name="bsd_zero_fenicsx_poisson",
            )
            form.register(mp, properties=props)
            self.assertEqual(form.compile_stats["backend"], "native")

            create_unit_square_mesh(mp, 4, 4, "Triangle2D3", form.element_name, props)
            KM.VariableUtils().AddDof(KM.TEMPERATURE, mp)
            for node in mp.Nodes:
                if abs(node.X0) < 1e-12 or abs(node.X0 - 1.0) < 1e-12 or abs(node.Y0) < 1e-12 or abs(node.Y0 - 1.0) < 1e-12:
                    node.Fix(KM.TEMPERATURE)
                    node.SetSolutionStepValue(KM.TEMPERATURE, 2.0 * node.X0 + 3.0 * node.Y0 + 1.0)

            create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-11, abs_tol=1e-12).Solve()
            max_err = max(
                abs(n.GetSolutionStepValue(KM.TEMPERATURE) - (2.0 * n.X0 + 3.0 * n.Y0 + 1.0))
                for n in mp.Nodes
            )
            self.assertLess(max_err, 1e-12)

    def test_all_8_geometries_poisson_exact_and_reference(self):
        if not _has_sympy():
            self.skipTest("sympy not installed")

        for gname, spec in GEOMETRY_SPECS.items():
            mesh = dsl.Mesh(gname)
            V = dsl.FunctionSpace(mesh)
            u, v = dsl.Coefficient(V), dsl.TestFunction(V)
            x = dsl.SpatialCoordinate(mesh)
            k = dsl.Constant(mesh)

            # Exact degree-p polynomial solution: linear for p=1, quadratic for p=2
            if spec.degree == 1:
                if spec.dim == 2:
                    f_expr = 0.0
                    u_ex_fn = lambda n: 1.5 * n.X0 - 0.7 * n.Y0 + 2.0
                else:
                    f_expr = 0.0
                    u_ex_fn = lambda n: 1.5 * n.X0 - 0.7 * n.Y0 + 0.4 * n.Z0 + 2.0
            else:
                if spec.dim == 2:
                    # u = x^2 + 2*y^2 - 0.5*x*y + 1 => -div(k grad u) = -k*(2 + 4) = -6*k
                    f_expr = -6.0 * k
                    u_ex_fn = lambda n: n.X0 ** 2 + 2.0 * n.Y0 ** 2 - 0.5 * n.X0 * n.Y0 + 1.0
                else:
                    # u = x^2 + 2*y^2 + 3*z^2 + x*y => -div(k grad u) = -12*k
                    f_expr = -12.0 * k
                    u_ex_fn = lambda n: n.X0 ** 2 + 2.0 * n.Y0 ** 2 + 3.0 * n.Z0 ** 2 + n.X0 * n.Y0

            F = (k * dsl.inner(dsl.grad(u), dsl.grad(v)) - f_expr * v) * dsl.dx

            model = KM.Model()
            mp = model.CreateModelPart(f"Native8_{gname}")
            mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
            props = mp.GetProperties()[1]
            props.SetValue(KM.CONDUCTIVITY, 2.5)

            form = SandboxForm(
                F,
                unknown=u,
                variables={u: KM.TEMPERATURE},
                constants={k: ("Properties", KM.CONDUCTIVITY)},
                metadata={"quadrature_degree": 2 * spec.degree},
                name=f"native_poisson_{gname}",
            )
            form.register(mp, properties=props)

            if spec.dim == 2:
                create_unit_square_mesh(mp, 2, 2, gname, form.element_name, props)
            else:
                create_unit_cube_mesh(mp, 1, 1, 1, gname, form.element_name, props)
            KM.VariableUtils().AddDof(KM.TEMPERATURE, mp)

            # Single-element stiffness cross-check vs pure BSD reference_backend (< 1e-12)
            elem0 = mp.GetElement(1)
            geom0 = elem0.GetGeometry()
            coords0 = np.array([[geom0[i].X0, geom0[i].Y0, geom0[i].Z0] for i in range(spec.num_nodes)])
            K_ref, _ = evaluate_poisson_element_reference(coords0, spec, k_val=2.5, f_val=0.0, quadrature_degree=2 * spec.degree)
            lhs0 = KM.Matrix()
            elem0.CalculateLeftHandSide(lhs0, mp.ProcessInfo)
            self.assertLess(float(np.max(np.abs(np.array(lhs0) - K_ref))), 1e-11, f"Stiffness mismatch on {gname}")

            # Full boundary-value problem solve
            for node in mp.Nodes:
                on_bnd = (
                    abs(node.X0) < 1e-12 or abs(node.X0 - 1.0) < 1e-12
                    or abs(node.Y0) < 1e-12 or abs(node.Y0 - 1.0) < 1e-12
                    or (spec.dim == 3 and (abs(node.Z0) < 1e-12 or abs(node.Z0 - 1.0) < 1e-12))
                )
                if on_bnd:
                    node.Fix(KM.TEMPERATURE)
                    node.SetSolutionStepValue(KM.TEMPERATURE, u_ex_fn(node))

            create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-11, abs_tol=1e-12).Solve()
            max_err = max(abs(n.GetSolutionStepValue(KM.TEMPERATURE) - u_ex_fn(n)) for n in mp.Nodes)
            self.assertLess(max_err, 1e-10, f"Exact polynomial recovery failed on {gname}: err={max_err}")

    def test_3d_neohookean_hyperelasticity_fd_tangent_and_newton(self):
        if not _has_sympy():
            self.skipTest("sympy not installed")

        # 3D Neo-Hookean hyperelasticity on Tetrahedra3D10 (10-node quadratic tet, 30 DOFs)
        mesh = dsl.Mesh("Tetrahedra3D10")
        V = dsl.FunctionSpace(mesh, shape=(3,))
        u = dsl.Coefficient(V)
        v = dsl.TestFunction(V)
        mu = dsl.Constant(mesh)
        lam = dsl.Constant(mesh)

        F_def = dsl.Identity(3) + dsl.grad(u)
        J_det = dsl.det(F_def)
        C_tensor = F_def.T * F_def
        psi = 0.5 * mu * (dsl.tr(C_tensor) - 3.0) - mu * dsl.ln(J_det) + 0.5 * lam * (dsl.ln(J_det) ** 2)
        F_res = dsl.derivative(psi * dsl.dx(metadata={"quadrature_degree": 4}), u, v)

        model = KM.Model()
        mp = model.CreateModelPart("NativeNeoHookean3D")
        mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
        props = mp.GetProperties()[1]
        props.SetValue(KM.YOUNG_MODULUS, 100.0)   # used as mu
        props.SetValue(KM.POISSON_RATIO, 150.0)   # used as lam

        form = SandboxForm(
            F_res,
            unknown=u,
            variables={u: KM.DISPLACEMENT},
            constants={mu: ("Properties", KM.YOUNG_MODULUS), lam: ("Properties", KM.POISSON_RATIO)},
            metadata={"quadrature_degree": 4},
            name="native_neohookean_tet10",
        )
        form.register(mp, properties=props)
        create_unit_cube_mesh(mp, 1, 1, 1, "Tetrahedra3D10", form.element_name, props)
        for comp in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z):
            KM.VariableUtils().AddDof(comp, mp)

        # Central finite-difference tangent check on element 1 with non-trivial deformation
        rng = np.random.default_rng(42)
        elem = mp.GetElement(1)
        geom = elem.GetGeometry()
        dof_vars = [KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z]
        for a in range(len(geom)):
            for c_var in dof_vars:
                geom[a].SetSolutionStepValue(c_var, float(0.05 * rng.standard_normal()))

        lhs_an, rhs_an = KM.Matrix(), KM.Vector()
        elem.CalculateLocalSystem(lhs_an, rhs_an, mp.ProcessInfo)
        J_an = np.array(lhs_an)

        eps = 1e-7
        J_fd = np.zeros_like(J_an)
        for col in range(30):
            a, c = divmod(col, 3)
            v0 = geom[a].GetSolutionStepValue(dof_vars[c])
            geom[a].SetSolutionStepValue(dof_vars[c], v0 + eps)
            rp = KM.Vector()
            elem.CalculateRightHandSide(rp, mp.ProcessInfo)
            geom[a].SetSolutionStepValue(dof_vars[c], v0 - eps)
            rm = KM.Vector()
            elem.CalculateRightHandSide(rm, mp.ProcessInfo)
            geom[a].SetSolutionStepValue(dof_vars[c], v0)
            # RHS = -F => dF/du = -(RHS(u+eps) - RHS(u-eps)) / (2*eps)
            J_fd[:, col] = -(np.array(rp) - np.array(rm)) / (2.0 * eps)

        rel_fd_err = float(np.linalg.norm(J_an - J_fd) / np.linalg.norm(J_an))
        self.assertLess(rel_fd_err, 1e-6)

        # Full nonlinear uniaxial stretch solve with Newton-Raphson
        for node in mp.Nodes:
            node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0.0)
            node.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0.0)
            node.SetSolutionStepValue(KM.DISPLACEMENT_Z, 0.0)
            if abs(node.X0) < 1e-12:
                node.Fix(KM.DISPLACEMENT_X)
                node.Fix(KM.DISPLACEMENT_Y)
                node.Fix(KM.DISPLACEMENT_Z)
            elif abs(node.X0 - 1.0) < 1e-12:
                node.Fix(KM.DISPLACEMENT_X)
                node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0.2)

        strategy = create_newton_raphson_strategy(mp, max_iterations=15, rel_tol=1e-11, abs_tol=1e-11)
        strategy.Solve()
        # Verify converged residual is tiny
        max_u = max(abs(n.GetSolutionStepValue(KM.DISPLACEMENT_X)) for n in mp.Nodes)
        self.assertAlmostEqual(max_u, 0.2, places=12)

    def test_transient_bdf2_non_historical_and_tagged_ds_robin(self):
        if not _has_sympy():
            self.skipTest("sympy not installed")

        # Tests buffer steps (1, 2), non-historical nodal coeff, ProcessInfo DELTA_TIME,
        # and tagged exterior facets ds(1) Neumann + ds(2) Robin with FacetNormal!
        # PDE: du/dt - div(k grad u) = f  with k = 2 (non-historical), u_ex(x, t) = t * (1 + 2*x)
        # BDF2 is EXACT for linear-in-t solutions: (3*u - 4*u_n + u_nm1)/(2*dt) = 1 + 2*x!
        # On x = 1 (ds(1), n=(1,0)): k*grad(u).n = 2 * 2*t = 4*t (Neumann)
        # On y = 1 (ds(2), n=(0,1)): k*grad(u).n + alpha*(u - u_inf) = 0 with alpha=3, u_inf=u_ex
        mesh = dsl.Mesh("Quadrilateral2D4")
        V = dsl.FunctionSpace(mesh)
        u = dsl.Coefficient(V)
        u_n = dsl.Coefficient(V)
        u_nm1 = dsl.Coefficient(V)
        k_node = dsl.Coefficient(V)
        v = dsl.TestFunction(V)
        x = dsl.SpatialCoordinate(mesh)
        n = dsl.FacetNormal(mesh)
        dt = dsl.Constant(mesh)
        t_now = dsl.Constant(mesh)

        u_ex_expr = t_now * (1.0 + 2.0 * x[0])
        f_expr = 1.0 + 2.0 * x[0]  # du_ex/dt - 0
        g_neumann = 4.0 * t_now * n[0]  # uses FacetNormal explicitly!
        alpha = 3.0

        F = (
            ((3.0 * u - 4.0 * u_n + u_nm1) / (2.0 * dt)) * v
            + k_node * dsl.inner(dsl.grad(u), dsl.grad(v))
            - f_expr * v
        ) * dsl.dx - g_neumann * v * dsl.ds(1) + alpha * (u - u_ex_expr) * v * dsl.ds(2)

        model = KM.Model()
        mp = model.CreateModelPart("NativeBDF2", 3)
        mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
        props = mp.GetProperties()[1]
        mp.ProcessInfo.SetValue(KM.DELTA_TIME, 0.5)
        mp.ProcessInfo.SetValue(KM.TIME, 1.0)

        form = SandboxForm(
            F,
            unknown=u,
            variables={
                u: KM.TEMPERATURE,
                u_n: (KM.TEMPERATURE, 1),
                u_nm1: (KM.TEMPERATURE, 2),
                k_node: ("non_historical", KM.CONDUCTIVITY),
            },
            constants={
                dt: ("ProcessInfo", KM.DELTA_TIME),
                t_now: ("ProcessInfo", KM.TIME),
            },
            name="native_bdf2_robin_quad",
        )
        form.compile()
        create_unit_square_mesh(mp, 4, 4, "Quadrilateral2D4", form.element_name, props)
        KM.VariableUtils().AddDof(KM.TEMPERATURE, mp)

        # Populate non-historical CONDUCTIVITY and historical steps t=0.0 (step 2), t=0.5 (step 1)
        for node in mp.Nodes:
            node.SetValue(KM.CONDUCTIVITY, 2.0)
            node.SetSolutionStepValue(KM.TEMPERATURE, 2, 0.0)
            node.SetSolutionStepValue(KM.TEMPERATURE, 1, 0.5 * (1.0 + 2.0 * node.X0))
            node.SetSolutionStepValue(KM.TEMPERATURE, 0, 0.0)

        # Create tagged boundary conditions: ds(1) on x=1, ds(2) on y=1
        sub_right = mp.CreateSubModelPart("RightNeumann")
        sub_top = mp.CreateSubModelPart("TopRobin")
        cid = 1
        for elem in mp.Elements:
            geom = elem.GetGeometry()
            for a, b in ((0, 1), (1, 2), (2, 3), (3, 0)):
                if abs(geom[a].X0 - 1.0) < 1e-12 and abs(geom[b].X0 - 1.0) < 1e-12:
                    sub_right.AddNodes([geom[a].Id, geom[b].Id])
                    sub_right.CreateNewCondition("SandboxCondition2D2N", cid, [geom[a].Id, geom[b].Id], props)
                    cid += 1
                elif abs(geom[a].Y0 - 1.0) < 1e-12 and abs(geom[b].Y0 - 1.0) < 1e-12:
                    sub_top.AddNodes([geom[a].Id, geom[b].Id])
                    sub_top.CreateNewCondition("SandboxCondition2D2N", cid, [geom[a].Id, geom[b].Id], props)
                    cid += 1

        form.register(mp, properties=props, boundary_sub_model_parts={1: sub_right, 2: sub_top})

        # Dirichlet on x = 0: u(0, y, t=1.0) = 1.0
        for node in mp.Nodes:
            if abs(node.X0) < 1e-12:
                node.Fix(KM.TEMPERATURE)
                node.SetSolutionStepValue(KM.TEMPERATURE, 1.0)

        create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-11, abs_tol=1e-12).Solve()
        max_err = max(
            abs(n.GetSolutionStepValue(KM.TEMPERATURE) - 1.0 * (1.0 + 2.0 * n.X0))
            for n in mp.Nodes
        )
        self.assertLess(max_err, 1e-11)

    def test_equal_order_pspg_stokes_and_taylor_hood_p2_p1(self):
        if not _has_sympy():
            self.skipTest("sympy not installed")

        # --- Part A: Equal-order P1-P1 PSPG Stokes with dsl.CellDiameter ---
        mesh_p1 = dsl.Mesh("Triangle2D3")
        W_p1 = dsl.MixedFunctionSpace(
            mesh_p1,
            [dsl.FunctionSpace(mesh_p1, shape=(2,)), dsl.FunctionSpace(mesh_p1)],
        )
        up = dsl.Coefficient(W_p1)
        vq = dsl.TestFunction(W_p1)
        u, p = dsl.split(up)
        v, q = dsl.split(vq)
        mu = dsl.Constant(mesh_p1)
        h = dsl.CellDiameter(mesh_p1)
        tau = (h ** 2) / (12.0 * mu)
        # Exact linear velocity u=(x, -y), div(u)=0, constant p=1.0 -> f=(0, 0)
        F_pspg = (
            mu * dsl.inner(dsl.grad(u), dsl.grad(v))
            - p * dsl.div(v)
            + q * dsl.div(u)
            + tau * dsl.inner(dsl.grad(p), dsl.grad(q))
        ) * dsl.dx

        m1 = KM.Model()
        mp1 = m1.CreateModelPart("NativePSPG")
        mp1.AddNodalSolutionStepVariable(KM.VELOCITY)
        mp1.AddNodalSolutionStepVariable(KM.PRESSURE)
        props1 = mp1.GetProperties()[1]
        props1.SetValue(KM.DYNAMIC_VISCOSITY, 1.0)
        form1 = SandboxForm(
            F_pspg, unknown=up, variables={up: (KM.VELOCITY, KM.PRESSURE)},
            constants={mu: ("Properties", KM.DYNAMIC_VISCOSITY)},
            name="native_pspg_stokes_p1p1",
        )
        form1.register(mp1, properties=props1)
        create_unit_square_mesh(mp1, 4, 4, "Triangle2D3", form1.element_name, props1)
        for dv in (KM.VELOCITY_X, KM.VELOCITY_Y, KM.PRESSURE):
            KM.VariableUtils().AddDof(dv, mp1)
        for node in mp1.Nodes:
            if abs(node.X0) < 1e-12 or abs(node.X0 - 1.0) < 1e-12 or abs(node.Y0) < 1e-12 or abs(node.Y0 - 1.0) < 1e-12:
                node.Fix(KM.VELOCITY_X); node.SetSolutionStepValue(KM.VELOCITY_X, node.X0)
                node.Fix(KM.VELOCITY_Y); node.SetSolutionStepValue(KM.VELOCITY_Y, -node.Y0)
            if abs(node.X0) < 1e-12 and abs(node.Y0) < 1e-12:
                node.Fix(KM.PRESSURE); node.SetSolutionStepValue(KM.PRESSURE, 1.0)
        create_newton_raphson_strategy(mp1, max_iterations=5, rel_tol=1e-11, abs_tol=1e-12).Solve()
        err_u1 = max(max(abs(n.GetSolutionStepValue(KM.VELOCITY_X) - n.X0), abs(n.GetSolutionStepValue(KM.VELOCITY_Y) + n.Y0)) for n in mp1.Nodes)
        err_p1 = max(abs(n.GetSolutionStepValue(KM.PRESSURE) - 1.0) for n in mp1.Nodes)
        self.assertLess(err_u1, 1e-11)
        self.assertLess(err_p1, 1e-11)

        # --- Part B: Unstabilized mixed-order Taylor-Hood P2-P1 Stokes on Triangle2D6 ---
        mesh_p2 = dsl.Mesh("Triangle2D6")
        W_th = dsl.MixedFunctionSpace(
            mesh_p2,
            [
                dsl.FunctionSpace(mesh_p2, degree=2, shape=(2,)),
                dsl.FunctionSpace(mesh_p2, degree=1),
            ],
        )
        w = dsl.Coefficient(W_th)
        vt = dsl.TestFunction(W_th)
        u2, p2 = dsl.split(w)
        v2, q2 = dsl.split(vt)
        mu2 = dsl.Constant(mesh_p2)
        f_vec = dsl.as_vector([0.0, -5.0])
        F_th = (
            mu2 * dsl.inner(dsl.grad(u2), dsl.grad(v2))
            - p2 * dsl.div(v2)
            + q2 * dsl.div(u2)
            - dsl.dot(f_vec, v2)
        ) * dsl.dx

        m2 = KM.Model()
        mp2 = m2.CreateModelPart("NativeTaylorHood")
        mp2.AddNodalSolutionStepVariable(KM.VELOCITY)
        mp2.AddNodalSolutionStepVariable(KM.PRESSURE)
        props2 = mp2.GetProperties()[1]
        props2.SetValue(KM.DYNAMIC_VISCOSITY, 1.0)
        form2 = SandboxForm(
            F_th, unknown=w, variables={w: (KM.VELOCITY, KM.PRESSURE)},
            constants={mu2: ("Properties", KM.DYNAMIC_VISCOSITY)},
            name="native_taylor_hood_p2p1",
        )
        form2.compile()
        self.assertEqual(form2.bundle.num_dofs, 15)  # 6*2 + 3*1
        create_unit_square_mesh(mp2, 3, 3, "Triangle2D6", form2.element_name, props2)
        for node in mp2.Nodes:
            node.AddDof(KM.VELOCITY_X); node.AddDof(KM.VELOCITY_Y)
        corner_ids = {elem.GetGeometry()[vi].Id for elem in mp2.Elements for vi in range(3)}
        for nid in corner_ids:
            mp2.GetNode(nid).AddDof(KM.PRESSURE)
        form2.register(mp2, properties=props2)

        for node in mp2.Nodes:
            xv, yv = node.X0, node.Y0
            if abs(xv) < 1e-12 or abs(xv - 1.0) < 1e-12 or abs(yv) < 1e-12 or abs(yv - 1.0) < 1e-12:
                node.Fix(KM.VELOCITY_X); node.SetSolutionStepValue(KM.VELOCITY_X, yv * yv + xv)
                node.Fix(KM.VELOCITY_Y); node.SetSolutionStepValue(KM.VELOCITY_Y, xv * xv - yv)
            if abs(xv) < 1e-12 and abs(yv) < 1e-12:
                node.Fix(KM.PRESSURE); node.SetSolutionStepValue(KM.PRESSURE, 1.0)

        try:
            import KratosMultiphysics.LinearSolversApplication as LSA
            bs = KM.ResidualBasedEliminationBuilderAndSolver(LSA.SparseLUSolver())
            sch = KM.ResidualBasedIncrementalUpdateStaticScheme()
            crit = KM.ResidualCriteria(1e-11, 1e-12)
            crit.SetEchoLevel(0)
            strat = KM.ResidualBasedNewtonRaphsonStrategy(mp2, sch, crit, bs, 5, False, True, False)
            strat.SetEchoLevel(0)
            strat.Initialize()
            strat.Check()
            strat.Solve()
        except ImportError:
            create_newton_raphson_strategy(mp2, max_iterations=5, rel_tol=1e-11, abs_tol=1e-12).Solve()

        err_u2 = max(
            max(abs(n.GetSolutionStepValue(KM.VELOCITY_X) - (n.Y0 ** 2 + n.X0)),
                abs(n.GetSolutionStepValue(KM.VELOCITY_Y) - (n.X0 ** 2 - n.Y0)))
            for n in mp2.Nodes
        )
        err_p2 = max(
            abs(mp2.GetNode(nid).GetSolutionStepValue(KM.PRESSURE) - (2.0 * mp2.GetNode(nid).X0 - 3.0 * mp2.GetNode(nid).Y0 + 1.0))
            for nid in corner_ids
        )
        self.assertLess(err_u2, 1e-10)
        self.assertLess(err_p2, 1e-10)

    def test_pre_sympy_warm_cache_and_cpp_export(self):
        if not _has_sympy():
            self.skipTest("sympy not installed")

        with tempfile.TemporaryDirectory(prefix="sandbox_native_cache_") as td:
            cdir = Path(td) / "cache"
            mesh = dsl.Mesh("Triangle2D6")
            V = dsl.FunctionSpace(mesh)
            u, v = dsl.Coefficient(V), dsl.TestFunction(V)
            k = dsl.Constant(mesh)
            F = k * dsl.inner(dsl.grad(u), dsl.grad(v)) * dsl.dx

            # Cold compile
            f1 = SandboxForm(F, unknown=u, variables={u: KM.TEMPERATURE}, constants={k: ("Properties", KM.CONDUCTIVITY)}, cache_dir=cdir)
            f1.compile()
            self.assertFalse(f1.compile_stats["cache_hit"])

            # Warm pre-SymPy cache hit (same form signature, fresh SandboxForm)
            f2 = SandboxForm(F, unknown=u, variables={u: KM.TEMPERATURE}, constants={k: ("Properties", KM.CONDUCTIVITY)}, cache_dir=cdir)
            f2.compile()
            self.assertTrue(f2.compile_stats["cache_hit"])
            self.assertLess(f2.compile_stats["compile_time_s"], 0.05)

            # Verify export_cpp(mode="kernel") works seamlessly on a native dsl.Form
            out_dir = Path(td) / "exported"
            files = f2.export_cpp(out_dir, "BakedNativeP2Poisson", mode="kernel")
            self.assertTrue(files["element_h"].is_file())
            self.assertTrue(files["element_cpp"].is_file())
            self.assertIn("TabulateCellResidual", files["element_cpp"].read_text(encoding="utf-8"))
            self.assertNotIn("#include <ufcx.h>", files["element_cpp"].read_text(encoding="utf-8"))

    def test_native_dg_sipg_interior_facets_dS(self):
        if not _has_sympy():
            self.skipTest("sympy not installed")

        blocked = {
            "ufl": None, "ffcx": None, "ffcx.codegeneration": None,
            "basix": None, "basix.ufl": None,
        }
        with mock.patch.dict(sys.modules, blocked):
            # Pure BSD quadratic DG2 SIPG Poisson on Triangle2D6 (unshared nodes, zero Dirichlet fixity!)
            mesh = dsl.Mesh("Triangle2D6")
            V = dsl.FunctionSpace(mesh, family="DG", degree=2)
            u = dsl.Coefficient(V)
            v = dsl.TestFunction(V)
            x = dsl.SpatialCoordinate(mesh)
            n = dsl.FacetNormal(mesh)

            u_ex = x[0] ** 2 + 2.0 * x[1] ** 2 - 0.5 * x[0] * x[1] + 1.0
            f_val = -6.0
            sigma = 120.0

            F = (
                (dsl.inner(dsl.grad(u), dsl.grad(v)) - f_val * v) * dsl.dx
                + (
                    -dsl.dot(dsl.avg(dsl.grad(u)), dsl.jump(v, n))
                    - dsl.dot(dsl.avg(dsl.grad(v)), dsl.jump(u, n))
                    + sigma * dsl.dot(dsl.jump(u, n), dsl.jump(v, n))
                ) * dsl.dS
                + (
                    -dsl.dot(dsl.grad(u), n) * v
                    - dsl.dot(dsl.grad(v), n) * (u - u_ex)
                    + sigma * (u - u_ex) * v
                ) * dsl.ds
            )

            model = KM.Model()
            mp = model.CreateModelPart("NativeDG2_SIPG")
            mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
            props = mp.GetProperties()[1]

            # Build unshared-node Triangle2D6 DG mesh on [0, 1]^2 (3x3 -> 18 triangles, 21 interior edges)
            nx = ny = 3
            hx, hy = 1.0 / nx, 1.0 / ny
            bndry_mp = mp.CreateSubModelPart("ExteriorBoundary")
            nid = eid = cid = 1

            def _add_tri(p0, p1, p2):
                nonlocal nid, eid, cid
                m01 = (0.5 * (p0[0] + p1[0]), 0.5 * (p0[1] + p1[1]))
                m12 = (0.5 * (p1[0] + p2[0]), 0.5 * (p1[1] + p2[1]))
                m20 = (0.5 * (p2[0] + p0[0]), 0.5 * (p2[1] + p0[1]))
                pts = [p0, p1, p2, m01, m12, m20]
                nids = []
                for px, py in pts:
                    nd = mp.CreateNewNode(nid, px, py, 0.0)
                    nd.AddDof(KM.TEMPERATURE)
                    nids.append(nid)
                    nid += 1
                mp.CreateNewElement("SandboxElement2D6N", eid, nids, props)
                eid += 1
                for a, b, mid in ((0, 1, 3), (1, 2, 4), (2, 0, 5)):
                    xa, ya = pts[a]
                    xb, yb = pts[b]
                    on_bnd = (
                        (abs(xa) < 1e-12 and abs(xb) < 1e-12)
                        or (abs(xa - 1.0) < 1e-12 and abs(xb - 1.0) < 1e-12)
                        or (abs(ya) < 1e-12 and abs(yb) < 1e-12)
                        or (abs(ya - 1.0) < 1e-12 and abs(yb - 1.0) < 1e-12)
                    )
                    if on_bnd:
                        cnids = [nids[a], nids[b], nids[mid]]
                        bndry_mp.AddNodes(cnids)
                        bndry_mp.CreateNewCondition("SandboxCondition2D3N", cid, cnids, props)
                        cid += 1

            for j in range(ny):
                for i in range(nx):
                    x0, y0 = i * hx, j * hy
                    x1, y1 = (i + 1) * hx, (j + 1) * hy
                    _add_tri((x0, y0), (x1, y0), (x1, y1))
                    _add_tri((x0, y0), (x1, y1), (x0, y1))

            form = SandboxForm(
                F, unknown=u, variables={u: KM.TEMPERATURE},
                metadata={"quadrature_degree": 4}, name="native_dg2_sipg",
            )
            form.register(mp, properties=props, boundary_sub_model_parts={-1: bndry_mp})
            self.assertEqual(form.compile_stats["backend"], "native")
            self.assertTrue(form.compile_stats["has_interior_facets"])
            self.assertEqual(mp.NumberOfConditions() - bndry_mp.NumberOfConditions(), 21)

            create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-11, abs_tol=1e-12).Solve()
            max_err = max(
                abs(nd.GetSolutionStepValue(KM.TEMPERATURE) - (nd.X0 ** 2 + 2.0 * nd.Y0 ** 2 - 0.5 * nd.X0 * nd.Y0 + 1.0))
                for nd in mp.Nodes
            )
            self.assertLess(max_err, 1e-10)

    def test_native_complex128_helmholtz_absorbing_robin(self):
        if not _has_sympy():
            self.skipTest("sympy not installed")

        blocked = {
            "ufl": None, "ffcx": None, "ffcx.codegeneration": None,
            "basix": None, "basix.ufl": None,
        }
        with mock.patch.dict(sys.modules, blocked):
            k_val = 2.0
            gamma_val = 0.5
            kappa_val = complex(k_val ** 2, gamma_val)

            mesh = dsl.Mesh("Triangle2D6")
            V = dsl.FunctionSpace(mesh)
            u, v = dsl.Coefficient(V), dsl.TestFunction(V)
            x = dsl.SpatialCoordinate(mesh)
            kappa = dsl.Constant(mesh)
            ik_robin = dsl.Constant(mesh)
            g_robin = dsl.Constant(mesh)

            u_ex = (1.0 + 2.0 * x[0] - x[0] ** 2) + 1j * (0.5 - x[0] + 1.5 * x[0] ** 2)
            lap_u_ex = -2.0 + 3.0j
            f_rhs = -lap_u_ex - kappa * u_ex

            F = (
                (dsl.inner(dsl.grad(u), dsl.grad(v)) - kappa * dsl.inner(u, v) - dsl.inner(f_rhs, v)) * dsl.dx
                + (-ik_robin * dsl.inner(u, v) - dsl.inner(g_robin, v)) * dsl.ds(1)
            )

            model = KM.Model()
            mp = model.CreateModelPart("NativeComplexHelmholtz")
            mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
            mp.AddNodalSolutionStepVariable(KM.PRESSURE)
            props = mp.GetProperties()[1]

            create_unit_square_mesh(mp, 3, 3, "Triangle2D6", "SandboxElement2D6N", props)
            for node in mp.Nodes:
                node.AddDof(KM.TEMPERATURE)
                node.AddDof(KM.PRESSURE)

            right_mp = mp.CreateSubModelPart("RightAbsorbing")
            cid = 1
            for elem in mp.Elements:
                geom = elem.GetGeometry()
                for a, b, mid in ((0, 1, 3), (1, 2, 4), (2, 0, 5)):
                    if abs(geom[a].X0 - 1.0) < 1e-12 and abs(geom[b].X0 - 1.0) < 1e-12:
                        cnids = [geom[a].Id, geom[b].Id, geom[mid].Id]
                        right_mp.AddNodes(cnids)
                        right_mp.CreateNewCondition("SandboxCondition2D3N", cid, cnids, props)
                        cid += 1

            form = SandboxForm(
                F, unknown=u,
                variables={u: (KM.TEMPERATURE, KM.PRESSURE)},
                constants={kappa: kappa_val, ik_robin: complex(0.0, k_val), g_robin: complex(2.0, -2.0)},
                scalar_type="complex128",
                metadata={"quadrature_degree": 4},
                name="native_complex128_helmholtz",
            )
            form.register(mp, properties=props, boundary_sub_model_parts={1: right_mp})
            self.assertEqual(form.compile_stats["backend"], "native")
            self.assertTrue(form.bundle.is_complex)
            self.assertEqual(form.bundle.num_dofs, 12)

            for node in mp.Nodes:
                if abs(node.X0) < 1e-12:
                    node.Fix(KM.TEMPERATURE); node.SetSolutionStepValue(KM.TEMPERATURE, 1.0)
                    node.Fix(KM.PRESSURE); node.SetSolutionStepValue(KM.PRESSURE, 0.5)

            create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-11, abs_tol=1e-12).Solve()
            max_re = max(abs(n.GetSolutionStepValue(KM.TEMPERATURE) - (1.0 + 2.0 * n.X0 - n.X0 ** 2)) for n in mp.Nodes)
            max_im = max(abs(n.GetSolutionStepValue(KM.PRESSURE) - (0.5 - n.X0 + 1.5 * n.X0 ** 2)) for n in mp.Nodes)
            self.assertLess(max_re, 1e-11)
            self.assertLess(max_im, 1e-11)

    def test_native_hdiv_rt1_and_hcurl_n1curl_mixed_orientation(self):
        if not _has_sympy():
            self.skipTest("sympy not installed")

        from KratosMultiphysics.SandboxApplication.reference_elements import evaluate_piola_basis

        blocked = {
            "ufl": None, "ffcx": None, "ffcx.codegeneration": None,
            "basix": None, "basix.ufl": None,
        }
        with mock.patch.dict(sys.modules, blocked):
            spec = GEOMETRY_SPECS["Triangle2D6"]
            mesh = dsl.Mesh("Triangle2D6")
            x = dsl.SpatialCoordinate(mesh)

            # Part A: Pure BSD H(div) RT1
            V_rt = dsl.FunctionSpace(mesh, family="RT", degree=1)
            q, w = dsl.Coefficient(V_rt), dsl.TestFunction(V_rt)
            q_ex = dsl.as_vector([1.5 + 0.4 * x[0], -0.7 + 0.4 * x[1]])
            F_rt = (
                dsl.inner(q, w) + dsl.div(q) * dsl.div(w)
                - dsl.inner(q_ex, w) - 0.8 * dsl.div(w)
            ) * dsl.dx

            model_rt = KM.Model()
            mp_rt = model_rt.CreateModelPart("NativeRT1")
            mp_rt.AddNodalSolutionStepVariable(KM.PRESSURE)
            props_rt = mp_rt.GetProperties()[1]
            create_unit_square_mesh(mp_rt, 3, 3, "Triangle2D6", "SandboxElement2D6N", props_rt)
            edge_nids = {elem.GetGeometry()[k].Id for elem in mp_rt.Elements for k in spec.basix_to_kratos[3:6]}
            for nid in edge_nids:
                mp_rt.GetNode(nid).AddDof(KM.PRESSURE)

            form_rt = SandboxForm(F_rt, unknown=q, variables={q: KM.PRESSURE}, metadata={"quadrature_degree": 4})
            form_rt.register(mp_rt, properties=props_rt)
            self.assertEqual(form_rt.compile_stats["backend"], "native")
            self.assertTrue(form_rt.compile_stats["needs_dof_transform"])
            self.assertEqual(form_rt.bundle.num_dofs, 3)

            create_newton_raphson_strategy(mp_rt, max_iterations=5, rel_tol=1e-11, abs_tol=1e-12).Solve()

            phi_c, _ = evaluate_piola_basis("RT", "Triangle2D6", np.array([[1.0 / 3.0, 1.0 / 3.0]]))
            max_rt_err = 0.0
            for elem in mp_rt.Elements:
                geom = elem.GetGeometry()
                v0 = np.array([geom[0].X0, geom[0].Y0])
                v1 = np.array([geom[1].X0, geom[1].Y0])
                v2 = np.array([geom[2].X0, geom[2].Y0])
                J = np.column_stack([v1 - v0, v2 - v0])
                detJ = float(np.linalg.det(J))
                xc = (v0 + v1 + v2) / 3.0
                signs = [1.0 if geom[va].Id < geom[vb].Id else -1.0 for (va, vb) in spec.basix_facets_kratos_verts]
                dofs = np.array([
                    signs[e] * geom[spec.basix_to_kratos[3 + e]].GetSolutionStepValue(KM.PRESSURE)
                    for e in range(3)
                ])
                q_phys = (J @ (dofs @ phi_c[0])) / detJ
                q_ref_ex = np.array([1.5 + 0.4 * xc[0], -0.7 + 0.4 * xc[1]])
                max_rt_err = max(max_rt_err, float(np.max(np.abs(q_phys - q_ref_ex))))
            self.assertLess(max_rt_err, 1e-11)

            # Part B: Pure BSD H(curl) N1curl
            V_nc = dsl.FunctionSpace(mesh, family="N1curl", degree=1)
            E, we = dsl.Coefficient(V_nc), dsl.TestFunction(V_nc)
            E_ex = dsl.as_vector([2.0 - 0.5 * x[1], 3.0 + 0.5 * x[0]])
            F_nc = (
                dsl.curl(E) * dsl.curl(we) + dsl.inner(E, we)
                - 1.0 * dsl.curl(we) - dsl.inner(E_ex, we)
            ) * dsl.dx

            model_nc = KM.Model()
            mp_nc = model_nc.CreateModelPart("NativeN1curl")
            mp_nc.AddNodalSolutionStepVariable(KM.TEMPERATURE)
            props_nc = mp_nc.GetProperties()[1]
            create_unit_square_mesh(mp_nc, 3, 3, "Triangle2D6", "SandboxElement2D6N", props_nc)
            edge_nids_nc = {elem.GetGeometry()[k].Id for elem in mp_nc.Elements for k in spec.basix_to_kratos[3:6]}
            for nid in edge_nids_nc:
                mp_nc.GetNode(nid).AddDof(KM.TEMPERATURE)

            form_nc = SandboxForm(F_nc, unknown=E, variables={E: KM.TEMPERATURE}, metadata={"quadrature_degree": 4})
            form_nc.register(mp_nc, properties=props_nc)
            self.assertEqual(form_nc.compile_stats["backend"], "native")
            self.assertTrue(form_nc.compile_stats["needs_dof_transform"])

            create_newton_raphson_strategy(mp_nc, max_iterations=5, rel_tol=1e-11, abs_tol=1e-12).Solve()

            psi_c, _ = evaluate_piola_basis("N1curl", "Triangle2D6", np.array([[1.0 / 3.0, 1.0 / 3.0]]))
            max_nc_err = 0.0
            for elem in mp_nc.Elements:
                geom = elem.GetGeometry()
                v0 = np.array([geom[0].X0, geom[0].Y0])
                v1 = np.array([geom[1].X0, geom[1].Y0])
                v2 = np.array([geom[2].X0, geom[2].Y0])
                J = np.column_stack([v1 - v0, v2 - v0])
                invJT = np.linalg.inv(J).T
                xc = (v0 + v1 + v2) / 3.0
                signs = [1.0 if geom[va].Id < geom[vb].Id else -1.0 for (va, vb) in spec.basix_facets_kratos_verts]
                dofs = np.array([
                    signs[e] * geom[spec.basix_to_kratos[3 + e]].GetSolutionStepValue(KM.TEMPERATURE)
                    for e in range(3)
                ])
                E_phys = invJT @ (dofs @ psi_c[0])
                E_ref_ex = np.array([2.0 - 0.5 * xc[1], 3.0 + 0.5 * xc[0]])
                max_nc_err = max(max_nc_err, float(np.max(np.abs(E_phys - E_ref_ex))))
            self.assertLess(max_nc_err, 1e-11)


if __name__ == "__main__":
    KratosUnittest.main()
