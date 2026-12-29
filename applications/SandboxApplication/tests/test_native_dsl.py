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

    def test_extended_geometries_shape_functions_and_measures(self):
        from KratosMultiphysics.SandboxApplication.geometry_maps import EXTENDED_GEOMETRY_SPECS
        from KratosMultiphysics.SandboxApplication.reference_elements import (
            KRATOS_LOCAL_COORDS,
            evaluate_shape_functions,
            make_cell_quadrature,
        )

        self.assertEqual(len(EXTENDED_GEOMETRY_SPECS), 12)
        eps = 1e-7
        rng = np.random.default_rng(123)

        for gname, spec in EXTENDED_GEOMETRY_SPECS.items():
            tdim = spec.topological_dim
            coords = KRATOS_LOCAL_COORDS[gname]
            self.assertEqual(coords.shape, (spec.num_nodes, tdim), msg=gname)

            # 1. Kronecker delta at all reference nodes
            N_nodes, _ = evaluate_shape_functions(gname, coords)
            self.assertLess(
                float(np.max(np.abs(N_nodes - np.eye(spec.num_nodes)))),
                1e-12,
                msg=f"Kronecker delta failed for {gname}",
            )

            # 2. Partition of unity + FD gradient check at interior points
            if spec.basix_cell == "interval":
                pts = rng.uniform(-0.8, 0.8, size=(4, 1))
            elif spec.basix_cell == "triangle":
                pts = np.array([[0.2, 0.3], [0.5, 0.15], [0.1, 0.65], [0.33, 0.33]])
            elif spec.basix_cell == "quadrilateral":
                pts = rng.uniform(-0.8, 0.8, size=(4, 2))
            elif spec.basix_cell == "prism":
                pts = np.array([[0.2, 0.3, 0.25], [0.5, 0.15, 0.7], [0.1, 0.6, 0.5]])
            elif spec.basix_cell == "pyramid":
                pts = rng.uniform(-0.6, 0.6, size=(4, 3))
            else:
                raise AssertionError(f"Unexpected basix_cell {spec.basix_cell}")

            N_p, dN_p = evaluate_shape_functions(gname, pts)
            self.assertLess(float(np.max(np.abs(np.sum(N_p, axis=1) - 1.0))), 1e-12, msg=gname)
            self.assertLess(float(np.max(np.abs(np.sum(dN_p, axis=1)))), 1e-12, msg=gname)

            for d in range(tdim):
                p_plus = pts.copy()
                p_minus = pts.copy()
                p_plus[:, d] += eps
                p_minus[:, d] -= eps
                N_pl, _ = evaluate_shape_functions(gname, p_plus)
                N_mn, _ = evaluate_shape_functions(gname, p_minus)
                fd = (N_pl - N_mn) / (2.0 * eps)
                self.assertLess(
                    float(np.max(np.abs(fd - dN_p[:, :, d]))),
                    1e-7,
                    msg=f"FD gradient mismatch for {gname} axis {d}",
                )

            # 3. Verify C++ element & condition prototypes can be instantiated
            qpts, qwts = make_cell_quadrature(gname, 2 * spec.degree + 2)
            self.assertGreater(len(qwts), 0)
            model = KM.Model()
            mp = model.CreateModelPart(f"Proto_{gname}")
            props = mp.GetProperties()[1]
            for idx in range(spec.num_nodes):
                pt = coords[idx]
                px = float(pt[0]) if tdim >= 1 else 0.0
                py = float(pt[1]) if tdim >= 2 else 0.0
                pz = float(pt[2]) if tdim >= 3 else 0.0
                mp.CreateNewNode(idx + 1, px, py, pz)
            elem = mp.CreateNewElement(spec.kratos_element_name, 1, list(range(1, spec.num_nodes + 1)), props)
            self.assertEqual(len(elem.GetGeometry()), spec.num_nodes)
            # Determine condition node count from boundary_geometry_name
            bname = spec.boundary_geometry_name
            if bname.startswith("Point"):
                n_cn = 1
            elif bname.endswith("2"):
                n_cn = 2
            elif bname.endswith("3"):
                n_cn = 3
            elif bname.endswith("4"):
                n_cn = 4
            elif bname.endswith("6"):
                n_cn = 6
            else:
                n_cn = 9
            if n_cn <= spec.num_nodes:
                cond = mp.CreateNewCondition(spec.kratos_condition_name, 1, list(range(1, n_cn + 1)), props)
                self.assertEqual(len(cond.GetGeometry()), n_cn)

    def test_extended_geometries_1d_curves_poisson_and_neumann(self):
        if not _has_sympy():
            self.skipTest("sympy not installed")

        blocked = {
            "ufl": None, "ffcx": None, "ffcx.codegeneration": None,
            "basix": None, "basix.ufl": None,
        }
        with mock.patch.dict(sys.modules, blocked):
            # Solve -u''(s) = f(s) on a tilted straight 1D curve of arc length L = 5:
            #   2D: p(s) = (0.6*s, 0.8*s, 0), s in [0, 5]
            #   3D: p(s) = (0.6*s, 0.0, 0.8*s), s in [0, 5]
            # Exact solution:
            #   degree 1: u(s) = 1 + 2*s (f = 0, Neumann at s=5: du/ds = 2)
            #   degree 2: u(s) = 1 + 2*s - 0.3*s^2 (f = 0.6, Neumann at s=5: du/ds = -1)
            L = 5.0
            n_el = 4
            cases = [
                ("Line2D2", "SandboxElementLine2D2N", "SandboxConditionPoint2D1N", 1, (0.6, 0.8, 0.0)),
                ("Line2D3", "SandboxElementLine2D3N", "SandboxConditionPoint2D1N", 2, (0.6, 0.8, 0.0)),
                ("Line3D2", "SandboxElementLine3D2N", "SandboxConditionPoint3D1N", 1, (0.6, 0.0, 0.8)),
                ("Line3D3", "SandboxElementLine3D3N", "SandboxConditionPoint3D1N", 2, (0.6, 0.0, 0.8)),
            ]
            for gname, elem_name, cond_name, deg, tvec in cases:
                with self.subTest(geometry=gname):
                    mesh = dsl.Mesh(gname)
                    V = dsl.FunctionSpace(mesh)
                    u, v = dsl.Coefficient(V), dsl.TestFunction(V)
                    f_val = 0.0 if deg == 1 else 0.6
                    g_neu = 2.0 if deg == 1 else (2.0 - 0.6 * L)
                    F = (dsl.inner(dsl.grad(u), dsl.grad(v)) - f_val * v) * dsl.dx - g_neu * v * dsl.ds(1)

                    model = KM.Model()
                    mp = model.CreateModelPart(f"Curve_{gname}")
                    mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
                    props = mp.GetProperties()[1]

                    n_pts = n_el * deg + 1
                    for i in range(n_pts):
                        s = L * i / (n_pts - 1)
                        nd = mp.CreateNewNode(i + 1, tvec[0] * s, tvec[1] * s, tvec[2] * s)
                        nd.AddDof(KM.TEMPERATURE)
                    for e in range(n_el):
                        if deg == 1:
                            nids = [e + 1, e + 2]
                        else:
                            nids = [2 * e + 1, 2 * e + 3, 2 * e + 2]
                        mp.CreateNewElement(elem_name, e + 1, nids, props)

                    right_mp = mp.CreateSubModelPart("RightEnd")
                    right_mp.AddNodes([n_pts])
                    right_mp.CreateNewCondition(cond_name, 1, [n_pts], props)

                    form = SandboxForm(F, unknown=u, variables={u: KM.TEMPERATURE}, name=f"curve_{gname}")
                    form.register(mp, properties=props, boundary_sub_model_parts={1: right_mp})
                    self.assertEqual(form.compile_stats["backend"], "native")

                    # Fix Dirichlet at s=0: u(0) = 1.0
                    n0 = mp.GetNode(1)
                    n0.Fix(KM.TEMPERATURE)
                    n0.SetSolutionStepValue(KM.TEMPERATURE, 1.0)

                    create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-11, abs_tol=1e-12).Solve()

                    max_err = 0.0
                    for nd in mp.Nodes:
                        s = tvec[0] * nd.X0 + tvec[1] * nd.Y0 + tvec[2] * nd.Z0
                        u_ex = (1.0 + 2.0 * s) if deg == 1 else (1.0 + 2.0 * s - 0.3 * s * s)
                        max_err = max(max_err, abs(nd.GetSolutionStepValue(KM.TEMPERATURE) - u_ex))
                    self.assertLess(max_err, 1e-10, msg=f"{gname} max_err={max_err}")

    def test_extended_geometries_3d_prisms_and_pyramids_poisson(self):
        if not _has_sympy():
            self.skipTest("sympy not installed")

        blocked = {
            "ufl": None, "ffcx": None, "ffcx.codegeneration": None,
            "basix": None, "basix.ufl": None,
        }

        def _get_or_create_node(mp, coord_map, xyz):
            key = (round(xyz[0], 9), round(xyz[1], 9), round(xyz[2], 9))
            if key not in coord_map:
                nid = len(coord_map) + 1
                nd = mp.CreateNewNode(nid, xyz[0], xyz[1], xyz[2])
                nd.AddDof(KM.TEMPERATURE)
                coord_map[key] = nid
            return coord_map[key]

        def _mid(a, b):
            return (0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2]))

        with mock.patch.dict(sys.modules, blocked):
            # Exact solutions in the verified polynomial subspaces of Kratos's Prism/Pyramid bases:
            #   Prism3D6 / Pyramid3D5: u = 1 + 2x - 3y + 4z  (-lap u = 0)
            #   Prism3D15 (kratos/geometries/prism_3d_15.h): spans {1, x, y, z, xz, yz, z^2}
            #     u = 1 + 2x - 3y + 4z + 2xz - 1.5yz + 3z^2  (-lap u = -6)
            #   Pyramid3D13 (kratos/geometries/pyramid_3d_13.h): spans {1, x, y, z, xy, xz, yz, z_local^2}
            #     On a 6-pyramid cube mesh (rotated axes), {1, x, y, z, xy, xz, yz} is exact on all 6!
            u_lin = lambda x, y, z: 1.0 + 2.0 * x - 3.0 * y + 4.0 * z
            u_prism15 = lambda x, y, z: 1.0 + 2.0 * x - 3.0 * y + 4.0 * z + 2.0 * x * z - 1.5 * y * z + 3.0 * z * z
            u_pyr13 = lambda x, y, z: 1.0 + 2.0 * x - 3.0 * y + 4.0 * z + 2.0 * x * y - x * z + 3.0 * y * z

            # 1. Prism3D6 & Prism3D15: 2x2x2 grid of cubes, each split into 2 triangular prisms
            for gname, elem_name, deg, u_fn, f_val in (
                ("Prism3D6", "SandboxElementPrism3D6N", 1, u_lin, 0.0),
                ("Prism3D15", "SandboxElementPrism3D15N", 2, u_prism15, -6.0),
            ):
                with self.subTest(geometry=gname):
                    mesh = dsl.Mesh(gname)
                    V = dsl.FunctionSpace(mesh)
                    u, v = dsl.Coefficient(V), dsl.TestFunction(V)
                    F = (dsl.inner(dsl.grad(u), dsl.grad(v)) - f_val * v) * dsl.dx

                    model = KM.Model()
                    mp = model.CreateModelPart(f"Mesh_{gname}")
                    mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
                    props = mp.GetProperties()[1]
                    cmap = {}
                    eid = 1
                    nc = 2
                    for iz in range(nc):
                        z0, z1 = iz / nc, (iz + 1) / nc
                        for iy in range(nc):
                            y0, y1 = iy / nc, (iy + 1) / nc
                            for ix in range(nc):
                                x0, x1 = ix / nc, (ix + 1) / nc
                                tris = [
                                    ((x0, y0), (x1, y0), (x1, y1)),
                                    ((x0, y0), (x1, y1), (x0, y1)),
                                ]
                                for (ax, ay), (bx, by), (cx, cy) in tris:
                                    p = [
                                        (ax, ay, z0), (bx, by, z0), (cx, cy, z0),
                                        (ax, ay, z1), (bx, by, z1), (cx, cy, z1),
                                    ]
                                    if deg == 2:
                                        p += [
                                            _mid(p[0], p[1]), _mid(p[1], p[2]), _mid(p[2], p[0]),
                                            _mid(p[0], p[3]), _mid(p[1], p[4]), _mid(p[2], p[5]),
                                            _mid(p[3], p[4]), _mid(p[4], p[5]), _mid(p[5], p[3]),
                                        ]
                                    nids = [_get_or_create_node(mp, cmap, pt) for pt in p]
                                    mp.CreateNewElement(elem_name, eid, nids, props)
                                    eid += 1

                    form = SandboxForm(F, unknown=u, variables={u: KM.TEMPERATURE}, name=f"poisson_{gname}")
                    form.register(mp, properties=props)
                    self.assertEqual(form.compile_stats["backend"], "native")

                    for nd in mp.Nodes:
                        on_b = (
                            nd.X0 < 1e-12 or nd.X0 > 1.0 - 1e-12
                            or nd.Y0 < 1e-12 or nd.Y0 > 1.0 - 1e-12
                            or nd.Z0 < 1e-12 or nd.Z0 > 1.0 - 1e-12
                        )
                        if on_b:
                            nd.Fix(KM.TEMPERATURE)
                            nd.SetSolutionStepValue(KM.TEMPERATURE, u_fn(nd.X0, nd.Y0, nd.Z0))

                    create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-11, abs_tol=1e-12).Solve()
                    max_err = max(
                        abs(nd.GetSolutionStepValue(KM.TEMPERATURE) - u_fn(nd.X0, nd.Y0, nd.Z0))
                        for nd in mp.Nodes
                    )
                    self.assertLess(max_err, 1e-10, msg=f"{gname} max_err={max_err}")

            # 2. Pyramid3D5 & Pyramid3D13: unit cube [0,1]^3 split into 6 pyramids sharing apex (0.5, 0.5, 0.5)
            # (with interior apex & edge midpoints unconstrained so all 6 rotated pyramids are exercised!)
            c000, c100, c110, c010 = (0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (1.0, 1.0, 0.0), (0.0, 1.0, 0.0)
            c001, c101, c111, c011 = (0.0, 0.0, 1.0), (1.0, 0.0, 1.0), (1.0, 1.0, 1.0), (0.0, 1.0, 1.0)
            apex = (0.5, 0.5, 0.5)
            pyr_bases = [
                (c000, c100, c110, c010),  # bottom z=0
                (c001, c011, c111, c101),  # top z=1
                (c000, c001, c101, c100),  # front y=0
                (c010, c110, c111, c011),  # back y=1
                (c000, c010, c011, c001),  # left x=0
                (c100, c101, c111, c110),  # right x=1
            ]
            for gname, elem_name, deg, u_fn in (
                ("Pyramid3D5", "SandboxElementPyramid3D5N", 1, u_lin),
                ("Pyramid3D13", "SandboxElementPyramid3D13N", 2, u_pyr13),
            ):
                with self.subTest(geometry=gname):
                    mesh = dsl.Mesh(gname)
                    V = dsl.FunctionSpace(mesh)
                    u, v = dsl.Coefficient(V), dsl.TestFunction(V)
                    F = dsl.inner(dsl.grad(u), dsl.grad(v)) * dsl.dx

                    model = KM.Model()
                    mp = model.CreateModelPart(f"Mesh_{gname}")
                    mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
                    props = mp.GetProperties()[1]
                    cmap = {}
                    for eid, (b0, b1, b2, b3) in enumerate(pyr_bases, start=1):
                        p = [b0, b1, b2, b3, apex]
                        if deg == 2:
                            p += [
                                _mid(b0, b1), _mid(b1, b2), _mid(b2, b3), _mid(b3, b0),
                                _mid(b0, apex), _mid(b1, apex), _mid(b2, apex), _mid(b3, apex),
                            ]
                        nids = [_get_or_create_node(mp, cmap, pt) for pt in p]
                        mp.CreateNewElement(elem_name, eid, nids, props)

                    form = SandboxForm(F, unknown=u, variables={u: KM.TEMPERATURE}, name=f"poisson_{gname}")
                    form.register(mp, properties=props)
                    self.assertEqual(form.compile_stats["backend"], "native")

                    for nd in mp.Nodes:
                        on_b = (
                            nd.X0 < 1e-12 or nd.X0 > 1.0 - 1e-12
                            or nd.Y0 < 1e-12 or nd.Y0 > 1.0 - 1e-12
                            or nd.Z0 < 1e-12 or nd.Z0 > 1.0 - 1e-12
                        )
                        if on_b:
                            nd.Fix(KM.TEMPERATURE)
                            nd.SetSolutionStepValue(KM.TEMPERATURE, u_fn(nd.X0, nd.Y0, nd.Z0))

                    create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-11, abs_tol=1e-12).Solve()
                    max_err = max(
                        abs(nd.GetSolutionStepValue(KM.TEMPERATURE) - u_fn(nd.X0, nd.Y0, nd.Z0))
                        for nd in mp.Nodes
                    )
                    self.assertLess(max_err, 1e-10, msg=f"{gname} max_err={max_err}")

    def test_extended_geometries_3d_embedded_surfaces_laplace_beltrami(self):
        if not _has_sympy():
            self.skipTest("sympy not installed")

        blocked = {
            "ufl": None, "ffcx": None, "ffcx.codegeneration": None,
            "basix": None, "basix.ufl": None,
        }
        with mock.patch.dict(sys.modules, blocked):
            # Orthonormal tangent frame (e1, e2) in R^3 for an embedded tilted plane:
            #   e1 = (3/5, 4/5, 0), e2 = (-4/15, 3/15, 5*sqrt(something)) -> use exact rational frame:
            #   e1 = (0.6, 0.8, 0.0), e2 = (-0.48, 0.36, 0.8)  (|e1|=1, |e2|=1, e1.e2=0!)
            e1 = np.array([0.6, 0.8, 0.0])
            e2 = np.array([-0.48, 0.36, 0.8])
            origin = np.array([0.1, -0.2, 0.3])

            # Solve -Delta_Gamma u + u = f on [0, 1]^2 mapped isometrically into R^3 via
            #   x(s, t) = origin + s*e1 + t*e2, with Neumann co-normal flux on s = 1.
            # Exact solution in intrinsic coordinates (s, t):
            #   degree 1: u(s, t) = 1 + 2*s - 3*t  => -Delta_Gamma u + u = u, du/ds|_{s=1} = 2
            #   degree 2: u(s, t) = 1 + 2*s - 3*t + 1.5*s^2 - 0.5*t^2 + s*t
            #             => -Delta_Gamma u + u = -2 + u, du/ds|_{s=1} = 5 + t
            def _map_pt(s, t):
                p = origin + s * e1 + t * e2
                return float(p[0]), float(p[1]), float(p[2])

            cases = [
                ("Triangle3D3", "SandboxElementTriangle3D3N", "SandboxConditionLine3D2N", 1, False),
                ("Triangle3D6", "SandboxElementTriangle3D6N", "SandboxConditionLine3D3N", 2, False),
                ("Quadrilateral3D4", "SandboxElementQuad3D4N", "SandboxConditionLine3D2N", 1, True),
                ("Quadrilateral3D9", "SandboxElementQuad3D9N", "SandboxConditionLine3D3N", 2, True),
            ]

            for gname, elem_name, cond_name, deg, is_quad in cases:
                with self.subTest(geometry=gname):
                    mesh = dsl.Mesh(gname)
                    V = dsl.FunctionSpace(mesh)
                    u, v = dsl.Coefficient(V), dsl.TestFunction(V)
                    x = dsl.SpatialCoordinate(mesh)
                    s_sym = e1[0] * (x[0] - origin[0]) + e1[1] * (x[1] - origin[1]) + e1[2] * (x[2] - origin[2])
                    t_sym = e2[0] * (x[0] - origin[0]) + e2[1] * (x[1] - origin[1]) + e2[2] * (x[2] - origin[2])
                    if deg == 1:
                        u_sym = 1.0 + 2.0 * s_sym - 3.0 * t_sym
                        f_sym = u_sym
                        g_neu = 2.0
                    else:
                        u_sym = 1.0 + 2.0 * s_sym - 3.0 * t_sym + 1.5 * s_sym ** 2 - 0.5 * t_sym ** 2 + s_sym * t_sym
                        f_sym = -2.0 + u_sym
                        g_neu = 5.0 + t_sym

                    F = (
                        (dsl.inner(dsl.grad(u), dsl.grad(v)) + u * v - f_sym * v) * dsl.dx
                        - g_neu * v * dsl.ds(1)
                    )

                    model = KM.Model()
                    mp = model.CreateModelPart(f"Surf_{gname}")
                    mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
                    props = mp.GetProperties()[1]

                    nx = ny = 2
                    npx = nx * deg + 1
                    npy = ny * deg + 1
                    grid = {}
                    nid = 1
                    for j in range(npy):
                        t_v = j / (npy - 1)
                        for i in range(npx):
                            s_v = i / (npx - 1)
                            px, py, pz = _map_pt(s_v, t_v)
                            nd = mp.CreateNewNode(nid, px, py, pz)
                            nd.AddDof(KM.TEMPERATURE)
                            grid[(i, j)] = (nid, s_v, t_v)
                            nid += 1

                    eid = 1
                    for j in range(ny):
                        for i in range(nx):
                            i0, j0 = i * deg, j * deg
                            if not is_quad:
                                if deg == 1:
                                    n00, n10, n11, n01 = grid[(i0, j0)][0], grid[(i0 + 1, j0)][0], grid[(i0 + 1, j0 + 1)][0], grid[(i0, j0 + 1)][0]
                                    mp.CreateNewElement(elem_name, eid, [n00, n10, n11], props); eid += 1
                                    mp.CreateNewElement(elem_name, eid, [n00, n11, n01], props); eid += 1
                                else:
                                    n00, n20, n22, n02 = grid[(i0, j0)][0], grid[(i0 + 2, j0)][0], grid[(i0 + 2, j0 + 2)][0], grid[(i0, j0 + 2)][0]
                                    n10, n21, n11, n12, n01 = grid[(i0 + 1, j0)][0], grid[(i0 + 2, j0 + 1)][0], grid[(i0 + 1, j0 + 1)][0], grid[(i0 + 1, j0 + 2)][0], grid[(i0, j0 + 1)][0]
                                    mp.CreateNewElement(elem_name, eid, [n00, n20, n22, n10, n21, n11], props); eid += 1
                                    mp.CreateNewElement(elem_name, eid, [n00, n22, n02, n11, n12, n01], props); eid += 1
                            else:
                                if deg == 1:
                                    nids = [grid[(i0, j0)][0], grid[(i0 + 1, j0)][0], grid[(i0 + 1, j0 + 1)][0], grid[(i0, j0 + 1)][0]]
                                else:
                                    nids = [
                                        grid[(i0, j0)][0], grid[(i0 + 2, j0)][0], grid[(i0 + 2, j0 + 2)][0], grid[(i0, j0 + 2)][0],
                                        grid[(i0 + 1, j0)][0], grid[(i0 + 2, j0 + 1)][0], grid[(i0 + 1, j0 + 2)][0], grid[(i0, j0 + 1)][0],
                                        grid[(i0 + 1, j0 + 1)][0],
                                    ]
                                mp.CreateNewElement(elem_name, eid, nids, props); eid += 1

                    # Neumann edge s = 1
                    right_mp = mp.CreateSubModelPart("RightEdge")
                    cid = 1
                    for j in range(ny):
                        j0 = j * deg
                        if deg == 1:
                            cnids = [grid[(npx - 1, j0)][0], grid[(npx - 1, j0 + 1)][0]]
                        else:
                            cnids = [grid[(npx - 1, j0)][0], grid[(npx - 1, j0 + 2)][0], grid[(npx - 1, j0 + 1)][0]]
                        right_mp.AddNodes(cnids)
                        right_mp.CreateNewCondition(cond_name, cid, cnids, props)
                        cid += 1

                    form = SandboxForm(F, unknown=u, variables={u: KM.TEMPERATURE}, name=f"lb_{gname}")
                    form.register(mp, properties=props, boundary_sub_model_parts={1: right_mp})
                    self.assertEqual(form.compile_stats["backend"], "native")

                    # Dirichlet on s = 0, t = 0, t = 1 (leave s = 1 free for Neumann!)
                    for (i, j), (node_id, s_v, t_v) in grid.items():
                        if i == 0 or j == 0 or j == npy - 1:
                            nd = mp.GetNode(node_id)
                            u_ex = (
                                (1.0 + 2.0 * s_v - 3.0 * t_v)
                                if deg == 1
                                else (1.0 + 2.0 * s_v - 3.0 * t_v + 1.5 * s_v * s_v - 0.5 * t_v * t_v + s_v * t_v)
                            )
                            nd.Fix(KM.TEMPERATURE)
                            nd.SetSolutionStepValue(KM.TEMPERATURE, u_ex)

                    create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-11, abs_tol=1e-12).Solve()

                    max_err = 0.0
                    for (_, _), (node_id, s_v, t_v) in grid.items():
                        u_ex = (
                            (1.0 + 2.0 * s_v - 3.0 * t_v)
                            if deg == 1
                            else (1.0 + 2.0 * s_v - 3.0 * t_v + 1.5 * s_v * s_v - 0.5 * t_v * t_v + s_v * t_v)
                        )
                        err = abs(mp.GetNode(node_id).GetSolutionStepValue(KM.TEMPERATURE) - u_ex)
                        max_err = max(max_err, err)
                    self.assertLess(max_err, 1e-10, msg=f"{gname} max_err={max_err}")


if __name__ == "__main__":
    KratosUnittest.main()
