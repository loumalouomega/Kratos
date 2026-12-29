import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.SandboxApplication as Sandbox
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.geometry_maps import (
    GEOMETRY_SPECS,
    link_boundary_conditions,
)
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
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


def _create_dg_triangle_mesh(model_part, nx: int, ny: int, props, order: int = 1):
    """Create a discontinuous (unshared-node) triangular mesh on [0, 1]^2.

    Every triangle owns its own independent nodes, so cells are coupled purely through
    interior facet (dS) SandboxConditions. Also creates exterior boundary SandboxConditions
    in a sub-model-part named 'ExteriorBoundary'.
    """
    hx = 1.0 / nx
    hy = 1.0 / ny
    elem_name = "SandboxElement2D3N" if order == 1 else "SandboxElement2D6N"
    cond_name = "SandboxCondition2D2N" if order == 1 else "SandboxCondition2D3N"
    bndry_mp = model_part.CreateSubModelPart("ExteriorBoundary")

    next_nid = 1
    next_eid = 1
    next_cid = 1

    def _add_tri(p0, p1, p2):
        nonlocal next_nid, next_eid, next_cid
        if order == 1:
            pts = [p0, p1, p2]
        else:
            m01 = (0.5 * (p0[0] + p1[0]), 0.5 * (p0[1] + p1[1]))
            m12 = (0.5 * (p1[0] + p2[0]), 0.5 * (p1[1] + p2[1]))
            m20 = (0.5 * (p2[0] + p0[0]), 0.5 * (p2[1] + p0[1]))
            pts = [p0, p1, p2, m01, m12, m20]

        nids = []
        for x, y in pts:
            node = model_part.CreateNewNode(next_nid, x, y, 0.0)
            node.AddDof(KM.TEMPERATURE)
            nids.append(next_nid)
            next_nid += 1

        model_part.CreateNewElement(elem_name, next_eid, nids, props)
        next_eid += 1

        # Create boundary conditions on any edge lying on the outer boundary of [0, 1]^2
        edges = [(0, 1, 3), (1, 2, 4), (2, 0, 5)] if order == 2 else [(0, 1, None), (1, 2, None), (2, 0, None)]
        for a, b, mid in edges:
            xa, ya = pts[a]
            xb, yb = pts[b]
            on_bnd = (
                (abs(xa) < 1e-12 and abs(xb) < 1e-12)
                or (abs(xa - 1.0) < 1e-12 and abs(xb - 1.0) < 1e-12)
                or (abs(ya) < 1e-12 and abs(yb) < 1e-12)
                or (abs(ya - 1.0) < 1e-12 and abs(yb - 1.0) < 1e-12)
            )
            if on_bnd:
                c_nids = [nids[a], nids[b]] if order == 1 else [nids[a], nids[b], nids[mid]]
                bndry_mp.AddNodes(c_nids)
                bndry_mp.CreateNewCondition(cond_name, next_cid, c_nids, props)
                next_cid += 1

    for j in range(ny):
        for i in range(nx):
            x0, y0 = i * hx, j * hy
            x1, y1 = (i + 1) * hx, (j + 1) * hy
            _add_tri((x0, y0), (x1, y0), (x1, y1))
            _add_tri((x0, y0), (x1, y1), (x0, y1))

    return bndry_mp


class TestExtendedSpacesAndFeatures(KratosUnittest.TestCase):
    """Tests for Roadmap Section 3: mixed-order Taylor-Hood, GP state/CL hooks,
    DG interior facets (dS), H(div)/H(curl) Piola spaces, and complex128 forms.
    """

    def _run_taylor_hood_stokes(self, kratos_name: str, nx: int = 3, ny: int = 3):
        import basix.ufl
        import ufl

        spec = GEOMETRY_SPECS[kratos_name]
        mesh = ufl.Mesh(
            basix.ufl.element("Lagrange", spec.basix_cell, 2, shape=(2,))
        )
        V_el = basix.ufl.element("Lagrange", spec.basix_cell, 2, shape=(2,))
        Q_el = basix.ufl.element("Lagrange", spec.basix_cell, 1)
        W = ufl.FunctionSpace(mesh, basix.ufl.mixed_element([V_el, Q_el]))

        w = ufl.Coefficient(W)
        v_test = ufl.TestFunction(W)
        u, p = ufl.split(w)
        v, q = ufl.split(v_test)

        # Exact divergence-free quadratic velocity & linear pressure:
        #   u = (y^2 + x, x^2 - y),  div(u) = 0
        #   p = 2*x - 3*y + 1
        #   f = -mu * laplacian(u) + grad(p) = (0, -5) for mu = 1
        mu = ufl.Constant(mesh)
        f_vec = ufl.as_vector([0.0, -5.0])

        # Pure unstabilized Galerkin Taylor-Hood Stokes form
        F = (
            mu * ufl.inner(ufl.grad(u), ufl.grad(v))
            - p * ufl.div(v)
            + q * ufl.div(u)
            - ufl.dot(f_vec, v)
        ) * ufl.dx

        model = KM.Model()
        mp = model.CreateModelPart(f"TaylorHood_{kratos_name}")
        mp.AddNodalSolutionStepVariable(KM.VELOCITY)
        mp.AddNodalSolutionStepVariable(KM.PRESSURE)
        props = mp.GetProperties()[1]
        props.SetValue(KM.DYNAMIC_VISCOSITY, 1.0)

        form = SandboxForm(
            F,
            unknown=w,
            variables={w: (KM.VELOCITY, KM.PRESSURE)},
            constants={mu: ("Properties", KM.DYNAMIC_VISCOSITY)},
            name=f"stokes_th_{kratos_name}",
        )
        form.compile(data_communicator=mp.GetCommunicator().GetDataCommunicator())

        # Verify mixed-order DOF counts: P2-P1 tri has 6*2+3=15 DOFs; Q2-Q1 quad has 9*2+4=22 DOFs
        expected_dofs = spec.num_nodes * 2 + spec.num_vertices
        self.assertEqual(form.bundle.num_dofs, expected_dofs)

        create_unit_square_mesh(mp, nx, ny, kratos_name, form.element_name, props)
        for node in mp.Nodes:
            node.AddDof(KM.VELOCITY_X)
            node.AddDof(KM.VELOCITY_Y)
        # Add PRESSURE DOF exclusively on corner vertices of each element
        corner_node_ids = set()
        for elem in mp.Elements:
            geom = elem.GetGeometry()
            for vi in range(spec.num_vertices):
                corner_node_ids.add(geom[vi].Id)
        for nid in corner_node_ids:
            mp.GetNode(nid).AddDof(KM.PRESSURE)

        form.register(mp, properties=props)

        # Apply exact Dirichlet velocity on outer boundary and pin pressure at (0, 0)
        for node in mp.Nodes:
            x, y = node.X0, node.Y0
            if abs(x) < 1e-12 or abs(x - 1.0) < 1e-12 or abs(y) < 1e-12 or abs(y - 1.0) < 1e-12:
                node.Fix(KM.VELOCITY_X)
                node.Fix(KM.VELOCITY_Y)
                node.SetSolutionStepValue(KM.VELOCITY_X, y * y + x)
                node.SetSolutionStepValue(KM.VELOCITY_Y, x * x - y)
            if abs(x) < 1e-12 and abs(y) < 1e-12:
                node.Fix(KM.PRESSURE)
                node.SetSolutionStepValue(KM.PRESSURE, 1.0)

        try:
            import KratosMultiphysics.LinearSolversApplication as LSA
            lin_solver = LSA.SparseLUSolver()
            builder_and_solver = KM.ResidualBasedEliminationBuilderAndSolver(lin_solver)
            scheme = KM.ResidualBasedIncrementalUpdateStaticScheme()
            conv = KM.ResidualCriteria(1e-11, 1e-12)
            conv.SetEchoLevel(0)
            strategy = KM.ResidualBasedNewtonRaphsonStrategy(
                mp, scheme, conv, builder_and_solver, 5, False, True, False
            )
            strategy.SetEchoLevel(0)
            strategy.Initialize()
            strategy.Check()
        except ImportError:
            strategy = create_newton_raphson_strategy(
                mp, max_iterations=5, rel_tol=1e-11, abs_tol=1e-12
            )
        strategy.Solve()

        max_u_err = max(
            max(
                abs(n.GetSolutionStepValue(KM.VELOCITY_X) - (n.Y0 * n.Y0 + n.X0)),
                abs(n.GetSolutionStepValue(KM.VELOCITY_Y) - (n.X0 * n.X0 - n.Y0)),
            )
            for n in mp.Nodes
        )
        max_p_err = max(
            abs(mp.GetNode(nid).GetSolutionStepValue(KM.PRESSURE) - (2.0 * mp.GetNode(nid).X0 - 3.0 * mp.GetNode(nid).Y0 + 1.0))
            for nid in corner_node_ids
        )
        self.assertLess(max_u_err, 1e-10)
        self.assertLess(max_p_err, 1e-10)

    def test_taylor_hood_p2_p1_stokes_exact_recovery(self):
        if not _has_fenicsx():
            self.skipTest("FEniCSx packages not installed")
        self._run_taylor_hood_stokes("Triangle2D6", nx=3, ny=3)

    def test_taylor_hood_q2_q1_stokes_exact_recovery(self):
        if not _has_fenicsx():
            self.skipTest("FEniCSx packages not installed")
        self._run_taylor_hood_stokes("Quadrilateral2D9", nx=3, ny=3)

    def test_gauss_point_state_and_constitutive_law_hook(self):
        import KratosSandboxApplication as _SandboxCore

        model = KM.Model()
        mp = model.CreateModelPart("StatefulCLPart", 2)
        mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
        n1 = mp.CreateNewNode(1, 0.0, 0.0, 0.0)
        n2 = mp.CreateNewNode(2, 1.0, 0.0, 0.0)
        n3 = mp.CreateNewNode(3, 0.0, 1.0, 0.0)
        for n in (n1, n2, n3):
            n.AddDof(KM.TEMPERATURE)

        bundle = Sandbox.SandboxKernelBundle()
        bundle.key = "py_test_stateful_cl_2d3n"
        bundle.geometry_name = "Triangle2D3"
        bundle.num_nodes = 3
        bundle.num_dofs = 3
        bundle.num_gauss_points = 3
        bundle.state_stride = 1
        bundle.use_constitutive_law = True
        bundle.add_dof_variable(KM.TEMPERATURE)
        bundle.geom_basix_to_kratos = [0, 1, 2]
        bundle.ufc_to_kratos_dof = [0, 1, 2]
        bundle.set_cell_residual_ptr(_SandboxCore._builtin_stateful_2d3n_residual_ptr())
        bundle.set_cell_jacobian_ptr(_SandboxCore._builtin_stateful_2d3n_jacobian_ptr())

        u_blk = Sandbox.SandboxCoeffBlock()
        u_blk.add_variable(KM.TEMPERATURE)
        u_blk.basix_to_kratos = [0, 1, 2]
        u_bind = Sandbox.SandboxCoeffBinding()
        u_bind.source = Sandbox.SandboxCoeffSource.NodalHistorical
        u_bind.buffer_step = 0
        u_bind.w_offset = 0
        u_bind.add_block(u_blk)

        k_bind = Sandbox.SandboxConstBinding()
        k_bind.source = Sandbox.SandboxConstSource.Properties
        k_bind.c_offset = 0
        k_bind.set_double_variable(KM.CONDUCTIVITY)

        f_bind = Sandbox.SandboxConstBinding()
        f_bind.source = Sandbox.SandboxConstSource.Properties
        f_bind.c_offset = 1
        f_bind.set_double_variable(KM.HEAT_FLUX)

        res_in = Sandbox.SandboxKernelInputSpec()
        res_in.num_w = 3
        res_in.num_c = 2
        res_in.add_coeff(u_bind)
        res_in.add_const(k_bind)
        res_in.add_const(f_bind)
        bundle.cell_residual_inputs = res_in

        jac_in = Sandbox.SandboxKernelInputSpec()
        jac_in.num_w = 0
        jac_in.num_c = 1
        jac_in.add_const(k_bind)
        bundle.cell_jacobian_inputs = jac_in

        kid = Sandbox.KernelRegistry.register(bundle)
        props = mp.GetProperties()[1]
        props.SetValue(KM.CONDUCTIVITY, 2.0)
        props.SetValue(KM.HEAT_FLUX, 0.0)
        props.SetValue(Sandbox.SANDBOX_KERNEL_ID, kid)
        props.SetValue(Sandbox.SANDBOX_KERNEL_KEY, bundle.key)

        has_cl = False
        try:
            import KratosMultiphysics.StructuralMechanicsApplication as SMA
            props.SetValue(KM.YOUNG_MODULUS, 1e5)
            props.SetValue(KM.POISSON_RATIO, 0.3)
            props.SetValue(KM.THICKNESS, 1.0)
            props.SetValue(KM.CONSTITUTIVE_LAW, SMA.LinearElasticPlaneStrain2DLaw())
            has_cl = True
        except ImportError:
            pass

        elem = mp.CreateNewElement("SandboxElement2D3N", 1, [1, 2, 3], props)
        scheme = KM.ResidualBasedIncrementalUpdateStaticScheme()
        scheme.Initialize(mp)
        scheme.InitializeElements(mp)

        if has_cl:
            self.assertEqual(Sandbox.get_element_num_constitutive_laws(elem), 3)
        self.assertEqual(len(Sandbox.get_element_committed_state(elem)), 3)

        dummy_A = KM.CompressedMatrix(3, 3)
        dummy_v = KM.Vector(3, 0.0)

        # Load step 1: grad(u) = (2, 0), |grad(u)| = 2 -> d_trial = 0.5
        n1.SetSolutionStepValue(KM.TEMPERATURE, 0.0)
        n2.SetSolutionStepValue(KM.TEMPERATURE, 2.0)
        n3.SetSolutionStepValue(KM.TEMPERATURE, 0.0)
        scheme.InitializeSolutionStep(mp, dummy_A, dummy_v, dummy_v)
        lhs = KM.Matrix()
        rhs = KM.Vector()
        elem.CalculateLocalSystem(lhs, rhs, mp.ProcessInfo)
        self.assertAlmostEqual(Sandbox.get_element_trial_state(elem)[0], 0.5, places=12)
        self.assertAlmostEqual(Sandbox.get_element_committed_state(elem)[0], 0.0, places=12)
        # k_eff = (1 - 0.5) * 2.0 = 1.0 => lhs(0,0) = 1.0
        self.assertAlmostEqual(lhs[0, 0], 1.0, places=12)

        scheme.FinalizeSolutionStep(mp, dummy_A, dummy_v, dummy_v)
        self.assertAlmostEqual(Sandbox.get_element_committed_state(elem)[0], 0.5, places=12)

        # Load step 2: unload to u2 = 0.5 (|grad| = 0.5 < previous) -> irreversible damage stays 0.5
        n2.SetSolutionStepValue(KM.TEMPERATURE, 0.5)
        scheme.InitializeSolutionStep(mp, dummy_A, dummy_v, dummy_v)
        elem.CalculateLocalSystem(lhs, rhs, mp.ProcessInfo)
        self.assertAlmostEqual(Sandbox.get_element_trial_state(elem)[0], 0.5, places=12)
        self.assertAlmostEqual(lhs[0, 0], 1.0, places=12)

    def test_dg_sipg_poisson_interior_facets(self):
        if not _has_fenicsx():
            self.skipTest("FEniCSx packages not installed")
        import basix.ufl
        import ufl

        # Quadratic DG2 SIPG Poisson on Triangle2D6 with unshared per-cell nodes
        # Exact quadratic solution: u(x, y) = x^2 + 2*y^2 - 0.5*x*y + 1, f = -6
        mesh = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 2, shape=(2,)))
        V = ufl.FunctionSpace(mesh, basix.ufl.element("DG", "triangle", 2))
        u = ufl.Coefficient(V)
        v = ufl.TestFunction(V)
        x = ufl.SpatialCoordinate(mesh)
        n = ufl.FacetNormal(mesh)

        u_exact_ufl = x[0] ** 2 + 2.0 * x[1] ** 2 - 0.5 * x[0] * x[1] + 1.0
        f_ufl = -6.0
        sigma = 120.0  # SIPG penalty alpha / h for nx = ny = 3

        F = (
            (ufl.inner(ufl.grad(u), ufl.grad(v)) - f_ufl * v) * ufl.dx
            + (
                -ufl.dot(ufl.avg(ufl.grad(u)), ufl.jump(v, n))
                - ufl.dot(ufl.avg(ufl.grad(v)), ufl.jump(u, n))
                + sigma * ufl.dot(ufl.jump(u, n), ufl.jump(v, n))
            ) * ufl.dS
            + (
                -ufl.dot(ufl.grad(u), n) * v
                - ufl.dot(ufl.grad(v), n) * (u - u_exact_ufl)
                + sigma * (u - u_exact_ufl) * v
            ) * ufl.ds
        )

        model = KM.Model()
        mp = model.CreateModelPart("DG_SIPG_Poisson")
        mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
        props = mp.GetProperties()[1]

        bndry_mp = _create_dg_triangle_mesh(mp, nx=3, ny=3, props=props, order=2)

        form = SandboxForm(
            F,
            unknown=u,
            variables={u: KM.TEMPERATURE},
            metadata={"quadrature_degree": 4},
            name="dg2_sipg_poisson",
        )
        form.register(
            mp,
            properties=props,
            boundary_sub_model_parts={-1: bndry_mp},
            link_interior_facets=True,
        )

        # Confirm interior facet conditions were automatically created (18 triangles -> 21 interior edges)
        n_interior = mp.NumberOfConditions() - bndry_mp.NumberOfConditions()
        self.assertEqual(n_interior, 21)

        # No strong Dirichlet fixity at all — every node is free and coupled solely via dx + dS + ds!
        strategy = create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-11, abs_tol=1e-12)
        strategy.Solve()

        max_err = 0.0
        for node in mp.Nodes:
            u_ex = node.X0 ** 2 + 2.0 * node.Y0 ** 2 - 0.5 * node.X0 * node.Y0 + 1.0
            max_err = max(max_err, abs(node.GetSolutionStepValue(KM.TEMPERATURE) - u_ex))
        self.assertLess(max_err, 1e-10)

    def test_hdiv_rt1_and_hcurl_n1curl_mixed_orientation(self):
        if not _has_fenicsx():
            self.skipTest("FEniCSx packages not installed")
        import basix
        import basix.ufl
        import ufl

        spec = GEOMETRY_SPECS["Triangle2D6"]
        mesh = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 2, shape=(2,)))
        x = ufl.SpatialCoordinate(mesh)

        # --- Part A: H(div) Raviart-Thomas RT1 ---
        V_rt = ufl.FunctionSpace(mesh, basix.ufl.element("RT", "triangle", 1))
        q = ufl.Coefficient(V_rt)
        w = ufl.TestFunction(V_rt)
        # Exact RT1 field: q_ex = (1.5 + 0.4*x, -0.7 + 0.4*y), div(q_ex) = 0.8
        q_ex_ufl = ufl.as_vector([1.5 + 0.4 * x[0], -0.7 + 0.4 * x[1]])
        div_q_ex = 0.8
        F_rt = (
            ufl.inner(q, w) + ufl.div(q) * ufl.div(w)
            - ufl.inner(q_ex_ufl, w) - div_q_ex * ufl.div(w)
        ) * ufl.dx

        model_rt = KM.Model()
        mp_rt = model_rt.CreateModelPart("Hdiv_RT1")
        mp_rt.AddNodalSolutionStepVariable(KM.PRESSURE)
        props_rt = mp_rt.GetProperties()[1]
        create_unit_square_mesh(mp_rt, 3, 3, "Triangle2D6", "SandboxElement2D6N", props_rt)
        edge_nids = set()
        for elem in mp_rt.Elements:
            geom = elem.GetGeometry()
            for k_edge in spec.basix_to_kratos[3:6]:
                edge_nids.add(geom[k_edge].Id)
        for nid in edge_nids:
            mp_rt.GetNode(nid).AddDof(KM.PRESSURE)

        form_rt = SandboxForm(
            F_rt,
            unknown=q,
            variables={q: KM.PRESSURE},
            metadata={"quadrature_degree": 4},
            name="hdiv_rt1_projection",
        )
        form_rt.register(mp_rt, properties=props_rt)
        self.assertEqual(form_rt.bundle.num_dofs, 3)

        strategy_rt = create_newton_raphson_strategy(mp_rt, max_iterations=5, rel_tol=1e-11, abs_tol=1e-12)
        strategy_rt.Solve()

        # Reconstruct RT1 vector field at each triangle centroid using contravariant Piola map
        rt_el = basix.create_element(basix.ElementFamily.RT, basix.CellType.triangle, 1)
        phi_c = rt_el.tabulate(0, np.array([[1.0 / 3.0, 1.0 / 3.0]]))[0, 0]  # (3, 2)
        max_rt_err = 0.0
        for elem in mp_rt.Elements:
            geom = elem.GetGeometry()
            v0 = np.array([geom[0].X0, geom[0].Y0])
            v1 = np.array([geom[1].X0, geom[1].Y0])
            v2 = np.array([geom[2].X0, geom[2].Y0])
            J = np.column_stack([v1 - v0, v2 - v0])
            detJ = np.linalg.det(J)
            xc = (v0 + v1 + v2) / 3.0
            signs = [
                1.0 if geom[va].Id < geom[vb].Id else -1.0
                for (va, vb) in spec.basix_facets_kratos_verts
            ]
            dofs_local = np.array([
                signs[e] * geom[spec.basix_to_kratos[3 + e]].GetSolutionStepValue(KM.PRESSURE)
                for e in range(3)
            ])
            q_ref = dofs_local @ phi_c  # (2,)
            q_phys = (J @ q_ref) / detJ
            q_ex = np.array([1.5 + 0.4 * xc[0], -0.7 + 0.4 * xc[1]])
            max_rt_err = max(max_rt_err, float(np.max(np.abs(q_phys - q_ex))))
        self.assertLess(max_rt_err, 1e-11)

        # --- Part B: H(curl) Nedelec 1st kind N1curl ---
        V_nc = ufl.FunctionSpace(mesh, basix.ufl.element("N1curl", "triangle", 1))
        E = ufl.Coefficient(V_nc)
        w_e = ufl.TestFunction(V_nc)
        # Exact N1curl field: E_ex = (2 - 0.5*y, 3 + 0.5*x), curl(E_ex) = 1.0
        E_ex_ufl = ufl.as_vector([2.0 - 0.5 * x[1], 3.0 + 0.5 * x[0]])
        curl2d = lambda vec: vec[1].dx(0) - vec[0].dx(1)
        F_nc = (
            curl2d(E) * curl2d(w_e) + ufl.inner(E, w_e)
            - 1.0 * curl2d(w_e) - ufl.inner(E_ex_ufl, w_e)
        ) * ufl.dx

        model_nc = KM.Model()
        mp_nc = model_nc.CreateModelPart("Hcurl_N1curl")
        mp_nc.AddNodalSolutionStepVariable(KM.TEMPERATURE)
        props_nc = mp_nc.GetProperties()[1]
        create_unit_square_mesh(mp_nc, 3, 3, "Triangle2D6", "SandboxElement2D6N", props_nc)
        edge_nids_nc = set()
        for elem in mp_nc.Elements:
            geom = elem.GetGeometry()
            for k_edge in spec.basix_to_kratos[3:6]:
                edge_nids_nc.add(geom[k_edge].Id)
        for nid in edge_nids_nc:
            mp_nc.GetNode(nid).AddDof(KM.TEMPERATURE)

        form_nc = SandboxForm(
            F_nc,
            unknown=E,
            variables={E: KM.TEMPERATURE},
            metadata={"quadrature_degree": 4},
            name="hcurl_n1curl_projection",
        )
        form_nc.register(mp_nc, properties=props_nc)

        strategy_nc = create_newton_raphson_strategy(mp_nc, max_iterations=5, rel_tol=1e-11, abs_tol=1e-12)
        strategy_nc.Solve()

        # Reconstruct N1curl vector field at each triangle centroid using covariant Piola map
        nc_el = basix.create_element(basix.ElementFamily.N1E, basix.CellType.triangle, 1)
        psi_c = nc_el.tabulate(0, np.array([[1.0 / 3.0, 1.0 / 3.0]]))[0, 0]  # (3, 2)
        max_nc_err = 0.0
        for elem in mp_nc.Elements:
            geom = elem.GetGeometry()
            v0 = np.array([geom[0].X0, geom[0].Y0])
            v1 = np.array([geom[1].X0, geom[1].Y0])
            v2 = np.array([geom[2].X0, geom[2].Y0])
            J = np.column_stack([v1 - v0, v2 - v0])
            invJT = np.linalg.inv(J).T
            xc = (v0 + v1 + v2) / 3.0
            signs = [
                1.0 if geom[va].Id < geom[vb].Id else -1.0
                for (va, vb) in spec.basix_facets_kratos_verts
            ]
            dofs_local = np.array([
                signs[e] * geom[spec.basix_to_kratos[3 + e]].GetSolutionStepValue(KM.TEMPERATURE)
                for e in range(3)
            ])
            E_ref = dofs_local @ psi_c
            E_phys = invJT @ E_ref
            E_ex = np.array([2.0 - 0.5 * xc[1], 3.0 + 0.5 * xc[0]])
            max_nc_err = max(max_nc_err, float(np.max(np.abs(E_phys - E_ex))))
        self.assertLess(max_nc_err, 1e-11)

    def test_complex128_helmholtz_with_absorbing_robin_bc(self):
        if not _has_fenicsx():
            self.skipTest("FEniCSx packages not installed")
        import basix.ufl
        import ufl

        # Frequency-domain damped Helmholtz on [0, 1]^2 (Triangle2D6, P2 complex):
        #   -laplacian(u) - (k^2 + i*gamma)*u = f  in Omega
        #   du/dn - i*k*u = g                      on x = 1 (ds(1))
        #   du/dn = 0                              on y = 0, 1
        #   u = u_ex                               on x = 0
        # Exact P2 solution: u_ex(x) = (1 + 2x - x^2) + i*(0.5 - x + 1.5*x^2)
        k_val = 2.0
        gamma_val = 0.5
        kappa_val = complex(k_val ** 2, gamma_val)

        mesh = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 2, shape=(2,)))
        V = ufl.FunctionSpace(mesh, basix.ufl.element("Lagrange", "triangle", 2))
        u = ufl.Coefficient(V)
        v = ufl.TestFunction(V)
        x = ufl.SpatialCoordinate(mesh)
        kappa = ufl.Constant(mesh)
        ik_robin = ufl.Constant(mesh)
        g_robin = ufl.Constant(mesh)

        u_ex_ufl = (1.0 + 2.0 * x[0] - x[0] ** 2) + 1j * (0.5 - x[0] + 1.5 * x[0] ** 2)
        lap_u_ex = -2.0 + 3.0j
        f_ufl = -lap_u_ex - kappa * u_ex_ufl

        # Sesquilinear residual form (inner conjugates test function v)
        F = (
            (ufl.inner(ufl.grad(u), ufl.grad(v)) - kappa * ufl.inner(u, v) - ufl.inner(f_ufl, v)) * ufl.dx
            + (-ik_robin * ufl.inner(u, v) - ufl.inner(g_robin, v)) * ufl.ds(1)
        )

        # At x = 1: du/dx = 0 + 2i, u = 2 + 1i => g = du/dx - i*k*u = 2i - 2i*(2 + i) = 2 - 2i
        g_val = complex(2.0, -2.0)

        model = KM.Model()
        mp = model.CreateModelPart("ComplexHelmholtz")
        mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)  # Re(u)
        mp.AddNodalSolutionStepVariable(KM.PRESSURE)     # Im(u)
        props = mp.GetProperties()[1]

        create_unit_square_mesh(mp, 3, 3, "Triangle2D6", "SandboxElement2D6N", props)
        for node in mp.Nodes:
            node.AddDof(KM.TEMPERATURE)
            node.AddDof(KM.PRESSURE)

        # Build right-edge absorbing boundary conditions (x = 1)
        right_mp = mp.CreateSubModelPart("RightAbsorbing")
        cid = 1
        for elem in mp.Elements:
            geom = elem.GetGeometry()
            # Kratos Triangle2D6 edges: (0,1,3), (1,2,4), (2,0,5)
            for a, b, mid in ((0, 1, 3), (1, 2, 4), (2, 0, 5)):
                if abs(geom[a].X0 - 1.0) < 1e-12 and abs(geom[b].X0 - 1.0) < 1e-12:
                    c_nids = [geom[a].Id, geom[b].Id, geom[mid].Id]
                    right_mp.AddNodes(c_nids)
                    right_mp.CreateNewCondition("SandboxCondition2D3N", cid, c_nids, props)
                    cid += 1

        form = SandboxForm(
            F,
            unknown=u,
            variables={u: (KM.TEMPERATURE, KM.PRESSURE)},
            constants={
                kappa: kappa_val,
                ik_robin: complex(0.0, k_val),
                g_robin: g_val,
            },
            scalar_type="complex128",
            metadata={"quadrature_degree": 4},
            name="complex128_helmholtz_p2",
        )
        form.register(mp, properties=props, boundary_sub_model_parts={1: right_mp})
        self.assertTrue(form.bundle.is_complex)
        self.assertEqual(form.bundle.num_dofs, 12)  # 6 complex DOFs -> 12 real DOFs

        # Dirichlet BC on x = 0: u(0, y) = 1.0 + 0.5i
        for node in mp.Nodes:
            if abs(node.X0) < 1e-12:
                node.Fix(KM.TEMPERATURE)
                node.Fix(KM.PRESSURE)
                node.SetSolutionStepValue(KM.TEMPERATURE, 1.0)
                node.SetSolutionStepValue(KM.PRESSURE, 0.5)

        strategy = create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-11, abs_tol=1e-12)
        strategy.Solve()

        max_re_err = 0.0
        max_im_err = 0.0
        for node in mp.Nodes:
            xv = node.X0
            ex_re = 1.0 + 2.0 * xv - xv * xv
            ex_im = 0.5 - xv + 1.5 * xv * xv
            max_re_err = max(max_re_err, abs(node.GetSolutionStepValue(KM.TEMPERATURE) - ex_re))
            max_im_err = max(max_im_err, abs(node.GetSolutionStepValue(KM.PRESSURE) - ex_im))
        self.assertLess(max_re_err, 1e-11)
        self.assertLess(max_im_err, 1e-11)


if __name__ == "__main__":
    KratosUnittest.main()
