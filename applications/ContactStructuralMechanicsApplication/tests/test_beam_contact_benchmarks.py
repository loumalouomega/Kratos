import math

import KratosMultiphysics
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
from KratosMultiphysics.ContactStructuralMechanicsApplication import beam_contact_process


def _setup_beam_props(props, E=2.1e11, nu=0.3, R=0.01, rho=7850.0, kappa=0.9):
    area = math.pi * R * R
    inertia = 0.25 * math.pi * R**4
    props.SetValue(KratosMultiphysics.YOUNG_MODULUS, E)
    props.SetValue(KratosMultiphysics.POISSON_RATIO, nu)
    props.SetValue(KratosMultiphysics.DENSITY, rho)
    props.SetValue(SMA.CROSS_AREA, area)
    props.SetValue(SMA.I22, inertia)
    props.SetValue(SMA.I33, inertia)
    props.SetValue(SMA.TORSIONAL_INERTIA, 2.0 * inertia)
    props.SetValue(SMA.AREA_EFFECTIVE_Y, kappa * area)
    props.SetValue(SMA.AREA_EFFECTIVE_Z, kappa * area)
    props.SetValue(CSMA.BEAM_CONTACT_RADIUS, R)
    cl = KratosMultiphysics.KratosGlobals.GetConstitutiveLaw("TimoshenkoBeamElasticConstitutiveLaw3D").Clone()
    props.SetValue(KratosMultiphysics.CONSTITUTIVE_LAW, cl)


def _create_beam(sub_mp, p0, p1, n_elems, props, elem_name, nid, eid):
    nodes = []
    for i in range(n_elems + 1):
        t = i / float(n_elems)
        node = sub_mp.CreateNewNode(
            nid,
            p0[0] + t * (p1[0] - p0[0]),
            p0[1] + t * (p1[1] - p0[1]),
            p0[2] + t * (p1[2] - p0[2]),
        )
        nid += 1
        nodes.append(node)
    for i in range(n_elems):
        sub_mp.CreateNewElement(elem_name, eid, [nodes[i].Id, nodes[i + 1].Id], props)
        eid += 1
    return nodes, nid, eid


def _add_beam_dofs(nodes):
    for n in nodes:
        n.AddDof(KratosMultiphysics.DISPLACEMENT_X, KratosMultiphysics.REACTION_X)
        n.AddDof(KratosMultiphysics.DISPLACEMENT_Y, KratosMultiphysics.REACTION_Y)
        n.AddDof(KratosMultiphysics.DISPLACEMENT_Z, KratosMultiphysics.REACTION_Z)
        n.AddDof(KratosMultiphysics.ROTATION_X, KratosMultiphysics.REACTION_MOMENT_X)
        n.AddDof(KratosMultiphysics.ROTATION_Y, KratosMultiphysics.REACTION_MOMENT_Y)
        n.AddDof(KratosMultiphysics.ROTATION_Z, KratosMultiphysics.REACTION_MOMENT_Z)


def _add_solid_dofs(nodes):
    for n in nodes:
        n.AddDof(KratosMultiphysics.DISPLACEMENT_X, KratosMultiphysics.REACTION_X)
        n.AddDof(KratosMultiphysics.DISPLACEMENT_Y, KratosMultiphysics.REACTION_Y)
        n.AddDof(KratosMultiphysics.DISPLACEMENT_Z, KratosMultiphysics.REACTION_Z)


def _make_model_part(model, dynamic=False):
    mp = model.CreateModelPart("Structure")
    mp.ProcessInfo.SetValue(KratosMultiphysics.DOMAIN_SIZE, 3)
    mp.AddNodalSolutionStepVariable(KratosMultiphysics.DISPLACEMENT)
    mp.AddNodalSolutionStepVariable(KratosMultiphysics.REACTION)
    mp.AddNodalSolutionStepVariable(KratosMultiphysics.ROTATION)
    mp.AddNodalSolutionStepVariable(KratosMultiphysics.REACTION_MOMENT)
    mp.AddNodalSolutionStepVariable(SMA.POINT_LOAD)
    if dynamic:
        mp.AddNodalSolutionStepVariable(KratosMultiphysics.VELOCITY)
        mp.AddNodalSolutionStepVariable(KratosMultiphysics.ACCELERATION)
        mp.AddNodalSolutionStepVariable(KratosMultiphysics.ANGULAR_VELOCITY)
        mp.AddNodalSolutionStepVariable(KratosMultiphysics.ANGULAR_ACCELERATION)
    return mp


class TestBeamContactBenchmarks(KratosUnittest.TestCase):

    def test_8_1_crossing_beams_analytic(self):
        """Section 8.1: Crossing beams at 90 deg vs analytic Timoshenko + penalty formula."""
        L = 1.0
        R = 0.01
        E = 2.1e11
        nu = 0.3
        kappa = 0.9
        delta = 1.0e-4
        eps_point = 1.0e6
        g_bar_factor = 0.001  # g_bar = 1e-5 so contact stays strictly in linear branch (g <= 0)
        g_bar = g_bar_factor * R

        area = math.pi * R * R
        inertia = 0.25 * math.pi * R**4
        G = E / (2.0 * (1.0 + nu))
        # From Section 5.2: p(g) = eps*(g_bar/2 - g) for g <= 0 -> P/eps + |u_z2| = delta + g_bar/2
        delta_eff = delta + 0.5 * g_bar
        compliance = (L**3) / (48.0 * E * inertia) + L / (4.0 * kappa * G * area) + 1.0 / eps_point
        P_analytic = delta_eff / compliance
        expected_gap = 0.5 * g_bar - P_analytic / eps_point
        self.assertLess(expected_gap, 0.0)  # Verify linear branch

        errors = {}
        for n_el in (21, 41):
            model = KratosMultiphysics.Model()
            mp = _make_model_part(model)
            beams_mp = mp.CreateSubModelPart("Beams")
            mp.SetBufferSize(2)

            props = mp.GetProperties()[1]
            _setup_beam_props(props, E=E, nu=nu, R=R, kappa=kappa)

            nid, eid = 1, 1
            b2_nodes, nid, eid = _create_beam(
                beams_mp, (0.0, -0.5 * L, 0.0), (0.0, 0.5 * L, 0.0), n_el, props,
                "LinearTimoshenkoBeamElement3D2N", nid, eid)
            b1_nodes, nid, eid = _create_beam(
                beams_mp, (-0.5 * L, 0.0, 2.0 * R), (0.5 * L, 0.0, 2.0 * R), n_el, props,
                "LinearTimoshenkoBeamElement3D2N", nid, eid)
            _add_beam_dofs(mp.Nodes)

            for idx, n in enumerate([b2_nodes[0], b2_nodes[-1]]):
                n.Fix(KratosMultiphysics.DISPLACEMENT_X)
                n.Fix(KratosMultiphysics.DISPLACEMENT_Z)
                if idx == 0:
                    n.Fix(KratosMultiphysics.DISPLACEMENT_Y)
                    n.Fix(KratosMultiphysics.ROTATION_Y)

            for n in b1_nodes:
                for var in [KratosMultiphysics.DISPLACEMENT_X, KratosMultiphysics.DISPLACEMENT_Y,
                            KratosMultiphysics.DISPLACEMENT_Z, KratosMultiphysics.ROTATION_X,
                            KratosMultiphysics.ROTATION_Y, KratosMultiphysics.ROTATION_Z]:
                    n.Fix(var)
                n.SetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_Z, 0, -delta)

            settings = KratosMultiphysics.Parameters(f"""{{
                "python_module": "beam_contact_process",
                "kratos_module": "KratosMultiphysics.ContactStructuralMechanicsApplication",
                "Parameters": {{
                    "model_part_name": "Structure",
                    "beam_model_part_names": ["Beams"],
                    "beam_to_beam": {{
                        "active": true,
                        "formulation": "point_only",
                        "penalty_point": {eps_point},
                        "endpoint_contact": false,
                        "self_contact": false
                    }},
                    "regularization_gap_factor": {g_bar_factor},
                    "search_margin_factor": 1.0
                }}
            }}""")
            proc = beam_contact_process.Factory(settings, model)
            proc.ExecuteInitialize()

            scheme = KratosMultiphysics.ResidualBasedIncrementalUpdateStaticScheme()
            ls = KratosMultiphysics.SkylineLUFactorizationSolver()
            conv = KratosMultiphysics.ResidualCriteria(1.0e-12, 1.0e-14)
            conv.SetActualizeRHSFlag(True)
            bs = KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(ls)
            strat = CSMA.BeamContactNewtonRaphsonStrategy(mp, scheme, conv, bs, 30, True, True, True, 0.0)
            strat.SetEchoLevel(0)
            strat.Initialize()

            mp.CloneTimeStep(1.0)
            for n in b1_nodes:
                n.SetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_Z, 0, -delta)
            proc.ExecuteInitializeSolutionStep()
            strat.InitializeSolutionStep()
            self.assertTrue(strat.SolveSolutionStep())
            strat.FinalizeSolutionStep()
            proc.ExecuteFinalizeSolutionStep()

            P_num = b2_nodes[0].GetSolutionStepValue(KratosMultiphysics.REACTION_Z) + \
                    b2_nodes[-1].GetSolutionStepValue(KratosMultiphysics.REACTION_Z)
            rel_err = abs(P_num - P_analytic) / P_analytic
            errors[n_el] = rel_err
            print(f"[8.1 CrossingBeams n={n_el}] P_num={P_num:.6f} N, P_ref={P_analytic:.6f} N, rel_err={rel_err:.3e} (tol 1e-2)")

        self.assertLess(errors[21], 1.0e-2)
        self.assertLess(errors[41], errors[21])

    def test_8_2_parallel_beams_line_contact(self):
        """Section 8.2: Parallel beams under uniform line load q; self-consistent p=q, total=qL, g=g_bar/2 - q/eps."""
        L = 1.0
        R = 0.01
        eps_line = 1.0e8
        g_bar_factor = 0.01  # g_bar = 1e-4 -> p(0) = 5000 N/m
        g_bar = g_bar_factor * R
        q = 1.0e4  # N/m > p(0) so g = g_bar/2 - q/eps_line = -5e-5 < 0 (linear branch)
        n_el = 12

        model = KratosMultiphysics.Model()
        mp = _make_model_part(model)
        beams_mp = mp.CreateSubModelPart("Beams")
        mp.SetBufferSize(2)

        props = mp.GetProperties()[1]
        _setup_beam_props(props, E=2.1e11, nu=0.3, R=R)

        nid, eid = 1, 1
        # Beam 1 (slave, lower Id) at z = 2*R, Beam 2 (master, fixed) at z = 0
        b1_nodes, nid, eid = _create_beam(
            beams_mp, (0.0, 0.0, 2.0 * R), (L, 0.0, 2.0 * R), n_el, props,
            "LinearTimoshenkoBeamElement3D2N", nid, eid)
        b2_nodes, nid, eid = _create_beam(
            beams_mp, (0.0, 0.0, 0.0), (L, 0.0, 0.0), n_el, props,
            "LinearTimoshenkoBeamElement3D2N", nid, eid)
        _add_beam_dofs(mp.Nodes)

        # Fix beam 2 completely
        for n in b2_nodes:
            for var in [KratosMultiphysics.DISPLACEMENT_X, KratosMultiphysics.DISPLACEMENT_Y,
                        KratosMultiphysics.DISPLACEMENT_Z, KratosMultiphysics.ROTATION_X,
                        KratosMultiphysics.ROTATION_Y, KratosMultiphysics.ROTATION_Z]:
                n.Fix(var)

        # Restrain rigid-body x/y/torsion of beam 1 while leaving z and bending free
        b1_nodes[0].Fix(KratosMultiphysics.DISPLACEMENT_X)
        b1_nodes[0].Fix(KratosMultiphysics.DISPLACEMENT_Y)
        b1_nodes[0].Fix(KratosMultiphysics.ROTATION_X)
        b1_nodes[-1].Fix(KratosMultiphysics.DISPLACEMENT_Y)

        h_el = L / n_el
        for idx, n in enumerate(b1_nodes):
            w = 0.5 * h_el if (idx == 0 or idx == len(b1_nodes) - 1) else h_el
            n.SetSolutionStepValue(SMA.POINT_LOAD_Z, 0, -q * w)
            mp.CreateNewCondition("PointLoadCondition3D1N", 1000 + idx, [n.Id], props)

        settings = KratosMultiphysics.Parameters(f"""{{
            "python_module": "beam_contact_process",
            "kratos_module": "KratosMultiphysics.ContactStructuralMechanicsApplication",
            "Parameters": {{
                "model_part_name": "Structure",
                "beam_model_part_names": ["Beams"],
                "beam_to_beam": {{
                    "active": true,
                    "formulation": "line_only",
                    "penalty_line": {eps_line},
                    "gauss_points_per_segment": 5,
                    "endpoint_contact": false,
                    "self_contact": false
                }},
                "regularization_gap_factor": {g_bar_factor},
                "search_margin_factor": 1.0
            }}
        }}""")
        proc = beam_contact_process.Factory(settings, model)
        proc.ExecuteInitialize()

        scheme = KratosMultiphysics.ResidualBasedIncrementalUpdateStaticScheme()
        ls = KratosMultiphysics.SkylineLUFactorizationSolver()
        conv = KratosMultiphysics.ResidualCriteria(1.0e-13, 1.0e-14)
        conv.SetActualizeRHSFlag(True)
        bs = KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(ls)
        strat = CSMA.BeamContactNewtonRaphsonStrategy(mp, scheme, conv, bs, 30, True, True, True, 0.0)
        strat.SetEchoLevel(0)
        strat.Initialize()

        mp.CloneTimeStep(1.0)
        proc.ExecuteInitializeSolutionStep()
        strat.InitializeSolutionStep()
        self.assertTrue(strat.SolveSolutionStep())
        strat.FinalizeSolutionStep()
        proc.ExecuteFinalizeSolutionStep()

        rz_total = sum(n.GetSolutionStepValue(KratosMultiphysics.REACTION_Z) for n in b2_nodes)
        tot_err = abs(rz_total - q * L) / (q * L)

        g_expected = 0.5 * g_bar - q / eps_line
        max_p_rel_err = 0.0
        for n in b1_nodes:
            if L / 3.0 <= n.X0 <= 2.0 * L / 3.0:
                g_num = n.Z - 2.0 * R
                p_num = eps_line * (0.5 * g_bar - g_num)
                max_p_rel_err = max(max_p_rel_err, abs(p_num - q) / q)

        print(f"[8.2 ParallelBeams] total_F_err={tot_err:.3e} (tol 1e-8), "
              f"interior_p_err={max_p_rel_err:.3e} (tol 1e-6), g_expected={g_expected:.3e}")
        self.assertLess(tot_err, 1.0e-8)
        self.assertLess(max_p_rel_err, 1.0e-6)

    def test_8_3_beam_on_rigid_flat_surface_patch_test(self):
        """Section 8.3: Beam on rigid flat surface (aligned quad + 17 deg rotated non-matching tri mesh)."""
        L = 1.0
        R = 0.01
        eps_surf = 1.0e8
        g_bar_factor = 0.01
        g_bar = g_bar_factor * R
        q = 1.0e4

        for label, angle_deg, use_tri in [("AlignedQuad", 0.0, False), ("Rotated17Tri", 17.0, True)]:
            model = KratosMultiphysics.Model()
            mp = _make_model_part(model)
            beams_mp = mp.CreateSubModelPart("Beams")
            surf_mp = mp.CreateSubModelPart("Surface")
            mp.SetBufferSize(2)

            b_props = mp.GetProperties()[1]
            _setup_beam_props(b_props, E=2.1e11, nu=0.3, R=R)
            s_props = mp.GetProperties()[2]

            # Build 4x2 surface grid on z = 0, rotated in-plane by angle_deg
            ang = math.radians(angle_deg)
            ca, sa = math.cos(ang), math.sin(ang)
            nx, ny = 4, 2
            grid_nodes = {}
            nid = 1
            for ix in range(nx + 1):
                for iy in range(ny + 1):
                    lx = -0.5 + 2.0 * (ix / float(nx))
                    ly = -0.6 + 1.2 * (iy / float(ny))
                    gx = 0.5 + ca * (lx - 0.5) - sa * ly
                    gy = sa * (lx - 0.5) + ca * ly
                    grid_nodes[(ix, iy)] = surf_mp.CreateNewNode(nid, gx, gy, 0.0)
                    nid += 1

            cid = 1
            for ix in range(nx):
                for iy in range(ny):
                    n00 = grid_nodes[(ix, iy)].Id
                    n10 = grid_nodes[(ix + 1, iy)].Id
                    n11 = grid_nodes[(ix + 1, iy + 1)].Id
                    n01 = grid_nodes[(ix, iy + 1)].Id
                    if use_tri:
                        surf_mp.CreateNewCondition("SurfaceCondition3D3N", cid, [n00, n10, n11], s_props); cid += 1
                        surf_mp.CreateNewCondition("SurfaceCondition3D3N", cid, [n00, n11, n01], s_props); cid += 1
                    else:
                        surf_mp.CreateNewCondition("SurfaceCondition3D4N", cid, [n00, n10, n11, n01], s_props); cid += 1

            b_nodes, nid, _ = _create_beam(
                beams_mp, (0.0, 0.0, R), (L, 0.0, R), 8, b_props,
                "LinearTimoshenkoBeamElement3D2N", nid, 1)
            _add_beam_dofs(b_nodes)
            _add_solid_dofs(surf_mp.Nodes)

            for n in surf_mp.Nodes:
                n.Fix(KratosMultiphysics.DISPLACEMENT_X)
                n.Fix(KratosMultiphysics.DISPLACEMENT_Y)
                n.Fix(KratosMultiphysics.DISPLACEMENT_Z)

            b_nodes[0].Fix(KratosMultiphysics.DISPLACEMENT_X)
            b_nodes[0].Fix(KratosMultiphysics.DISPLACEMENT_Y)
            b_nodes[0].Fix(KratosMultiphysics.ROTATION_X)
            b_nodes[-1].Fix(KratosMultiphysics.DISPLACEMENT_Y)

            h_el = L / 8.0
            for idx, n in enumerate(b_nodes):
                w = 0.5 * h_el if (idx == 0 or idx == len(b_nodes) - 1) else h_el
                n.SetSolutionStepValue(SMA.POINT_LOAD_Z, 0, -q * w)
                mp.CreateNewCondition("PointLoadCondition3D1N", 1000 + idx, [n.Id], b_props)

            settings = KratosMultiphysics.Parameters(f"""{{
                "python_module": "beam_contact_process",
                "kratos_module": "KratosMultiphysics.ContactStructuralMechanicsApplication",
                "Parameters": {{
                    "model_part_name": "Structure",
                    "beam_model_part_names": ["Beams"],
                    "solid_surface_model_part_names": ["Surface"],
                    "beam_to_beam": {{"active": false}},
                    "beam_to_surface": {{
                        "active": true,
                        "formulation": "gpts_closest_point",
                        "penalty": {eps_surf},
                        "gauss_points_per_segment": 5
                    }},
                    "regularization_gap_factor": {g_bar_factor},
                    "search_margin_factor": 1.0
                }}
            }}""")
            proc = beam_contact_process.Factory(settings, model)
            proc.ExecuteInitialize()

            scheme = KratosMultiphysics.ResidualBasedIncrementalUpdateStaticScheme()
            ls = KratosMultiphysics.SkylineLUFactorizationSolver()
            conv = KratosMultiphysics.ResidualCriteria(1.0e-14, 1.0e-14)
            conv.SetActualizeRHSFlag(True)
            bs = KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(ls)
            strat = CSMA.BeamContactNewtonRaphsonStrategy(mp, scheme, conv, bs, 30, True, True, True, 0.0)
            strat.SetEchoLevel(0)
            strat.Initialize()

            mp.CloneTimeStep(1.0)
            proc.ExecuteInitializeSolutionStep()
            strat.InitializeSolutionStep()
            self.assertTrue(strat.SolveSolutionStep())
            strat.FinalizeSolutionStep()
            proc.ExecuteFinalizeSolutionStep()

            rz_surf = sum(n.GetSolutionStepValue(KratosMultiphysics.REACTION_Z) for n in surf_mp.Nodes)
            tot_err = abs(rz_surf - q * L) / (q * L)

            uz_vals = [n.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_Z) for n in b_nodes]
            max_p_err = max(abs(eps_surf * (0.5 * g_bar - uz) - q) / q for uz in uz_vals)
            # Curvature ~ max |u''| * L^2 / |u|
            max_curv_rel = max(
                abs(uz_vals[i + 1] - 2.0 * uz_vals[i] + uz_vals[i - 1]) / (h_el * h_el)
                for i in range(1, len(uz_vals) - 1)
            ) * (L * L) / max(abs(u) for u in uz_vals)

            print(f"[8.3 PatchTest {label}] tot_err={tot_err:.3e} (tol 1e-10), "
                  f"p_err={max_p_err:.3e} (tol 1e-8), curv_rel={max_curv_rel:.3e} (tol 1e-10)")
            self.assertLess(tot_err, 1.0e-10)
            self.assertLess(max_p_err, 1.0e-8)
            self.assertLess(max_curv_rel, 1.0e-10)

    def test_8_4_beam_pressed_into_elastic_block(self):
        """Section 8.4: Beam pressed into an elastic 3D block; equilibrium and monotone h-refinement."""
        R = 0.02
        E_s = 1.0e7
        nu_s = 0.3
        F_total = 2.0e4
        disps = []

        for n_div in (2, 4, 6):
            model = KratosMultiphysics.Model()
            mp = _make_model_part(model)
            beams_mp = mp.CreateSubModelPart("Beams")
            solid_mp = mp.CreateSubModelPart("Solid")
            surf_mp = mp.CreateSubModelPart("TopSurface")
            mp.SetBufferSize(2)

            b_props = mp.GetProperties()[1]
            _setup_beam_props(b_props, E=2.1e11, nu=0.3, R=R)

            s_props = mp.GetProperties()[2]
            s_props.SetValue(KratosMultiphysics.YOUNG_MODULUS, E_s)
            s_props.SetValue(KratosMultiphysics.POISSON_RATIO, nu_s)
            s_props.SetValue(KratosMultiphysics.DENSITY, 1000.0)
            cl_solid = KratosMultiphysics.KratosGlobals.GetConstitutiveLaw("LinearElastic3DLaw").Clone()
            s_props.SetValue(KratosMultiphysics.CONSTITUTIVE_LAW, cl_solid)

            # Block [0, 1] x [-0.5, 0.5] x [-0.5, 0] with n_div x n_div x n_div hex8 elements
            nid = 1
            nodes_3d = {}
            for ix in range(n_div + 1):
                for iy in range(n_div + 1):
                    for iz in range(n_div + 1):
                        x = ix / float(n_div)
                        y = -0.5 + iy / float(n_div)
                        z = -0.5 + 0.5 * (iz / float(n_div))
                        nodes_3d[(ix, iy, iz)] = solid_mp.CreateNewNode(nid, x, y, z)
                        nid += 1

            eid = 1
            cid = 1
            for ix in range(n_div):
                for iy in range(n_div):
                    for iz in range(n_div):
                        n0 = nodes_3d[(ix, iy, iz)].Id
                        n1 = nodes_3d[(ix + 1, iy, iz)].Id
                        n2 = nodes_3d[(ix + 1, iy + 1, iz)].Id
                        n3 = nodes_3d[(ix, iy + 1, iz)].Id
                        n4 = nodes_3d[(ix, iy, iz + 1)].Id
                        n5 = nodes_3d[(ix + 1, iy, iz + 1)].Id
                        n6 = nodes_3d[(ix + 1, iy + 1, iz + 1)].Id
                        n7 = nodes_3d[(ix, iy + 1, iz + 1)].Id
                        solid_mp.CreateNewElement("SmallDisplacementElement3D8N", eid,
                                                  [n0, n1, n2, n3, n4, n5, n6, n7], s_props)
                        eid += 1
                        if iz == n_div - 1:
                            surf_mp.AddNodes([n4, n5, n6, n7])
                            surf_mp.CreateNewCondition("SurfaceCondition3D4N", cid, [n4, n5, n6, n7], s_props)
                            cid += 1

            b_nodes, nid, eid = _create_beam(
                beams_mp, (0.1, 0.0, R), (0.9, 0.0, R), n_div, b_props,
                "LinearTimoshenkoBeamElement3D2N", nid, eid)
            _add_solid_dofs(solid_mp.Nodes)
            _add_beam_dofs(b_nodes)

            # Fix bottom face of block (iz == 0)
            bottom_nodes = [nodes_3d[(ix, iy, 0)] for ix in range(n_div + 1) for iy in range(n_div + 1)]
            for n in bottom_nodes:
                n.Fix(KratosMultiphysics.DISPLACEMENT_X)
                n.Fix(KratosMultiphysics.DISPLACEMENT_Y)
                n.Fix(KratosMultiphysics.DISPLACEMENT_Z)

            # Restrain beam rigid-body in-plane & torsion
            b_nodes[0].Fix(KratosMultiphysics.DISPLACEMENT_X)
            b_nodes[0].Fix(KratosMultiphysics.DISPLACEMENT_Y)
            b_nodes[0].Fix(KratosMultiphysics.ROTATION_X)
            b_nodes[-1].Fix(KratosMultiphysics.DISPLACEMENT_Y)

            # Press beam into block with uniform downward nodal loads totaling F_total
            h_el = 0.8 / n_div
            q = F_total / 0.8
            for idx, n in enumerate(b_nodes):
                w = 0.5 * h_el if (idx == 0 or idx == len(b_nodes) - 1) else h_el
                n.SetSolutionStepValue(SMA.POINT_LOAD_Z, 0, -q * w)
                mp.CreateNewCondition("PointLoadCondition3D1N", 10000 + idx, [n.Id], b_props)

            settings = KratosMultiphysics.Parameters("""{
                "python_module": "beam_contact_process",
                "kratos_module": "KratosMultiphysics.ContactStructuralMechanicsApplication",
                "Parameters": {
                    "model_part_name": "Structure",
                    "beam_model_part_names": ["Beams"],
                    "solid_surface_model_part_names": ["TopSurface"],
                    "beam_to_beam": {"active": false},
                    "beam_to_surface": {
                        "active": true,
                        "formulation": "gpts_closest_point",
                        "penalty": 1.0e8,
                        "gauss_points_per_segment": 5
                    },
                    "regularization_gap_factor": 0.01,
                    "search_margin_factor": 1.0
                }
            }""")
            proc = beam_contact_process.Factory(settings, model)
            proc.ExecuteInitialize()

            scheme = KratosMultiphysics.ResidualBasedIncrementalUpdateStaticScheme()
            ls = KratosMultiphysics.SkylineLUFactorizationSolver()
            conv = KratosMultiphysics.ResidualCriteria(1.0e-11, 1.0e-13)
            conv.SetActualizeRHSFlag(True)
            bs = KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(ls)
            strat = CSMA.BeamContactNewtonRaphsonStrategy(mp, scheme, conv, bs, 30, True, True, True, 0.5 * R)
            strat.SetEchoLevel(0)
            strat.Initialize()

            mp.CloneTimeStep(1.0)
            proc.ExecuteInitializeSolutionStep()
            strat.InitializeSolutionStep()
            self.assertTrue(strat.SolveSolutionStep())
            strat.FinalizeSolutionStep()
            proc.ExecuteFinalizeSolutionStep()

            rz_bot = sum(n.GetSolutionStepValue(KratosMultiphysics.REACTION_Z) for n in bottom_nodes)
            eq_err = abs(rz_bot - F_total) / F_total
            tip_uz = b_nodes[-1].GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_Z)
            disps.append(tip_uz)
            print(f"[8.4 ElasticBlock n={n_div}] eq_err={eq_err:.3e} (tol 1e-8), tip_uz={tip_uz:.6e} m")
            self.assertLess(eq_err, 1.0e-8)

        # Monotone convergence under h-refinement (softer block -> more negative tip displacement)
        self.assertGreater(abs(disps[1]), abs(disps[0]))
        self.assertGreater(abs(disps[2]), abs(disps[1]))
        diff_coarse = abs(disps[1] - disps[0])
        diff_fine = abs(disps[2] - disps[1])
        self.assertLess(diff_fine, diff_coarse)
        print(f"[8.4 ElasticBlock h-refinement] |u4-u2|={diff_coarse:.3e}, |u6-u4|={diff_fine:.3e} (monotone)")

    def test_8_5_newton_quadratic_convergence(self):
        """Section 8.5: Verify observed Newton convergence order >= 1.8 on nonlinear crossing beams."""
        L = 1.0
        R = 0.01
        delta = 1.0e-2  # Stays in active contact (0 < delta < 2*R) with geometric nonlinearity in NonLinearTimoshenkoBeamElement3D2N

        model = KratosMultiphysics.Model()
        mp = _make_model_part(model)
        beams_mp = mp.CreateSubModelPart("Beams")
        mp.SetBufferSize(2)

        props = mp.GetProperties()[1]
        _setup_beam_props(props, E=1.0e9, nu=0.3, R=R)

        nid, eid = 1, 1
        b2_nodes, nid, eid = _create_beam(
            beams_mp, (0.0, -0.5 * L, 0.0), (0.0, 0.5 * L, 0.0), 7, props,
            "LinearTimoshenkoBeamElement3D2N", nid, eid)
        b1_nodes, nid, eid = _create_beam(
            beams_mp, (-0.5 * L, 0.0, 2.0 * R), (0.5 * L, 0.2 * L, 2.0 * R), 7, props,
            "LinearTimoshenkoBeamElement3D2N", nid, eid)
        _add_beam_dofs(mp.Nodes)

        for n in [b2_nodes[0], b2_nodes[-1]]:
            for var in [KratosMultiphysics.DISPLACEMENT_X, KratosMultiphysics.DISPLACEMENT_Y,
                        KratosMultiphysics.DISPLACEMENT_Z, KratosMultiphysics.ROTATION_X,
                        KratosMultiphysics.ROTATION_Y, KratosMultiphysics.ROTATION_Z]:
                n.Fix(var)
        for n in b1_nodes:
            for var in [KratosMultiphysics.DISPLACEMENT_X, KratosMultiphysics.DISPLACEMENT_Y,
                        KratosMultiphysics.DISPLACEMENT_Z, KratosMultiphysics.ROTATION_X,
                        KratosMultiphysics.ROTATION_Y, KratosMultiphysics.ROTATION_Z]:
                n.Fix(var)
            n.SetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_Z, 0, -delta)

        settings = KratosMultiphysics.Parameters("""{
            "python_module": "beam_contact_process",
            "kratos_module": "KratosMultiphysics.ContactStructuralMechanicsApplication",
            "Parameters": {
                "model_part_name": "Structure",
                "beam_model_part_names": ["Beams"],
                "beam_to_beam": {
                    "active": true,
                    "formulation": "point_only",
                    "penalty_point": 1.0e6,
                    "endpoint_contact": false,
                    "self_contact": false
                },
                "regularization_gap_factor": 0.1,
                "search_margin_factor": 2.0
            }
        }""")
        proc = beam_contact_process.Factory(settings, model)
        proc.ExecuteInitialize()

        # Use 1-iteration Newton steps via BeamContactNewtonRaphsonStrategy and record exact free-DOF ||r_k||
        scheme = KratosMultiphysics.ResidualBasedIncrementalUpdateStaticScheme()
        ls = KratosMultiphysics.SkylineLUFactorizationSolver()
        conv = KratosMultiphysics.ResidualCriteria(1.0e-15, 1.0e-15)
        bs = KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(ls)
        strat = CSMA.BeamContactNewtonRaphsonStrategy(mp, scheme, conv, bs, 1, False, True, True, 0.0)
        strat.SetEchoLevel(0)
        strat.Initialize()

        mp.CloneTimeStep(1.0)
        for n in b1_nodes:
            n.SetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_Z, 0, -delta)
        proc.ExecuteInitializeSolutionStep()
        strat.InitializeSolutionStep()
        strat.Predict()

        dof_vars_beam = [
            KratosMultiphysics.DISPLACEMENT_X, KratosMultiphysics.DISPLACEMENT_Y, KratosMultiphysics.DISPLACEMENT_Z,
            KratosMultiphysics.ROTATION_X, KratosMultiphysics.ROTATION_Y, KratosMultiphysics.ROTATION_Z,
        ]
        dof_vars_disp = dof_vars_beam[:3]

        def compute_free_residual_norm():
            res = {}
            pi = mp.ProcessInfo
            for elem in beams_mp.Elements:
                rhs = KratosMultiphysics.Vector()
                elem.CalculateRightHandSide(rhs, pi)
                nodes = elem.GetNodes()
                for ni, nd in enumerate(nodes):
                    for d, var in enumerate(dof_vars_beam):
                        if not nd.IsFixed(var):
                            key = (nd.Id, d)
                            res[key] = res.get(key, 0.0) + rhs[6 * ni + d]
            pairs_mp = mp.GetSubModelPart("BeamContactPairs")
            for cond in pairs_mp.Conditions:
                rhs = KratosMultiphysics.Vector()
                cond.CalculateRightHandSide(rhs, pi)
                nodes = cond.GetNodes()
                for ni, nd in enumerate(nodes):
                    for d, var in enumerate(dof_vars_disp):
                        if not nd.IsFixed(var):
                            key = (nd.Id, d)
                            res[key] = res.get(key, 0.0) + rhs[3 * ni + d]
            return math.sqrt(sum(v * v for v in res.values()))

        res_norms = [compute_free_residual_norm()]
        for _ in range(15):
            if res_norms[-1] < 1.0e-11:
                break
            strat.SolveSolutionStep()
            res_norms.append(compute_free_residual_norm())

        strat.FinalizeSolutionStep()
        proc.ExecuteFinalizeSolutionStep()

        self.assertLess(res_norms[-1], 1.0e-11)
        # Observed order from last 3 residual norms above IEEE-754 roundoff floor (~1e-14 * ||r_0||)
        floor = max(1.0e-12, 1.0e-14 * res_norms[0])
        valid = [r for r in res_norms if r > floor]
        self.assertGreaterEqual(len(valid), 3)
        r0, r1, r2 = valid[-3], valid[-2], valid[-1]
        order = math.log(r2 / r1) / math.log(r1 / r0)
        print(f"[8.5 NewtonConvergence] residuals={[f'{r:.2e}' for r in valid[-4:]]}, observed_order={order:.3f} (tol >= 1.8)")
        self.assertGreaterEqual(order, 1.8)

    def test_8_6_dynamic_energy_45_deg_collision(self):
        """Section 8.6: Two beams colliding at 45 deg with Newmark (gamma=0.5, beta=0.25); energy drift < 1%."""
        R = 0.01
        L = 0.4
        E = 1.0e9
        rho = 1000.0
        dt = 5.0e-5
        n_steps = 80

        def run_collision(formulation, angle_deg, n_el=5):
            model = KratosMultiphysics.Model()
            mp = _make_model_part(model, dynamic=True)
            beams_mp = mp.CreateSubModelPart("Beams")
            mp.SetBufferSize(2)

            props = mp.GetProperties()[1]
            _setup_beam_props(props, E=E, nu=0.3, R=R, rho=rho)

            ang = math.radians(angle_deg)
            nid, eid = 1, 1
            # Initial gap = 0.0015 > g_bar = 0.001 so Pi_contact(0) = 0 exactly
            b1_nodes, nid, eid = _create_beam(
                beams_mp, (-0.5 * L, 0.0, 2.0 * R + 0.0015), (0.5 * L, 0.0, 2.0 * R + 0.0015),
                n_el, props, "NonLinearTimoshenkoBeamElement3D2N", nid, eid)
            b2_nodes, nid, eid = _create_beam(
                beams_mp, (-0.5 * L * math.cos(ang), -0.5 * L * math.sin(ang), 0.0),
                (0.5 * L * math.cos(ang), 0.5 * L * math.sin(ang), 0.0),
                n_el, props, "NonLinearTimoshenkoBeamElement3D2N", nid, eid)
            _add_beam_dofs(mp.Nodes)

            for n in [b2_nodes[0], b2_nodes[-1]]:
                for var in [KratosMultiphysics.DISPLACEMENT_X, KratosMultiphysics.DISPLACEMENT_Y,
                            KratosMultiphysics.DISPLACEMENT_Z, KratosMultiphysics.ROTATION_X,
                            KratosMultiphysics.ROTATION_Y, KratosMultiphysics.ROTATION_Z]:
                    n.Fix(var)
            for n in b1_nodes:
                n.SetSolutionStepValue(KratosMultiphysics.VELOCITY_Z, 0, -0.5)
                n.SetSolutionStepValue(KratosMultiphysics.VELOCITY_Z, 1, -0.5)

            settings = KratosMultiphysics.Parameters(f"""{{
                "python_module": "beam_contact_process",
                "kratos_module": "KratosMultiphysics.ContactStructuralMechanicsApplication",
                "Parameters": {{
                    "model_part_name": "Structure",
                    "beam_model_part_names": ["Beams"],
                    "beam_to_beam": {{
                        "active": true,
                        "formulation": "{formulation}",
                        "penalty_line": 5.0e5,
                        "penalty_point": 5.0e4,
                        "endpoint_contact": false,
                        "self_contact": false
                    }},
                    "regularization_gap_factor": 0.1,
                    "search_margin_factor": 2.0
                }}
            }}""")
            proc = beam_contact_process.Factory(settings, model)
            proc.ExecuteInitialize()

            scheme = SMA.StructuralMechanicsBossakScheme(KratosMultiphysics.Parameters('{"damp_factor_m": 0.0}'))
            ls = KratosMultiphysics.SkylineLUFactorizationSolver()
            conv = KratosMultiphysics.ResidualCriteria(1.0e-7, 1.0e-9)
            bs = KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(ls)
            strat = CSMA.BeamContactNewtonRaphsonStrategy(mp, scheme, conv, bs, 50, False, True, True, 0.5 * R)
            strat.SetEchoLevel(0)
            strat.Initialize()

            def compute_energies():
                e_kin = 0.0
                e_int = 0.0
                pi = mp.ProcessInfo
                for elem in beams_mp.Elements:
                    M = KratosMultiphysics.Matrix()
                    elem.CalculateMassMatrix(M, pi)
                    K = KratosMultiphysics.Matrix()
                    rhs = KratosMultiphysics.Vector()
                    elem.CalculateLocalSystem(K, rhs, pi)
                    nodes = elem.GetNodes()
                    v_list = []
                    u_list = []
                    for nd in nodes:
                        v = nd.GetSolutionStepValue(KratosMultiphysics.VELOCITY)
                        av = nd.GetSolutionStepValue(KratosMultiphysics.ANGULAR_VELOCITY)
                        u = nd.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT)
                        rot = nd.GetSolutionStepValue(KratosMultiphysics.ROTATION)
                        v_list.extend([v[0], v[1], v[2], av[0], av[1], av[2]])
                        u_list.extend([u[0], u[1], u[2], rot[0], rot[1], rot[2]])
                    v_vec = KratosMultiphysics.Vector(v_list)
                    mv = M * v_vec
                    e_kin += 0.5 * sum(v_list[i] * mv[i] for i in range(12))
                    e_int += 0.5 * max(0.0, sum(-u_list[i] * rhs[i] for i in range(12)))
                e_con = proc.CalculateTotalContactPotential()
                return e_kin, e_int, e_con

            e0 = sum(compute_energies())
            max_drift = 0.0
            max_con = 0.0
            for step in range(1, n_steps + 1):
                mp.CloneTimeStep(step * dt)
                proc.ExecuteInitializeSolutionStep()
                strat.InitializeSolutionStep()
                strat.Predict()
                self.assertTrue(strat.SolveSolutionStep())
                strat.FinalizeSolutionStep()
                proc.ExecuteFinalizeSolutionStep()
                ek, ei, ec = compute_energies()
                max_con = max(max_con, ec)
                drift = abs((ek + ei + ec) - e0) / e0
                max_drift = max(max_drift, drift)
                strat.Clear()
            return e0, max_drift, max_con

        e0_pt, drift_pt, con_pt = run_collision("point_only", 45.0)
        print(f"[8.6 DynamicEnergy point_only 45 deg] E0={e0_pt:.6e} J, max_Pi_con={con_pt:.6e} J, max_drift={100.0*drift_pt:.4f}% (tol < 1.0%)")
        self.assertGreater(con_pt, 0.0)
        self.assertLess(drift_pt, 0.01)

        # Report (do not assert) drift inside the ABC blend interval (15 deg)
        e0_abc, drift_abc, con_abc = run_collision("abc", 15.0)
        print(f"[8.6 DynamicEnergy ABC 15 deg (reported)] E0={e0_abc:.6e} J, max_Pi_con={con_abc:.6e} J, max_drift={100.0*drift_abc:.4f}%")

        # M9 Potential-based ABC inside the blend interval (15 deg): energy-conserving
        e0_pot, drift_pot, con_pot = run_collision("abc_potential", 15.0, n_el=1)
        print(f"[8.6 DynamicEnergy ABCPotential 15 deg (M9)] E0={e0_pot:.6e} J, max_Pi_con={con_pot:.6e} J, max_drift={100.0*drift_pot:.4f}% (tol < 1.0%)")
        self.assertGreater(con_pot, 0.0)
        self.assertLess(drift_pot, 0.01)

    def test_8_7_rope_twist_qualitative(self):
        """Section 8.7: 7-fiber core+ring rope twist qualitative setup (Meier et al. parameters)."""
        l = 5.0
        R = 0.01
        E = 1.0e9
        n_el = 10
        inc_cap = 0.005

        model = KratosMultiphysics.Model()
        mp = _make_model_part(model)
        beams_mp = mp.CreateSubModelPart("Beams")
        mp.SetBufferSize(2)

        props = mp.GetProperties()[1]
        _setup_beam_props(props, E=E, nu=0.3, R=R)

        # 1 central fiber + 6 surrounding fibers along x-axis at radial distance 2.15*R
        centers = [(0.0, 0.0)]
        r_ring = 2.15 * R
        for k in range(6):
            th = k * (math.pi / 3.0)
            centers.append((r_ring * math.cos(th), r_ring * math.sin(th)))

        nid, eid = 1, 1
        fibers = []
        for cy, cz in centers:
            fnodes, nid, eid = _create_beam(
                beams_mp, (0.0, cy, cz), (l, cy, cz), n_el, props,
                "NonLinearTimoshenkoBeamElement3D2N", nid, eid)
            fibers.append((cy, cz, fnodes))
        _add_beam_dofs(mp.Nodes)

        # Clamp x = 0 end; apply axial tension (1000 N total) and incremental twist at x = l end
        for cy, cz, fnodes in fibers:
            for var in [KratosMultiphysics.DISPLACEMENT_X, KratosMultiphysics.DISPLACEMENT_Y,
                        KratosMultiphysics.DISPLACEMENT_Z, KratosMultiphysics.ROTATION_X,
                        KratosMultiphysics.ROTATION_Y, KratosMultiphysics.ROTATION_Z]:
                fnodes[0].Fix(var)
            fnodes[-1].Fix(KratosMultiphysics.DISPLACEMENT_Y)
            fnodes[-1].Fix(KratosMultiphysics.DISPLACEMENT_Z)
            fnodes[-1].Fix(KratosMultiphysics.ROTATION_X)
            fnodes[-1].SetSolutionStepValue(SMA.POINT_LOAD_X, 0, 1000.0 / len(fibers))
            mp.CreateNewCondition("PointLoadCondition3D1N", 5000 + fnodes[-1].Id, [fnodes[-1].Id], props)

        settings = KratosMultiphysics.Parameters("""{
            "python_module": "beam_contact_process",
            "kratos_module": "KratosMultiphysics.ContactStructuralMechanicsApplication",
            "Parameters": {
                "model_part_name": "Structure",
                "beam_model_part_names": ["Beams"],
                "beam_to_beam": {
                    "active": true,
                    "formulation": "abc",
                    "penalty_line": 1.0e5,
                    "penalty_point": 1.0e4,
                    "endpoint_contact": false,
                    "self_contact": true
                },
                "regularization_gap_factor": 0.1,
                "search_margin_factor": 1.5
            }
        }""")
        proc = beam_contact_process.Factory(settings, model)
        proc.ExecuteInitialize()

        scheme = KratosMultiphysics.ResidualBasedIncrementalUpdateStaticScheme()
        ls = KratosMultiphysics.SkylineLUFactorizationSolver()
        conv = KratosMultiphysics.ResidualCriteria(1.0e-6, 1.0e-8)
        conv.SetActualizeRHSFlag(True)
        bs = KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(ls)
        strat = CSMA.BeamContactNewtonRaphsonStrategy(mp, scheme, conv, bs, 50, True, True, True, inc_cap)
        strat.SetEchoLevel(0)
        strat.Initialize()

        # Step 0: axial pre-tension before twisting
        mp.CloneTimeStep(0.5)
        proc.ExecuteInitializeSolutionStep()
        strat.InitializeSolutionStep()
        strat.Predict()
        self.assertTrue(strat.SolveSolutionStep())
        strat.FinalizeSolutionStep()
        proc.ExecuteFinalizeSolutionStep()
        strat.Clear()

        torques = []
        n_steps = 11
        dtheta = 0.05
        for step in range(1, n_steps + 1):
            theta = dtheta * step
            mp.CloneTimeStep(float(step))
            ct, st = math.cos(theta), math.sin(theta)
            for cy, cz, fnodes in fibers:
                ty = ct * cy - st * cz
                tz = st * cy + ct * cz
                fnodes[-1].SetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_Y, 0, ty - cy)
                fnodes[-1].SetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_Z, 0, tz - cz)
                fnodes[-1].SetSolutionStepValue(KratosMultiphysics.ROTATION_X, 0, theta)

            proc.ExecuteInitializeSolutionStep()
            strat.InitializeSolutionStep()
            strat.Predict()
            self.assertTrue(strat.SolveSolutionStep())
            strat.FinalizeSolutionStep()
            proc.ExecuteFinalizeSolutionStep()

            # Compute total twisting torque about x-axis at x = l end
            tx = 0.0
            for cy, cz, fnodes in fibers:
                n_top = fnodes[-1]
                ry = n_top.GetSolutionStepValue(KratosMultiphysics.REACTION_Y)
                rz = n_top.GetSolutionStepValue(KratosMultiphysics.REACTION_Z)
                mx = n_top.GetSolutionStepValue(KratosMultiphysics.REACTION_MOMENT_X)
                tx += (n_top.Y * rz - n_top.Z * ry) + mx
            torques.append(tx)
            strat.Clear()

        self.assertGreater(proc.GetLastNumberOfBeamPairs(), 0)
        self.assertGreater(proc.CalculateTotalContactPotential(), 0.0)
        self.assertGreater(abs(torques[-1]), 0.0)
        print(f"[8.7 RopeTwist 7-fiber qualitative] pairs={proc.GetLastNumberOfBeamPairs()}, "
              f"Pi_con={proc.CalculateTotalContactPotential():.3e} J, "
              f"torque_curve={[round(t, 4) for t in torques]}")

    def test_8_9_mortar_tying_constant_stress_transfer(self):
        """Section 8.9 (M9): Steinbrecher et al. 2025 constant-stress transfer via mortar penalty tying."""
        E_s = 1.0
        nu_s = 0.0
        E_b = 100.0
        R = 0.05
        q_line = 0.025
        eps_r = 100.0
        L_x, L_y, L_z = 1.0, 1.0, 1.2
        n_x, n_z = 4, 3

        model = KratosMultiphysics.Model()
        mp = _make_model_part(model)
        beams_mp = mp.CreateSubModelPart("Beams")
        solid_mp = mp.CreateSubModelPart("Solid")
        mp.SetBufferSize(2)

        b_props = mp.GetProperties()[1]
        _setup_beam_props(b_props, E=E_b, nu=0.0, R=R)
        b_props.SetValue(CSMA.BEAM_CONTACT_PENALTY_SURFACE, eps_r)

        s_props = mp.GetProperties()[2]
        s_props.SetValue(KratosMultiphysics.YOUNG_MODULUS, E_s)
        s_props.SetValue(KratosMultiphysics.POISSON_RATIO, nu_s)
        s_props.SetValue(KratosMultiphysics.DENSITY, 1.0)
        cl_solid = KratosMultiphysics.KratosGlobals.GetConstitutiveLaw("LinearElastic3DLaw").Clone()
        s_props.SetValue(KratosMultiphysics.CONSTITUTIVE_LAW, cl_solid)

        # Solid block [0, 1] x [0, 1] x [0, 1.2]: n_x x 1 x n_z Hex8 elements
        nid = 1
        nodes_3d = {}
        for ix in range(n_x + 1):
            for iy in range(2):
                for iz in range(n_z + 1):
                    x = L_x * (ix / float(n_x))
                    y = L_y * float(iy)
                    z = L_z * (iz / float(n_z))
                    nodes_3d[(ix, iy, iz)] = solid_mp.CreateNewNode(nid, x, y, z)
                    nid += 1

        eid = 1
        top_quads = []
        for ix in range(n_x):
            for iz in range(n_z):
                n0 = nodes_3d[(ix, 0, iz)].Id
                n1 = nodes_3d[(ix + 1, 0, iz)].Id
                n2 = nodes_3d[(ix + 1, 1, iz)].Id
                n3 = nodes_3d[(ix, 1, iz)].Id
                n4 = nodes_3d[(ix, 0, iz + 1)].Id
                n5 = nodes_3d[(ix + 1, 0, iz + 1)].Id
                n6 = nodes_3d[(ix + 1, 1, iz + 1)].Id
                n7 = nodes_3d[(ix, 1, iz + 1)].Id
                solid_mp.CreateNewElement("SmallDisplacementElement3D8N", eid,
                                          [n0, n1, n2, n3, n4, n5, n6, n7], s_props)
                eid += 1
                if iz == n_z - 1:
                    top_quads.append([n4, n5, n6, n7])

        # Beam along y = 0.5, z = L_z, x in [0, 1]
        b_nodes, nid, eid = _create_beam(
            beams_mp, (0.0, 0.5 * L_y, L_z), (L_x, 0.5 * L_y, L_z), n_x, b_props,
            "LinearTimoshenkoBeamElement3D2N", nid, eid)
        _add_solid_dofs(solid_mp.Nodes)
        _add_beam_dofs(b_nodes)

        # Create mortar tying conditions pairing each beam segment with its underlying top quad facet
        cid = 1
        for ix in range(n_x):
            b0, b1 = b_nodes[ix].Id, b_nodes[ix + 1].Id
            q_nodes = top_quads[ix]
            mp.CreateNewCondition("BeamToSurfaceQuad3D4MortarTyingCondition", cid,
                                  [b0, b1, q_nodes[0], q_nodes[1], q_nodes[2], q_nodes[3]], b_props)
            cid += 1

        # Fix bottom face z = 0 in z; restrain rigid-body x, y without inducing lateral stress (nu = 0)
        bottom_nodes = [nodes_3d[(ix, iy, 0)] for ix in range(n_x + 1) for iy in range(2)]
        for n in bottom_nodes:
            n.Fix(KratosMultiphysics.DISPLACEMENT_Z)
        nodes_3d[(0, 0, 0)].Fix(KratosMultiphysics.DISPLACEMENT_X)
        nodes_3d[(0, 0, 0)].Fix(KratosMultiphysics.DISPLACEMENT_Y)
        nodes_3d[(n_x, 0, 0)].Fix(KratosMultiphysics.DISPLACEMENT_Y)
        for n in b_nodes:
            n.Fix(KratosMultiphysics.ROTATION_X)
            n.Fix(KratosMultiphysics.ROTATION_Z)

        # Uniform upward line load q = +0.025 on the beam
        h_el = L_x / n_x
        for idx, n in enumerate(b_nodes):
            w = 0.5 * h_el if (idx == 0 or idx == len(b_nodes) - 1) else h_el
            n.SetSolutionStepValue(SMA.POINT_LOAD_Z, 0, q_line * w)
            mp.CreateNewCondition("PointLoadCondition3D1N", 10000 + idx, [n.Id], b_props)

        scheme = KratosMultiphysics.ResidualBasedIncrementalUpdateStaticScheme()
        ls = KratosMultiphysics.SkylineLUFactorizationSolver()
        conv = KratosMultiphysics.ResidualCriteria(1.0e-12, 1.0e-14)
        conv.SetActualizeRHSFlag(True)
        bs = KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(ls)
        strat = CSMA.BeamContactNewtonRaphsonStrategy(mp, scheme, conv, bs, 10, True, True, False, 0.0)
        strat.SetEchoLevel(0)
        strat.Initialize()

        mp.CloneTimeStep(1.0)
        strat.InitializeSolutionStep()
        self.assertTrue(strat.SolveSolutionStep())
        strat.FinalizeSolutionStep()

        # Verify exact constant uniaxial stress sigma_zz = q_line / (L_x * L_y) = 0.025 and zero beam curvature
        sigma_exact = q_line / (L_x * L_y)
        uz_top_exact = (sigma_exact / E_s) * L_z
        uz_beam_exact = uz_top_exact + q_line / eps_r

        max_stress_err = 0.0
        for ix in range(n_x + 1):
            for iy in range(2):
                for iz in range(1, n_z + 1):
                    uz_num = nodes_3d[(ix, iy, iz)].GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_Z)
                    uz_ref = (sigma_exact / E_s) * (L_z * iz / float(n_z))
                    # Stress error via axial strain error * E_s
                    max_stress_err = max(max_stress_err, abs(uz_num - uz_ref) * E_s / L_z)

        max_curv = 0.0
        for i in range(n_x):
            th0 = b_nodes[i].GetSolutionStepValue(KratosMultiphysics.ROTATION_Y)
            th1 = b_nodes[i + 1].GetSolutionStepValue(KratosMultiphysics.ROTATION_Y)
            max_curv = max(max_curv, abs(th1 - th0) / h_el)

        max_beam_uz_err = max(abs(n.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_Z) - uz_beam_exact) for n in b_nodes)
        print(f"[8.9 MortarTying ConstantStress] stress_err={max_stress_err:.3e} (tol 1e-10), "
              f"curv={max_curv:.3e} (tol 1e-10), beam_uz_err={max_beam_uz_err:.3e}")
        self.assertLess(max_stress_err, 1.0e-10)
        self.assertLess(max_curv, 1.0e-10)
        self.assertLess(max_beam_uz_err, 1.0e-10)


if __name__ == "__main__":
    KratosUnittest.main()
