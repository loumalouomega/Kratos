import math

import KratosMultiphysics
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
from KratosMultiphysics.ContactStructuralMechanicsApplication import beam_contact_process


def _setup_beam_properties(props, E=2.1e11, nu=0.3, R=0.01, rho=7850.0):
    area = math.pi * R * R
    inertia = 0.25 * math.pi * R**4
    kappa = 0.9  # Timoshenko shear factor for circular section
    props.SetValue(KratosMultiphysics.YOUNG_MODULUS, E)
    props.SetValue(KratosMultiphysics.POISSON_RATIO, nu)
    props.SetValue(KratosMultiphysics.DENSITY, rho)
    props.SetValue(SMA.CROSS_AREA, area)
    props.SetValue(SMA.I22, inertia)
    props.SetValue(SMA.I33, inertia)
    props.SetValue(SMA.AREA_EFFECTIVE_Y, kappa * area)
    props.SetValue(SMA.AREA_EFFECTIVE_Z, kappa * area)
    props.SetValue(CSMA.BEAM_CONTACT_RADIUS, R)
    cl = KratosMultiphysics.KratosGlobals.GetConstitutiveLaw("TimoshenkoBeamElasticConstitutiveLaw3D").Clone()
    props.SetValue(KratosMultiphysics.CONSTITUTIVE_LAW, cl)


def _create_beam_mesh(sub_mp, p0, p1, n_elems, props, elem_name, next_node_id, next_elem_id):
    nodes = []
    for i in range(n_elems + 1):
        t = i / float(n_elems)
        x = p0[0] + t * (p1[0] - p0[0])
        y = p0[1] + t * (p1[1] - p0[1])
        z = p0[2] + t * (p1[2] - p0[2])
        node = sub_mp.CreateNewNode(next_node_id, x, y, z)
        next_node_id += 1
        nodes.append(node)
    for i in range(n_elems):
        sub_mp.CreateNewElement(elem_name, next_elem_id, [nodes[i].Id, nodes[i + 1].Id], props)
        next_elem_id += 1
    return nodes, next_node_id, next_elem_id


def _add_structural_dofs(model_part, dynamic=False):
    for node in model_part.Nodes:
        node.AddDof(KratosMultiphysics.DISPLACEMENT_X, KratosMultiphysics.REACTION_X)
        node.AddDof(KratosMultiphysics.DISPLACEMENT_Y, KratosMultiphysics.REACTION_Y)
        node.AddDof(KratosMultiphysics.DISPLACEMENT_Z, KratosMultiphysics.REACTION_Z)
        node.AddDof(KratosMultiphysics.ROTATION_X, KratosMultiphysics.REACTION_MOMENT_X)
        node.AddDof(KratosMultiphysics.ROTATION_Y, KratosMultiphysics.REACTION_MOMENT_Y)
        node.AddDof(KratosMultiphysics.ROTATION_Z, KratosMultiphysics.REACTION_MOMENT_Z)


def _make_base_model_part(model, dynamic=False):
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


class TestBeamContact(KratosUnittest.TestCase):

    def test_factory_and_check_failures(self):
        model = KratosMultiphysics.Model()
        mp = _make_base_model_part(model)
        mp.CreateSubModelPart("Beams")

        # Penalty = 0.0 must fail Check() with a clear error
        bad_settings = KratosMultiphysics.Parameters("""{
            "python_module": "beam_contact_process",
            "kratos_module": "KratosMultiphysics.ContactStructuralMechanicsApplication",
            "Parameters": {
                "model_part_name": "Structure",
                "beam_model_part_names": ["Beams"],
                "beam_to_beam": {
                    "active": true,
                    "formulation": "abc",
                    "penalty_line": 0.0,
                    "penalty_point": 0.0
                }
            }
        }""")
        proc = beam_contact_process.Factory(bad_settings, model)
        with self.assertRaises(RuntimeError):
            proc.Check()

        # Beam-to-surface with penalty = 0.0 must fail Check()
        bad_b2s = KratosMultiphysics.Parameters("""{
            "python_module": "beam_contact_process",
            "kratos_module": "KratosMultiphysics.ContactStructuralMechanicsApplication",
            "Parameters": {
                "model_part_name": "Structure",
                "beam_model_part_names": ["Beams"],
                "solid_surface_model_part_names": [],
                "beam_to_beam": {"active": false},
                "beam_to_surface": {"active": true, "penalty": 0.0}
            }
        }""")
        proc_b2s = beam_contact_process.Factory(bad_b2s, model)
        with self.assertRaises(RuntimeError):
            proc_b2s.Check()

    def test_static_crossing_beams_and_increment_cap(self):
        model = KratosMultiphysics.Model()
        mp = _make_base_model_part(model)
        beams_mp = mp.CreateSubModelPart("Beams")
        mp.SetBufferSize(2)

        R = 0.01
        L = 1.0
        props = mp.GetProperties()[1]
        _setup_beam_properties(props, E=2.1e11, nu=0.3, R=R)

        # Beam 2 along Y (simply supported), Beam 1 along X (prescribed downward by delta)
        n_el = 9
        nid, eid = 1, 1
        b2_nodes, nid, eid = _create_beam_mesh(
            beams_mp, (0.0, -0.5 * L, 0.0), (0.0, 0.5 * L, 0.0), n_el, props,
            "LinearTimoshenkoBeamElement3D2N", nid, eid)
        b1_nodes, nid, eid = _create_beam_mesh(
            beams_mp, (-0.5 * L, 0.0, 2.0 * R), (0.5 * L, 0.0, 2.0 * R), n_el, props,
            "LinearTimoshenkoBeamElement3D2N", nid, eid)
        _add_structural_dofs(mp)

        # Simply supported beam 2 (prevent rigid-body x/y/torsion as well)
        for idx, n in enumerate([b2_nodes[0], b2_nodes[-1]]):
            n.Fix(KratosMultiphysics.DISPLACEMENT_X)
            n.Fix(KratosMultiphysics.DISPLACEMENT_Z)
            if idx == 0:
                n.Fix(KratosMultiphysics.DISPLACEMENT_Y)
                n.Fix(KratosMultiphysics.ROTATION_Y)

        # Rigidly prescribed beam 1
        delta = 1.0e-3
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
                    "penalty_point": 1.0e7,
                    "endpoint_contact": false,
                    "self_contact": false
                },
                "regularization_gap_factor": 0.1,
                "search_margin_factor": 1.0
            }
        }""")
        proc = beam_contact_process.Factory(settings, model)
        proc.ExecuteInitialize()

        # Use BeamContactNewtonRaphsonStrategy with a tight increment cap to verify capping triggers and converges
        scheme = KratosMultiphysics.ResidualBasedIncrementalUpdateStaticScheme()
        linear_solver = KratosMultiphysics.SkylineLUFactorizationSolver()
        conv = KratosMultiphysics.ResidualCriteria(1.0e-9, 1.0e-12)
        b_and_s = KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(linear_solver)
        cap = 2.0e-4  # smaller than beam 2 deflection (~9e-4), so capping must trigger!
        strategy = CSMA.BeamContactNewtonRaphsonStrategy(
            mp, scheme, conv, b_and_s, 40, True, True, True, cap)
        strategy.SetEchoLevel(0)
        strategy.Initialize()

        mp.CloneTimeStep(1.0)
        for n in b1_nodes:
            n.SetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_Z, 0, -delta)
        proc.ExecuteInitializeSolutionStep()
        strategy.Clear()
        strategy.InitializeSolutionStep()
        converged = strategy.SolveSolutionStep()
        strategy.FinalizeSolutionStep()
        proc.ExecuteFinalizeSolutionStep()

        self.assertTrue(converged)
        self.assertGreater(proc.GetLastNumberOfBeamPairs(), 0)
        self.assertGreater(strategy.GetClipCount(), 0)

        # Equilibrium: sum of z-reactions on beam 2 must equal -sum of z-reactions on beam 1
        rz_b2 = b2_nodes[0].GetSolutionStepValue(KratosMultiphysics.REACTION_Z) + \
                b2_nodes[-1].GetSolutionStepValue(KratosMultiphysics.REACTION_Z)
        rz_b1 = sum(n.GetSolutionStepValue(KratosMultiphysics.REACTION_Z) for n in b1_nodes)
        self.assertGreater(abs(rz_b2), 1.0)
        rel_eq = abs(rz_b1 + rz_b2) / abs(rz_b2)
        self.assertLess(rel_eq, 1.0e-8)

    def test_dynamic_colliding_beams_newmark(self):
        model = KratosMultiphysics.Model()
        mp = _make_base_model_part(model, dynamic=True)
        beams_mp = mp.CreateSubModelPart("Beams")
        mp.SetBufferSize(2)

        R = 0.01
        L = 0.4
        props = mp.GetProperties()[1]
        _setup_beam_properties(props, E=1.0e9, nu=0.3, R=R, rho=1000.0)

        # Two NonLinearTimoshenkoBeamElement3D2N beams colliding at 90 deg
        n_el = 5
        nid, eid = 1, 1
        b1_nodes, nid, eid = _create_beam_mesh(
            beams_mp, (-0.5 * L, 0.0, 2.0 * R + 0.002), (0.5 * L, 0.0, 2.0 * R + 0.002),
            n_el, props, "NonLinearTimoshenkoBeamElement3D2N", nid, eid)
        b2_nodes, nid, eid = _create_beam_mesh(
            beams_mp, (0.0, -0.5 * L, 0.0), (0.0, 0.5 * L, 0.0),
            n_el, props, "NonLinearTimoshenkoBeamElement3D2N", nid, eid)
        _add_structural_dofs(mp, dynamic=True)

        # Fix ends of beam 2; give beam 1 downward initial velocity vz = -1.0 m/s
        for n in [b2_nodes[0], b2_nodes[-1]]:
            for var in [KratosMultiphysics.DISPLACEMENT_X, KratosMultiphysics.DISPLACEMENT_Y,
                        KratosMultiphysics.DISPLACEMENT_Z, KratosMultiphysics.ROTATION_X,
                        KratosMultiphysics.ROTATION_Y, KratosMultiphysics.ROTATION_Z]:
                n.Fix(var)
        for n in b1_nodes:
            n.SetSolutionStepValue(KratosMultiphysics.VELOCITY_Z, 0, -1.0)
            n.SetSolutionStepValue(KratosMultiphysics.VELOCITY_Z, 1, -1.0)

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

        # Newmark with rotation DOFs (damp_factor_m = 0.0 -> gamma = 0.5, beta = 0.25)
        scheme = SMA.StructuralMechanicsBossakScheme(KratosMultiphysics.Parameters('{"damp_factor_m": 0.0}'))
        linear_solver = KratosMultiphysics.SkylineLUFactorizationSolver()
        conv = KratosMultiphysics.ResidualCriteria(1.0e-8, 1.0e-11)
        b_and_s = KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(linear_solver)
        strategy = CSMA.BeamContactNewtonRaphsonStrategy(
            mp, scheme, conv, b_and_s, 30, False, True, True, 0.5 * R)
        strategy.SetEchoLevel(0)
        strategy.Initialize()

        dt = 5.0e-4
        max_contact_pot = 0.0
        for step in range(1, 11):
            mp.CloneTimeStep(step * dt)
            proc.ExecuteInitializeSolutionStep()
            strategy.InitializeSolutionStep()
            strategy.Predict()
            self.assertTrue(strategy.SolveSolutionStep())
            strategy.FinalizeSolutionStep()
            proc.ExecuteFinalizeSolutionStep()
            max_contact_pot = max(max_contact_pot, proc.CalculateTotalContactPotential())
            strategy.Clear()

        # Beams must have collided (positive contact potential during impact)
        self.assertGreater(max_contact_pot, 0.0)

    def test_static_beam_on_rigid_quad_surface(self):
        model = KratosMultiphysics.Model()
        mp = _make_base_model_part(model)
        beams_mp = mp.CreateSubModelPart("Beams")
        surf_mp = mp.CreateSubModelPart("Surface")
        mp.SetBufferSize(2)

        R = 0.01
        L = 1.0
        b_props = mp.GetProperties()[1]
        _setup_beam_properties(b_props, E=2.1e11, nu=0.3, R=R)
        s_props = mp.GetProperties()[2]

        # Rigid flat quad surface at z = 0 (outward normal = +z)
        sn1 = surf_mp.CreateNewNode(1, -0.5, -0.5, 0.0)
        sn2 = surf_mp.CreateNewNode(2,  1.5, -0.5, 0.0)
        sn3 = surf_mp.CreateNewNode(3,  1.5,  0.5, 0.0)
        sn4 = surf_mp.CreateNewNode(4, -0.5,  0.5, 0.0)
        surf_mp.CreateNewCondition("SurfaceCondition3D4N", 1, [1, 2, 3, 4], s_props)

        # Straight beam resting at z = R (initially just touching)
        b_nodes, _, _ = _create_beam_mesh(
            beams_mp, (0.0, 0.0, R), (L, 0.0, R), 4, b_props,
            "LinearTimoshenkoBeamElement3D2N", 5, 1)
        _add_structural_dofs(mp)

        for n in [sn1, sn2, sn3, sn4]:
            for var in [KratosMultiphysics.DISPLACEMENT_X, KratosMultiphysics.DISPLACEMENT_Y,
                        KratosMultiphysics.DISPLACEMENT_Z, KratosMultiphysics.ROTATION_X,
                        KratosMultiphysics.ROTATION_Y, KratosMultiphysics.ROTATION_Z]:
                n.Fix(var)

        # Prevent rigid-body in-plane/torsion motion of the beam while leaving z free
        b_nodes[0].Fix(KratosMultiphysics.DISPLACEMENT_X)
        b_nodes[0].Fix(KratosMultiphysics.DISPLACEMENT_Y)
        b_nodes[0].Fix(KratosMultiphysics.ROTATION_X)
        b_nodes[-1].Fix(KratosMultiphysics.DISPLACEMENT_Y)

        # Apply uniform downward nodal loads totaling Q = 100 N via PointLoadCondition3D1N
        q = 100.0
        h_el = L / 4.0
        for idx, n in enumerate(b_nodes):
            w = 0.5 * h_el if (idx == 0 or idx == len(b_nodes) - 1) else h_el
            n.SetSolutionStepValue(SMA.POINT_LOAD_Z, 0, -q * w)
            mp.CreateNewCondition("PointLoadCondition3D1N", 100 + idx, [n.Id], b_props)

        settings = KratosMultiphysics.Parameters("""{
            "python_module": "beam_contact_process",
            "kratos_module": "KratosMultiphysics.ContactStructuralMechanicsApplication",
            "Parameters": {
                "model_part_name": "Structure",
                "beam_model_part_names": ["Beams"],
                "solid_surface_model_part_names": ["Surface"],
                "beam_to_beam": {"active": false},
                "beam_to_surface": {
                    "active": true,
                    "formulation": "gpts_closest_point",
                    "penalty": 1.0e8,
                    "gauss_points_per_segment": 5
                },
                "regularization_gap_factor": 0.1,
                "search_margin_factor": 1.0
            }
        }""")
        proc = beam_contact_process.Factory(settings, model)
        proc.ExecuteInitialize()

        scheme = KratosMultiphysics.ResidualBasedIncrementalUpdateStaticScheme()
        linear_solver = KratosMultiphysics.SkylineLUFactorizationSolver()
        conv = KratosMultiphysics.ResidualCriteria(1.0e-14, 1.0e-14)
        conv.SetActualizeRHSFlag(True)
        b_and_s = KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(linear_solver)
        strategy = CSMA.BeamContactNewtonRaphsonStrategy(
            mp, scheme, conv, b_and_s, 30, True, True, True, 0.0)
        strategy.SetEchoLevel(0)
        strategy.Initialize()

        mp.CloneTimeStep(1.0)
        proc.ExecuteInitializeSolutionStep()
        strategy.Clear()
        strategy.InitializeSolutionStep()
        self.assertTrue(strategy.SolveSolutionStep())
        strategy.FinalizeSolutionStep()
        proc.ExecuteFinalizeSolutionStep()

        # Check equilibrium: total upward z-reaction on rigid surface == +q*L
        rz_surf = sum(n.GetSolutionStepValue(KratosMultiphysics.REACTION_Z) for n in [sn1, sn2, sn3, sn4])
        rel_err = abs(rz_surf - (q * L)) / (q * L)
        self.assertLess(rel_err, 1.0e-10)


if __name__ == "__main__":
    KratosUnittest.main()
