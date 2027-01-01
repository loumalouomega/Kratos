# Importing the Kratos Library
import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as kratos_utils
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
from KratosMultiphysics.ContactStructuralMechanicsApplication import frictional_law_factory

from math import cos, exp, pi, sqrt
import json
import numpy as np

from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis
from frictional_blocks_utilities import CreateParameters, FrictionalBlocksAnalysis, FixDisplacement, TotalReaction

ALM, PENALTY = "ALMContactFrictional", "PenaltyContactFrictional"

def _Law(**settings):
    return CSMA.GeneralFrictionalLaw(KM.Parameters(json.dumps(settings)))

class TestGeneralFrictionalLaw(KratosUnittest.TestCase):
    """ The maximum tangential traction of each law and its derivatives """

    def setUp(self):
        self.model_part = KM.Model().CreateModelPart("Main")
        self.node = self.model_part.CreateNewNode(1, 0.0, 0.0, 0.0)

    def _Threshold(self, law, pressure, velocity=0.0, temperature=0.0, integral=0.0):
        state = CSMA.FrictionalState()
        state.Pressure, state.SlipVelocity, state.Temperature, state.PressureSlipIntegral = pressure, velocity, temperature, integral
        return law.CalculateThreshold(state, self.node, self.model_part.ProcessInfo)

    def test_thresholds(self):
        rate = lambda v : 0.2 + 0.1 * exp(- v / 0.5)
        for settings, state, reference in (
            (dict(name="Coulomb", friction_coefficient=0.3), (10.0, 2.0), 3.0),
            (dict(name="Tresca", friction_threshold=4.0), (10.0, 2.0), 4.0),
            (dict(name="CappedCoulomb", friction_coefficient=0.3, friction_threshold=4.0), (10.0, 2.0), 3.0),
            (dict(name="CappedCoulomb", friction_coefficient=0.3, friction_threshold=4.0), (20.0, 2.0), 4.0),
            (dict(name="RateDependentCoulomb", static_friction_coefficient=0.3, kinetic_friction_coefficient=0.2, critical_velocity=0.5), (10.0, 0.0), 3.0),
            (dict(name="RateDependentCoulomb", static_friction_coefficient=0.3, kinetic_friction_coefficient=0.2, critical_velocity=0.5), (10.0, 0.7), 10.0 * rate(0.7)),
            (dict(name="Coulomb", friction_coefficient=0.3, temperature_factors=[[20.0, 1.0], [120.0, 0.5]]), (10.0, 0.0, 70.0), 3.0 * 0.75),
            (dict(name="Coulomb", friction_coefficient=0.3, temperature_factors=[[20.0, 1.0], [120.0, 0.5]]), (10.0, 0.0, 500.0), 3.0 * 0.5),
            (dict(name="Coulomb", friction_coefficient=0.3, wear_factors=[[0.0, 1.0], [8.0, 2.0]]), (10.0, 0.0, 0.0, 2.0), 3.0 * 1.25)):
            with self.subTest(settings=settings, state=state):
                self.assertAlmostEqual(self._Threshold(_Law(**settings), *state).Value, reference, 12)

    def test_derivatives(self):
        law = _Law(name="General", static_friction_coefficient=0.3, kinetic_friction_coefficient=0.2, critical_velocity=0.5, cohesion=1.0, friction_threshold=50.0)
        for pressure, velocity in ((10.0, 0.3), (40.0, 1.2), (400.0, 0.1)):
            threshold, step = self._Threshold(law, pressure, velocity), 1.0e-6
            self.assertAlmostEqual(threshold.PressureDerivative, (self._Threshold(law, pressure + step, velocity).Value - self._Threshold(law, pressure - step, velocity).Value) / (2.0 * step), 6)
            self.assertAlmostEqual(threshold.VelocityDerivative, (self._Threshold(law, pressure, velocity + step).Value - self._Threshold(law, pressure, velocity - step).Value) / (2.0 * step), 6)

    def test_wrong_settings(self):
        for settings in (dict(name="Unknown"), dict(name="Coulomb", friction_coefficient=-0.1), dict(name="Tresca", friction_coefficient=0.1),
            dict(name="RateDependentCoulomb", static_friction_coefficient=0.3, kinetic_friction_coefficient=0.2, critical_velocity=0.0),
            dict(name="Coulomb", friction_coefficient=0.3, wear_factors=[[1.0, 1.0], [0.0, 2.0]])):
            with self.subTest(settings=settings), self.assertRaises(Exception):
                _Law(**settings)

    def test_factory(self):
        settings = KM.Parameters("""{"frictional_law" : "Coulomb", "frictional_laws" : [{"pair" : "1", "name" : "Tresca", "friction_threshold" : 2.0}]}""")
        laws = frictional_law_factory.CreateFrictionalLaws(settings)
        self.assertEqual(list(laws), ["1"])
        self.assertAlmostEqual(self._Threshold(laws["1"], 10.0).Value, 2.0)

        settings["frictional_law"].SetString("Tresca")
        with self.assertRaisesRegex(Exception, "frictional_laws"):
            frictional_law_factory.CreateFrictionalLaws(settings)
        settings["frictional_law"].SetString("Coulomb")
        settings["frictional_laws"].Append(settings["frictional_laws"][0])
        with self.assertRaisesRegex(Exception, "two frictional laws"):
            frictional_law_factory.CreateFrictionalLaws(settings)

class _FrictionalBlocksTest(KratosUnittest.TestCase):
    """ Common methods of the tests with blocks """

    def setUp(self):
        self.file_name = self.id().split(".")[-1]
        severity = KM.Logger.GetDefaultOutput().GetSeverity()
        KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
        self.addCleanup(KM.Logger.GetDefaultOutput().SetSeverity, severity)
        for extension in (".mdpa", ".time", "_materials.json"):
            self.addCleanup(kratos_utils.DeleteFileIfExisting, self.file_name + extension)

    def _Run(self, blocks, pairs, mortar_type, laws, end_time, time_step, conditions, output, **settings):
        parameters = CreateParameters(self.file_name, blocks, pairs, mortar_type, laws, end_time, time_step, **settings)
        analysis = FrictionalBlocksAnalysis(KM.Model(), parameters, conditions, output)
        analysis.Run()
        self.assertTrue(analysis.all_converged, analysis.iterations)
        return analysis

class TestFrictionalBlocks(_FrictionalBlocksTest):

    def _SlideBlock(self, mortar_type, law):
        """ A block of unit length is pressed in the first step, dragged in the next ones, and finally dragged backwards """
        blocks = {"upper" : (np.linspace(0.0, 1.0, 5), np.linspace(1.0, 1.5, 3)), "base" : (np.linspace(-0.5, 1.5, 8), np.linspace(0.5, 1.0, 2))}
        positions, reactions = [0.0, 2.0e-3, 4.0e-3, 2.0e-3, 0.0, -2.0e-3], []

        def conditions(model_part, time):
            FixDisplacement(model_part.GetSubModelPart("base").Nodes, 0.0, 0.0)
            FixDisplacement(model_part.GetSubModelPart("upper_top").Nodes, positions[len(reactions)], -1.0e-3)

        self._Run(blocks, [("upper_bottom", "base_top")], mortar_type, [law], 6.0, 1.0, conditions,
            lambda model_part, time : reactions.append(TotalReaction(model_part.GetSubModelPart("upper_top").Nodes)))
        return np.array(reactions)

    def test_sliding_force(self):
        # The maximum force is the one of the law: g A with Tresca or the limited Coulomb, and mu N with Coulomb
        laws = {
            "Coulomb" : 0.3,
            "GeneralCoulomb" : {"name" : "Coulomb", "friction_coefficient" : 0.3},
            "Tresca" : {"name" : "Tresca", "friction_threshold" : 0.5},
            "CappedCoulomb" : {"name" : "CappedCoulomb", "friction_coefficient" : 0.3, "friction_threshold" : 0.4}}
        results = {(mortar_type, name) : self._SlideBlock(mortar_type, law) for mortar_type in (ALM, PENALTY) for name, law in laws.items()}
        for (mortar_type, name), reactions in results.items():
            with self.subTest(mortar_type=mortar_type, law=name):
                force = {"Tresca" : 0.5, "CappedCoulomb" : 0.4}.get(name)
                # NOTE: With Coulomb some nodes still stick in the fourth step, when the movement is inverted
                for (shear, normal), direction in zip(reactions[[0, 1, 2, 4, 5]], (0, 1, 1, -1, -1)):
                    reference = direction * (force if force else - 0.3 * normal)
                    self.assertAlmostEqual(shear, reference, delta=2.0e-3 * abs(reference) + 1.0e-5)
                # The penalty formulation only differs in the small penetration
                np.testing.assert_allclose(reactions, results[ALM, name], atol=3.0e-3)
        # The constant coefficient and the equivalent law are the same problem
        for mortar_type in (ALM, PENALTY):
            np.testing.assert_allclose(results[mortar_type, "GeneralCoulomb"], results[mortar_type, "Coulomb"], rtol=1.0e-10, atol=1.0e-10)

    def test_two_pairs(self):
        # Two blocks over different bases, each one with its law
        xs, lower_xs = np.linspace(0.0, 1.0, 4), np.linspace(-0.5, 1.5, 7)
        blocks, offset = {}, 5.0
        for i, name in enumerate(("first", "second")):
            blocks[name] = (xs + offset * i, np.linspace(1.0, 1.5, 3))
            blocks[name + "_base"] = (lower_xs + offset * i, np.linspace(0.5, 1.0, 2))
        reactions = []

        def conditions(model_part, time):
            for name in ("first", "second"):
                FixDisplacement(model_part.GetSubModelPart(name + "_base").Nodes, 0.0, 0.0)
                FixDisplacement(model_part.GetSubModelPart(name + "_top").Nodes, 2.0e-3 * (time - 1.0), -1.0e-3)

        for mortar_type in (ALM, PENALTY):
            with self.subTest(mortar_type=mortar_type):
                reactions.clear()
                self._Run(blocks, [(name + "_bottom", name + "_base_top") for name in ("first", "second")], mortar_type,
                    [0.25, {"name" : "Tresca", "friction_threshold" : 0.3}], 3.0, 1.0, conditions,
                    lambda model_part, time : reactions.append([TotalReaction(model_part.GetSubModelPart(name + "_top").Nodes) for name in ("first", "second")]))
                (first_shear, first_normal), (second_shear, _) = reactions[-1]
                self.assertAlmostEqual(first_shear, - 0.25 * first_normal, delta=1.0e-3)
                self.assertAlmostEqual(second_shear, 0.3, delta=1.0e-3)

    def test_dissipated_energy(self):
        # The contact column of the energy balance is the work of the friction, also when the nodes change their pairs
        blocks = {"upper" : (np.linspace(0.0, 1.0, 5), np.linspace(1.0, 1.5, 3)), "base" : (np.linspace(-0.5, 2.5, 13), np.linspace(0.5, 1.0, 2))}
        slip = 0.03
        for mortar_type in (ALM, PENALTY):
            with self.subTest(mortar_type=mortar_type):
                utility, results, pairs = [], [], set()

                def conditions(model_part, time):
                    if not utility:
                        contact_name = model_part.GetSubModelPart("ComputingContact").FullName()
                        utility.append(SMA.EnergyBalanceUtility(model_part, KM.Parameters(json.dumps({"contact_model_part_name" : contact_name}))))
                        utility[0].Initialize()
                    FixDisplacement(model_part.GetSubModelPart("base").Nodes, 0.0, 0.0)
                    FixDisplacement(model_part.GetSubModelPart("upper_top").Nodes, slip * (time - 1.0), -1.0e-3)

                def output(model_part, time):
                    energies = utility[0].Update()
                    pairs.add(tuple(condition.Id for condition in model_part.GetSubModelPart("ComputingContact").Conditions))
                    results.append((energies.contact, energies.residual, TotalReaction(model_part.GetSubModelPart("upper_top").Nodes)[0]))

                self._Run(blocks, [("upper_bottom", "base_top")], mortar_type, [{"name" : "Tresca", "friction_threshold" : 0.5}], 14.0, 1.0, conditions, output)
                self.assertGreater(len(pairs), 1)
                contact, residual, shear = np.array(results).T
                # The work of the friction. In the first sliding steps the blocks also deform
                # NOTE: The force is a bit smaller in the steps where the nodes change their pairs, as the search uses the positions of the start of the step
                np.testing.assert_allclose(np.diff(contact)[2:], 0.5 * (shear[2:-1] + shear[3:]) * slip, rtol=0.005)
                self.assertAlmostEqual(shear[-1], 0.5, delta=1.0e-3)
                self.assertLess(np.abs(residual).max(), 1.0e-3 * contact[-1])

    def test_wrong_pair(self):
        blocks = {"upper" : ((0.0, 1.0), (1.0, 2.0)), "base" : ((0.0, 1.0), (0.0, 1.0))}
        parameters = CreateParameters(self.file_name, blocks, [("upper_bottom", "base_top")], ALM, [0.3], 1.0, 1.0,
            contact_settings={"frictional_law" : "Tresca"})
        with self.assertRaisesRegex(Exception, "frictional_laws"):
            FrictionalBlocksAnalysis(KM.Model(), parameters, None, None).Initialize()

    def test_consistent_tangent(self):
        # The derivatives of the friction coefficient are needed to get the derivatives of the residual
        law = {"name" : "RateDependentCoulomb", "static_friction_coefficient" : 0.3, "kinetic_friction_coefficient" : 0.1, "critical_velocity" : 2.0e-3}
        blocks = {"upper" : ((0.0, 1.0), (1.0, 1.5)), "base" : ((0.0, 1.0), (0.5, 1.0))}

        def conditions(model_part, time):
            FixDisplacement(model_part.GetSubModelPart("base").Nodes, 0.0, 0.0)
            FixDisplacement(model_part.GetSubModelPart("upper_top").Nodes, 4.0e-3 * (time - 1.0), -1.0e-3)

        def check(model_part, time):
            if time < 1.5:
                return
            process_info = model_part.ProcessInfo
            slave_nodes = list(model_part.GetSubModelPart("upper_bottom").Nodes)
            self.assertTrue(all(node.Is(KM.SLIP) for node in slave_nodes))
            conditions = [condition for condition in model_part.GetSubModelPart("ComputingContact").Conditions if condition.Is(KM.ACTIVE)]
            self.assertEqual(len(conditions), 1)
            lhs, rhs = KM.Matrix(), KM.Vector()
            conditions[0].CalculateLocalSystem(lhs, rhs, process_info)
            lhs = np.array(lhs)

            # Horizontal displacement of all the slave nodes, which only changes the slip velocity
            direction = np.zeros(lhs.shape[0])
            direction[4:8:2] = 1.0
            step, residuals = 1.0e-7, []
            for sign in (1.0, -1.0):
                for node in slave_nodes:
                    node.X += sign * step
                    node.SetSolutionStepValue(KM.DISPLACEMENT_X, node.GetSolutionStepValue(KM.DISPLACEMENT_X) + sign * step)
                KM.VariableUtils().SetVariable(CSMA.WEIGHTED_GAP, 0.0, model_part.Nodes)
                KM.VariableUtils().SetVariable(CSMA.WEIGHTED_SLIP, KM.Vector(3, 0.0), model_part.Nodes)
                CSMA.ContactUtilities.ComputeExplicitContributionConditions(model_part.GetSubModelPart("ComputingContact"))
                CSMA.ActiveSetUtilities.ComputeALMFrictionalActiveSet(model_part)
                conditions[0].CalculateRightHandSide(rhs, process_info)
                residuals.append(np.array(rhs))
                for node in slave_nodes:
                    node.X -= sign * step
                    node.SetSolutionStepValue(KM.DISPLACEMENT_X, node.GetSolutionStepValue(KM.DISPLACEMENT_X) - sign * step)
            reference = (residuals[1] - residuals[0]) / (2.0 * step)
            self.assertGreater(np.abs(reference[8:12:2]).max(), 1.0)
            np.testing.assert_allclose((lhs @ direction)[8:12:2], reference[8:12:2], rtol=0.02)

        self._Run(blocks, [("upper_bottom", "base_top")], ALM, [law], 2.0, 1.0, conditions, check)

class TestFrictionalBenchmarks(_FrictionalBlocksTest):

    def test_stick_slip(self):
        # A block dragged by a spring over a base with a friction coefficient that decreases with the velocity moves
        # intermittently. The reference is the integration of the equation of motion of a rigid block
        stiffness, mass, drag_velocity, static, kinetic, critical_velocity = 0.5 * (2.0 * pi)**2, 0.5, 0.2, 0.3, 0.2, 0.01
        law = {"name" : "RateDependentCoulomb", "static_friction_coefficient" : static, "kinetic_friction_coefficient" : kinetic, "critical_velocity" : critical_velocity}
        blocks = {"upper" : (np.linspace(0.0, 1.0, 3), np.linspace(0.0, 0.5, 2)), "base" : (np.linspace(-0.5, 1.5, 5), np.linspace(-0.5, 0.0, 2))}

        def rigid_block(normal_force, end_time, number_of_steps=100000):
            time_step = end_time / number_of_steps
            times, forces = time_step * np.arange(1, number_of_steps + 1), np.empty(number_of_steps)
            position = velocity = 0.0
            stick = True
            for i, time in enumerate(times):
                forces[i] = stiffness * (drag_velocity * time - position)
                stick = stick and forces[i] <= static * normal_force
                if not stick:
                    coefficient = kinetic + (static - kinetic) * exp(- velocity / critical_velocity)
                    new_velocity = velocity + time_step * (forces[i] - coefficient * normal_force) / mass
                    stick = new_velocity <= 0.0 and velocity > 0.0
                    velocity = max(new_velocity, 0.0)
                    position += time_step * velocity
            return times, forces

        for mortar_type in (ALM, PENALTY):
            with self.subTest(mortar_type=mortar_type):
                results, position = [], [0.0]

                def conditions(model_part, time):
                    FixDisplacement(model_part.GetSubModelPart("base").Nodes, 0.0, 0.0)
                    FixDisplacement(model_part.GetSubModelPart("upper_top").Nodes, None, - 2.275e-5 * (1.0 - cos(pi * min(time / 0.1, 1.0))))
                    acceleration = stiffness * (drag_velocity * time - position[0]) / mass
                    KM.VariableUtils().SetVariable(KM.VOLUME_ACCELERATION_X, acceleration, model_part.GetSubModelPart("upper").Nodes)
                    results.append([time, mass * acceleration])

                def output(model_part, time):
                    nodes = model_part.GetSubModelPart("upper").Nodes
                    position[0] = sum(node.GetSolutionStepValue(KM.DISPLACEMENT_X) for node in nodes) / len(nodes)
                    results[-1].append(- TotalReaction(model_part.GetSubModelPart("upper_top").Nodes)[1])

                self._Run(blocks, [("upper_bottom", "base_top")], mortar_type, [law], 1.6, 0.0025, conditions, output, young_modulus=1.0e5,
                    solver_settings={"solver_type" : "Dynamic", "residual_relative_tolerance" : 1.0e-6})
                times, forces, normal_forces = np.array(results).T
                reference = np.interp(times, *rigid_block(normal_forces[-1], times[-1]))
                # The force increases up to the static friction, and the slip releases most of it
                self.assertAlmostEqual(forces.max(), reference.max(), delta=0.02 * reference.max())
                self.assertAlmostEqual(forces[300:].min(), reference[300:].min(), delta=0.1)
                self.assertLess(np.abs(forces - reference).max(), 0.1 * np.ptp(reference))

    def _CylinderContact(self, mortar_type, divisions, normal_steps, shear_steps, **settings):
        """ Cylinder of unit radius over a block, both with the same material, pressed and then sheared. The half width of the
        contact is meshed with the given number of elements """
        def grid():
            width, points = 0.1, list(np.linspace(0.0, 0.15, int(1.5 * divisions) + 1))
            first, size = len(points) - 1, width / divisions
            while points[-1] < 1.0:
                size *= 1.35
                points.append(points[-1] + size)
            points = np.array(points)
            points[first:] = points[first] + (points[first:] - points[first]) * (1.0 - points[first]) / (points[-1] - points[first])
            return points

        line = grid()
        xs = np.concatenate([- line[:0:-1], line])
        surface = lambda i, j : (xs[i], line[j] + (1.0 - line[j]) * min(0.5 * xs[i]**2, 0.2))
        blocks = {"upper" : (len(xs) - 1, len(line) - 1, surface), "base" : (xs, - line[::-1])}
        results = []

        def conditions(model_part, time):
            step = len(results) + 1
            FixDisplacement(model_part.GetSubModelPart("base_bottom").Nodes, 0.0, 0.0)
            FixDisplacement(model_part.GetSubModelPart("upper_top").Nodes, 6.0e-3 * max(step - normal_steps, 0) / shear_steps, -0.02 * min(step / normal_steps, 1.0))

        def output(model_part, time):
            nodes = [node for node in model_part.GetSubModelPart("upper_bottom").Nodes if node.Is(KM.ACTIVE)]
            results.append((TotalReaction(model_part.GetSubModelPart("upper_top").Nodes),
                np.array([[node.X0, node.Is(KM.SLIP), abs(node.GetValue(CSMA.AUGMENTED_TANGENT_CONTACT_PRESSURE)[0])] for node in nodes])))

        contact_settings = {"search_parameters" : {"octree_search_parameters" : {"bounding_box_factor" : 1.0}}}
        contact_settings.update(settings)
        steps = normal_steps + shear_steps
        self._Run(blocks, [("upper_bottom", "base_top")], mortar_type, [0.3], float(steps), 1.0, conditions, output, contact_settings=contact_settings,
            solver_settings={"linear_solver_settings" : {"solver_type" : "LinearSolversApplication.sparse_lu"}})
        return results

    @KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
    def test_cattaneo_mindlin(self):
        # R.D. Mindlin, Compliance of elastic bodies in contact, J. Appl. Mech. 16 (1949): with a shear force Q < mu P the
        # center of the contact sticks, in a zone of half width c = a sqrt(1 - Q / (mu P))
        divisions = 10
        for mortar_type in (ALM, PENALTY):
            with self.subTest(mortar_type=mortar_type):
                results = self._CylinderContact(mortar_type, divisions, 4, 4)
                modulus = 1.0e3 / (2.0 * (1.0 - 0.3**2))
                for (shear, normal), nodes in results[5:]:
                    half_width = sqrt(- 4.0 * normal / (pi * modulus))
                    stick_width = half_width * sqrt(1.0 - abs(shear) / (- 0.3 * normal))
                    tolerance = 1.5 * 0.1 / divisions
                    # The limit of the stick zone is between two nodes
                    stick = nodes[nodes[:, 1] == 0.0, 0] * (1.0 + 0.5 * 0.1 / divisions / np.abs(nodes[nodes[:, 1] == 0.0, 0]).max())
                    for end, reference in ((nodes[0, 0], - half_width), (nodes[-1, 0], half_width), (stick[0], - stick_width), (stick[-1], stick_width)):
                        self.assertAlmostEqual(end, reference, delta=tolerance)
                    # The traction in the slip zone
                    maximum = - 0.6 * normal / (pi * half_width)
                    slip = nodes[(nodes[:, 1] == 1.0) & (np.abs(nodes[:, 0]) < 0.95 * half_width)]
                    np.testing.assert_allclose(slip[:, 2], maximum * np.sqrt(1.0 - (slip[:, 0] / half_width)**2), atol=0.06 * maximum)

    @KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
    def test_cycling_control(self):
        # A node in the border of the contact area opens and closes forever without the control
        with self.assertRaises(AssertionError):
            self._CylinderContact(ALM, 14, 2, 4, advanced_ALM_parameters={"cycling_control" : False})
        for mortar_type in (ALM, PENALTY):
            self._CylinderContact(mortar_type, 14, 2, 4)

class TestAxisymmetricContact(_FrictionalBlocksTest):

    def test_hertz(self):
        # A hemisphere with a uniform vertical load over a rigid plate
        with open("ALM_frictionless_contact_test_2D/hertz_sphere_plate_test_parameters.json") as file:
            settings = json.load(file)
        settings["processes"].pop("json_check_process")
        settings["solver_settings"]["echo_level"] = 0
        radius, young_modulus, load = 8.0, 2.0e3, 0.2 * pi * 8.0**2
        half_width = (0.75 * load * radius / young_modulus)**(1.0 / 3.0)
        maximum = 1.5 * load / (pi * half_width**2)

        for mortar_type, module in (("ALMContactFrictionless", "alm_contact_process"), ("PenaltyContactFrictionless", "penalty_contact_process")):
            with self.subTest(mortar_type=mortar_type):
                settings["solver_settings"]["contact_settings"]["mortar_type"] = mortar_type
                settings["processes"]["contact_process_list"][0]["python_module"] = module
                model = KM.Model()
                StructuralMechanicsAnalysis(model, KM.Parameters(json.dumps(settings))).Run()
                nodes = [node for node in model["Structure.Contact_Part"].Nodes if node.Is(KM.SLAVE)]
                self.assertAlmostEqual(max(node.X0 for node in nodes if node.Is(KM.ACTIVE)), half_width, delta=0.02)
                if mortar_type.startswith("ALM"):
                    scale_factor = model["Structure"].ProcessInfo[KM.SCALE_FACTOR]
                    for node in nodes:
                        pressure = - scale_factor * node.GetSolutionStepValue(CSMA.LAGRANGE_MULTIPLIER_CONTACT_PRESSURE)
                        self.assertAlmostEqual(pressure, maximum * sqrt(max(1.0 - (node.X0 / half_width)**2, 0.0)), delta=0.05 * maximum if abs(node.X0 - half_width) > 0.03 else 0.35 * maximum)

    def test_friction(self):
        # A ring pressed radially against an inner one, and then pushed in the direction of the axis
        radius, height, threshold = 1.0, 1.0, 0.2
        blocks = {"upper" : (4, 2, lambda i, j : (radius + 0.25 * j, height * (1.0 - 0.25 * i))), "base" : (6, 2, lambda i, j : (0.5 + 0.25 * j, 1.5 * height - height * i / 3.0))}
        for mortar_type in (ALM, PENALTY):
            with self.subTest(mortar_type=mortar_type):
                forces = []

                def conditions(model_part, time):
                    FixDisplacement(model_part.GetSubModelPart("base").Nodes, 0.0, 0.0)
                    FixDisplacement(model_part.GetSubModelPart("upper_top").Nodes, -2.0e-3, 2.0e-3 * (time - 1.0))

                self._Run(blocks, [("upper_bottom", "base_top")], mortar_type, [{"name" : "Tresca", "friction_threshold" : threshold}], 4.0, 1.0, conditions,
                    lambda model_part, time : forces.append(TotalReaction(model_part.GetSubModelPart("upper_top").Nodes)[1]), axisymmetric=True)
                for force in forces[-2:]:
                    self.assertAlmostEqual(force, threshold * 2.0 * pi * radius * height, delta=5.0e-3)

class TestExplicitFriction(_FrictionalBlocksTest):

    def test_explicit_penalty(self):
        # A block pressed over a base slides with the action of a horizontal acceleration. Without normal movement of the block the
        # friction force is constant, and the acceleration of the block is the resultant of the forces divided by the mass
        young_modulus, mass, acceleration, loading = 1.0e3, 0.5, 2.0, 0.1
        blocks = {"upper" : (np.linspace(0.0, 1.0, 5), np.linspace(0.0, 0.5, 3)), "base" : (np.linspace(-0.5, 1.5, 7), np.linspace(-0.5, 0.0, 2))}
        time_step, results = 0.2 * 0.25 / sqrt(1.35 * young_modulus), []

        def conditions(model_part, time):
            FixDisplacement(model_part.GetSubModelPart("base").Nodes, 0.0, 0.0)
            factor = pi * min(time / loading, 1.0)
            for node in model_part.GetSubModelPart("upper_top").Nodes:
                node.Fix(KM.DISPLACEMENT_Y)
                node.Fix(KM.VELOCITY_Y)
                node.SetSolutionStepValue(KM.DISPLACEMENT_Y, - 0.5e-3 * (1.0 - cos(factor)))
                node.SetSolutionStepValue(KM.VELOCITY_Y, - 0.5e-3 * pi / loading * np.sin(factor))
            KM.VariableUtils().SetVariable(KM.VOLUME_ACCELERATION_X, acceleration * min(max(time / loading - 1.0, 0.0), 1.0), model_part.GetSubModelPart("upper").Nodes)

        def output(model_part, time):
            nodes = model_part.GetSubModelPart("upper").Nodes
            results.append((time, sum(node.GetSolutionStepValue(KM.VELOCITY_X) for node in nodes) / len(nodes)))

        for law, friction in ((0.0, 0.0), ({"name" : "Tresca", "friction_threshold" : 0.3}, 0.3)):
            with self.subTest(friction=friction):
                results.clear()
                parameters = CreateParameters(self.file_name, blocks, [("upper_bottom", "base_top")], PENALTY, [law], 0.4, time_step, young_modulus=young_modulus,
                    solver_settings={"solver_type" : "Dynamic", "time_integration_method" : "explicit"})
                for name in ("linear_solver_settings", "convergence_criterion", "displacement_relative_tolerance", "displacement_absolute_tolerance", "residual_relative_tolerance", "residual_absolute_tolerance"):
                    parameters["solver_settings"].RemoveValue(name)
                FrictionalBlocksAnalysis(KM.Model(), parameters, conditions, output).Run()
                times, velocities = np.array(results).T
                steady = times > 2.0 * loading
                slope = np.polyfit(times[steady], velocities[steady], 1)[0]
                self.assertAlmostEqual(slope, acceleration - friction / mass, delta=0.05)

class TestCyclingControl(KratosUnittest.TestCase):

    def test_penalty_of_cycling_nodes(self):
        # A node that alternates between open and closed doubles its penalty, and starts again with a small one when it is too large
        model_part = KM.Model().CreateModelPart("Main")
        model_part.SetBufferSize(2)
        for variable in (KM.NORMAL, CSMA.WEIGHTED_GAP, CSMA.LAGRANGE_MULTIPLIER_CONTACT_PRESSURE):
            model_part.AddNodalSolutionStepVariable(variable)
        contact_model_part = model_part.CreateSubModelPart("Contact")
        node = contact_model_part.CreateNewNode(1, 0.0, 0.0, 0.0)
        node.Set(KM.SLAVE, True)
        node.Set(KM.ACTIVE, True)
        model_part.Set(KM.INTERACTION, True)
        process_info = model_part.ProcessInfo
        process_info[KM.INITIAL_PENALTY], process_info[KM.SCALE_FACTOR], process_info[CSMA.CYCLING_CONTROL] = 5.0, 1.0, True

        factors = []
        for iteration in range(1, 61):
            process_info[KM.NL_ITERATION_NUMBER] = iteration
            node.SetSolutionStepValue(CSMA.LAGRANGE_MULTIPLIER_CONTACT_PRESSURE, 0.0)
            node.SetSolutionStepValue(CSMA.WEIGHTED_GAP, 1.0 if node.Is(KM.ACTIVE) else -1.0)
            CSMA.ActiveSetUtilities.ComputeALMFrictionlessActiveSet(model_part)
            factors.append(node.GetValue(KM.INITIAL_PENALTY) / 5.0 if node.Has(KM.INITIAL_PENALTY) else 1.0)

        self.assertEqual(factors[:6], [1.0, 1.0, 1.0, 2.0, 4.0, 8.0])
        self.assertLessEqual(max(factors), 1.0e8)
        self.assertGreaterEqual(min(factors), 1.0e-8)
        self.assertLess(min(factors), 1.0e-7)
        self.assertGreater(max(factors), 5.0e7)

if __name__ == '__main__':
    KratosUnittest.main()
