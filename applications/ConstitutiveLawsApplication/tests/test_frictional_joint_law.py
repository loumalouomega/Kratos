# Importing the Kratos Library
import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.ConstitutiveLawsApplication as CLA
from KratosMultiphysics.ConstitutiveLawsApplication.joint_construction_process import JointConstructionProcess
from KratosMultiphysics.ConstitutiveLawsApplication.joint_uplift_process import JointUpliftProcess

# Other imports
import numpy as np
from test_cohesive_laws import Driver

def _settings(**others):
    parameters = {"COHESIVE_NORMAL_STIFFNESS": 2.0e10, "COHESIVE_SHEAR_STIFFNESS": 1.0e10, "FRICTION_ANGLE": 40.0}
    parameters.update(others)
    return parameters

BOND = {"COHESION": 2.0e6, "CRITICAL_JOINT_SLIP": 2.0e-3, "COHESIVE_NORMAL_STRENGTH": 1.5e6, "CRITICAL_JOINT_OPENING": 1.0e-3}

class TestFrictionalJointLaw(KratosUnittest.TestCase):
    def test_closure(self):
        """Curve of Bandis, and its energy"""
        closure = 1.0e-4
        driver = Driver("FrictionalJoint", _settings(MAXIMUM_JOINT_CLOSURE=closure), 2)
        previous, energy, previous_traction = 0.0, 0.0, 0.0
        for opening in -np.linspace(0.0, 0.9 * closure, 2001)[1:]:
            traction = driver.Calculate([0.0, opening])[1]
            self.assertAlmostEqual(traction / (2.0e10 * opening / (1.0 + opening / closure)), 1.0, 12)
            energy += 0.5 * (traction + previous_traction) * (opening - previous)
            previous, previous_traction = opening, traction
        self.assertAlmostEqual(driver.Value(KM.STRAIN_ENERGY, [0.0, previous]) / energy, 1.0, 4)
        # The iterations can go over the maximum closure
        tractions = [driver.Calculate([0.0, -factor * closure])[1] for factor in (0.998, 0.9991, 1.0, 1.5)]
        self.assertTrue(all(np.diff(tractions) < 0.0))
        self.assertEqual(driver.Calculate([0.0, 1.0e-4])[1], 0.0)

    def test_friction(self):
        """The shear follows the cone, in the direction of the slip, and the sides do not separate"""
        driver = Driver("FrictionalJoint", _settings())
        normal, direction = -1.0e-4, np.array([0.6, 0.8])
        limit = 2.0e6 * np.tan(np.radians(40.0))
        for slide in (1.0e-4, 5.0e-4):
            traction = driver.Calculate([*(slide * direction), normal])
            np.testing.assert_allclose(traction, [*(min(limit, 1.0e10 * slide) * direction), -2.0e6], rtol=1.0e-12)
            driver.Finalize([*(slide * direction), normal])
        slip = 5.0e-4 - limit / 1.0e10
        self.assertAlmostEqual(driver.law.GetValue(CLA.JOINT_SLIP) / slip, 1.0, 10)
        # After the unloading it stays with the slip
        np.testing.assert_allclose(driver.Calculate([*(slip * direction), normal])[:2], 0.0, atol=1.0e-5)

    def test_bond_in_opening(self):
        """The work until the separation is f g_c / 2, and the unloading goes to the origin"""
        driver = Driver("FrictionalJoint", _settings(**BOND), 2)
        openings = np.linspace(0.0, 1.1e-3, 4401)
        tractions = []
        for opening in openings:
            tractions.append(driver.Calculate([0.0, opening])[1])
            driver.Finalize([0.0, opening])
            if abs(opening - 5.0e-4) < 1.0e-10: np.testing.assert_allclose(driver.Calculate([0.0, 0.5 * opening])[1], 0.5 * tractions[-1], rtol=1.0e-12)
        self.assertAlmostEqual(max(tractions) / 1.5e6, 1.0, 2)
        self.assertAlmostEqual(np.sum(0.5 * np.diff(openings) * (np.array(tractions)[1:] + np.array(tractions)[:-1])) / (0.5 * 1.5e6 * 1.0e-3), 1.0, 5)
        self.assertEqual(driver.law.GetValue(CLA.DAMAGE), 1.0)
        # Only the friction remains
        np.testing.assert_allclose(driver.Calculate([1.0e-2, -1.0e-4]), [2.0e6 * np.tan(np.radians(40.0)), -2.0e6], rtol=1.0e-12)

    def test_bond_in_slip(self):
        """The cohesion decreases linearly with the slip"""
        driver = Driver("FrictionalJoint", _settings(**BOND), 2)
        friction = 2.0e6 * np.tan(np.radians(40.0))
        for slide in np.linspace(0.0, 3.0e-3, 61)[1:]:
            traction = driver.Calculate([slide, -1.0e-4])[0]
            driver.Finalize([slide, -1.0e-4])
            slip = driver.law.GetValue(CLA.JOINT_SLIP)
            self.assertAlmostEqual(traction / 1.0e10 + slip, slide, 12)
            if slip > 0.0: self.assertAlmostEqual(traction / (friction + 2.0e6 * max(0.0, 1.0 - slip / 2.0e-3)), 1.0, 10)
        self.assertGreater(slip, 2.0e-3)
        # With an initial damage there is only a part of the cohesion
        damaged = Driver("FrictionalJoint", _settings(**BOND, INITIAL_JOINT_DAMAGE=0.5), 2)
        self.assertAlmostEqual(damaged.Calculate([2.8e-4, -1.0e-4])[0] / (friction + 1.0e6), 1.0, 10)

    def test_tangent(self):
        """Against finite differences, in the two sides of the opening"""
        for size in (2, 3):
            driver = Driver("FrictionalJoint", _settings(**BOND, MAXIMUM_JOINT_CLOSURE=3.0e-4), size)
            driver.Finalize([2.0e-4] * (size - 1) + [1.0e-4])
            driver.Finalize([5.0e-4] * (size - 1) + [-1.0e-4])
            for opening in ([6.0e-4, 1.0e-4, -2.0e-4], [1.3e-3, -2.0e-4, -5.0e-5], [7.0e-4, 2.0e-4, 3.0e-4], [-3.0e-4, 2.0e-4, 5.0e-5], [2.0e-4, 3.0e-4, -1.0e-4], [5.0e-3, 2.0e-4, -1.0e-4]):
                opening = np.array(opening[3 - size:] if size == 3 else [opening[0], opening[2]])
                _, tangent = driver.Calculate(opening, True)
                numerical = np.zeros((size, size))
                for i in range(size):
                    step = np.zeros(size); step[i] = 1.0e-9
                    numerical[:, i] = (driver.Calculate(opening + step) - driver.Calculate(opening - step)) / 2.0e-9
                np.testing.assert_allclose(tangent, numerical, atol=2.0e5)

    def test_construction(self):
        """Sawing and grouting, in one process with two events"""
        driver = Driver("FrictionalJoint", _settings(**BOND), 2)
        driver.properties.SetValue(CLA.INITIAL_JOINT_DAMAGE, 1.0)
        model_part = driver.model["law"]
        model_part.CreateNewElement("Element2D3N", 1, [1, 2, 3], driver.properties)
        process = JointConstructionProcess(driver.model, KM.Parameters("""{"model_part_name" : "law", "events" : [{"type" : "grouting", "time" : 2.0}, {"type" : "sawing", "time" : 4.0, "width" : 1.0e-3}]}"""))
        def step(time, opening):
            model_part.CloneTimeStep(time)
            model_part.ProcessInfo[KM.STEP] += 1
            process.ExecuteInitializeSolutionStep()
            traction = driver.Calculate(opening)
            driver.Finalize(opening)
            return traction

        # It is open and without bond
        np.testing.assert_allclose(step(1.0, [0.0, 2.0e-4]), 0.0)
        self.assertFalse(driver.law.Has(CLA.JOINT_GROUTED))
        # With the grout it touches at this opening, with bond
        np.testing.assert_allclose(step(2.0, [0.0, 2.0e-4]), 0.0, atol=1.0e-6)
        self.assertTrue(driver.law.Has(CLA.JOINT_GROUTED))
        self.assertAlmostEqual(driver.law.GetValue(CLA.JOINT_CONTACT_OPENING), 2.0e-4, 15)
        np.testing.assert_allclose(step(3.0, [5.0e-5, 1.5e-4]), [5.0e5, -1.0e6], rtol=1.0e-10)
        np.testing.assert_allclose(step(3.5, [0.0, 2.5e-4]), [0.0, 1.0e6], rtol=1.0e-10)
        # After the sawing it can close 1 mm more
        np.testing.assert_allclose(step(4.0, [0.0, 2.5e-4]), 0.0)
        np.testing.assert_allclose(step(5.0, [0.0, -7.0e-4]), 0.0)
        np.testing.assert_allclose(step(6.0, [0.0, -9.0e-4]), [0.0, -2.0e6], rtol=1.0e-10)
        # The state has all
        other = Driver("FrictionalJoint", _settings(**BOND), 2)
        for name in ("JOINT_GROUTING_TIME", "JOINT_SAWING_TIME", "JOINT_SAWING_WIDTH", "INITIAL_JOINT_DAMAGE"): other.properties.SetValue(KM.KratosGlobals.GetVariable(name), driver.properties[KM.KratosGlobals.GetVariable(name)])
        other.process_info[KM.TIME] = 7.0
        other.law.SetValue(KM.KratosGlobals.GetVariable("INTERNAL_VARIABLES"), driver.law.GetValue(KM.KratosGlobals.GetVariable("INTERNAL_VARIABLES")), other.process_info)
        np.testing.assert_allclose(other.Calculate([1.0e-4, -9.0e-4]), driver.Calculate([1.0e-4, -9.0e-4]))

    def test_wrong_parameters(self):
        for parameters, message in ((_settings(COHESION=2.0e6, CRITICAL_JOINT_SLIP=1.0e-4), "snap-back"), (_settings(**{**BOND, "COHESIVE_NORMAL_STRENGTH": 3.0e6}), "apex"), (_settings(MAXIMUM_JOINT_CLOSURE=0.0), "MAXIMUM_JOINT_CLOSURE")):
            with self.assertRaisesRegex(Exception, message): Driver("FrictionalJoint", parameters, 2)

@KratosUnittest.skipIfApplicationsNotAvailable("StructuralMechanicsApplication")
class TestJointUplift(KratosUnittest.TestCase):
    """A stiff block over a joint without tension, with its weight, the pressure of the reservoir and the uplift"""
    width, height, divisions, weight, stiffness = 10.0, 12.0, 80, 20000.0, 1.0e9

    def _Create(self, model, **others):
        import KratosMultiphysics.StructuralMechanicsApplication
        model_part = model.CreateModelPart("dam")
        model_part.SetBufferSize(2)
        model_part.ProcessInfo[KM.DOMAIN_SIZE] = 2
        for variable in (KM.DISPLACEMENT, KM.REACTION, KM.VOLUME_ACCELERATION, KM.WATER_PRESSURE): model_part.AddNodalSolutionStepVariable(variable)
        n = self.divisions
        for row, y in enumerate((0.0, 0.0, self.height)):
            for i in range(n + 1): model_part.CreateNewNode(row * (n + 1) + i + 1, self.width * i / n, y, 0.0)
        joint = model_part.CreateSubModelPart("joint")
        joint.AddNodes(list(range(1, 2 * n + 3)))
        properties = model_part.CreateNewProperties(1)
        parameters = {"COHESIVE_NORMAL_STIFFNESS": self.stiffness, "COHESIVE_SHEAR_STIFFNESS": self.stiffness, "FRICTION_ANGLE": 55.0, "JOINT_UPLIFT_COEFFICIENT": 1.0}
        parameters.update(others)
        for name, value in parameters.items(): properties.SetValue(KM.KratosGlobals.GetVariable(name), value)
        properties.SetValue(KM.THICKNESS, 1.0)
        properties.SetValue(KM.CONSTITUTIVE_LAW, KM.KratosGlobals.GetConstitutiveLaw("FrictionalJoint2DLaw").Clone())
        for i in range(n): joint.CreateNewElement("SmallDisplacementCohesiveElement2D4N", i + 1, [i + 1, i + 2, n + i + 3, n + i + 2], properties)
        KM.VariableUtils().AddDof(KM.DISPLACEMENT_X, KM.REACTION_X, model_part)
        KM.VariableUtils().AddDof(KM.DISPLACEMENT_Y, KM.REACTION_Y, model_part)
        for node in joint.Nodes:
            if node.Id <= n + 1: node.Fix(KM.DISPLACEMENT_X); node.Fix(KM.DISPLACEMENT_Y)
        # The block only has three unknowns, the ones of a rigid body
        KM.EntitiesUtilities.InitializeAllEntities(model_part)
        self.top = [model_part.GetNode(n + 2 + i) for i in range(n + 1)]
        return model_part, joint

    def _Solve(self, model_part, joint, load):
        """Equilibrium of the rigid block with the forces and the matrices of the joint, load = (horizontal, vertical, moment about the upstream corner)"""
        process_info, n = model_part.ProcessInfo, self.divisions
        modes = np.array([[[1.0, 0.0, 0.0], [0.0, 1.0, node.X0]] for node in self.top])
        unknowns = np.zeros(3) if not hasattr(self, "unknowns") else self.unknowns
        for iteration in range(60):
            for node, mode in zip(self.top, modes):
                value = mode @ unknowns
                node.SetSolutionStepValue(KM.DISPLACEMENT, [value[0], value[1], 0.0])
            matrix, residual = np.zeros((3, 3)), np.array(load, dtype=float)
            for element in joint.Elements:
                lhs, rhs = KM.Matrix(), KM.Vector()
                element.CalculateLocalSystem(lhs, rhs, process_info)
                first = element.Id - 1
                transformation = np.zeros((8, 3))
                transformation[4:6], transformation[6:8] = modes[first + 1], modes[first]
                matrix += transformation.T @ np.array(lhs) @ transformation
                residual += transformation.T @ np.array(rhs)
            if np.linalg.norm(residual) < 1.0e-9 * np.linalg.norm(load): break
            unknowns = unknowns + np.linalg.solve(matrix, residual)
        else: self.fail("The equilibrium has not converged")
        self.unknowns = unknowns
        KM.ResidualBasedIncrementalUpdateStaticScheme().FinalizeSolutionStep(model_part, KM.CompressedMatrix(), KM.Vector(), KM.Vector())
        return unknowns

    def _Process(self, model, level, crack, **others):
        settings = KM.Parameters("""{"model_part_name" : "dam.joint", "specific_weight" : 10000.0}""")
        settings.AddString("upstream_level", level) if isinstance(level, str) else settings.AddDouble("upstream_level", level)
        settings.AddBool("full_pressure_in_crack", crack)
        for name, value in others.items(): settings.AddDouble(name, value)
        return JointUpliftProcess(model, settings)

    def _Load(self, level):
        """Weight and the pressure of the reservoir, with the moment that is positive if it presses the downstream side down, in the convention of the vertical displacement u_y = a + b x"""
        weight, thrust = self.weight * self.width * self.height, 0.5e4 * level**2
        return thrust, -weight, -weight * 0.5 * self.width - thrust * level / 3.0

    def _GetUplift(self):
        x = np.array([node.X0 for node in self.top])
        p = np.array([node.GetSolutionStepValue(KM.WATER_PRESSURE) for node in self.top])
        return np.sum(0.5 * (p[1:] + p[:-1]) * np.diff(x))

    def test_profiles(self):
        model = KM.Model()
        model_part, joint = self._Create(model)
        process = self._Process(model, "4.0 * t", False, downstream_level=2.0)
        model_part.ProcessInfo[KM.TIME] = 2.0
        process.ExecuteInitializeSolutionStep()
        self.assertAlmostEqual(self._GetUplift() / (0.5 * (8.0e4 + 2.0e4) * 10.0), 1.0, 12)
        process = self._Process(model, 8.0, False, downstream_level=2.0, drain_position=2.5, drain_factor=0.25)
        process.ExecuteInitializeSolutionStep()
        self.assertAlmostEqual(self._GetUplift() / (0.5 * (8.0e4 + 3.5e4) * 2.5 + 0.5 * (3.5e4 + 2.0e4) * 7.5), 1.0, 12)

    def test_crack_with_uplift(self):
        """The length of the crack is the one of the equilibrium of the block, with and without the pressure of the reservoir in the crack"""
        level = 12.0
        thrust, vertical, moment = self._Load(level)
        pressure = 1.0e4 * level
        for crack in (False, True):
            self.unknowns = np.zeros(3)
            model = KM.Model()
            model_part, joint = self._Create(model)
            process = self._Process(model, level, crack)
            previous = -1.0
            for step in range(60):
                process.ExecuteInitializeSolutionStep()
                solution = self._Solve(model_part, joint, (thrust, vertical, moment))
                if crack and abs(process.crack_length - previous) < 1.0e-8: break
                if not crack and step > 0: break
                previous = process.crack_length

            # Triangle of effective stresses in the closed part: its resultant is at a third of the closed part
            def calculate_residual(length):
                full = length if crack else 0.0
                uplift = pressure * (full + 0.5 * (self.width - full))
                arm = pressure * (0.5 * full**2 + 0.5 * (self.width - full) * (full + (self.width - full) / 3.0))
                resultant, resultant_moment = -vertical - uplift, -moment - arm
                return (self.width - (self.width - length) / 3.0) * resultant - resultant_moment
            low, high = 0.0, 9.0
            self.assertLess(calculate_residual(low) * calculate_residual(high), 0.0)
            for _ in range(60):
                middle = 0.5 * (low + high)
                if calculate_residual(middle) * calculate_residual(low) > 0.0: low = middle
                else: high = middle
            self.assertAlmostEqual(-solution[1] / solution[2] / low, 1.0, 2)
            self.assertGreater(low, 0.5)

if __name__ == "__main__":
    KratosUnittest.main()
