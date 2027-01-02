import json
import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA
from KratosMultiphysics.ConstitutiveLawsApplication import footing
from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite

from test_discrete_elements import X, Y, Z, RX, RY, RZ, Driver, _law, _matrix, _motions, _work, _create_element, _create_strategy, _advance

# MN, m. The rotational stiffnesses are the ones of vertical springs
KV, KH, LY, LZ = 400.0, 300.0, 2.0, 3.0
ELASTIC = {"type" : "footing", "length_y" : LY, "length_z" : LZ, "vertical_stiffness" : KV, "horizontal_stiffness" : [KH, KH], "rotational_stiffness" : [KV * LZ**2 / 12.0, KV * LY**2 / 12.0]}
SOIL = dict(ELASTIC, friction_angle=30.0, cohesion=0.02, initial_capacity=2.0, capacity=6.0, bearing_hardening=100.0)


def _advance_with_load(driver, motion, compression):
    """Newton iterations to have a vertical load with the other displacements given. Returns the displacement and the forces"""
    motion = np.array(motion, dtype=float)
    driver.process_info[KM.TIME], driver.process_info[KM.DELTA_TIME] = driver.time + 1.0, 1.0
    for _ in range(50):
        driver.law.CalculateMaterialResponseCauchy(driver._GetParameters(motion))
        residual = driver.data[1][0] + compression
        if abs(residual) < 1.0e-12 * (1.0 + compression): break
        motion[X] -= residual / driver.data[2][0, 0]
    else: raise RuntimeError("The load was not found")
    return motion, driver.Advance(motion)


class TestFootingLaw(KratosUnittest.TestCase):
    def test_uplift(self):
        compression = 1.5
        for direction, length, stiffness in ((RY, LZ, ELASTIC["rotational_stiffness"][0]), (RZ, LY, ELASTIC["rotational_stiffness"][1])):
            driver, limit = Driver(ELASTIC), compression * length / (6.0 * stiffness)
            angles = np.concatenate((np.linspace(0.0, 5.0, 51), np.linspace(5.0, -5.0, 101)[1:], np.linspace(-5.0, 0.0, 51)[1:])) * limit
            motions, forces = [], []
            for angle in angles:
                motion = np.zeros(6)
                if motions: motion[X] = motions[-1][X]
                else: motion[X] = -compression / KV
                motion[direction] = angle
                motion, force = _advance_with_load(driver, motion, compression)
                motions.append(motion)
                forces.append(force)
                self.assertAlmostEqual(force[direction], footing.CalculateUpliftMoment(compression, length, stiffness, angle), delta=1.0e-9)
            motions, forces = np.array(motions), np.array(forces)
            self.assertAlmostEqual(forces[20, direction] / (0.5 * compression * length), 0.5286, delta=5.0e-5) # Twice the limit
            # Strip on springs: the part in contact is sqrt(2 N / (k angle)), with k = KV / L by unit of length
            contact = np.sqrt(2.0 * compression * length / (KV * angles[50]))
            self.assertAlmostEqual(-motions[50, X], angles[50] * (contact - 0.5 * length), delta=1.0e-9)
            # Without loss of energy
            np.testing.assert_allclose(forces[100], [-compression, 0.0, 0.0, 0.0, 0.0, 0.0], atol=1.0e-9)
            self.assertAlmostEqual(_work(motions, forces), 0.0, delta=1.0e-12)

        # Any closed path in all the directions is without loss, and the tangent is symmetric
        rng = np.random.default_rng(2)
        center, axes = np.array([-0.004, 0.0, 0.0, 0.0, 0.001, 0.002]), 0.004 * rng.normal(size=(2, 6))
        angle = np.linspace(0.0, 2.0 * math.pi, 2001)
        motions = center + np.outer(np.cos(angle), axes[0]) + np.outer(np.sin(angle), axes[1])
        driver = Driver(ELASTIC)
        forces = driver.Run(motions)
        energy = np.abs(forces * np.gradient(motions, axis=0)).sum()
        self.assertAlmostEqual(_work(motions, forces) / energy, 0.0, delta=1.0e-5)
        self.assertGreater(-forces[:, X].min(), 0.0)
        driver.Advance([-0.001, 0.0, 0.0, 0.0, 0.004, -0.005])
        tangent = np.array(driver.data[2])
        np.testing.assert_allclose(tangent, tangent.T, atol=1.0e-5 * np.abs(tangent).max())
        # In the air
        np.testing.assert_array_equal(driver.Advance([0.02, 0.1, 0.0, 0.0, 0.01, 0.0]), np.zeros(6))

    def test_sliding(self):
        compression, size = 0.5, 0.02
        limit = compression * math.tan(math.radians(30.0)) + 0.02 * LY * LZ
        law = dict(ELASTIC, friction_angle=30.0, cohesion=0.02)
        angle = np.linspace(0.0, 4.0 * math.pi, 2001)[1:]
        motions = _motions(2000, X=-compression / KV, Y=0.6 * size * np.sin(angle), Z=0.8 * size * np.sin(angle))
        driver = Driver(law)
        forces = driver.Run(motions)
        self.assertAlmostEqual(np.hypot(forces[:, Y], forces[:, Z]).max(), limit, delta=1.0e-10)
        np.testing.assert_allclose(forces[:, X], -compression, rtol=1.0e-10)
        self.assertAlmostEqual(_work(motions[999:], forces[999:]) / (4.0 * limit * (size - limit / KH)), 1.0, delta=1.0e-3)
        # With an eccentric load, the cohesion only acts in the contact
        rotation = 0.004
        motion, force = _advance_with_load(Driver(law), [-compression / KV, 0.02, 0.0, 0.0, rotation, 0.0], compression)
        contact = math.sqrt(2.0 * compression * LZ / (KV * rotation)) / LZ
        self.assertLess(contact, 0.9)
        self.assertAlmostEqual(force[Y], compression * math.tan(math.radians(30.0)) + 0.02 * LY * LZ * contact, delta=1.0e-9)
        # Kinematic hardening: the slope, and the size of the elastic zone
        driver = Driver(dict(law, sliding_hardening=100.0 / compression))
        forces = driver.Run(_motions(3, X=-compression / KV, Y=[0.01, 0.02, 0.02 - 2.0 * limit / KH]))[:, Y]
        self.assertAlmostEqual(forces[1] - forces[0], 0.01 * KH * 100.0 / (KH + 100.0), delta=1.0e-10)
        self.assertAlmostEqual(forces[1] - forces[2], 2.0 * limit, delta=1.0e-10)

    def test_bearing(self):
        initial, capacity, hardening = (SOIL[name] for name in ("initial_capacity", "capacity", "bearing_hardening"))
        driver = Driver(SOIL)
        depths = np.linspace(0.0, 0.4, 201)[1:]
        forces = -driver.Run(_motions(200, X=-depths))[:, X]
        plastic = depths - forces / KV
        np.testing.assert_allclose(forces[depths > 0.01], capacity - (capacity - initial) * np.exp(-hardening * plastic[depths > 0.01] / (capacity - initial)), rtol=1.0e-9)
        self.assertLess(forces[-1], capacity)
        self.assertGreater(forces[-1], 0.99 * capacity)
        self.assertAlmostEqual(-driver.Advance([-0.398, 0.0, 0.0, 0.0, 0.0, 0.0])[X], forces[-1] - 0.002 * KV, delta=1.0e-10) # Elastic unloading

        # The combined loads are in the surface, and the two mechanisms act at the same time
        rng = np.random.default_rng(7)
        number_of_both = 0
        for case in range(12):
            driver = Driver(dict(SOIL, friction_angle=3.0))
            direction = np.array([0.0, *(0.02 * rng.normal(size=2)), 0.0, *(0.01 * rng.normal(size=2))])
            motion = np.array([-1.5 / KV, 0.0, 0.0, 0.0, 0.0, 0.0])
            for part in np.linspace(0.0, 1.0, 41)[1:]: motion, force = _advance_with_load(driver, part * direction + motion * [1.0, 0.0, 0.0, 0.0, 0.0, 0.0], 1.5)
            n, h = -force[X], math.hypot(force[Y], force[Z])
            my, mz = 2.0 * abs(force[RY]) / (LZ * n), 2.0 * abs(force[RZ]) / (LY * n)
            p = np.array(driver.law.GetValue(KM.KratosGlobals.GetVariable("INTERNAL_VARIABLES")))[17]
            shape = (capacity - (capacity - initial) * math.exp(-hardening * p / (capacity - initial))) * (1.0 - h / n)**3 * (1.0 - my) * (1.0 - mz)
            area = LY * LZ * min(1.0, 1.5 * (1.0 - my)) * min(1.0, 1.5 * (1.0 - mz))
            sliding = h / (n * math.tan(math.radians(3.0)) + 0.02 * area)
            self.assertLess(n / shape, 1.007)
            self.assertLess(sliding, 1.0 + 1.0e-8)
            self.assertGreater(max(n / shape, sliding), 1.0 - 1.0e-6)
            number_of_both += n / shape > 1.0 - 1.0e-6 and sliding > 1.0 - 1.0e-8
        self.assertGreater(number_of_both, 0)

    def test_step_size(self):
        """The same path in many steps and in few ones"""
        end = np.array([-0.03, 0.012, -0.004, 0.001, 0.006, 0.009])
        reference = Driver(SOIL).Run(np.outer(np.linspace(0.0, 1.0, 2001)[1:], end))[-1]
        errors = []
        for number in (1, 10, 100, 400):
            force = Driver(SOIL).Run(np.outer(np.linspace(0.0, 1.0, number + 1)[1:], end))[-1]
            errors.append(np.abs(force - reference).max() / np.abs(reference).max())
        self.assertLess(errors[0], 1.0e-2)
        self.assertLess(errors[3], 0.35 * errors[2] + 1.0e-9)

    def test_robustness(self):
        path = {"XX" : [[0.0, 0.0], [0.2, -0.01], [0.6, -0.03], [1.0, -0.015]], "YY" : [[0.0, 0.0], [0.5, 0.01], [1.0, -0.01]], "ZZ" : [[0.0, 0.0], [1.0, 0.006]], "XY" : [[0.0, 0.0], [1.0, 0.001]],
            "YZ" : [[0.0, 0.0], [0.7, 0.008], [1.0, -0.002]], "XZ" : [[0.0, 0.0], [0.4, -0.004], [1.0, 0.01]]}
        for component in (ELASTIC, SOIL, dict(SOIL, sliding_hardening=8.0, horizontal_hardening=5.0, rotational_hardening=5.0)):
            analysis = {"constitutive_law" : {"name" : "DiscreteLaw", "components" : [dict(component, torsional_stiffness=100.0)]}, "material_parameters" : {},
                "controls" : {name : {"type" : "strain", "table" : table} for name, table in path.items()}, "time_steps" : {"end_time" : 1.0, "number_of_steps" : 47}}
            settings = KM.Parameters(json.dumps({"analysis" : analysis, "checks" : ["tangent", "restart", "clone", "repeat_call"], "tolerances" : {"tangent" : 1.0e-4}}))
            for result in RunLawRobustnessSuite(settings).values():
                with self.subTest(check=result.name): self.assertTrue(result.passed, msg=str(result))

    def test_stiffness_helper(self):
        # A square is almost a circle with the same area, or the same inertia
        g, nu, side = 50.0, 0.3, 2.0
        result = footing.CalculateSurfaceStiffness(side, side, g, nu)
        radius, rocking = side / math.sqrt(math.pi), (side**4 / (3.0 * math.pi))**0.25
        self.assertAlmostEqual(result["vertical_stiffness"] / (4.0 * g * radius / (1.0 - nu)), 1.0, delta=0.05)
        for i in range(2):
            self.assertAlmostEqual(result["horizontal_stiffness"][i] / (8.0 * g * radius / (2.0 - nu)), 1.0, delta=0.05)
            self.assertAlmostEqual(result["rotational_stiffness"][i] / (8.0 * g * rocking**3 / (3.0 * (1.0 - nu))), 1.0, delta=0.05)
        one, other = footing.CalculateSurfaceStiffness(2.0, 5.0, g, nu), footing.CalculateSurfaceStiffness(5.0, 2.0, g, nu)
        self.assertEqual(one["rotational_stiffness"], other["rotational_stiffness"][::-1])
        self.assertGreater(one["rotational_stiffness"][0], one["rotational_stiffness"][1]) # The moment around Y acts on the side of Z
        with self.assertRaises(ValueError): footing.CalculateSurfaceStiffness(0.0, 1.0, g, nu)
        _law(dict(one, type="footing"))

    def test_rocking_oscillator(self):
        """A mass over the footing, against the same mass on many springs without tension"""
        mass, height, gravity, width, kv = 0.1, 3.0, 9.81, 2.0, 50.0
        weight, number = mass * gravity, 60
        rotational = kv * width**2 / 12.0
        variables = (KM.DISPLACEMENT, KM.VELOCITY, KM.ACCELERATION, KM.ROTATION, KM.ANGULAR_VELOCITY, KM.ANGULAR_ACCELERATION)
        # The node is the base. The mass is in the top: matrix of its inertia with the arm
        arm = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, height], [0.0, 0.0, 1.0]]) # (X, Y, RZ) of the top, u_y = y + h rz
        inertia = mass * arm.T @ np.diag([1.0, 1.0, 0.0]) @ arm
        full = np.eye(6) * 1.0e-3
        for a, i in enumerate((0, 1, 5)):
            for b, j in enumerate((0, 1, 5)): full[i, j] = inertia[a, b] + (1.0e-3 if a == b else 0.0)
        def run(laws):
            model, model_part, element = _create_element("DiscreteElement3D1N", [(0.0, 0.0, 0.0)], None, [(SMA.DISCRETE_MASS_MATRIX, _matrix(full))], variables)
            for i, (component, offset) in enumerate(laws):
                properties = model_part.CreateNewProperties(i + 2)
                properties[KM.CONSTITUTIVE_LAW] = _law(component)
                support = model_part.CreateNewElement("DiscreteElement3D1N", i + 2, [1], properties)
                support.SetValue(SMA.RIGID_OFFSET_FIRST_NODE, KM.Vector([0.0, offset, 0.0]))
                support.Initialize(model_part.ProcessInfo)
            node = model_part.GetNode(1)
            for name in ("DISPLACEMENT_Z", "ROTATION_X", "ROTATION_Y"): node.Fix(KM.KratosGlobals.GetVariable(name))
            condition = model_part.CreateNewCondition("PointLoadCondition3D1N", 1, [1], properties)
            moment = model_part.CreateNewCondition("PointMomentCondition3D1N", 2, [1], properties)
            for step in range(2): node.SetSolutionStepValue(KM.DISPLACEMENT_X, step, -weight / kv)
            strategy = _create_strategy(model_part, "newmark", 1.0e-9)
            def load(time):
                force = 0.35 * weight * math.sin(3.0 * time) if time < 2.0 * math.pi / 3.0 else 0.0
                condition.SetValue(SMA.POINT_LOAD, KM.Vector([-weight, force, 0.0]))
                moment.SetValue(SMA.POINT_MOMENT, KM.Vector([0.0, 0.0, height * force]))
            history = []
            for step in range(800):
                self.assertTrue(_advance(model_part, strategy, 5.0e-3, load))
                history.append((node.GetSolutionStepValue(KM.DISPLACEMENT_X), node.GetSolutionStepValue(KM.ROTATION_Z)))
            return np.array(history), model_part
        sway = {"type" : "linear", "stiffness" : [0.0, 200.0, 0.0, 0.0, 0.0, 0.0]}
        element = dict(ELASTIC, length_y=width, length_z=1.0, vertical_stiffness=kv, horizontal_stiffness=[200.0, 1.0], rotational_stiffness=[1.0, rotational])
        macro, model_part = run([(element, 0.0)])
        positions = width * ((np.arange(number) + 0.5) / number - 0.5)
        springs, _unused = run([(sway, 0.0)] + [({"type" : "gap_friction", "normal_stiffness" : kv / number}, float(y)) for y in positions])
        limit = weight * width / (6.0 * rotational)
        self.assertGreater(np.abs(springs[:, 1]).max(), 3.0 * limit) # It lifts
        np.testing.assert_allclose(macro[:, 1], springs[:, 1], atol=0.03 * np.abs(springs[:, 1]).max())
        np.testing.assert_allclose(macro[:, 0], springs[:, 0], atol=0.03 * np.abs(springs[:, 0]).max())
        results = footing.GetResults(model_part.GetElement(2), model_part.ProcessInfo, width, 1.0)
        self.assertEqual(results["settlement"], 0.0)
        self.assertGreater(results["contact_ratio"], 0.0)

    def test_soil_damping(self):
        """A dashpot in parallel: free decay of the vertical motion"""
        mass, stiffness, ratio = 0.5, KV, 0.05
        omega = math.sqrt(stiffness / mass)
        damping = 2.0 * ratio * mass * omega
        variables = (KM.DISPLACEMENT, KM.VELOCITY, KM.ACCELERATION, KM.ROTATION, KM.ANGULAR_VELOCITY, KM.ANGULAR_ACCELERATION)
        law = _law(SOIL, {"type" : "linear", "damping" : [damping, 0.0, 0.0, 0.0, 0.0, 0.0]})
        model, model_part, element = _create_element("DiscreteElement3D1N", [(0.0, 0.0, 0.0)], law, [(SMA.DISCRETE_MASS_MATRIX, _matrix(mass * np.eye(6)))], variables)
        node, weight = model_part.GetNode(1), 1.0
        for name in ("DISPLACEMENT_Y", "DISPLACEMENT_Z", "ROTATION_X", "ROTATION_Y", "ROTATION_Z"): node.Fix(KM.KratosGlobals.GetVariable(name))
        model_part.CreateNewCondition("PointLoadCondition3D1N", 1, [1], model_part.GetProperties()[1]).SetValue(SMA.POINT_LOAD, KM.Vector([-weight, 0.0, 0.0]))
        size = 0.5 * weight / stiffness
        for step in range(2): node.SetSolutionStepValue(KM.DISPLACEMENT_X, step, -weight / stiffness + size)
        node.SetSolutionStepValue(KM.ACCELERATION_X, 0, -size * stiffness / mass)
        strategy, motion = _create_strategy(model_part, "newmark"), []
        period = 2.0 * math.pi / (omega * math.sqrt(1.0 - ratio**2))
        for step in range(600):
            self.assertTrue(_advance(model_part, strategy, period / 200.0))
            motion.append(node.GetSolutionStepValue(KM.DISPLACEMENT_X) + weight / stiffness)
        self.assertAlmostEqual(motion[-1] / size, math.exp(-ratio * omega * 3.0 * period), delta=1.0e-3)


if __name__ == "__main__":
    KratosUnittest.main()
