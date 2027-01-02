import json
import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA
from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite

X, Y, Z, RX, RY, RZ = range(6)
ROTATIONS = (KM.DISPLACEMENT, KM.ROTATION)
ISOLATOR = {"type" : "bouc_wen", "stiffness" : 20.0, "yield_force" : 2.0, "hardening_ratio" : 0.1}


def _law(*components):
    return KM.KratosGlobals.GetConstitutiveLaw("DiscreteLaw").Create(KM.Parameters(json.dumps({"name" : "DiscreteLaw", "components" : list(components)})), KM.Properties(0))


def _matrix(values):
    values = np.asarray(values, dtype=float)
    matrix = KM.Matrix(*values.shape)
    for i, j in np.ndindex(values.shape): matrix[i, j] = values[i, j]
    return matrix


class Driver:
    """A law with a given motion, without elements"""
    def __init__(self, *components, properties=()):
        self.model = KM.Model()
        model_part = self.model.CreateModelPart("law")
        self.properties = model_part.CreateNewProperties(1)
        for name, value in properties: self.properties[KM.KratosGlobals.GetVariable(name)] = value
        self.geometry = KM.Line3D2(model_part.CreateNewNode(1, 0.0, 0.0, 0.0), model_part.CreateNewNode(2, 1.0, 0.0, 0.0))
        self.process_info = model_part.ProcessInfo
        self.functions = KM.Vector(2, 0.5)
        self.law = _law(*components)
        self.law.Check(self.properties, self.geometry, self.process_info)
        self.law.InitializeMaterial(self.properties, self.geometry, self.functions)
        self.time = 0.0

    def _GetParameters(self, motion):
        self.data = [KM.Vector([float(x) for x in motion]), KM.Vector(6), KM.Matrix(6, 6)]
        self.options = KM.Flags()
        for flag in (KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN, KM.ConstitutiveLaw.COMPUTE_STRESS, KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR): self.options.Set(flag, True)
        parameters = KM.ConstitutiveLawParameters()
        parameters.SetElementGeometry(self.geometry)
        parameters.SetMaterialProperties(self.properties)
        parameters.SetProcessInfo(self.process_info)
        parameters.SetOptions(self.options)
        parameters.SetStrainVector(self.data[0])
        parameters.SetStressVector(self.data[1])
        parameters.SetConstitutiveMatrix(self.data[2])
        parameters.SetShapeFunctionsValues(self.functions)
        return parameters

    def Advance(self, motion, delta_time=1.0):
        """The forces at the end of the step"""
        self.time += delta_time
        self.process_info[KM.TIME], self.process_info[KM.DELTA_TIME] = self.time, delta_time
        self.law.CalculateMaterialResponseCauchy(self._GetParameters(motion))
        force = np.array(self.data[1])
        self.law.FinalizeMaterialResponseCauchy(self._GetParameters(motion))
        self.law.CalculateMaterialResponseCauchy(self._GetParameters(motion))
        np.testing.assert_allclose(np.array(self.data[1]), force, atol=1.0e-9 * (1.0 + np.abs(force).max())) # The results after the end of the step
        return force

    def Run(self, motions, delta_time=1.0): return np.array([self.Advance(motion, delta_time) for motion in motions])


def _motions(number, **values):
    """Displacements of each direction"""
    motions = np.zeros((number, 6))
    for name, value in values.items(): motions[:, globals()[name]] = value
    return motions


def _work(motions, forces):
    """From the first row"""
    return float(np.sum(0.5 * (forces[1:] + forces[:-1]) * np.diff(motions, axis=0)))


def _create_element(name, coordinates, law=None, values=(), variables=ROTATIONS, buffer_size=2):
    model = KM.Model()
    model_part = model.CreateModelPart("connection")
    for variable in variables + (KM.REACTION, KM.REACTION_MOMENT): model_part.AddNodalSolutionStepVariable(variable)
    model_part.SetBufferSize(buffer_size)
    model_part.ProcessInfo[KM.DOMAIN_SIZE] = 3
    for i, point in enumerate(coordinates): model_part.CreateNewNode(i + 1, *point)
    for base, reaction in (("DISPLACEMENT_", "REACTION_"), ("ROTATION_", "REACTION_MOMENT_")):
        if base == "ROTATION_" and KM.ROTATION not in variables: continue
        for axis in "XYZ": KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable(base + axis), KM.KratosGlobals.GetVariable(reaction + axis), model_part)
    properties = model_part.CreateNewProperties(1)
    if law is not None: properties[KM.CONSTITUTIVE_LAW] = law
    element = model_part.CreateNewElement(name, 1, [node.Id for node in model_part.Nodes], properties)
    for variable, value in values: element.SetValue(variable, value)
    element.Initialize(model_part.ProcessInfo)
    return model, model_part, element


def _set_motion(model_part, values, variables=(KM.DISPLACEMENT, KM.ROTATION)):
    for node, row in zip(model_part.Nodes, np.reshape(values, (model_part.NumberOfNodes(), -1))):
        for variable, part in zip(variables, np.reshape(row, (-1, 3))): node.SetSolutionStepValue(variable, KM.Vector(part.tolist()))


def _get_system(model_part, element):
    lhs, rhs = KM.Matrix(), KM.Vector()
    element.CalculateLocalSystem(lhs, rhs, model_part.ProcessInfo)
    return np.array(lhs), np.array(rhs)


def _result(model_part, element, variable): return np.array(element.CalculateOnIntegrationPoints(variable, model_part.ProcessInfo)[0])


def _turn(vector):
    """Matrix of a rotation vector"""
    angle = np.linalg.norm(vector)
    if angle == 0.0: return np.eye(3)
    a, b, c = np.asarray(vector) / angle
    skew = np.array([[0.0, -c, b], [c, 0.0, -a], [-b, a, 0.0]])
    return np.eye(3) + math.sin(angle) * skew + (1.0 - math.cos(angle)) * skew @ skew


def _create_strategy(model_part, scheme="bossak", tolerance=1.0e-11):
    builder = KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver())
    scheme = KM.ResidualBasedIncrementalUpdateStaticScheme() if scheme == "static" else SMA.StructuralDynamicsScheme(KM.Parameters("""{"method" : "%s", "spectral_radius" : 0.9}""" % scheme))
    strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, scheme, KM.DisplacementCriteria(tolerance, 1.0e-14), builder, 30, True, False, False)
    strategy.SetEchoLevel(0)
    strategy.Initialize()
    strategy.Check()
    return strategy


def _advance(model_part, strategy, delta_time, function=None):
    model_part.ProcessInfo[KM.STEP] += 1
    model_part.CloneTimeStep(model_part.ProcessInfo[KM.TIME] + delta_time)
    if function is not None: function(model_part.ProcessInfo[KM.TIME])
    strategy.InitializeSolutionStep()
    strategy.Predict()
    is_converged = strategy.SolveSolutionStep()
    strategy.FinalizeSolutionStep()
    return is_converged


def _create_mass(law, mass, velocity=(0.0, 0.0, 0.0), displacement=(0.0, 0.0, 0.0)):
    """A node with a law and a mass"""
    variables = (KM.DISPLACEMENT, KM.VELOCITY, KM.ACCELERATION)
    model, model_part, element = _create_element("DiscreteElement3D1N", [(0.0, 0.0, 0.0)], law, [(SMA.DISCRETE_MASS_MATRIX, _matrix(mass * np.eye(3)))], variables)
    node = model_part.GetNode(1)
    for step in range(2):
        node.SetSolutionStepValue(KM.VELOCITY, step, KM.Vector(list(velocity)))
        node.SetSolutionStepValue(KM.DISPLACEMENT, step, KM.Vector(list(displacement)))
    return model, model_part, element, node


class TestDiscreteLaws(KratosUnittest.TestCase):
    def test_gap_and_friction(self):
        k, kt, mu, gap = 1000.0, 1.0e5, 0.3, 0.01
        contact = {"type" : "gap_friction", "gap" : gap, "normal_stiffness" : k, "tangential_stiffness" : kt, "friction" : mu}
        driver = Driver(contact)
        np.testing.assert_array_equal(driver.Advance([-0.009, 0.1, 0.0, 0.0, 0.0, 0.0]), np.zeros(6)) # Open
        # Cycles with constant compression N. The energy of a cycle is 4 mu N d, if the elastic part of the sliding is small
        driver, compression, size = Driver(contact), 50.0, 0.02
        angle = np.linspace(0.0, 4.0 * math.pi, 801)[1:]
        motions = _motions(800, X=-gap - compression / k, Y=0.8 * size * np.sin(angle), Z=0.6 * size * np.sin(angle))
        forces = driver.Run(motions)
        np.testing.assert_allclose(forces[:, X], -compression, rtol=1.0e-12)
        self.assertAlmostEqual(np.hypot(forces[:, Y], forces[:, Z]).max(), mu * compression, delta=1.0e-10)
        self.assertAlmostEqual(_work(motions[399:], forces[399:]), 4.0 * mu * compression * (size - mu * compression / kt), delta=2.0e-3 * 4.0 * mu * compression * size)
        # The friction that changes with the velocity
        driver = Driver(dict(contact, friction=-1.0, static_friction=0.1, dynamic_friction=0.4, decay_velocity=0.5))
        for velocity in (0.05, 0.5, 5.0):
            forces = driver.Run(_motions(50, X=-gap - compression / k, Y=velocity * 0.1 * np.arange(1, 51)), 0.1)
            self.assertAlmostEqual(forces[-1, Y], (0.4 - 0.3 * math.exp(-velocity / 0.5)) * compression, delta=1.0e-9)

    def test_plasticity(self):
        k, yield_force, hardening = 100.0, 5.0, 10.0
        angle = np.linspace(0.0, 4.0 * math.pi, 8001)[1:]
        # Area of the cycle of the bilinear law: 4 Fy (d - Fy / k) k / (k + H)
        motions = _motions(8000, Y=0.3 * np.sin(angle))
        forces = Driver({"type" : "plastic", "directions" : ["Y"], "stiffness" : k, "yield_force" : yield_force, "hardening" : hardening}).Run(motions)
        self.assertAlmostEqual(_work(motions[3999:], forces[3999:]), 4.0 * yield_force * (0.3 - yield_force / k) * k / (k + hardening), delta=1.0e-4)
        self.assertAlmostEqual(forces[:, Y].max(), yield_force + k * hardening / (k + hardening) * (0.3 - yield_force / k), delta=1.0e-5)
        # Circular path, without hardening: the force has a constant norm and turns with the velocity
        motions = _motions(8000, Y=0.3 * np.cos(angle), Z=0.3 * np.sin(angle))
        forces = Driver({"type" : "plastic", "directions" : ["Y", "Z"], "stiffness" : k, "yield_force" : yield_force}).Run(motions)
        np.testing.assert_allclose(np.hypot(forces[2000:, Y], forces[2000:, Z]), yield_force, rtol=1.0e-9)
        # The elastic part turns with the same angular velocity, so the plastic one is perpendicular to the force: it has a lag with sin = Fy / (k d)
        lag = math.acos(yield_force / (k * 0.3))
        np.testing.assert_allclose(forces[-1, [Y, Z]], yield_force * np.array([math.cos(lag), math.sin(lag)]), atol=2.0e-3 * yield_force)

    def test_bouc_wen(self):
        k, f, a = ISOLATOR["stiffness"], ISOLATOR["yield_force"], ISOLATOR["hardening_ratio"]
        # Monotonic: with beta = gamma = 0.5, dz/dx = 1 - z^2, so z = tanh(x), where x = k d / f
        d = np.linspace(0.0, 0.5, 101)[1:]
        forces = Driver(ISOLATOR).Run(_motions(100, Y=d))
        np.testing.assert_allclose(forces[:, Y], a * k * d + (1.0 - a) * f * np.tanh(k * d / f), atol=2.0e-4 * f)
        # The unloading with beta = gamma is elastic until z = 0
        angle = np.linspace(0.0, 4.0 * math.pi, 1601)[1:]
        motions = _motions(1600, Z=np.sin(angle))
        forces = Driver(ISOLATOR).Run(motions)
        self.assertAlmostEqual((forces[605, Z] - forces[604, Z]) / (motions[605, Z] - motions[604, Z]) / k, 1.0, delta=2.0e-2)
        # Area of a large cycle: z goes in each half from -1 to 0 in a length f / k without the saturation, and then it is tanh(x)
        y = f / k
        area = 2.0 * (1.0 - a) * f * ((2.0 - y) - y * math.log(2.0) - 0.5 * y)
        self.assertAlmostEqual(_work(motions[799:], forces[799:]) / area, 1.0, delta=2.0e-3)
        # Two directions: isotropic, and the limit of z in the circle is one
        both = Driver(ISOLATOR).Run(_motions(1600, Y=0.6 * np.sin(angle), Z=0.8 * np.sin(angle)))
        np.testing.assert_allclose(both[:, [Y, Z]], np.outer(forces[:, Z], [0.6, 0.8]), atol=1.0e-9)
        motions = _motions(1600, Y=np.cos(angle), Z=np.sin(angle))
        z = (Driver(ISOLATOR).Run(motions) - a * k * motions)[800:, [Y, Z]] / ((1.0 - a) * f)
        self.assertLess(np.linalg.norm(z, axis=1).max(), 1.0 + 1.0e-4)
        self.assertGreater(np.linalg.norm(z, axis=1).min(), 0.95)
        # The velocity does not change it
        slow, fast = (Driver(ISOLATOR).Run(motions[:50], delta_time) for delta_time in (1.0, 0.01))
        np.testing.assert_allclose(slow, fast, atol=1.0e-12)

    def test_viscous(self):
        c, exponent = 30.0, 0.3
        damper = {"type" : "viscous", "direction" : "Y", "coefficient" : c, "exponent" : exponent, "linear_velocity" : 1.0e-3}
        for velocity in (-2.0, 0.1):
            forces = Driver(damper).Run(_motions(5, Y=velocity * 0.01 * np.arange(1, 6)), 0.01)
            np.testing.assert_allclose(forces[:, Y], math.copysign(c * abs(velocity)**exponent, velocity), rtol=1.0e-10)
        # With a spring in series and constant velocity, the force tends to the one of the dashpot
        forces = Driver(dict(damper, stiffness=1000.0)).Run(_motions(300, Y=-0.5 * 0.01 * np.arange(1, 301)), 0.01)
        self.assertAlmostEqual(forces[-1, Y], -c * 0.5**exponent, delta=1.0e-8)
        # Linear dashpot with a spring: relaxation with the time c / k
        driver = Driver(dict(damper, exponent=1.0, stiffness=1000.0))
        force = driver.Advance([0.0, 0.1, 0.0, 0.0, 0.0, 0.0], 1.0e-9)[Y]
        self.assertAlmostEqual(force, 100.0, delta=1.0e-4)
        forces = driver.Run(_motions(3000, Y=0.1), 1.0e-5)
        self.assertAlmostEqual(forces[-1, Y] / (100.0 * math.exp(-1.0)), 1.0, delta=2.0e-4)

    def test_zener(self):
        k, branch, time = 10.0, 40.0, 0.2
        driver = Driver({"type" : "zener", "direction" : "RZ", "stiffness" : k, "branch_stiffness" : branch, "relaxation_time" : time})
        # Exact with a linear motion, for any step
        for end in (0.3, 0.5):
            force = driver.Advance([0.0] * 5 + [2.0 * end], end - driver.time)[RZ]
            self.assertAlmostEqual(force, k * 2.0 * end + 2.0 * branch * time * -math.expm1(-end / time), delta=1.0e-12)
        self.assertAlmostEqual(driver.Advance([0.0] * 5 + [1.0], 0.4)[RZ], k + 2.0 * branch * time * -math.expm1(-2.5) * math.exp(-2.0), delta=1.0e-12)

    def test_impact(self):
        # The force has the cap of the crush, and the gap and the stiffness change with it
        k, gap = 1000.0, 0.01
        capacity, stiffness = [[0.0, 10.0], [0.1, 20.0]], [[0.0, k], [0.1, 0.5 * k]]
        driver = Driver({"type" : "impact", "gap" : gap, "capacity" : capacity, "stiffness" : stiffness})
        path = np.concatenate((np.linspace(0.0, -0.08, 200), np.linspace(-0.08, 0.0, 200)))
        forces = driver.Run(_motions(400, X=path))[:, X]
        crush = np.array(driver.law.GetValue(KM.KratosGlobals.GetVariable("INTERNAL_VARIABLES")))[-1]
        self.assertEqual(np.abs(forces[:25]).max(), 0.0)
        # k(p) (0.07 - p) = 10 + 100 p
        p = np.roots([5000.0, -(k + 350.0 + 100.0), 0.07 * k - 10.0]).min()
        self.assertAlmostEqual(forces[199], -(10.0 + 100.0 * p), delta=1.0e-9)
        self.assertLessEqual(np.abs(forces).max(), 10.0 + 100.0 * p + 1.0e-9)
        self.assertAlmostEqual(crush, p, delta=1.0e-12)
        unloading = forces[200:][forces[200:] < 0.0]
        np.testing.assert_allclose(np.diff(unloading) / np.diff(path[200:200 + len(unloading)]), k - 5000.0 * p, rtol=1.0e-8)
        # In the second cycle it does not touch until the crushed surface
        again = driver.Run(_motions(200, X=path[:200]))[:, X]
        self.assertEqual(np.abs(again[path[:200] > -gap - p]).max(), 0.0)
        self.assertAlmostEqual(again[-1], forces[199], delta=1.0e-9)
        # The damping cannot give tension, nor more than the capacity
        driver = Driver({"type" : "impact", "capacity" : 10.0, "stiffness" : k, "damping" : 1.0e4})
        self.assertAlmostEqual(driver.Advance([-0.005, 0.0, 0.0, 0.0, 0.0, 0.0], 0.01)[X], -10.0, delta=1.0e-12)
        self.assertEqual(driver.Advance([-0.001, 0.0, 0.0, 0.0, 0.0, 0.0], 0.01)[X], 0.0)

    def test_hinge(self):
        k, cracking, ratio, yield_moment, hardening = 1000.0, 2.0, 0.2, 5.0, 50.0
        hinge = {"type" : "hinge", "stiffness" : k, "cracking_moment" : [cracking, 1.5 * cracking], "cracked_ratio" : ratio, "yield_moment" : yield_moment, "hardening" : hardening}
        driver = Driver(hinge)
        def moment(rotation): return driver.Advance([0.0] * 4 + [rotation, 0.0])[RY]
        self.assertAlmostEqual(moment(0.001), 1.0, delta=1.0e-12)
        self.assertAlmostEqual(moment(0.012), 2.0 + ratio * k * 0.01, delta=1.0e-12)
        # Secant to the origin, and the other side does not have a crack
        self.assertAlmostEqual(moment(0.006), 2.0, delta=1.0e-12)
        self.assertAlmostEqual(moment(-0.002), -2.0, delta=1.0e-12)
        self.assertAlmostEqual(moment(-0.003), -3.0, delta=1.0e-12)
        self.assertAlmostEqual(moment(0.012), 4.0, delta=1.0e-12)
        # Yielding: M = My + H p and M = Mc + r k (rotation - p - Mc / k)
        rotation = 0.05
        p = (cracking + ratio * k * (rotation - cracking / k) - yield_moment) / (ratio * k + hardening)
        self.assertAlmostEqual(moment(rotation), yield_moment + hardening * p, delta=1.0e-10)
        secant = (yield_moment + hardening * p) / (rotation - p)
        self.assertAlmostEqual(moment(p + 0.005), 0.005 * secant, delta=1.0e-10)
        # Negative yielding after the kinematic hardening
        value = moment(-0.1)
        self.assertLess(value, -yield_moment + hardening * p)
        cap = Driver(dict(hinge, hardening=0.0)).Run(_motions(200, RY=0.1 * np.sin(np.linspace(0.0, 10.0, 200))))[:, RY]
        self.assertAlmostEqual(np.abs(cap).max(), yield_moment, delta=1.0e-9)

    def test_uniaxial_and_stabilizer(self):
        steel = [("YOUNG_MODULUS", 200.0), ("YIELD_STRESS", 1.0), ("ISOTROPIC_HARDENING_MODULUS", 0.0), ("CHABOCHE_C", KM.Vector([0.0])), ("CHABOCHE_GAMMA", KM.Vector([0.0]))]
        bar = {"type" : "uniaxial", "base_law" : "UniaxialChabocheLaw", "direction" : "Z", "area" : 0.5, "length" : 2.0}
        driver = Driver(bar, {"type" : "linear", "stiffness" : [0.0, 0.0, 0.0, 7.0, 0.0, 0.0]}, properties=steel)
        forces = driver.Run([[0.0, 0.0, d, 0.1, 0.0, 0.0] for d in (0.005, 0.03, 0.028)])
        np.testing.assert_allclose(forces[:, Z], [0.25, 0.5, 0.5 - 0.5 * 200.0 * 0.001], atol=1.0e-9)
        np.testing.assert_allclose(forces[:, RX], 0.7, rtol=1.0e-12)
        driver = Driver({"type" : "stabilizer", "coefficients" : [10.0, 0.0, 0.0, 0.0, 0.0, 0.0]})
        np.testing.assert_allclose(driver.Run(_motions(3, X=[0.1, 0.3, 0.3]))[:, X], [1.0, 2.0, 0.0], atol=1.0e-12)

    def test_robustness(self):
        # N, mm, s. Each law follows a path with all its directions
        size = {"gap_friction" : 2.0, "friction_pendulum" : 2.0}
        friction = {"normal_stiffness" : 100.0, "normal_damping" : 1.0, "tangential_stiffness" : 50.0, "static_friction" : 0.1, "dynamic_friction" : 0.3, "decay_velocity" : 2.0}
        for component in (dict(friction, type="gap_friction", gap=0.1), dict(friction, type="friction_pendulum", radius=10.0), {"type" : "plastic", "directions" : ["X", "Y", "Z"], "stiffness" : 100.0, "yield_force" : 30.0, "hardening" : 10.0},
            dict(ISOLATOR, damping=0.3, gamma=0.3), {"type" : "viscous", "coefficient" : 20.0, "exponent" : 0.4, "linear_velocity" : 0.01, "stiffness" : 100.0}, {"type" : "viscous", "coefficient" : 20.0, "exponent" : 1.5},
            {"type" : "zener", "stiffness" : 10.0, "branch_stiffness" : 40.0, "relaxation_time" : 0.2}, {"type" : "impact", "gap" : 0.1, "capacity" : [[0.0, 10.0], [0.5, 30.0]], "stiffness" : [[0.0, 100.0], [1.0, 50.0]], "damping" : 1.0},
            {"type" : "hinge", "direction" : "X", "stiffness" : 100.0, "cracking_moment" : 5.0, "cracked_ratio" : 0.3, "yield_moment" : [20.0, 15.0], "hardening" : 10.0},
            {"type" : "stabilizer", "coefficients" : [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]}):
            path = {"XX" : [[0.0, 0.0], [0.5, -0.5], [1.0, 0.2]], "YY" : [[0.0, 0.0], [0.4, 1.0], [1.0, -0.5]], "ZZ" : [[0.0, 0.0], [1.0, 1.0]], "XY" : [[0.0, 0.0], [1.0, 0.1]], "YZ" : [[0.0, 0.0], [1.0, 0.1]], "XZ" : [[0.0, 0.0], [1.0, 0.1]]}
            analysis = {"constitutive_law" : {"name" : "DiscreteLaw", "components" : [component, {"type" : "linear", "stiffness" : [1.0] * 6}]}, "material_parameters" : {},
                "controls" : {name : {"type" : "strain", "table" : table} for name, table in path.items()}, "time_steps" : {"end_time" : 1.0, "number_of_steps" : 63}}
            settings = KM.Parameters(json.dumps({"analysis" : analysis, "checks" : ["tangent", "restart", "clone", "repeat_call"], "tolerances" : {"tangent" : 1.0e-4}}))
            for result in RunLawRobustnessSuite(settings).values():
                with self.subTest(component=component["type"], check=result.name): self.assertTrue(result.passed, msg=str(result))

    def test_errors(self):
        for component, message in (({"type" : "spring"}, "Unknown type"), ({"type" : "zener", "stifness" : 1.0}, "Unknown setting"), ({"type" : "plastic", "directions" : ["U"], "stiffness" : 1.0, "yield_force" : 1.0}, "Unknown direction"),
            ({"type" : "plastic", "stiffness" : 1.0}, "must be positive"), (dict(ISOLATOR, directions=["X", "Y", "Z"]), "must have 2 names"), ({"type" : "viscous", "coefficient" : 1.0, "exponent" : 0.5}, "needs \"linear_velocity\""),
            ({"type" : "gap_friction", "normal_stiffness" : 1.0, "friction" : 0.3}, "tangential_stiffness"), ({"type" : "impact", "stiffness" : 1.0, "capacity" : [[1.0, 1.0], [0.0, 1.0]]}, "must increase"), (dict(ISOLATOR, beta=-1.0, gamma=2.0), "give energy")):
            with self.subTest(message=message), self.assertRaisesRegex(Exception, message): _law(component)


class TestDiscreteElement(KratosUnittest.TestCase):
    def test_bushing(self):
        """The matrices of the bushing element, and the rigid motions"""
        values = (3.0, 5.0, 7.0, 11.0, 13.0, 17.0)
        names = [kind + axis for kind in ("NODAL_DISPLACEMENT_STIFFNESS_", "NODAL_ROTATIONAL_STIFFNESS_") for axis in "XYZ"]
        points = [(0.0, 0.0, 0.0), (1.5, 0.0, 0.0)]
        rng = np.random.default_rng(3)
        motion = 0.01 * rng.normal(size=12)
        reference = _create_element("BushingElement3D2N", points)
        for name, value in zip(names, values): reference[1].GetProperties()[1][KM.KratosGlobals.GetVariable(name)] = value
        reference[2].Initialize(reference[1].ProcessInfo)
        discrete = _create_element("DiscreteElement3D2N", points, None, [(SMA.DISCRETE_STIFFNESS_MATRIX, _matrix(np.diag(values)))])
        systems = []
        for model, model_part, element in (reference, discrete):
            _set_motion(model_part, motion)
            systems.append(_get_system(model_part, element))
        np.testing.assert_allclose(systems[1][0], systems[0][0], atol=1.0e-12)
        np.testing.assert_allclose(systems[1][1], systems[0][1], atol=1.0e-12)

        # Any position, arms, and a full matrix
        factor = rng.normal(size=(6, 6))
        stiffness = factor @ factor.T
        coordinates = np.array([[1.0, 2.0, 3.0], [1.5, 2.7, 2.6]])
        for arms in ([], [(SMA.RIGID_OFFSET_FIRST_NODE, [0.1, 0.2, -0.3])], [(SMA.RIGID_OFFSET_SECOND_NODE, [0.1, 0.2, -0.3])], [(SMA.RIGID_OFFSET_FIRST_NODE, [0.5, 0.3, -0.1]), (SMA.RIGID_OFFSET_SECOND_NODE, [0.1, 0.2, -0.3])]):
            model, model_part, element = _create_element("DiscreteElement3D2N", coordinates.tolist(), None, [(SMA.DISCRETE_STIFFNESS_MATRIX, _matrix(stiffness)), (KM.LOCAL_AXIS_1, KM.Vector([1.0, 1.0, 0.2]))] + [(name, KM.Vector(value)) for name, value in arms])
            _set_motion(model_part, motion)
            lhs, rhs = _get_system(model_part, element)
            np.testing.assert_allclose(lhs, lhs.T, atol=1.0e-12)
            np.testing.assert_allclose(rhs, -lhs @ motion, atol=1.0e-12)
            np.testing.assert_allclose(rhs[:3] + rhs[6:9], 0.0, atol=1.0e-12)
            self.assertEqual(np.linalg.matrix_rank(lhs, tol=1.0e-10), 6)
            if len(arms) == 2: continue # The arms are not in the same point
            np.testing.assert_allclose(rhs[3:6] + rhs[9:12] + np.cross(coordinates[1] - coordinates[0], rhs[6:9]), 0.0, atol=1.0e-12)
            turn = np.array([0.1, 0.3, -0.2])
            np.testing.assert_allclose(lhs @ np.concatenate([np.concatenate((np.array([1.0, 2.0, 3.0]) + np.cross(turn, point), turn)) for point in coordinates]), 0.0, atol=1.0e-12)

    def test_nodal_matrices_and_one_node(self):
        rng = np.random.default_rng(4)
        factor = rng.normal(size=(12, 12))
        axes = np.array([[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]) # In the rows
        values = [(KM.LOCAL_AXIS_1, KM.Vector(axes[0].tolist())), (KM.LOCAL_AXIS_2, KM.Vector(axes[1].tolist()))]
        rotation = np.kron(np.eye(4), axes)
        motion = rng.normal(size=12)
        for number in (1, 2):
            size = 6 * number
            matrices = [(factor + i * np.eye(12))[:size, :size] for i in range(3)]
            variables = (SMA.DISCRETE_STIFFNESS_MATRIX, SMA.DISCRETE_DAMPING_MATRIX, SMA.DISCRETE_MASS_MATRIX)
            model, model_part, element = _create_element("DiscreteElement3D%dN" % number, [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0)][:number], None, values + [(variable, _matrix(matrix)) for variable, matrix in zip(variables, matrices)])
            _set_motion(model_part, motion[:size])
            lhs, rhs = _get_system(model_part, element)
            damping, mass = KM.Matrix(), KM.Matrix()
            element.CalculateDampingMatrix(damping, model_part.ProcessInfo)
            element.CalculateMassMatrix(mass, model_part.ProcessInfo)
            t = rotation[:size, :size]
            for result, matrix in zip((lhs, np.array(damping), np.array(mass)), matrices): np.testing.assert_allclose(result, t.T @ matrix @ t, atol=1.0e-12)
            np.testing.assert_allclose(rhs, -lhs @ motion[:size], atol=1.0e-12)
        # One node with an arm: a force in its end gives a moment
        model, model_part, element = _create_element("DiscreteElement3D1N", [(0.0, 0.0, 0.0)], _law({"type" : "linear", "stiffness" : [0.0, 0.0, 10.0, 0.0, 0.0, 0.0]}), [(SMA.RIGID_OFFSET_FIRST_NODE, KM.Vector([2.0, 0.0, 0.0]))])
        _set_motion(model_part, [0.0, 0.0, 0.1, 0.0, 0.0, 0.0])
        np.testing.assert_allclose(_get_system(model_part, element)[1], [0.0, 0.0, -1.0, 0.0, 2.0, 0.0], atol=1.0e-14)
        # Without rotations
        model, model_part, element = _create_element("DiscreteElement3D2N", [(0.0, 0.0, 0.0), (0.0, 0.0, 0.0)], _law({"type" : "linear", "stiffness" : [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]}), (), (KM.DISPLACEMENT,))
        np.testing.assert_allclose(_get_system(model_part, element)[0], np.kron([[1.0, -1.0], [-1.0, 1.0]], np.diag([1.0, 2.0, 3.0])), atol=1.0e-14)
        element.SetValue(SMA.RIGID_OFFSET_FIRST_NODE, KM.Vector([1.0, 0.0, 0.0]))
        with self.assertRaisesRegex(Exception, "rigid offsets"): _create_strategy(model_part, "static")

    def test_large_rotations(self):
        rng = np.random.default_rng(5)
        factor = rng.normal(size=(6, 6))
        stiffness = factor @ factor.T
        coordinates = np.array([[1.0, 2.0, 3.0], [1.5, 2.7, 2.6]])
        for number in (1, 2):
            points = coordinates[:number]
            values = [(SMA.DISCRETE_STIFFNESS_MATRIX, _matrix(stiffness)), (SMA.RIGID_OFFSET_FIRST_NODE, KM.Vector([0.3, 0.2, -0.3]))]
            model, model_part, element = _create_element("LargeRotationDiscreteElement3D%dN" % number, points.tolist(), None, values)
            small_model, small_part, small = _create_element("DiscreteElement3D%dN" % number, points.tolist(), None, values)
            # Equal to the other one in the origin
            np.testing.assert_allclose(_get_system(model_part, element)[0], _get_system(small_part, small)[0], atol=1.0e-12)

            # The state of the end of the step is the origin of the next rotations, so there the tangent is exact
            strategy = _create_strategy(model_part, "static")
            motion = np.concatenate([np.concatenate((rng.normal(size=3), 0.6 * rng.normal(size=3))) for i in range(number)])
            _set_motion(model_part, motion)
            strategy.FinalizeSolutionStep()
            lhs, rhs = _get_system(model_part, element)
            step, numeric = 1.0e-6, np.zeros_like(lhs)
            for j in range(len(motion)):
                difference = np.zeros(len(motion))
                difference[j] = step
                for sign in (1.0, -1.0):
                    _set_motion(model_part, motion + sign * difference)
                    numeric[:, j] -= sign * _get_system(model_part, element)[1] / (2.0 * step)
            # The moments turn with the nodes: the antisymmetric part is a half of them, and it vanishes in the equilibrium of the node
            for node in range(number):
                x, y, z = -0.5 * rhs[6 * node + 3:6 * node + 6]
                numeric[6 * node + 3:6 * node + 6, 6 * node + 3:6 * node + 6] -= np.array([[0.0, z, -y], [-z, 0.0, x], [y, -x, 0.0]])
            np.testing.assert_allclose(numeric, lhs, atol=2.0e-7 * np.abs(lhs).max())
            np.testing.assert_allclose(lhs, lhs.T, atol=1.0e-12 * np.abs(lhs).max())
            _set_motion(model_part, motion)
            if number == 1: continue
            position = (coordinates + motion.reshape(2, 6)[:, :3])
            np.testing.assert_allclose(rhs[3:6] + rhs[9:12] + np.cross(position[1] - position[0], rhs[6:9]), 0.0, atol=1.0e-11)
            np.testing.assert_allclose(rhs[:3] + rhs[6:9], 0.0, atol=1.0e-12)

            # After a deformation, a large rigid turn in two steps: the forces in the local axes do not change
            forces = [_result(model_part, element, variable) for variable in (KM.FORCE, KM.MOMENT, SMA.RELATIVE_ROTATION)]
            reference, rotation, total = position, np.eye(3), motion.reshape(2, 6)[:, 3:].copy()
            for turn in (np.array([0.5, 1.2, -0.7]), np.array([-1.5, 0.4, 0.9])):
                rotation = _turn(turn) @ rotation
                total += turn
                new = reference @ rotation.T + np.array([1.0, 2.0, 3.0]) - coordinates
                _set_motion(model_part, np.hstack((new, total)).ravel())
                strategy.FinalizeSolutionStep()
                for variable, force in zip((KM.FORCE, KM.MOMENT, SMA.RELATIVE_ROTATION), forces): np.testing.assert_allclose(_result(model_part, element, variable), force, atol=1.0e-10)

    def test_static_analysis_with_large_rotations(self):
        """A moment of 2 pi C / 3 turns a hinge 120 degrees, and its arm with a force is a pendulum"""
        law = _law({"type" : "linear", "stiffness" : [1.0e4, 1.0e4, 1.0e4, 50.0, 50.0, 50.0]})
        model, model_part, element = _create_element("LargeRotationDiscreteElement3D2N", [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0)], law, [(SMA.RIGID_OFFSET_FIRST_NODE, KM.Vector([0.0, 0.0, 0.0])), (KM.LOCAL_AXIS_1, KM.Vector([1.0, 0.0, 0.0]))])
        model_part.ProcessInfo[KM.TIME] = 0.0
        first, second = model_part.GetNode(1), model_part.GetNode(2)
        for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z, KM.ROTATION_X, KM.ROTATION_Y, KM.ROTATION_Z): first.Fix(variable)
        # Force at the end of the arm, always vertical: 50 angle = P cos(angle)
        load = model_part.CreateNewElement("LargeRotationDiscreteElement3D1N", 2, [2], model_part.CreateNewProperties(2))
        load.SetValue(SMA.DISCRETE_STIFFNESS_MATRIX, _matrix(np.diag([0.0, 1.0e-3, 0.0, 0.0, 0.0, 0.0]))) # A long soft spring
        second.Fix(KM.DISPLACEMENT_Y)
        strategy = _create_strategy(model_part, "static", 1.0e-9)
        for step in range(1, 9):
            second.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0.1 * step)
            self.assertTrue(_advance(model_part, strategy, 1.0))
        # The hinge in the first node does not stretch, except with the stiffness of 1e4. Exact angle: sin(a) = 0.8 + Fy/k
        angle = second.GetSolutionStepValue(KM.ROTATION_Z)
        force = _result(model_part, element, KM.FORCE)
        arm = np.array([math.cos(angle), math.sin(angle)])
        self.assertAlmostEqual(arm[1] + force[1] / 1.0e4, 0.8, delta=1.0e-9)
        self.assertAlmostEqual(force[1] * arm[0], 50.0 * angle, delta=1.0e-6)
        self.assertAlmostEqual(force[0], 0.0, delta=1.0e-6)
        self.assertAlmostEqual(_result(model_part, element, SMA.RELATIVE_ROTATION)[2], angle, delta=1.0e-12)


class TestDiscreteElementDynamics(KratosUnittest.TestCase):
    def test_impact_on_a_gap(self):
        """A mass against a spring with a gap: it returns after pi sqrt(m / k) with the opposite velocity"""
        mass, k, gap, velocity = 2.0, 800.0, 0.1, 3.0
        omega = math.sqrt(k / mass)
        start, end = gap / velocity, gap / velocity + math.pi / omega
        model, model_part, element, node = _create_mass(_law({"type" : "gap_friction", "gap" : gap, "normal_stiffness" : k}), mass, (-velocity, 0.0, 0.0))
        strategy = _create_strategy(model_part, "newmark")
        delta_time, results = 1.0e-4, []
        while model_part.ProcessInfo[KM.TIME] < 0.25:
            self.assertTrue(_advance(model_part, strategy, delta_time))
            results.append((model_part.ProcessInfo[KM.TIME], node.GetSolutionStepValue(KM.DISPLACEMENT_X), _result(model_part, element, KM.FORCE)[0]))
        time, displacement, force = np.array(results).T
        exact = np.where(time < start, -velocity * time, np.where(time < end, -gap - velocity / omega * np.sin(omega * (time - start)), -gap + velocity * (time - end)))
        np.testing.assert_allclose(displacement, exact, atol=2.0e-4 * velocity / omega * 10.0)
        self.assertAlmostEqual(force.min() / (-velocity * math.sqrt(k * mass)), 1.0, delta=1.0e-4)
        self.assertAlmostEqual(node.GetSolutionStepValue(KM.VELOCITY_X) / velocity, 1.0, delta=2.0e-3)

    def test_rate_laws(self):
        """The tangent with respect to the velocity: convergence, and the decay of a mass with a nonlinear damper"""
        mass, c, exponent, velocity = 2.0, 5.0, 0.5, 4.0
        for method in ("newmark", "bossak", "hht", "generalized_alpha"):
            model, model_part, element, node = _create_mass(_law({"type" : "viscous", "coefficient" : c, "exponent" : exponent, "linear_velocity" : 1.0e-4}), mass, (velocity, 0.0, 0.0))
            node.SetSolutionStepValue(KM.ACCELERATION_X, 0, -c * velocity**exponent / mass)
            strategy = _create_strategy(model_part, method)
            for step in range(100):
                self.assertTrue(_advance(model_part, strategy, 0.01))
                self.assertLessEqual(model_part.ProcessInfo[KM.NL_ITERATION_NUMBER], 5)
            # dv/dt = -c v^a / m
            exact = (velocity**(1.0 - exponent) - (1.0 - exponent) * c / mass)**(1.0 / (1.0 - exponent))
            self.assertAlmostEqual(node.GetSolutionStepValue(KM.VELOCITY_X) / exact, 1.0, delta=1.0e-4)
            self.assertAlmostEqual(_result(model_part, element, KM.FORCE)[0] / (c * exact**exponent), 1.0, delta=1.0e-4)

    def test_friction_pendulum(self):
        """Without friction the period is 2 pi sqrt(R / g), for any mass. With it, the amplitude of each half cycle decreases 2 mu R"""
        gravity, radius, size = 9.81, 2.0, 0.3
        period = 2.0 * math.pi * math.sqrt(radius / gravity)
        for mass, friction in ((1.0, 0.0), (1000.0, 0.0), (1000.0, 0.02)):
            weight = mass * gravity
            stiffness = weight / 1.0e-3
            pendulum = {"type" : "friction_pendulum", "radius" : radius, "normal_stiffness" : stiffness, "tangential_stiffness" : 1.0e3 * weight / radius, "friction" : friction}
            model, model_part, element, node = _create_mass(_law(pendulum), mass, displacement=(-weight / stiffness, size, 0.0))
            node.SetSolutionStepValue(KM.ACCELERATION_Y, 0, -gravity * (size / radius - friction))
            for variable in (KM.DISPLACEMENT_X,): node.Fix(variable) # The weight
            strategy = _create_strategy(model_part, "newmark")
            delta_time, motion = period / 2000.0, [size]
            for step in range(2000):
                self.assertTrue(_advance(model_part, strategy, delta_time))
                motion.append(node.GetSolutionStepValue(KM.DISPLACEMENT_Y))
            if friction == 0.0:
                np.testing.assert_allclose(motion, size * np.cos(2.0 * math.pi * np.arange(2001) / 2000.0), atol=1.0e-4 * size)
            else:
                self.assertAlmostEqual(min(motion), -(size - 2.0 * friction * radius), delta=2.0e-3 * size)
                self.assertAlmostEqual(max(motion[1000:]), size - 4.0 * friction * radius, delta=4.0e-3 * size)

    def test_isolated_mass(self):
        """Mass on four pendulums with a motion of the ground. The reference is the integration of the rigid mass, whose friction turns with the velocity"""
        gravity, radius, mass, friction = 9.81, 1.5, 4.0, 0.05
        def ground(time): return np.array([3.0 * math.sin(7.0 * time), 2.0 * math.cos(5.0 * time)]) * min(time, 1.0)
        weight = mass * gravity
        normal, elastic = weight / 4.0 / 1.0e-3, 200.0 * weight / 4.0 / radius
        pendulum = {"type" : "friction_pendulum", "radius" : radius, "normal_stiffness" : normal, "tangential_stiffness" : elastic, "friction" : friction}
        # The four corners of a rigid block that does not turn
        variables = (KM.DISPLACEMENT, KM.VELOCITY, KM.ACCELERATION, KM.ROTATION, KM.ANGULAR_VELOCITY, KM.ANGULAR_ACCELERATION)
        model, model_part, element = _create_element("DiscreteElement3D1N", [(0.0, 0.0, 0.0)], _law(pendulum), [(SMA.DISCRETE_MASS_MATRIX, _matrix(np.diag([mass] * 3 + [1.0] * 3)))], variables)
        up, side = KM.Vector([0.0, 0.0, 1.0]), KM.Vector([1.0, 0.0, 0.0])
        for i, arm in enumerate(((1.0, 1.0, 0.0), (1.0, -1.0, 0.0), (-1.0, 1.0, 0.0), (-1.0, -1.0, 0.0))):
            corner = element if i == 0 else model_part.CreateNewElement("DiscreteElement3D1N", i + 1, [1], model_part.GetProperties()[1])
            for variable, value in ((SMA.RIGID_OFFSET_FIRST_NODE, KM.Vector(list(arm))), (KM.LOCAL_AXIS_1, up), (KM.LOCAL_AXIS_2, side)): corner.SetValue(variable, value)
        node = model_part.GetNode(1)
        for variable in (KM.ROTATION_X, KM.ROTATION_Y, KM.ROTATION_Z, KM.DISPLACEMENT_Z): node.Fix(variable)
        for step in range(2): node.SetSolutionStepValue(KM.DISPLACEMENT_Z, step, -weight / 4.0 / normal)
        # The motion of the ground is an inertial force, in axes that move with it
        condition = model_part.CreateNewCondition("PointLoadCondition3D1N", 1, [1], model_part.CreateNewProperties(2))
        strategy = _create_strategy(model_part, "newmark", 1.0e-10)
        delta_time, steps, history = 1.0e-3, 3000, []
        def load(time): condition.SetValue(SMA.POINT_LOAD, KM.Vector((-mass * ground(time)).tolist() + [0.0]))
        for step in range(steps):
            self.assertTrue(_advance(model_part, strategy, delta_time, load))
            history.append(list(node.GetSolutionStepValue(KM.DISPLACEMENT))[:2])
        # Reference: central differences, with the force of friction projected on its limit
        h, reference = 0.25 * delta_time, []
        u, v, f = np.zeros(2), np.zeros(2), np.zeros(2)
        for step in range(4 * steps):
            v = v + h * (-ground(step * h) - gravity * u / radius - f)
            u = u + h * v
            f = f + 4.0 * elastic / mass * h * v
            f = f * min(1.0, friction * gravity / max(np.linalg.norm(f), 1.0e-30))
            if step % 4 == 3: reference.append(u)
        history, reference = np.array(history), np.array(reference)
        self.assertGreater(np.abs(reference).max(), 0.05)
        np.testing.assert_allclose(history, reference, atol=2.0e-3 * np.abs(reference).max())

    def test_restart(self):
        """The element with its law in the middle of a cycle"""
        law = _law(dict(ISOLATOR), {"type" : "uniaxial", "base_law" : "TrussConstitutiveLaw", "direction" : "X", "area" : 2.0})
        model, model_part, element = _create_element("LargeRotationDiscreteElement3D2N", [(0.0, 0.0, 0.0), (0.0, 0.0, 0.0)], law)
        model_part.GetProperties()[1][KM.YOUNG_MODULUS] = 10.0
        strategy = _create_strategy(model_part, "static")
        rng = np.random.default_rng(6)
        for step in range(1, 4):
            model_part.ProcessInfo[KM.STEP] = step
            model_part.CloneTimeStep(float(step))
            _set_motion(model_part, 0.3 * rng.normal(size=12))
            strategy.FinalizeSolutionStep()
        serializer = KM.StreamSerializer()
        serializer.Save("model", model)
        loaded = KM.Model()
        serializer.Load("model", loaded)
        other = loaded.GetModelPart("connection")
        motion = 0.3 * rng.normal(size=12)
        systems = []
        for part in (model_part, other):
            part.ProcessInfo[KM.STEP] = 4
            part.CloneTimeStep(4.0)
            _set_motion(part, motion)
            systems.append(_get_system(part, part.GetElement(1)))
        for a, b in zip(*systems): np.testing.assert_allclose(a, b, atol=1.0e-12)
        self.assertGreater(np.abs(systems[0][1]).max(), 1.0)

    def test_breathing_crack(self):
        """Hinge whose stiffness depends on the direction of the rotation, in axes that turn"""
        angles = np.linspace(0.0, 360.0, 25)
        table = [[float(a), 3.0 + 0.5 * math.cos(math.radians(a))] for a in angles]
        function = lambda p: (3.0 + 0.5 * math.cos(p), -0.5 * math.sin(p))
        driver = Driver({"type" : "breathing_crack", "stiffness" : 2.0, "angular_stiffness" : table, "shaft_angle" : "0.3 * t"})
        rotation = np.array([0.7, -0.4]) * 1.0e-3
        for step in range(1, 15):
            force = driver.Advance([0.0, 0.0, 0.0, 0.0, *rotation])
            local = np.exp(-0.3j * step) * (rotation[0] + 1.0j * rotation[1])
            k, slope = function(np.angle(local))
            moment = 2.0 * (k + 0.5j * slope) * local * np.exp(0.3j * step)
            np.testing.assert_allclose(force, [0.0, 0.0, 0.0, 0.0, moment.real, moment.imag], atol=1.0e-4 * abs(moment))
            # Tangent
            tangent, increment = np.array(driver.data[2]), 1.0e-8
            for j in range(2):
                values = []
                for sign in (1.0, -1.0):
                    motion = [0.0, 0.0, 0.0, 0.0, *rotation]
                    motion[4 + j] += sign * increment
                    driver.law.CalculateMaterialResponseCauchy(driver._GetParameters(motion))
                    values.append(np.array(driver.data[1]))
                np.testing.assert_allclose(tangent[:, 4 + j], (values[0] - values[1]) / (2.0 * increment), atol=1.0e-5)

        # With the same value in all the directions it is a linear hinge
        driver = Driver({"type" : "breathing_crack", "stiffness" : 2.0, "angular_stiffness" : [[0.0, 3.0], [90.0, 3.0], [200.0, 3.0]], "shaft_angle" : "0.3 * t"})
        np.testing.assert_allclose(driver.Advance([0.0, 0.0, 0.0, 0.0, *rotation])[4:], 6.0 * rotation, rtol=1.0e-12)
        np.testing.assert_allclose(np.array(driver.data[2])[4:, 4:], 6.0 * np.eye(2), atol=1.0e-12)

        with self.assertRaisesRegex(Exception, "must be sorted"): _law({"type" : "breathing_crack", "stiffness" : 2.0, "angular_stiffness" : [[0.0, 3.0], [200.0, 3.0], [100.0, 3.0]]})
        with self.assertRaisesRegex(Exception, "are different"): _law({"type" : "breathing_crack", "stiffness" : 2.0, "angular_stiffness" : [[0.0, 3.0], [100.0, 3.0], [200.0, 3.0], [360.0, 4.0]]})

    def test_shaft_with_a_breathing_crack(self):
        """Slow rotation under the weight: the crack opens twice in each turn for the stiffness, so the rotation of the hinge has the double of the frequency"""
        rows = []
        for amplitude in (0.0, 0.3):
            table = [[float(a), 1.0 + amplitude * math.cos(2.0 * math.radians(a))] for a in np.linspace(0.0, 360.0, 37)]
            law = _law({"type" : "linear", "stiffness" : [1.0, 1.0, 1.0, 1.0, 0.0, 0.0]}, {"type" : "breathing_crack", "stiffness" : 100.0, "angular_stiffness" : table, "shaft_angle" : "2.0 * 3.141592653589793 * t"})
            model, model_part, element = _create_element("DiscreteElement3D1N", [(0.0, 0.0, 0.0)], law)
            condition = model_part.CreateNewCondition("PointMomentCondition3D1N", 1, [1], model_part.GetProperties(1))
            condition.SetValue(SMA.POINT_MOMENT, KM.Array3([0.0, 1.0, 0.0]))
            strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.DisplacementCriteria(1.0e-10, 1.0e-16), KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver()), 30, False, False, False)
            strategy.SetEchoLevel(0)
            strategy.Initialize()
            values = []
            for step in range(1, 33):
                model_part.CloneTimeStep(step / 32.0)
                model_part.ProcessInfo[KM.DELTA_TIME] = 1.0 / 32.0
                strategy.InitializeSolutionStep()
                strategy.Predict()
                self.assertTrue(strategy.SolveSolutionStep())
                strategy.FinalizeSolutionStep()
                values.append(model_part.GetNode(1).GetSolutionStepValue(KM.ROTATION_Y))
            rows.append(np.abs(np.fft.rfft(values)) / 32.0)
        self.assertAlmostEqual(rows[0][0], 0.01, 10)
        self.assertLess(rows[0][1:].max(), 1.0e-12)
        self.assertLess(rows[1][1], 1.0e-9) # The table is the same after half a turn
        self.assertGreater(rows[1][2], 0.1 * rows[1][0])


if __name__ == "__main__":
    KratosUnittest.main()
