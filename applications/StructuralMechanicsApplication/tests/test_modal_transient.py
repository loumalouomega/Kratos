import math
import os

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as kratos_utils
from KratosMultiphysics.StructuralMechanicsApplication.modal_basis import ModalBasis
from KratosMultiphysics.StructuralMechanicsApplication.modal_transient_analysis import ModalTransientAnalysis
from KratosMultiphysics.StructuralMechanicsApplication.modal_transient_process import ModalTransientProcess

from test_modal_basis import _create_beam, _solve_eigenvalue_problem, _save_modes

GRAVITY = 9.81


def _solve(mass, stiffness, damping, times, settings="{}", loads=(), connections=(), initial=None):
    """Modes without a structure. The connections are pairs of the modes of their first axes, and their settings"""
    size = len(mass)
    analysis = SMA.ModalTransientAnalysis(KM.Vector(mass), KM.Vector(stiffness), KM.Vector(damping))
    for force, load_times, values in loads: analysis.AddLoad(KM.Vector(force), KM.Vector(load_times), KM.Vector(values))
    for modes, connection in connections:
        matrix = np.zeros((3, size))
        matrix[:len(modes)] = modes
        analysis.AddConnection(KM.Matrix(matrix), KM.Parameters(connection))
    if initial is not None: analysis.SetInitialConditions(KM.Vector(initial[0]), KM.Vector(initial[1]))
    analysis.Solve(KM.Vector(times), KM.Parameters(settings))
    return analysis


def _create_chain(model, number=3, stiffness=1.0, mass=1.0):
    """Masses in line, joined by springs, with the first one joined to the support. All the modes are saved"""
    model_part = model.CreateModelPart("chain")
    for variable in (KM.DISPLACEMENT, KM.VELOCITY, KM.ACCELERATION, KM.REACTION, KM.VOLUME_ACCELERATION, SMA.POINT_LOAD): model_part.AddNodalSolutionStepVariable(variable)
    model_part.ProcessInfo[KM.DOMAIN_SIZE] = 3
    model_part.SetBufferSize(3)
    properties, spring_properties = model_part.CreateNewProperties(1), model_part.CreateNewProperties(2)
    for i in range(number + 1): model_part.CreateNewNode(i + 1, float(i), 0.0, 0.0)
    for axis in "XYZ": KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + axis), KM.KratosGlobals.GetVariable("REACTION_" + axis), model_part)
    for name, value in ((KM.YOUNG_MODULUS, stiffness), (SMA.CROSS_AREA, 1.0), (KM.DENSITY, 0.0), (SMA.TRUSS_PRESTRESS_PK2, 0.0), (KM.CONSTITUTIVE_LAW, SMA.TrussConstitutiveLaw())): properties[name] = value
    for i in range(number): model_part.CreateNewElement("TrussLinearElement3D2N", i + 1, [i + 1, i + 2], properties)
    for i in range(number):
        element = model_part.CreateNewElement("NodalConcentratedElement3D1N", number + i + 1, [i + 2], spring_properties)
        element.SetValue(KM.NODAL_MASS, mass)
    for node in model_part.Nodes:
        for variable in (KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z): node.Fix(variable)
    model_part.GetNode(1).Fix(KM.DISPLACEMENT_X)
    for entity in model_part.Elements: entity.Initialize(model_part.ProcessInfo)
    matrix = stiffness * (2.0 * np.eye(number) - np.eye(number, k=1) - np.eye(number, k=-1))
    matrix[-1, -1] = stiffness
    eigenvalues, vectors = np.linalg.eigh(matrix / mass)
    utility = SMA.ModalBasisUtility(model_part)
    ids, names = utility.GetDofNodeIds(), utility.GetDofVariableNames()
    modes = np.zeros((number, len(ids)))
    for i, (node, name) in enumerate(zip(ids, names)):
        if node > 1 and name == "DISPLACEMENT_X": modes[:, i] = vectors[node - 2]
    _save_modes(model_part, eigenvalues, modes, ids, names)
    return model_part


def _select_modes(basis, number):
    """The same basis with fewer modes"""
    result = ModalBasis.__new__(ModalBasis)
    result._Initialize(basis.utility, basis.eigenvalues[:number], basis.modes[:number], basis.center)
    result.model_part = basis.model_part
    return result


class TestModalTransient(KratosUnittest.TestCase):

    def test_linear_response(self):
        """The exact integrator with any step, for all the types of damping and a mode without stiffness"""
        m, k, w = 2.0, 50.0, 5.0
        period = 2.0 * math.pi / w
        # Twice the static value
        analysis = _solve([m], [k], [0.0], [0.0, 0.25 * period, 0.5 * period, 10.5 * period], '{"integrator" : "exact"}', [([3.0], [0.0], [1.0])])
        np.testing.assert_allclose(np.array(analysis.GetDisplacements())[:, 0], 3.0 / k * np.array([0.0, 1.0, 2.0, 2.0]), atol=1.0e-12)
        np.testing.assert_allclose(np.array(analysis.GetAccelerations())[:, 0], 3.0 / m * np.array([1.0, 0.0, -1.0, -1.0]), atol=1.0e-10)
        # Ramp p = t
        times = np.array([0.0, 0.13, 0.4, 1.7, 9.0])
        for ratio in (0.0, 0.05, 1.0, 3.0):
            c, decay = 2.0 * ratio * w * m, ratio * w
            frequency = np.sqrt(complex(w**2 * (1.0 - ratio**2)))
            if ratio == 1.0: frequency = 1.0e-4 + 0.0j
            a, b = -c / k**2, 1.0 / k # Particular solution: a + b t
            expected = (a + b * times + np.exp(-decay * times) * (-a * np.cos(frequency * times) - (b + decay * a) / frequency * np.sin(frequency * times))).real
            expected = np.append(expected, 0.0)[:5]
            analysis = _solve([m], [k], [c], times, '{"integrator" : "exact"}', [([1.0], [0.0, 20.0], [0.0, 20.0])])
            np.testing.assert_allclose(np.array(analysis.GetDisplacements())[:, 0], expected, atol=1.0e-9)
        analysis = _solve([m], [0.0], [0.0], times, '{"integrator" : "exact"}', [([1.0], [0.0, 20.0], [0.0, 20.0])], initial=([0.3], [0.2]))
        np.testing.assert_allclose(np.array(analysis.GetDisplacements())[:, 0], 0.3 + 0.2 * times + times**3 / 6.0 / m, rtol=1.0e-12)

        # The other integrators
        load = [([1.0], np.linspace(0.0, 2.0, 21), np.random.default_rng(1).normal(size=21))]
        times = np.linspace(0.0, 2.0, 11)
        exact = np.array(_solve([m], [k], [1.0], times, '{"integrator" : "exact"}', load).GetDisplacements())
        runge_kutta = np.array(_solve([m], [k], [1.0], times, '{"relative_tolerance" : 1.0e-9}', load).GetDisplacements())
        np.testing.assert_allclose(runge_kutta, exact, atol=1.0e-8 * np.abs(exact).max())
        errors = [np.abs(np.array(_solve([m], [k], [1.0], times, '{"integrator" : "implicit", "time_step" : %g}' % step, load).GetDisplacements()) - exact).max() for step in (0.01, 0.005)]
        self.assertAlmostEqual(errors[0] / errors[1], 4.0, delta=0.2)

    def test_base_acceleration(self):
        """The same response as the implicit dynamic analysis with all the modes and the damping of Rayleigh"""
        model = KM.Model()
        model_part = _create_chain(model, 3, 100.0, 2.0)
        alpha, beta, steps, delta_time = 0.1, 0.004, 400, 0.01
        record_times = np.linspace(0.0, 4.0, 41)
        record = np.sin(3.0 * record_times) + 0.5 * np.cos(11.0 * record_times)
        analysis = ModalTransientAnalysis(ModalBasis(model_part), {"alpha" : alpha, "beta" : beta})
        analysis.AddBaseAcceleration("X", record_times, record)
        times = np.linspace(0.0, steps * delta_time, steps + 1)
        analysis.Solve(times)

        for properties in model_part.Properties: properties[SMA.RAYLEIGH_ALPHA], properties[SMA.RAYLEIGH_BETA] = alpha, beta
        # The concentrated elements do not have the damping of the properties
        for i in range(3): model_part.CreateNewCondition("PointLoadCondition3D1N", i + 1, [i + 2], model_part.GetProperties(1))
        for element in model_part.Elements:
            if element.Id > 3: element.SetValue(SMA.NODAL_DAMPING_RATIO, [alpha * 2.0] * 3)
        scheme = KM.ResidualBasedBossakDisplacementScheme(0.0)
        strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, scheme, KM.ResidualCriteria(1.0e-9, 1.0e-10), KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver()), 10, True, False, False)
        strategy.Initialize()
        # The acceleration in the start, without forces
        for node in model_part.Nodes:
            if node.Id > 1: node.SetSolutionStepValue(KM.ACCELERATION_X, -record[0])
        history = [0.0]
        for time in times[1:]:
            model_part.CloneTimeStep(float(time))
            for condition in model_part.Conditions: condition.SetValue(SMA.POINT_LOAD, [-2.0 * float(np.interp(time, record_times, record)), 0.0, 0.0])
            strategy.InitializeSolutionStep()
            strategy.Predict()
            strategy.SolveSolutionStep()
            strategy.FinalizeSolutionStep()
            history.append(model_part.GetNode(4).GetSolutionStepValue(KM.DISPLACEMENT_X))
        computed = analysis.GetHistory(4, KM.DISPLACEMENT_X)
        np.testing.assert_allclose(computed, history, atol=3.0e-3 * np.abs(computed).max())

    def test_bouncing_mass(self):
        """A mass that falls on a spring: flights of a parabola and contacts with half a period, more or less, of a vibration"""
        m, k, height = 1.0, 1.0e5, 0.1
        w, speed = math.sqrt(k / m), math.sqrt(2.0 * GRAVITY * height)
        fall = speed / GRAVITY
        # x = g/w2 (1 - cos wt) + v/w sin wt = 0 after the contact
        contact = 2.0 * (math.pi - math.atan2(speed * w, GRAVITY)) / w
        largest = m * GRAVITY + math.sqrt((m * GRAVITY)**2 + k * m * speed**2)
        period = 2.0 * fall + contact
        shock = '{"type" : "shock", "normal_stiffness" : %g, "gap" : %g, "rest_time" : %g}' % (k, height, 0.0)
        load = [([m * GRAVITY], [0.0], [1.0])]
        times = np.linspace(0.0, 4.0 * period, 9)
        errors, energies = [], []
        for tolerance in (1.0e-5, 1.0e-7, 1.0e-9):
            analysis = _solve([m], [0.0], [0.0], times, '{"relative_tolerance" : %g}' % tolerance, load, [([[1.0]], shock)])
            x, v = np.array(analysis.GetDisplacements())[:, 0], np.array(analysis.GetVelocities())[:, 0]
            energy = 0.5 * m * v**2 - m * GRAVITY * x + 0.5 * k * np.maximum(x - height, 0.0)**2
            energies.append(np.abs(energy).max() / (m * GRAVITY * height))
            errors.append(np.abs(x[::2]).max() / height)
        self.assertLess(energies[0], 1.0e-3)
        self.assertLess(energies[1], 0.05 * energies[0])
        self.assertLess(energies[2], 0.05 * energies[1])
        self.assertLess(errors[2], 1.0e-6)
        events = np.array(analysis.GetConnectionEvents(0))
        self.assertEqual(len(events), 4)
        np.testing.assert_allclose(events[:, 2], m * GRAVITY * period, rtol=1.0e-6)
        np.testing.assert_allclose(events[:, 3], largest, rtol=1.0e-2)
        np.testing.assert_allclose(events[:, 0], fall + period * np.arange(4), atol=0.1 * contact)
        np.testing.assert_allclose(events[:, 1], contact, atol=0.2 * contact)

        # With a longer rest time than the flights, all are the same contact
        analysis = _solve([m], [0.0], [0.0], times, "{}", load, [([[1.0]], shock.replace('"rest_time" : 0', '"rest_time" : 1.0'))])
        events = np.array(analysis.GetConnectionEvents(0))
        self.assertEqual(len(events), 1)
        self.assertAlmostEqual(events[0, 2] / (4.0 * m * GRAVITY * period), 1.0, 4)

        # The implicit integrator, of second order
        errors = [abs(np.array(_solve([m], [0.0], [0.0], times[:3], '{"integrator" : "implicit", "time_step" : %g}' % (contact / n), load, [([[1.0]], shock)]).GetDisplacements())[2, 0]) for n in (50, 100, 200)]
        self.assertLess(errors[2], 0.35 * errors[1])

        # With damping, the mass stops on the spring. The explicit steps are limited by the stability with a very stiff spring, and the implicit ones are not
        stop = '{"type" : "shock", "normal_stiffness" : 1.0e12, "normal_damping" : 1.0e6, "gap" : 0.1}'
        analysis = _solve([m], [0.0], [0.0], [0.0, 1.0], '{"integrator" : "implicit", "time_step" : 1.0e-3}', load, [([[1.0]], stop)])
        self.assertAlmostEqual(np.array(analysis.GetDisplacements())[1, 0], height + m * GRAVITY / 1.0e12, 12)
        self.assertAlmostEqual(np.array(analysis.GetConnectionForces(0))[1, 0], -m * GRAVITY, 4)

    def test_circular_gap(self):
        """A mass inside of a hole. The force has the direction of the radius, and without friction it keeps the angular momentum"""
        shock = '{"type" : "shock", "shape" : "circle", "normal_stiffness" : 1.0e4, "gap" : 0.5}'
        times = np.linspace(0.0, 5.0, 101)
        analysis = _solve([2.0, 2.0], [0.0, 0.0], [0.0, 0.0], times, '{"relative_tolerance" : 1.0e-9}', [], [(np.eye(2), shock)], ([0.3, 0.0], [0.7, 1.1]))
        x, v, f = np.array(analysis.GetDisplacements()), np.array(analysis.GetVelocities()), np.array(analysis.GetConnectionForces(0))
        np.testing.assert_allclose(x[:, 0] * v[:, 1] - x[:, 1] * v[:, 0], 0.33, rtol=1.0e-6)
        radius = np.hypot(*x.T)
        np.testing.assert_allclose(f[:, :2], -1.0e4 * np.maximum(radius - 0.5, 0.0)[:, None] * x / radius[:, None], atol=1.0e-6)
        self.assertGreater(len(np.array(analysis.GetConnectionEvents(0))), 3)

    def test_friction(self):
        """Sliding until the stop, and stick-slip of a mass on a belt"""
        m, mu, speed, kt = 2.0, 0.3, 1.5, 1.0e6
        weight = ([m * GRAVITY, 0.0], [0.0], [1.0])
        kn = 1.0e6
        law = '{"type" : "shock", "normal_stiffness" : %g, "tangential_stiffness" : %g, "static_friction" : %g, "dynamic_friction" : %g, "normal_damping" : %g, "tangential_damping" : %g, "surface_velocity" : [0.0, %g, 0.0]}'
        # The first mode is the vertical one, which starts in equilibrium
        initial = ([m * GRAVITY / kn, 0.0], [0.0, speed])
        for settings in ('{}', '{"integrator" : "implicit", "time_step" : 5.0e-4}'):
            analysis = _solve([m, m], [0.0, 0.0], [0.0, 0.0], [0.0, 0.1, 1.0], settings, [weight], [(np.eye(2), law % (kn, kt, mu, mu, 0.0, 1000.0, 0.0))], initial)
            distance = speed**2 / (2.0 * mu * GRAVITY)
            x = np.array(analysis.GetDisplacements())[:, 1]
            self.assertAlmostEqual(x[1] / (speed * 0.1 - 0.5 * mu * GRAVITY * 0.01), 1.0, delta=1.0e-4)
            self.assertAlmostEqual(x[2] / distance, 1.0, delta=1.0e-4)
            # The wear is proportional to the work of the friction, which is the kinetic energy
            self.assertAlmostEqual(np.array(analysis.GetConnectionIntegrals(0))[2, 1] / (0.5 * m * speed**2), 1.0, delta=1.0e-3)
            self.assertAlmostEqual(np.array(analysis.GetConnectionEvents(0))[0, 2] / (m * GRAVITY), 1.0, delta=1.0e-4)

        # Belt with the speed V and a spring k: in the slip, x oscillates around mu_d N / k from mu_s N / k with the velocity V
        k, mu_s, mu_d, belt = 200.0, 0.5, 0.3, 0.2
        w, normal = math.sqrt(k / m), m * GRAVITY
        amplitude = math.hypot((mu_s - mu_d) * normal / k, belt / w)
        times = np.linspace(0.0, 10.0, 4001)
        analysis = _solve([m, m], [0.0, k], [0.0, 0.0], times, '{"relative_tolerance" : 1.0e-7}', [weight], [(np.eye(2), law % (kn, kt, mu_s, mu_d, 0.0, 2.0 * math.sqrt(kt * m), belt))], (initial[0], [0.0, belt]))
        x = np.array(analysis.GetDisplacements())[2000:, 1]
        self.assertAlmostEqual(x.max() / (mu_d * normal / k + amplitude), 1.0, delta=5.0e-3)
        self.assertAlmostEqual(x.min() / (mu_d * normal / k - amplitude), 1.0, delta=5.0e-3)
        # The mass has the velocity of the belt between the slips
        v = np.array(analysis.GetVelocities())[2000:, 1]
        self.assertGreater(np.mean(np.abs(v - belt) < 1.0e-3 * belt), 0.2)

    def test_dampers(self):
        """Nonlinear damper with the decay of its differential equation, and the harmonic response of the Zener model"""
        # m v' = -C |v|^a: v^(1-a) = v0^(1-a) - (1-a) C t / m
        for a in (0.5, 1.0, 1.8):
            c, m, speed, time = 0.4, 2.0, 3.0, 1.5
            analysis = _solve([m], [0.0], [0.0], [0.0, time], '{"relative_tolerance" : 1.0e-9}', [], [([[1.0]], '{"type" : "damper", "coefficient" : %g, "exponent" : %g}' % (c, a))], ([0.0], [speed]))
            expected = speed * math.exp(-c * time / m) if a == 1.0 else (speed**(1.0 - a) - (1.0 - a) * c * time / m)**(1.0 / (1.0 - a))
            self.assertAlmostEqual(np.array(analysis.GetVelocities())[1, 0], expected, 7)
            self.assertAlmostEqual(np.array(analysis.GetConnectionIntegrals(0))[1, 1], 0.5 * m * (speed**2 - expected**2), 6)

        m, k1, k2, c, w = 1.0, 40.0, 60.0, 5.0, 8.0
        times = np.linspace(0.0, 30.0, 30001)
        for settings in ('{"relative_tolerance" : 1.0e-7}', '{"integrator" : "implicit", "time_step" : 1.0e-3}'):
            analysis = _solve([m], [0.0], [0.0], times, settings, [([1.0], times, np.cos(w * times))], [([[1.0]], '{"type" : "zener", "stiffness" : %g, "series_stiffness" : %g, "damping" : %g}' % (k1, k2, c))])
            stiffness = k1 + 1j * w * c * k2 / (k2 + 1j * w * c)
            expected = np.exp(1j * w * times) / (stiffness - m * w**2)
            np.testing.assert_allclose(np.array(analysis.GetDisplacements())[-2000:, 0], expected.real[-2000:], atol=1.0e-4 * np.abs(expected[0]))

    def test_static_modes(self):
        """The chain with its first mode and the static mode of the last mass, and the force of a shock in this mass"""
        model = KM.Model()
        basis = ModalBasis(_create_chain(model))
        np.testing.assert_allclose(basis.eigenvalues, [0.19806, 1.55496, 3.24698], rtol=2.0e-5)
        reduced = ModalTransientAnalysis(_select_modes(basis, 1))
        reduced.AddStaticModes([(4, [1.0, 0.0, 0.0])])
        np.testing.assert_allclose(reduced.basis.eigenvalues, [0.19806, 1.6667], rtol=2.0e-4)
        # A vector that is already in the basis does not change it
        self.assertEqual(reduced.basis.AddStaticModes(reduced.basis.modes).number_of_modes, 2)

        # Slow load against a stop: it must have the static force
        forces = {}
        for name, number, is_enriched in (("all", 3, False), ("one", 1, False), ("static", 1, True)):
            analysis = ModalTransientAnalysis(_select_modes(basis, number), 0.05)
            if is_enriched: analysis.AddStaticModes([4, 3])
            analysis.AddNodalLoad(3, [1.0, 0.0, 0.0], [0.0, 400.0], [0.0, 1.0])
            analysis.AddConnection("stop", 4, [1.0, 0.0, 0.0], KM.Parameters('{"type" : "shock", "gap" : 0.5, "normal_stiffness" : 1000.0, "normal_damping" : 10.0}'))
            analysis.Solve(np.linspace(0.0, 400.0, 11))
            forces[name] = -analysis.GetConnectionForces("stop")[-1, 0]
        # The displacement of the last mass without the stop is F L2 = 2, and its flexibility is 3
        expected = (2.0 - 0.5) / (3.0 + 1.0e-3)
        self.assertAlmostEqual(forces["all"] / expected, 1.0, delta=5.0e-3)
        self.assertAlmostEqual(forces["static"] / expected, 1.0, delta=5.0e-3)
        self.assertGreater(abs(forces["one"] / expected - 1.0), 0.02)
        with self.assertRaisesRegex(Exception, "cannot be added after"): analysis.AddStaticModes([4])

    def test_process(self):
        """A beam that hits a stop, with the JSON settings, compared with the implicit integrator"""
        model = KM.Model()
        model_part = _create_beam(model, 10)
        _solve_eigenvalue_problem(model_part, 12)
        folder = "modal_transient_results"
        self.addCleanup(kratos_utils.DeleteDirectoryIfExisting, folder)
        histories = []
        for integrator in ('{"relative_tolerance" : 1.0e-7}', '{"integrator" : "implicit", "time_step" : 5.0e-5}'):
            settings = KM.Parameters("""{
                "model_part_name"     : "%s",
                "damping_ratios"      : [0.02],
                "end_time"            : 0.5,
                "time_step"           : 0.005,
                "integrator_settings" : %s,
                "base_accelerations"  : [{"direction" : "Y", "table" : [[0.0, 0.0], [0.05, 5.0], [0.15, -5.0], [0.2, 0.0]]}],
                "connections"         : [{"name" : "stop", "node_ids" : [11], "axis" : [0.0, 1.0, 0.0], "second_axis" : [0.0, 0.0, 1.0], "law" : {"type" : "shock", "gap" : 0.003, "normal_stiffness" : 1.0e6, "normal_damping" : 500.0,
                                          "static_friction" : 0.2, "tangential_stiffness" : 1.0e6, "tangential_damping" : "critical"}},
                                         {"name" : "damper", "node_ids" : [1, 6], "axis" : [0.0, 1.0, 0.0], "law" : {"type" : "damper", "coefficient" : 100.0, "exponent" : 0.5, "linear_velocity" : 1.0e-3}}],
                "output_nodes"        : [11],
                "output_folder"       : "%s"
            }""" % (model_part.Name, integrator, folder))
            process = ModalTransientProcess(model, settings)
            process.ExecuteFinalizeSolutionStep()
            histories.append(process.analysis.GetHistory(11, KM.DISPLACEMENT_Y))
            self.assertGreater(len(process.analysis.GetEvents("stop")), 1)
            self.assertAlmostEqual(model_part.GetNode(11).GetValue(KM.DISPLACEMENT_Y), np.abs(histories[-1]).max(), 12)
            data = np.genfromtxt(os.path.join(folder, "node_11.csv"), delimiter=",", names=True)
            np.testing.assert_allclose(data["UY"], histories[-1])
            self.assertTrue(os.path.isfile(os.path.join(folder, "stop_events.csv")))
            forces = np.genfromtxt(os.path.join(folder, "stop.csv"), delimiter=",", names=True)
            self.assertGreater(forces["Impulse"][-1], 0.0)
        np.testing.assert_allclose(histories[0], histories[1], atol=0.02 * np.abs(histories[0]).max())
        process.analysis.SetSolution(50)
        self.assertAlmostEqual(model_part.GetNode(11).GetSolutionStepValue(KM.DISPLACEMENT_Y), histories[1][50], 12)

    def test_wrong_settings(self):
        for settings, message in (('{"type" : "other"}', "Unknown type of connection"), ('{"type" : "shock"}', "normal_stiffness"), ('{"type" : "shock", "normal_stiffness" : 1.0, "static_friction" : 0.1}', "tangential_stiffness"),
                                  ('{"type" : "shock", "normal_stiffness" : 1.0, "shape" : "cone"}', "shape"), ('{"type" : "damper", "coefficient" : -1.0}', "positive")):
            with self.assertRaisesRegex(Exception, message): _solve([1.0], [1.0], [0.0], [0.0, 1.0], "{}", [], [([[1.0]], settings)])
        with self.assertRaisesRegex(Exception, "cannot have connections"): _solve([1.0], [1.0], [0.0], [0.0, 1.0], '{"integrator" : "exact"}', [], [([[1.0]], '{"type" : "damper", "coefficient" : 1.0}')])
        with self.assertRaisesRegex(Exception, "needs \"time_step\""): _solve([1.0], [1.0], [0.0], [0.0, 1.0], '{"integrator" : "implicit"}')


if __name__ == '__main__':
    KratosUnittest.main()
