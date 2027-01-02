import json
import math
import os

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as kratos_utils
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.modal_basis import ModalBasis
from KratosMultiphysics.StructuralMechanicsApplication.modal_damping import SetModalDamping
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

from test_modal_basis import _create_beam, _solve_eigenvalue_problem


def _create_chain(stiffnesses, masses, is_fixed=True, with_constraint=False):
    """Trusses of unit area and length along X, with the masses in all the nodes but the first one if it is fixed. The constraint joins the last mass to another node with half of it"""
    model = KM.Model()
    model_part = model.CreateModelPart("chain")
    for variable in (KM.DISPLACEMENT, KM.VELOCITY, KM.ACCELERATION, KM.REACTION, KM.VOLUME_ACCELERATION): model_part.AddNodalSolutionStepVariable(variable)
    model_part.SetBufferSize(3)
    model_part.ProcessInfo[KM.DOMAIN_SIZE] = 3
    masses = [float(x) for x in masses]
    number = len(stiffnesses) + 1
    for i in range(number): model_part.CreateNewNode(i + 1, float(i), 0.0, 0.0)
    if with_constraint:
        masses[-1] *= 0.5
        masses.append(masses[-1])
        model_part.CreateNewNode(number + 1, float(number - 1), 0.0, 0.0)
    for name in "XYZ": KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + name), KM.KratosGlobals.GetVariable("REACTION_" + name), model_part)
    for node in model_part.Nodes:
        node.Fix(KM.DISPLACEMENT_Y)
        node.Fix(KM.DISPLACEMENT_Z)
    if is_fixed: model_part.GetNode(1).Fix(KM.DISPLACEMENT_X)
    for i, stiffness in enumerate(stiffnesses):
        properties = model_part.CreateNewProperties(i + 1)
        for variable, value in ((KM.YOUNG_MODULUS, stiffness), (SMA.CROSS_AREA, 1.0), (KM.DENSITY, 0.0), (SMA.TRUSS_PRESTRESS_PK2, 0.0), (KM.CONSTITUTIVE_LAW, SMA.TrussConstitutiveLaw())): properties.SetValue(variable, value)
        model_part.CreateNewElement("TrussLinearElement3D2N", i + 1, [i + 1, i + 2], properties)
    others = model_part.CreateNewProperties(number + 1)
    for i, mass in enumerate(masses): model_part.CreateNewElement("NodalConcentratedElement3D1N", number + i + 1, [i + 1 + int(is_fixed)], others).SetValue(KM.NODAL_MASS, mass)
    if with_constraint: model_part.CreateNewMasterSlaveConstraint("LinearMasterSlaveConstraint", 1, model_part.GetNode(number), KM.DISPLACEMENT_X, model_part.GetNode(number + 1), KM.DISPLACEMENT_X, 1.0, 0.0)
    for element in model_part.Elements: element.Initialize(model_part.ProcessInfo)
    return model, model_part


def _create_strategy(model_part, method, spectral_radius=0.8, builder=None, linear=True):
    settings = KM.Parameters("{}")
    settings.AddString("method", method)
    settings.AddDouble("spectral_radius", spectral_radius)
    scheme = SMA.StructuralDynamicsScheme(settings)
    if builder is None: builder = KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver())
    if linear:
        strategy = KM.ResidualBasedLinearStrategy(model_part, scheme, builder, True, False, False, False)
    else:
        criterion = KM.DisplacementCriteria(1.0e-11, 1.0e-13)
        strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, scheme, criterion, builder, 20, True, False, False)
    strategy.SetEchoLevel(0)
    strategy.Initialize()
    strategy.Check()
    return strategy, scheme


def _set_state(model_part, states):
    """(u, v, a) of some nodes"""
    for node_id, state in states.items():
        for variable, value in zip((KM.DISPLACEMENT_X, KM.VELOCITY_X, KM.ACCELERATION_X), state):
            for step in range(3): model_part.GetNode(node_id).SetSolutionStepValue(variable, step, value)


def _advance(model_part, strategy, delta_time, function=None):
    model_part.ProcessInfo[KM.STEP] += 1
    model_part.CloneTimeStep(model_part.ProcessInfo[KM.TIME] + delta_time)
    if function is not None: function(model_part.ProcessInfo[KM.TIME])
    strategy.InitializeSolutionStep()
    strategy.Predict()
    strategy.SolveSolutionStep()
    strategy.FinalizeSolutionStep()


def _advance_method(model_part, strategy, method, delta_time, function=None):
    """A complete step"""
    fractions = [1.0]
    if method == "tr_bdf2":
        c = SMA.StructuralDynamicsScheme.GetFractionOfFirstStage()
        fractions = [c, 1.0 - c]
    for fraction in fractions: _advance(model_part, strategy, fraction * delta_time, function)


def _get_state(node):
    return np.array([node.GetSolutionStepValue(variable) for variable in (KM.DISPLACEMENT_X, KM.VELOCITY_X, KM.ACCELERATION_X)])


def _get_amplification_matrix(method, spectral_radius, delta_time, frequency, damping_ratio=0.0):
    """Of (u, v, a), with one step from each unit state"""
    columns = []
    for i in range(3):
        model, model_part = _create_chain([frequency**2], [1.0])
        model_part.ProcessInfo[SMA.RAYLEIGH_ALPHA] = 2.0 * damping_ratio * frequency
        _set_state(model_part, {2 : np.eye(3)[i]})
        strategy, _ = _create_strategy(model_part, method, spectral_radius)
        _advance_method(model_part, strategy, method, delta_time)
        columns.append(_get_state(model_part.GetNode(2)))
    return np.array(columns).T


def _get_coefficients(method, r):
    am, af = {"generalized_alpha" : ((2.0 * r - 1.0) / (r + 1.0), r / (r + 1.0)), "hht" : (0.0, (1.0 - r) / (1.0 + r)), "bossak" : ((r - 1.0) / (r + 1.0), 0.0), "newmark" : (0.0, 0.0)}[method]
    return am, af, 0.25 * (1.0 - am + af)**2, 0.5 - am + af


class TestStructuralDynamicsScheme(KratosUnittest.TestCase):
    def test_coefficients(self):
        for method in ("generalized_alpha", "hht", "bossak", "newmark"):
            scheme = SMA.StructuralDynamicsScheme(KM.Parameters("""{"method" : "%s", "spectral_radius" : 0.8}""" % method))
            np.testing.assert_allclose(scheme.GetCoefficients(), _get_coefficients(method, 0.8), atol=1.0e-15)
        scheme = SMA.StructuralDynamicsScheme(KM.Parameters("""{}"""))
        np.testing.assert_allclose(scheme.GetCoefficients(), [0.3333, 0.4444, 0.3086, 0.6111], atol=5.0e-5)
        for settings, message in (("""{"method" : "wilson"}""", "Unknown method"), ("""{"spectral_radius" : 1.2}""", "must be between 0 and 1"), ("""{"method" : "hht", "spectral_radius" : 0.2}""", "between 0.5 and 1")):
            with self.assertRaisesRegex(Exception, message): SMA.StructuralDynamicsScheme(KM.Parameters(settings))

    def test_amplification(self):
        """Damping and period error for each step size. The expected matrix is of the equations of the method for one oscillator"""
        for method, r in (("generalized_alpha", 0.8), ("generalized_alpha", 0.0), ("generalized_alpha", 1.0), ("hht", 0.8), ("bossak", 0.6), ("newmark", 1.0)):
            am, af, beta, gamma = _get_coefficients(method, r)
            for omega_h, damping in ((0.1, 0.0), (1.0, 0.05), (10.0, 0.0), (1.0e5, 0.0)):
                # h = 1
                left = np.array([[1.0, 0.0, -beta], [0.0, 1.0, -gamma], [(1.0 - af) * omega_h**2, 2.0 * damping * omega_h * (1.0 - af), 1.0 - am]])
                right = np.array([[1.0, 1.0, 0.5 - beta], [0.0, 1.0, 1.0 - gamma], [-af * omega_h**2, -2.0 * damping * omega_h * af, -am]])
                if af > 0.0:
                    # In the first step the old forces are the ones of the equilibrium with the initial acceleration
                    right[2] = [0.0, 0.0, af - am]
                expected = np.linalg.solve(left, right)
                computed = _get_amplification_matrix(method, r, 1.0, omega_h, damping)
                self.assertLess((np.abs(computed - expected) / np.abs(expected).max(axis=1)[:, None]).max(), 1.0e-6)
        # The limit for large steps, from the steps after the first one
        for method, r in (("generalized_alpha", 0.8), ("generalized_alpha", 0.3), ("hht", 0.7), ("bossak", 0.5), ("tr_bdf2", 0.0)):
            model, model_part = _create_chain([1.0e10], [1.0])
            _set_state(model_part, {2 : [1.0, 0.0, -1.0e10]})
            strategy, _ = _create_strategy(model_part, method, r)
            norms = []
            for _ in range(60 if r > 0.0 else 3):
                _advance_method(model_part, strategy, method, 1.0)
                norms.append(abs(model_part.GetNode(2).GetSolutionStepValue(KM.ACCELERATION_X)))
            if r == 0.0: self.assertLess(norms[-1], 1.0e-8 * 1.0e10)
            else: self.assertAlmostEqual((norms[-1] / norms[-21])**(1.0 / 20.0), r, delta=0.03)

    def test_damping_and_period_error(self):
        """Free vibration: the measured values are the ones of the eigenvalues of the recurrence, and for a small step they are of third and second order"""
        for method, r in (("generalized_alpha", 0.8), ("hht", 0.8), ("tr_bdf2", 0.0), ("newmark", 1.0)):
            h = 0.3
            model, model_part = _create_chain([1.0], [1.0])
            _set_state(model_part, {2 : [1.0, 0.0, -1.0]})
            strategy, _ = _create_strategy(model_part, method, r)
            values = [1.0]
            for _ in range(60):
                _advance_method(model_part, strategy, method, h)
                values.append(model_part.GetNode(2).GetSolutionStepValue(KM.DISPLACEMENT_X))
            values = np.array(values[30:])
            # u_n+1 = s u_n - p u_n-1, where p is the square of the spectral radius
            s, p = np.linalg.lstsq(np.array([values[1:-1], -values[:-2]]).T, values[2:], rcond=None)[0]
            radius, angle = math.sqrt(p), math.acos(0.5 * s / math.sqrt(p))
            if method == "tr_bdf2":
                c, z = 2.0 - math.sqrt(2.0), 1.0j * h
                middle = (1.0 + 0.5 * c * z) / (1.0 - 0.5 * c * z)
                expected = (middle / (c * (2.0 - c)) - (1.0 - c)**2 / (c * (2.0 - c))) / (1.0 - (1.0 - c) / (2.0 - c) * z)
            else:
                am, af, beta, gamma = _get_coefficients(method, r)
                left = np.array([[1.0, 0.0, -beta], [0.0, 1.0, -gamma], [(1.0 - af) * h**2, 0.0, 1.0 - am]])
                right = np.array([[1.0, 1.0, 0.5 - beta], [0.0, 1.0, 1.0 - gamma], [-af * h**2, 0.0, -am]])
                eigenvalues = np.linalg.eigvals(np.linalg.solve(left, right))
                expected = eigenvalues[np.argmax(eigenvalues.imag)]
            self.assertAlmostEqual(radius, abs(expected), delta=1.0e-7)
            self.assertAlmostEqual(angle, abs(np.angle(expected)), delta=1.0e-7)
            self.assertLess(abs(-math.log(radius) / angle), 0.01 if method != "newmark" else 1.0e-8)
            self.assertLess(abs(h / angle - 1.0), 0.02)

    def test_order(self):
        """Damped oscillator with a load: the error is divided by four with half of the step"""
        load, frequency, ratio = 2.0, 3.0, 0.08
        def exact(time):
            # Load sin(t), from rest
            transfer = load / (frequency**2 - 1.0 + 2.0j * ratio * frequency)
            s = -ratio * frequency + 1.0j * frequency * math.sqrt(1.0 - ratio**2)
            # u = Im(transfer exp(i t)) + Re(A exp(s t))
            real = -transfer.imag
            imaginary = (transfer.real + s.real * real) / s.imag
            return (transfer * np.exp(1.0j * time)).imag + ((real + 1.0j * imaginary) * np.exp(s * time)).real
        for method, r in (("generalized_alpha", 0.5), ("hht", 0.6), ("bossak", 0.5), ("newmark", 1.0), ("tr_bdf2", 0.0)):
            errors = []
            for number in (80, 160, 320):
                model, model_part = _create_chain([frequency**2], [1.0])
                model_part.ProcessInfo[SMA.RAYLEIGH_ALPHA] = 2.0 * ratio * frequency
                node = model_part.GetNode(2)
                strategy, _ = _create_strategy(model_part, method, r)
                def set_load(time): node.SetSolutionStepValue(KM.VOLUME_ACCELERATION_X, load * math.sin(time))
                for _ in range(number): _advance_method(model_part, strategy, method, 4.0 / number, set_load)
                errors.append(abs(node.GetSolutionStepValue(KM.DISPLACEMENT_X) - exact(4.0)))
            for i in range(2): self.assertAlmostEqual(math.log2(errors[i] / errors[i + 1]), 2.0, delta=0.15, msg=method)

    def test_bossak(self):
        """The same results as the scheme of the core, with a nonlinear strategy"""
        results = []
        for is_new in (False, True):
            model, model_part = _create_chain([30.0, 50.0, 20.0], [1.0, 2.0, 1.0])
            model_part.ProcessInfo[SMA.RAYLEIGH_ALPHA] = 0.1
            model_part.ProcessInfo[SMA.RAYLEIGH_BETA] = 0.01
            _set_state(model_part, {4 : [0.1, 1.0, 0.0]})
            if is_new:
                strategy, _ = _create_strategy(model_part, "bossak", 0.6, linear=False)
            else:
                scheme = KM.ResidualBasedBossakDisplacementScheme(-0.25)
                strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, scheme, KM.DisplacementCriteria(1.0e-11, 1.0e-13), KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver()), 20, True, False, False)
                strategy.SetEchoLevel(0)
                strategy.Initialize()
            for _ in range(15): _advance(model_part, strategy, 0.07)
            results.append([_get_state(node) for node in model_part.Nodes])
        self.assertGreater(np.abs(results[0]).max(), 0.05)
        np.testing.assert_allclose(results[1], results[0], atol=1.0e-9)

    def test_adaptive_step(self):
        """A slow mass joined to a very fast one. The step follows the slow motion after the fast one disappears, and the error follows the tolerance"""
        errors, numbers = [], []
        for tolerance in (1.0e-3, 1.0e-5):
            model, model_part = _create_chain([1.0, 1.0e8], [1.0, 1.0])
            model_part.ProcessInfo[SMA.RAYLEIGH_BETA] = 1.0e-4 # Damping ratio of 0.7 in the fast mode, and nothing in the slow one
            # The fast mode also moves: it is out of phase
            _set_state(model_part, {2 : [1.0 - 1.0e-4, 0.0, 1.0e4], 3 : [1.0 + 1.0e-4, 0.0, -1.0e4]})
            strategy, scheme = _create_strategy(model_part, "tr_bdf2")
            c = scheme.GetFractionOfFirstStage()
            step, steps, time = 1.0e-4, [], 0.0
            while time < 20.0:
                self.assertTrue(scheme.NextStageIsFirst())
                _advance(model_part, strategy, c * step)
                self.assertFalse(scheme.NextStageIsFirst())
                _advance(model_part, strategy, (1.0 - c) * step)
                steps.append(step)
                time = model_part.ProcessInfo[KM.TIME]
                step *= min(2.0, max(0.1, 0.9 * (tolerance / scheme.GetErrorEstimate())**(1.0 / 3.0)))
            numbers.append(len(steps))
            self.assertGreater(max(steps), 500.0 * steps[0]) # The period of the fast mode is 4.4e-4
            errors.append(abs(model_part.GetNode(3).GetSolutionStepValue(KM.DISPLACEMENT_X) - math.cos(time * math.sqrt(0.5))))
            node = [model_part.GetNode(i).GetSolutionStepValue(KM.DISPLACEMENT_X) for i in (2, 3)]
            self.assertLess(abs(node[1] - node[0]), 1.0e-6)
        self.assertLess(errors[0], 0.1)
        self.assertLess(errors[1], 0.1 * errors[0])
        self.assertLess(numbers[0], 200)
        self.assertGreater(numbers[1], 3 * numbers[0])

    def test_error_estimate(self):
        """Against the difference of one step and the exact solution"""
        h = 0.05
        model, model_part = _create_chain([1.0], [1.0])
        _set_state(model_part, {2 : [math.cos(1.0), -math.sin(1.0), -math.cos(1.0)]})
        strategy, scheme = _create_strategy(model_part, "tr_bdf2")
        _advance_method(model_part, strategy, "tr_bdf2", h)
        state = _get_state(model_part.GetNode(2))
        exact = [math.cos(1.0 + h), -math.sin(1.0 + h)]
        estimate = max(abs(state[0] - exact[0]) / abs(state[0]), abs(state[1] - exact[1]) / abs(state[1]))
        self.assertAlmostEqual(scheme.GetErrorEstimate() / estimate, 1.0, delta=0.05)

    def test_first_steps(self):
        """Chain with a very stiff spring and a soft one, and the motion of its end: the last mass does not feel the stiff spring, as in the exact solution without it"""
        for method, r, h in (("generalized_alpha", 0.0, 0.05), ("generalized_alpha", 0.0, 0.025), ("generalized_alpha", 0.5, 0.05), ("tr_bdf2", 0.0, 0.05)):
            times = np.arange(h, 10.0, h)
            model, model_part = _create_chain([1.0e7, 1.0], [1.0, 1.0])
            strategy, _ = _create_strategy(model_part, method, r)
            def move(time): model_part.GetNode(1).SetSolutionStepValue(KM.DISPLACEMENT_X, math.sin(2.0 * time))
            # The motion begins with a velocity
            _set_state(model_part, {1 : [0.0, 2.0, 0.0], 2 : [0.0, 2.0, 0.0]})
            accelerations = []
            for _ in times:
                _advance_method(model_part, strategy, method, h, move)
                accelerations.append(model_part.GetNode(3).GetSolutionStepValue(KM.ACCELERATION_X))
            # Mass joined with k2 = 1 to sin 2t: u = (2 sin t - sin 2t) / 3. The acceleration of the generalized-alpha method is the one of other time
            shifted = times - (0.0 if method == "tr_bdf2" else (_get_coefficients(method, r)[1] - _get_coefficients(method, r)[0]) * h)
            exact = (-2.0 * np.sin(shifted) + 4.0 * np.sin(2.0 * shifted)) / 3.0
            errors = np.abs(np.array(accelerations) - exact)
            # The initial acceleration is the one of the time 0, so there is a small smooth error that disappears in some steps
            self.assertLess(errors.max(), 1.01 * h * (1.0 - r), msg=method)
            self.assertLess(errors[9:].max(), 0.03 * (h / 0.05)**2, msg=method)

    def test_rotations(self):
        """Free vibration of a beam with one of its modes, and the angular velocities. The energy does not change with the average acceleration"""
        model, beam = _create_dynamic_beam()
        _solve_eigenvalue_problem(beam)
        basis = ModalBasis(beam)
        mode, frequency = basis.modes[2], basis.angular_frequencies[2]
        h = 2.0 * math.pi / frequency / 50
        for method in ("newmark", "generalized_alpha", "tr_bdf2"):
            for variable in (KM.VELOCITY, KM.ANGULAR_VELOCITY, KM.ACCELERATION, KM.ANGULAR_ACCELERATION):
                for step in range(3): KM.VariableUtils().SetHistoricalVariableToZero(variable, beam.Nodes)
            basis.utility.SetSolution(KM.Vector(mode))
            acceleration = -frequency**2 * mode
            names, ids = basis.utility.GetDofVariableNames(), basis.utility.GetDofNodeIds()
            for name, node_id, value in zip(names, ids, acceleration):
                beam.GetNode(node_id).SetSolutionStepValue(KM.KratosGlobals.GetVariable(name.replace("DISPLACEMENT", "ACCELERATION").replace("ROTATION", "ANGULAR_ACCELERATION")), float(value))
            strategy, _ = _create_strategy(beam, method)
            for _ in range(10): _advance_method(beam, strategy, method, h)
            displacement = np.array(basis.utility.GetSolution())
            velocity = np.array([beam.GetNode(node_id).GetSolutionStepValue(KM.KratosGlobals.GetVariable(name.replace("DISPLACEMENT", "VELOCITY").replace("ROTATION", "ANGULAR_VELOCITY"))) for name, node_id in zip(names, ids)])
            angle = 10 * h * frequency
            np.testing.assert_allclose(displacement, math.cos(angle) * mode, atol=0.01 * np.abs(mode).max())
            np.testing.assert_allclose(velocity, -frequency * math.sin(angle) * mode, atol=0.01 * frequency * np.abs(mode).max())
            energy = velocity @ basis.MultiplyMass(velocity) + displacement @ basis.MultiplyStiffness(displacement)
            self.assertAlmostEqual(energy / (frequency**2 * basis.generalised_masses[2]), 1.0, delta=1.0e-6 if method == "newmark" else 0.01)

    def test_prescribed_motion(self):
        """A prescribed velocity and acceleration, with their own degrees of freedom"""
        for variable, function in ((KM.VELOCITY_X, lambda t: 2.0 * t), (KM.ACCELERATION_X, lambda t: 2.0)):
            for method in ("generalized_alpha", "tr_bdf2"):
                model, model_part = _create_chain([1.0e6], [1.0])
                node = model_part.GetNode(1)
                node.Free(KM.DISPLACEMENT_X)
                node.AddDof(variable)
                node.Fix(variable)
                if variable == KM.ACCELERATION_X: _set_state(model_part, {1 : [0.0, 0.0, 2.0]})
                strategy, _ = _create_strategy(model_part, method)
                for _ in range(10): _advance_method(model_part, strategy, method, 0.1, lambda time: node.SetSolutionStepValue(variable, function(time)))
                self.assertAlmostEqual(node.GetSolutionStepValue(variable), 2.0, delta=1.0e-9)
                self.assertAlmostEqual(node.GetSolutionStepValue(KM.DISPLACEMENT_X), 1.0, delta=0.02)


def _create_dynamic_beam():
    model = KM.Model()
    beam = _create_beam(model, number_of_elements=6, variables=(KM.VELOCITY, KM.ACCELERATION, KM.ANGULAR_VELOCITY, KM.ANGULAR_ACCELERATION))
    beam.SetBufferSize(3)
    return model, beam


class TestModalDamping(KratosUnittest.TestCase):
    def _create(self, model_part, ratios, method="generalized_alpha", radius=1.0, number_of_modes=None, linear=True, solver=None):
        _solve_eigenvalue_problem(model_part, number_of_modes)
        basis = ModalBasis(model_part)
        builder = SMA.ModalDampingBuilderAndSolver(KM.SkylineLUFactorizationSolver() if solver is None else solver, KM.Parameters("{}"))
        SetModalDamping(builder, basis, ratios, model_part.ProcessInfo[SMA.RAYLEIGH_ALPHA], model_part.ProcessInfo[SMA.RAYLEIGH_BETA])
        strategy, _ = _create_strategy(model_part, method, radius, builder, linear)
        return basis, strategy, builder

    def _check_decay(self, model_part, basis, strategy, method, ratios, h, number):
        """All the modes at the same time against the damped free vibration of each one"""
        names, ids = basis.utility.GetDofVariableNames(), basis.utility.GetDofNodeIds()
        initial = np.ones(len(ratios)) * 0.1
        states = np.zeros((len(names), 3))
        for q, mode, w, z in zip(initial, basis.modes, basis.angular_frequencies, ratios): states += q * np.outer(mode, [0.0, 1.0, -2.0 * z * w])
        _set_state(model_part, {node_id : state for node_id, name, state in zip(ids, names, states) if name == "DISPLACEMENT_X"})
        largest = np.zeros(len(ratios))
        for i in range(number):
            _advance_method(model_part, strategy, method, h)
            amplitudes = basis.modes_mass @ np.array(basis.utility.GetSolution()) / basis.generalised_masses
            time = (i + 1) * h
            w, z = basis.angular_frequencies, np.array(ratios)
            damped = w * np.sqrt(1.0 - z**2)
            exact = initial * np.exp(-z * w * time) * np.where(w > 1.0e-4, np.sin(damped * time) / np.maximum(damped, 1.0e-10), time)
            np.testing.assert_allclose(amplitudes, exact, atol=3.0e-4 * 0.1)
            largest = np.maximum(largest, np.abs(amplitudes))
        self.assertGreater(largest.min(), 0.01)

    def test_decay(self):
        """Each mode with its ratio, and the last one is not in the list"""
        for method, constraint, linear in (("generalized_alpha", False, True), ("generalized_alpha", True, False), ("tr_bdf2", True, True), ("newmark", False, False)):
            model, model_part = _create_chain([4.0, 3.0, 2.0], [1.0, 1.0, 1.0], with_constraint=constraint)
            _solve_eigenvalue_problem(model_part)
            complete = ModalBasis(model_part)
            _, strategy, builder = self._create(model_part, [0.02, 0.3], method, number_of_modes=2, linear=linear)
            self._check_decay(model_part, complete, strategy, method, [0.02, 0.3, 0.0], 0.01, 300)
            self.assertGreater(builder.GetDissipatedEnergy(), 0.0)

    def test_residual_damping(self):
        """Rayleigh damping for the modes that are not in the list"""
        model, model_part = _create_chain([4.0, 3.0, 2.0], [1.0, 1.0, 1.0])
        model_part.ProcessInfo[SMA.RAYLEIGH_ALPHA] = 0.1
        model_part.ProcessInfo[SMA.RAYLEIGH_BETA] = 0.05
        _solve_eigenvalue_problem(model_part)
        complete = ModalBasis(model_part)
        last = complete.angular_frequencies[2]
        _, strategy, _ = self._create(model_part, [0.0, 0.01], number_of_modes=2)
        self._check_decay(model_part, complete, strategy, "generalized_alpha", [0.0, 0.01, 0.05 / last + 0.025 * last], 0.01, 300)

    def test_iterative_solver(self):
        model, model_part = _create_chain([4.0, 3.0, 2.0], [1.0, 1.0, 1.0])
        solver = KM.CGSolver(1.0e-13, 100)
        complete, strategy, _ = self._create(model_part, [0.02, 0.3, 0.1], solver=solver)
        self._check_decay(model_part, complete, strategy, "generalized_alpha", [0.02, 0.3, 0.1], 0.01, 100)

    def test_rigid_motion(self):
        """A free chain with an initial velocity: the modal damping only stops the vibration, and the damping proportional to the mass also the motion"""
        for is_modal in (True, False):
            model, model_part = _create_chain([4.0, 3.0], [1.0, 2.0, 1.0], is_fixed=False)
            alpha = 0.2
            model_part.GetNode(1).Fix(KM.DISPLACEMENT_X) # Skyline needs a regular matrix only for the modes
            model_part.GetNode(1).Free(KM.DISPLACEMENT_X)
            if is_modal:
                basis, strategy, _ = self._create(model_part, 0.2)
                self.assertLess(abs(basis.eigenvalues[0]), 1.0e-9)
            else:
                model_part.ProcessInfo[SMA.RAYLEIGH_ALPHA] = alpha
                strategy, _ = _create_strategy(model_part, "generalized_alpha", 1.0)
            _set_state(model_part, {i : [0.0, 1.0, 0.0 if is_modal else -alpha] for i in (1, 2)})
            _set_state(model_part, {3 : [0.0, -1.0, 0.0]})
            if not is_modal: _set_state(model_part, {3 : [0.0, -1.0, alpha]})
            for _ in range(1000): _advance(model_part, strategy, 0.03)
            velocity = sum(mass * model_part.GetNode(i + 1).GetSolutionStepValue(KM.VELOCITY_X) for i, mass in enumerate((1.0, 2.0, 1.0))) / 4.0
            spread = max(abs(node.GetSolutionStepValue(KM.VELOCITY_X) - velocity) for node in model_part.Nodes)
            if is_modal:
                self.assertAlmostEqual(velocity, 0.5, delta=1.0e-5)
                self.assertLess(spread, 1.0e-3)
            else:
                self.assertAlmostEqual(velocity, 0.5 * math.exp(-alpha * 30.0), delta=1.0e-4)

    def test_energy(self):
        """Base motion and a load. The balance closes with the average acceleration, and the scheme with dissipation loses energy"""
        for method, radius in (("newmark", 1.0), ("generalized_alpha", 0.3)):
            model, model_part = _create_chain([400.0, 3.0, 2.0], [1.0, 1.0, 1.0])
            model_part.ProcessInfo[SMA.RAYLEIGH_ALPHA] = 0.02
            basis, strategy, builder = self._create(model_part, [0.05, 0.1, 0.02], method, radius)
            utility = SMA.EnergyBalanceUtility(model_part, KM.Parameters("{}"))
            utility.Initialize()
            def move(time):
                model_part.GetNode(1).SetSolutionStepValue(KM.DISPLACEMENT_X, 0.1 * (1.0 - math.cos(3.0 * time)))
                model_part.GetNode(4).SetSolutionStepValue(KM.VOLUME_ACCELERATION_X, math.sin(time))
            for _ in range(100):
                model_part.ProcessInfo[KM.STEP] += 1
                model_part.CloneTimeStep(model_part.ProcessInfo[KM.TIME] + 0.05)
                move(model_part.ProcessInfo[KM.TIME])
                strategy.InitializeSolutionStep()
                strategy.Predict()
                strategy.SolveSolutionStep()
                utility.Update()
                strategy.FinalizeSolutionStep()
            energies = utility.GetEnergies()
            residual = energies.residual + builder.GetDissipatedEnergy()
            self.assertGreater(builder.GetDissipatedEnergy(), 0.05 * abs(energies.external))
            if method == "newmark": self.assertLess(abs(residual), 1.0e-9 * abs(energies.external))
            else: self.assertLess(residual, -1.0e-5 * abs(energies.external))

    def test_errors(self):
        model, model_part = _create_chain([4.0], [1.0])
        _solve_eigenvalue_problem(model_part)
        builder = SMA.ModalDampingBuilderAndSolver(KM.SkylineLUFactorizationSolver(), KM.Parameters("{}"))
        SetModalDamping(builder, ModalBasis(model_part), 0.1)
        strategy = KM.ResidualBasedLinearStrategy(model_part, KM.ResidualBasedBossakDisplacementScheme(0.0), builder, False, False, False, False)
        model_part.CloneTimeStep(0.1)
        with self.assertRaisesRegex(Exception, "needs a scheme that gives the velocity"): strategy.Solve()


@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestStructuralDynamicsSolver(KratosUnittest.TestCase):
    """The options of the solver, with a cantilever beam that is released"""
    files = ["dynamics_beam.mdpa", "dynamics_materials.json", "dynamics_basis.npz"]

    def setUp(self):
        self.work_folder = KratosUnittest.WorkFolderScope(".", __file__)
        with self.work_folder:
            number = 8
            lines = ["Begin Properties 0\nEnd Properties\nBegin Nodes"]
            lines += ["{} {} 0.0 0.0".format(i + 1, i / number) for i in range(number + 1)] + ["End Nodes", "Begin Elements CrLinearBeamElement3D2N"]
            lines += ["{} 0 {} {}".format(i + 1, i + 1, i + 2) for i in range(number)] + ["End Elements"]
            lines += ["Begin SubModelPart support\nBegin SubModelPartNodes\n1\nEnd SubModelPartNodes\nEnd SubModelPart\n"]
            with open(self.files[0], "w") as file: file.write("\n".join(lines))
            variables = {"DENSITY" : 1000.0, "YOUNG_MODULUS" : 1.0e9, "POISSON_RATIO" : 0.3, "CROSS_AREA" : 0.01, "TORSIONAL_INERTIA" : 1.0e-5, "I22" : 1.0e-5, "I33" : 1.0e-5}
            with open(self.files[1], "w") as file: json.dump({"properties" : [{"model_part_name" : "Structure", "properties_id" : 1, "Material" : {"constitutive_law" : {"name" : "BeamConstitutiveLaw"}, "Variables" : variables, "Tables" : {}}}]}, file)

    def tearDown(self):
        with self.work_folder:
            for name in self.files: kratos_utils.DeleteFileIfExisting(name)

    def _run(self, solver_settings, end_time, history):
        settings = KM.Parameters("""{
            "problem_data" : {"problem_name" : "beam", "parallel_type" : "OpenMP", "echo_level" : 0, "start_time" : 0.0, "end_time" : 1.0},
            "solver_settings" : {
                "solver_type" : "dynamic", "model_part_name" : "Structure", "domain_size" : 3, "echo_level" : 0, "analysis_type" : "linear",
                "model_import_settings" : {"input_type" : "mdpa", "input_filename" : "dynamics_beam"},
                "material_import_settings" : {"materials_filename" : "dynamics_materials.json"},
                "time_stepping" : {"time_step" : 1.0e-3}, "rotation_dofs" : true,
                "linear_solver_settings" : {"solver_type" : "LinearSolversApplication.sparse_lu"}
            },
            "processes" : {"constraints" : []}
        }""")
        settings["problem_data"]["end_time"].SetDouble(end_time)
        for name, value in KM.Parameters(solver_settings).items(): settings["solver_settings"].AddValue(name, value)
        basis_file = self.files[2]

        class Analysis(StructuralMechanicsAnalysis):
            def ModifyInitialGeometry(self):
                model_part = self.model["Structure"]
                for name in "XYZ":
                    model_part.GetNode(1).Fix(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + name))
                    model_part.GetNode(1).Fix(KM.KratosGlobals.GetVariable("ROTATION_" + name))

            def ModifyBeforeSolutionLoop(self):
                # The first mode, without velocity
                model_part = self.model["Structure"]
                # The nodes also have the degrees of freedom of the velocities, so the modes are not read from them
                utility, eigenvalues, modes = _solve_eigenvalue_problem(model_part, 3)
                self.basis = ModalBasis.__new__(ModalBasis)
                self.basis._Initialize(utility, eigenvalues, modes, (0.0, 0.0, 0.0))
                self.basis.Save(basis_file)
                mode = self.basis.modes[0]
                mode = mode / np.abs(mode).max()
                for name, node_id, value in zip(self.basis.utility.GetDofVariableNames(), self.basis.utility.GetDofNodeIds(), mode):
                    node = model_part.GetNode(node_id)
                    node.SetSolutionStepValue(KM.KratosGlobals.GetVariable(name), float(value))
                    node.SetSolutionStepValue(KM.KratosGlobals.GetVariable(name.replace("DISPLACEMENT", "ACCELERATION").replace("ROTATION", "ANGULAR_ACCELERATION")), -float(value) * self.basis.eigenvalues[0])

            def FinalizeSolutionStep(self):
                super().FinalizeSolutionStep()
                model_part = self.model["Structure"]
                coordinate = self.basis.modes_mass[0] @ np.array(self.basis.utility.GetSolution()) / self.basis.generalised_masses[0] * np.abs(self.basis.modes[0]).max()
                history.append((model_part.ProcessInfo[KM.TIME], model_part.ProcessInfo[KM.DELTA_TIME], coordinate, self.basis.angular_frequencies[0]))

        with self.work_folder:
            Analysis(KM.Model(), settings).Run()

    def test_modal_damping(self):
        for ratios in ("0.05", "[0.05, 0.02, 0.02]"):
            history = []
            self._run("""{"scheme_type" : "generalized_alpha", "spectral_radius" : 0.9, "modal_damping_settings" : {"basis_file_name" : "dynamics_basis.npz", "damping_ratios" : %s}}""" % ratios, 0.3, history)
            for time, _, value, w in history:
                damped = w * math.sqrt(1.0 - 0.05**2)
                self.assertAlmostEqual(value, math.exp(-0.05 * w * time) * (math.cos(damped * time) + 0.05 * w / damped * math.sin(damped * time)), delta=0.01)

    def test_tr_bdf2(self):
        history = []
        self._run("""{"scheme_type" : "tr_bdf2", "adaptive_time_step_settings" : {"tolerance" : 5.0e-4}}""", 0.3, history)
        for time, _, value, w in history: self.assertAlmostEqual(value, math.cos(w * time), delta=0.08)
        steps = [history[i][1] + history[i + 1][1] for i in range(0, len(history) - 1, 2)]
        self.assertAlmostEqual(steps[0], 1.0e-3, delta=1.0e-12)
        self.assertGreater(min(steps[5:-1]), 1.4e-3)
        self.assertLess(max(steps), 3.0e-3)
        for i in range(0, len(history) - 1, 2): self.assertAlmostEqual(history[i][1] / (history[i][1] + history[i + 1][1]), 2.0 - math.sqrt(2.0), delta=1.0e-9)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
