import json
import math
import os

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as kratos_utilities
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication import convolution_quadrature
from KratosMultiphysics.StructuralMechanicsApplication.soil_impedance_process import SoilImpedanceProcess
from test_structural_dynamics_scheme import _create_strategy

KINDS = ("DISPLACEMENT", "VELOCITY", "ACCELERATION", "ROTATION", "ANGULAR_VELOCITY", "ANGULAR_ACCELERATION")


def _create_model(coordinates, free):
    """Nodes with the degrees of freedom of a frame. "free" has the names of the components that are not fixed"""
    model = KM.Model()
    model_part = model.CreateModelPart("main")
    for name in KINDS + ("REACTION", "REACTION_MOMENT", "POINT_LOAD", "POINT_MOMENT", "VOLUME_ACCELERATION"): model_part.AddNodalSolutionStepVariable(KM.KratosGlobals.GetVariable(name))
    model_part.SetBufferSize(3)
    model_part.ProcessInfo[KM.DOMAIN_SIZE] = 3
    for i, point in enumerate(coordinates): model_part.CreateNewNode(i + 1, *map(float, point))
    for base, reaction in (("DISPLACEMENT_", "REACTION_"), ("ROTATION_", "REACTION_MOMENT_")):
        for axis in "XYZ":
            variable = KM.KratosGlobals.GetVariable(base + axis)
            KM.VariableUtils().AddDof(variable, KM.KratosGlobals.GetVariable(reaction + axis), model_part)
            if base + axis not in free: KM.VariableUtils().ApplyFixity(variable, True, model_part.Nodes)
    model_part.CreateNewProperties(1)
    for i in range(len(coordinates)):
        model_part.CreateNewCondition("PointLoadCondition3D1N", i + 1, [i + 1], model_part.GetProperties(1))
        part = model_part.CreateSubModelPart(f"Node{i + 1}")
        part.AddNodes([i + 1])
    return model, model_part


def _add_mass(model_part, node_id, mass, stiffness=0.0):
    element = model_part.CreateNewElement("NodalConcentratedElement3D1N", model_part.NumberOfElements() + 1, [node_id], model_part.GetProperties(1))
    element.SetValue(KM.NODAL_MASS, mass)
    if stiffness: element.SetValue(SMA.NODAL_DISPLACEMENT_STIFFNESS, KM.Array3([stiffness] * 3))


def _create_process(model, components, function=None, static_stiffness=None, **settings):
    parameters = KM.Parameters(json.dumps({"model_part_name" : "main.Node1", "components" : components, **settings}))
    process = SoilImpedanceProcess(model, parameters)
    if function is not None: process.SetImpedance(function, static_stiffness)
    process.ExecuteInitialize()
    return process


def _advance(model_part, strategy, process, time_step, function=None):
    model_part.ProcessInfo[KM.STEP] += 1
    model_part.CloneTimeStep(model_part.ProcessInfo[KM.TIME] + time_step)
    if function: function(model_part.ProcessInfo[KM.TIME])
    process.ExecuteInitializeSolutionStep()
    strategy.InitializeSolutionStep()
    strategy.Predict()
    strategy.SolveSolutionStep()
    strategy.FinalizeSolutionStep()
    process.ExecuteFinalizeSolutionStep()


class TestSoilImpedance(KratosUnittest.TestCase):
    def test_weights(self):
        """M s^2 + C s + K has only five weights, whose sum is K. An exact case with memory is 1 / (s + a)"""
        mass, damping, stiffness, step = np.array([[2.0, 0.3], [0.3, 1.0]]), np.array([[1.0, 0.0], [0.2, 3.0]]), np.array([[50.0, 5.0], [5.0, 80.0]]), 0.1
        impedance = lambda s: mass * s**2 + damping * s + stiffness
        weights = convolution_quadrature.CalculateWeights(impedance, step, 40)
        scale = np.abs(weights[0]).max()
        np.testing.assert_allclose(weights[0], 2.25 * mass / step**2 + 1.5 * damping / step + stiffness, atol=1.0e-6 * scale)
        np.testing.assert_allclose(weights[5:], 0.0, atol=1.0e-6 * scale)
        np.testing.assert_allclose(weights.sum(axis=0), stiffness, atol=1.0e-5 * scale)
        # The same, with the values for another code
        values = np.array([impedance(s) for s in convolution_quadrature.GetLaplacePoints(step, 40)])
        np.testing.assert_allclose(convolution_quadrature.CalculateWeights(values, step, 40), weights)
        # Regular part
        regular = convolution_quadrature.RegularPart.Fit(lambda s: impedance(s) + 7.0 * np.eye(2) / (1.0 + s), step)
        np.testing.assert_allclose(regular.mass, mass, rtol=1.0e-4)
        np.testing.assert_allclose(regular.damping, damping, atol=0.01)
        # Convolution with u = t
        errors = []
        for n in (50, 100):
            h = 2.0 / n
            weights = convolution_quadrature.CalculateWeights(lambda s: 1.0 / (s + 3.0), h, n)[:, 0, 0]
            value = weights[::-1] @ (h * np.arange(n + 1))
            errors.append(abs(value - (2.0 / 3.0 - (1.0 - math.exp(-6.0)) / 9.0)))
        self.assertLess(errors[0], 1.0e-4)
        self.assertGreater(errors[0] / errors[1], 3.5)

    def test_oscillator(self):
        """A mass on a ground with spring, dashpot and mass, and a force sin(5 t)^2: second order, with the quadrature or with the scheme"""
        m, mg, c, k, force = 2.0, 0.5, 3.0, 200.0, 10.0
        total = m + mg
        for regular in ("none", "automatic"):
            errors = []
            for n in (100, 200):
                h = 1.0 / n
                model, model_part = _create_model([(0, 0, 0)], ["DISPLACEMENT_X"])
                _add_mass(model_part, 1, m)
                process = _create_process(model, ["DISPLACEMENT_X"], lambda s: mg * s**2 + c * s + k, time_step=h, number_of_steps=2 * n, regular_part=regular)
                strategy, _ = _create_strategy(model_part, "newmark")
                node = model_part.GetNode(1)
                history = []
                smooth = lambda t: node.SetSolutionStepValue(SMA.POINT_LOAD_X, force * math.sin(5.0 * t)**2)
                for _ in range(n):
                    _advance(model_part, strategy, process, h, smooth)
                    history.append(node.GetSolutionStepValue(KM.DISPLACEMENT_X))
                fine = self._integrate_oscillator(total, c, k, lambda t: force * math.sin(5.0 * t)**2, 1.0, 4000)
                errors.append(np.abs(np.array(history) - fine[4000 // n::4000 // n]).max() / np.abs(fine).max())
            self.assertLess(errors[1], 2.0e-3)
            self.assertGreater(errors[0] / errors[1], 3.5)

    @staticmethod
    def _integrate_oscillator(mass, damping, stiffness, force, end, number):
        """Runge and Kutta"""
        h, y, result = end / number, np.zeros(2), [0.0]
        derivative = lambda t, y: np.array([y[1], (force(t) - damping * y[1] - stiffness * y[0]) / mass])
        for i in range(number):
            t = i * h
            a = derivative(t, y)
            b = derivative(t + 0.5 * h, y + 0.5 * h * a)
            c = derivative(t + 0.5 * h, y + 0.5 * h * b)
            d = derivative(t + h, y + h * c)
            y = y + h / 6.0 * (a + 2.0 * b + 2.0 * c + d)
            result.append(y[0])
        return np.array(result)

    def test_rod(self):
        """Infinite rod on an elastic foundation: Z = (EA / c) sqrt(s^2 + wc^2). With sin(8 t) the force has an amplitude sqrt(8^2 - 5^2), and 5 in statics"""
        impedance = lambda s: np.sqrt(complex(s)**2 + 25.0)
        complete = None
        for regular, window in (("none", 0), ("automatic", 0), ("automatic", 50)):
            step, n = 0.01, 3000
            model, model_part = _create_model([(0, 0, 0)], [])
            process = _create_process(model, ["DISPLACEMENT_X"], impedance, time_step=step, number_of_steps=int(1.5 * n), regular_part=regular, window=window)
            self.assertAlmostEqual(process.static_stiffness[0, 0], 5.0)
            node, reactions = model_part.GetNode(1), []
            if window: self.assertLess(process.convolution.compression_error, 0.01)
            for i in range(n):
                model_part.CloneTimeStep((i + 1) * step)
                node.SetSolutionStepValue(KM.DISPLACEMENT_X, math.sin(8.0 * (i + 1) * step))
                process.ExecuteInitializeSolutionStep()
                process.ExecuteFinalizeSolutionStep()
                reactions.append(process.reactions[-1][1][0] + process.regular.damping[0, 0] * 8.0 * math.cos(8.0 * (i + 1) * step))
            amplitude = np.abs(reactions[-400:]).max()
            self.assertLess(abs(amplitude / math.sqrt(39.0) - 1.0), 0.02)
            if window:
                self.assertLess(process.convolution.memory, 200)
                self.assertLess(np.abs(np.array(reactions) - complete).max(), 1.0e-3 * amplitude)
            complete = np.array(reactions)

    def test_free_field_motion(self):
        """A motion of the ground gives the same as the force Z u_g on the foundation, and a rigid structure without mass follows it"""
        step, n, impedance = 0.01, 200, lambda s: np.sqrt(complex(s)**2 + 25.0)
        ground = lambda t: math.sin(6.0 * t)**2
        weights = convolution_quadrature.CalculateWeights(impedance, step, 2 * n)[:, 0, 0]
        histories = []
        for mass, with_motion in ((1.0e-9, True), (0.5, True), (0.5, False)):
            model, model_part = _create_model([(0, 0, 0)], ["DISPLACEMENT_X"])
            _add_mass(model_part, 1, mass)
            process = _create_process(model, ["DISPLACEMENT_X"], impedance, time_step=step, number_of_steps=2 * n, regular_part="none")
            if with_motion: process.SetFreeFieldMotion(lambda t: [ground(t)])
            strategy, _ = _create_strategy(model_part, "newmark")
            node, history = model_part.GetNode(1), []
            force = lambda t: node.SetSolutionStepValue(SMA.POINT_LOAD_X, 0.0 if with_motion else sum(weights[k] * ground(t - k * step) for k in range(round(t / step))))
            for _ in range(n):
                _advance(model_part, strategy, process, step, force)
                history.append(node.GetSolutionStepValue(KM.DISPLACEMENT_X))
            histories.append(np.array(history))
        np.testing.assert_allclose(histories[0], [ground((i + 1) * step) for i in range(n)], atol=1.0e-5)
        np.testing.assert_allclose(histories[1], histories[2], atol=1.0e-7)

    def test_disk(self):
        """Static stiffness, the damping of the plane waves under the disk in high frequencies, and the file with the values"""
        g, v, density, radius = 50.0e6, 0.3, 1800.0, 5.0
        impedance = convolution_quadrature.CreateDiskImpedance(g, v, density, radius)
        static = np.diag(impedance(0.0)).real
        np.testing.assert_allclose(static, [8.0 * g * radius / 1.7] * 2 + [4.0 * g * radius / 0.7] + [8.0 * g * radius**3 / 2.1] * 2 + [16.0 * g * radius**3 / 3.0], rtol=1.0e-12)
        s = 1.0e7
        shear, longitudinal = math.sqrt(g / density), math.sqrt(g / density * 2.0 * 0.7 / 0.4)
        area, inertia = math.pi * radius**2, 0.25 * math.pi * radius**4
        np.testing.assert_allclose(np.diag(impedance(s)).real / s, density * np.array([shear * area, shear * area, longitudinal * area, longitudinal * inertia, longitudinal * inertia, 2.0 * shear * inertia]), rtol=1.0e-3)
        # The process with the file is the one with the function
        step, n, file_name = 0.01, 50, "disk_impedance.npz"
        np.savez(file_name, values=[impedance(s) for s in convolution_quadrature.GetLaplacePoints(step, n)], static=impedance(0.0).real)
        components, forces = ["DISPLACEMENT_X", "DISPLACEMENT_Y", "ROTATION_Z"], []
        # The vertical axis is Y, and the order of the rows of the file is the one of the components
        small = lambda s: np.diag(np.diag(impedance(s))[[0, 2, 3]])
        np.savez(file_name, values=[small(s) for s in convolution_quadrature.GetLaplacePoints(step, n)], static=small(0.0).real)
        try:
            for data in ({"type" : "file", "file_name" : file_name}, {"type" : "disk", "shear_modulus" : g, "poisson_ratio" : v, "density" : density, "radius" : radius}):
                model, model_part = _create_model([(0, 0, 0)], [])
                process = _create_process(model, components, impedance=data, vertical_axis=1, time_step=step, number_of_steps=n, regular_part="none")
                for i in range(20):
                    model_part.CloneTimeStep((i + 1) * step)
                    for factor, name in enumerate(components, 1): model_part.GetNode(1).SetSolutionStepValue(KM.KratosGlobals.GetVariable(name), factor * 1.0e-3 * (1.0 - math.cos(20.0 * (i + 1) * step)))
                    process.ExecuteInitializeSolutionStep()
                    process.ExecuteFinalizeSolutionStep()
                forces.append(process.reactions[-1][1])
        finally: kratos_utilities.DeleteFileIfExisting(file_name)
        np.testing.assert_allclose(forces[0], forces[1], rtol=1.0e-9)

    @KratosUnittest.skipIfApplicationsNotAvailable("ConstitutiveLawsApplication")
    def test_rocking_block(self):
        """Tower of rigid base that can lift on a disk, with its weight in a static stage. Without uplift it is the solution in the domain of the frequency"""
        import KratosMultiphysics.ConstitutiveLawsApplication
        errors = []
        for step, amplitudes in ((0.01, (1.0e5, 6.0e6)), (0.005, (1.0e5,))):
            history, reference = self._solve_block(step, amplitudes)
            scale = np.abs(reference[:, 0]).max()
            errors.append(np.abs(history[1.0e5] - reference)[:, 0].max() / scale)
            if 6.0e6 in history:
                # It lifts: the motion is larger than the linear one, and the top goes up
                self.assertGreater(np.abs(history[6.0e6][:, 0]).max() / scale, 1.5)
                self.assertGreater(history[6.0e6][:, 1].max() * 6.0e6, 0.02)
        self.assertLess(errors[1], 0.006)
        self.assertGreater(errors[0] / errors[1], 3.5)

    @staticmethod
    def _solve_block(step, amplitudes):
        """Displacements of the top divided by the amplitude of the load, and the linear solution"""
        mass, height, half_width, stiffness, n = 1.0e6, 10.0, 4.0, 2.0e10, round(4.0 / step)
        components = ["DISPLACEMENT_X", "DISPLACEMENT_Y", "ROTATION_Z"]
        disk = {"type" : "disk", "shear_modulus" : 50.0e6, "poisson_ratio" : 0.3, "density" : 1800.0, "radius" : 5.0}
        history = {}
        pulse = lambda t: math.sin(math.pi * t / 0.4)**2 if 0.0 < t < 0.4 else 0.0
        for amplitude in amplitudes:
            model, model_part = _create_model([(0, 0, 0), (0, height, 0)], components)
            process = _create_process(model, components, impedance=disk, vertical_axis=1, time_step=step, number_of_steps=int(1.5 * n), static_time=5.0 * step)
            _add_mass(model_part, 2, mass)
            law = KM.Parameters(json.dumps({"name" : "DiscreteLaw", "components" : [{"type" : "gap_friction", "directions" : ["X", "Y", "Z"], "gap" : 0.0, "normal_stiffness" : stiffness, "tangential_stiffness" : stiffness, "friction" : 100.0}, {"type" : "linear", "stiffness" : [1.0e5, 1.0e5, 1.0e5, 0.0, 0.0, 0.0]}]})) # The second one is for the first iteration, without contact
            for side in (-1.0, 1.0):
                properties = model_part.CreateNewProperties(10 + int(side))
                properties[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw("DiscreteLaw").Create(law, KM.Properties(0))
                element = model_part.CreateNewElement("DiscreteElement3D2N", model_part.NumberOfElements() + 1, [1, 2], properties)
                for variable, value in ((KM.LOCAL_AXIS_1, [0.0, 1.0, 0.0]), (KM.LOCAL_AXIS_2, [1.0, 0.0, 0.0]), (SMA.RIGID_OFFSET_FIRST_NODE, [side * half_width, 0.0, 0.0]), (SMA.RIGID_OFFSET_SECOND_NODE, [side * half_width, -height, 0.0])): element.SetValue(variable, KM.Array3(value))
            strategy, _ = _create_strategy(model_part, "newmark", linear=False)
            top = model_part.GetNode(2)
            # Without the inertia, to apply the weight
            static = KM.ResidualBasedNewtonRaphsonStrategy(model_part, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.DisplacementCriteria(1.0e-11, 1.0e-13), KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver()), 20, True, False, False)
            static.SetEchoLevel(0)
            static.Initialize()
            for _ in range(5): _advance(model_part, static, process, step, lambda t: top.SetSolutionStepValue(SMA.POINT_LOAD_Y, -9.81 * mass * min(t / (5.0 * step), 1.0)))
            np.testing.assert_allclose(process.reactions[-1][1], [0.0, -9.81 * mass, 0.0], atol=2.0)
            static_top = np.array([top.GetSolutionStepValue(KM.KratosGlobals.GetVariable(name)) for name in components])
            result = []
            for _ in range(n):
                _advance(model_part, strategy, process, step, lambda t: top.SetSolutionStepValue(SMA.POINT_LOAD_X, amplitude * pulse(t - 5.0 * step)))
                result.append([top.GetSolutionStepValue(KM.KratosGlobals.GetVariable(name)) for name in components] - static_top)
            history[amplitude] = np.array(result) / amplitude

        # Fourier, with a long period. The contact has two springs in each direction
        number = round(80.0 / step)
        transform = lambda x, y: np.array([[1.0, 0.0, -y], [0.0, 1.0, x]])
        matrix = np.zeros((6, 6))
        for side in (-1.0, 1.0):
            b = np.hstack((-transform(side * half_width, 0.0), transform(side * half_width, -height)))
            matrix += stiffness * b.T @ b
        impedance = convolution_quadrature.CreateDiskImpedance(50.0e6, 0.3, 1800.0, 5.0, ("horizontal", "vertical", "rocking"))
        load = np.fft.rfft([pulse((i + 1) * step) for i in range(number)])
        response = []
        for frequency, value in zip(2.0 * math.pi * np.fft.rfftfreq(number, step), load):
            system = matrix.astype(complex)
            system[:3, :3] += impedance(1.0j * frequency)
            system[3:5, 3:5] -= frequency**2 * mass * np.eye(2)
            response.append(np.linalg.solve(system, [0.0, 0.0, 0.0, value, 0.0, 0.0])[3:])
        reference = np.fft.irfft(np.array(response), n=number, axis=0)[:n]
        return history, reference


if __name__ == "__main__":
    KratosUnittest.main()
