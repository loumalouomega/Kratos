import math
import os
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.ConvectionDiffusionApplication as CDA
import KratosMultiphysics.kratos_utilities as kratos_utilities

VARIABLES = (KM.TEMPERATURE, KM.WATER_CONTENT, KM.RELATIVE_HUMIDITY, KM.REACTION_FLUX, KM.HEAT_FLUX, KM.FACE_HEAT_FLUX, CDA.CONVECTION_VELOCITY)
ENTHALPY = {"DENSITY" : 2.0, "SPECIFIC_HEAT" : 3.0, "CONDUCTIVITY" : 1.5}
CAPILLARY = {"POROSITY" : 0.12, "CAPILLARY_PRESSURE_SCALE" : 2.0e7, "CAPILLARY_EXPONENT" : 0.45}


def _table(points):
    table = KM.PiecewiseLinearTable()
    for x, y in points: table.AddRow(x, y)
    return table


def _set_properties(properties, values, tables=()):
    for name, value in values.items(): properties[KM.KratosGlobals.GetVariable(name)] = value
    for x, y, points in tables: properties.SetTable(KM.KratosGlobals.GetVariable(x), KM.KratosGlobals.GetVariable(y), _table(points))


def _create_model(unknown=KM.TEMPERATURE, temperature=None):
    model = KM.Model()
    model_part = model.CreateModelPart("Main")
    for variable in VARIABLES:
        if variable != KM.TEMPERATURE or unknown == KM.TEMPERATURE or temperature is not None: model_part.AddNodalSolutionStepVariable(variable)
    model_part.SetBufferSize(2)
    settings = KM.ConvectionDiffusionSettings()
    settings.SetUnknownVariable(unknown)
    settings.SetReactionVariable(KM.REACTION_FLUX)
    settings.SetVolumeSourceVariable(KM.HEAT_FLUX)
    settings.SetSurfaceSourceVariable(KM.FACE_HEAT_FLUX)
    settings.SetConvectionVariable(CDA.CONVECTION_VELOCITY)
    model_part.ProcessInfo[KM.CONVECTION_DIFFUSION_SETTINGS] = settings
    model_part.ProcessInfo[KM.TIME_INTEGRATION_THETA] = 1.0
    return model, model_part


def _create_grid(coordinates, unknown=KM.TEMPERATURE, element="NonlinearHeatElement", temperature=None):
    """Grid of quadrilaterals or hexahedra"""
    model, model_part = _create_model(unknown, temperature)
    dimension = len(coordinates)
    model_part.ProcessInfo[KM.DOMAIN_SIZE] = dimension
    properties = model_part.CreateNewProperties(1)
    shape = [len(x) for x in coordinates]
    get_id = lambda index: int(np.ravel_multi_index(index, shape)) + 1
    for index in np.ndindex(*shape): model_part.CreateNewNode(get_id(index), *([float(coordinates[k][index[k]]) for k in range(dimension)] + [0.0] * (3 - dimension)))
    corners = [(0, 0), (1, 0), (1, 1), (0, 1)]
    corners = corners if dimension == 2 else [(a, b, c) for c in (0, 1) for a, b in corners]
    for number, index in enumerate(np.ndindex(*[n - 1 for n in shape])):
        model_part.CreateNewElement("{}{}D{}N".format(element, dimension, len(corners)), number + 1, [get_id(tuple(np.add(index, corner))) for corner in corners], properties)
    if temperature is not None: KM.VariableUtils().SetVariable(KM.TEMPERATURE, temperature, model_part.Nodes)
    KM.VariableUtils().AddDof(unknown, KM.REACTION_FLUX, model_part)
    return model, model_part


def _initialise(model_part, variable, value):
    for step in range(2): KM.VariableUtils().SetVariable(variable, value, model_part.Nodes, step)


def _create_strategy(model_part, line_search=True, relative=1.0e-12, absolute=1.0e-12):
    builder = KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver())
    arguments = (model_part, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.ResidualCriteria(relative, absolute), builder)
    strategy = KM.LineSearchStrategy(*arguments, KM.Parameters("""{"max_iteration" : 60, "compute_reactions" : true, "max_line_search_iterations" : 20, "min_alpha" : 1.0e-3, "max_alpha" : 1.0, "line_search_tolerance" : 0.5}""")) if line_search \
        else KM.ResidualBasedNewtonRaphsonStrategy(*arguments, 60, True, False, False)
    strategy.SetEchoLevel(0)
    strategy.Initialize()
    strategy.Check()
    return strategy


def _solve(strategy):
    strategy.InitializeSolutionStep()
    strategy.Predict()
    converged = strategy.SolveSolutionStep()
    strategy.FinalizeSolutionStep()
    return converged


def _line(model_part, variable):
    nodes = sorted((node for node in model_part.Nodes if node.Y0 == 0.0 and node.Z0 == 0.0), key=lambda node: node.X0)
    return np.array([node.X0 for node in nodes]), np.array([node.GetSolutionStepValue(variable) for node in nodes])


def _solve_radial(radius, diffusivity, flux, initial, time, n=400, steps=400):
    """Independent calculation of the drying of a cylinder: finite volumes in the radius and a linear system with the diffusivity and the flux of the last iteration. Mean content"""
    h = radius / n
    faces, centres = h * np.arange(n + 1), h * (np.arange(n) + 0.5)
    content, dt = np.full(n, initial), time / steps
    for _ in range(steps):
        new = content.copy()
        for _ in range(8):
            matrix, vector = np.zeros((n, n)), centres * h * content / dt
            matrix[np.arange(n), np.arange(n)] = centres * h / dt
            conductance = faces[1:-1] * diffusivity(0.5 * (new[1:] + new[:-1])) / h
            i = np.arange(n - 1)
            matrix[i, i] += conductance
            matrix[i + 1, i + 1] += conductance
            matrix[i, i + 1] -= conductance
            matrix[i + 1, i] -= conductance
            # Content of the surface from the equality of the fluxes, with a few iterations of Newton
            surface = new[-1]
            for _ in range(20):
                f = lambda c: flux(c) - diffusivity(new[-1]) * (new[-1] - c) / (0.5 * h)
                surface -= f(surface) * 1.0e-6 * initial / (f(surface + 1.0e-6 * initial) - f(surface))
            matrix[-1, -1] += radius * diffusivity(new[-1]) / (0.5 * h)
            vector[-1] += radius * diffusivity(new[-1]) / (0.5 * h) * surface
            new = np.linalg.solve(matrix, vector)
        content = new
    return float(np.sum(content * centres) / np.sum(centres))


class TestNonlinearHeat(KratosUnittest.TestCase):

    def test_tangent(self):
        """Derivative of the residual with all the laws and geometries"""
        phases = dict(ENTHALPY, LATENT_HEAT=50.0, MELT_TEMPERATURE_1=0.2, MELT_TEMPERATURE_2=0.6)
        conductivity = [("TEMPERATURE", "CONDUCTIVITY", [[0.0, 1.0], [1.0, 3.0]])]
        specific_heat = [("TEMPERATURE", "SPECIFIC_HEAT", [[0.0, 1.0], [1.0, 3.0]])]
        sorption = [("WATER_CONTENT", "RELATIVE_HUMIDITY", [[0.0, 0.0], [120.0, 1.0]])]
        bazant = {"DIFFUSION_LAW" : "bazant", "DRYING_DIFFUSIVITY" : 1.0e-2, "DRYING_DIFFUSIVITY_RATIO" : 0.05, "DRYING_CRITICAL_HUMIDITY" : 0.8, "DRYING_EXPONENT" : 6.0}
        cases = (
            (KM.TEMPERATURE, "NonlinearHeatElement2D4N", dict(ENTHALPY), conductivity + specific_heat),
            (KM.TEMPERATURE, "NonlinearHeatElement2D3N", phases, conductivity),
            (KM.TEMPERATURE, "NonlinearHeatElement3D8N", phases, conductivity),
            (KM.TEMPERATURE, "NonlinearHeatElement3D10N", phases, conductivity),
            (KM.TEMPERATURE, "NonlinearHeatElement2D8N", phases, conductivity),
            (KM.TEMPERATURE, "AxisymmetricNonlinearHeatElement2D4N", phases, conductivity),
            (KM.TEMPERATURE, "AxisymmetricNonlinearHeatElement2D6N", {}, conductivity + [("TEMPERATURE", "ENTHALPY", [[0.0, 0.0], [0.45, 3.0], [1.0, 9.0]])]),
            (KM.WATER_CONTENT, "NonlinearHeatElement2D4N", {"DIFFUSION_LAW" : "granger", "DRYING_DIFFUSIVITY" : 1.0e-3, "DRYING_EXPONENT" : 0.05, "DRYING_ACTIVATION_TEMPERATURE" : 4700.0, "REFERENCE_TEMPERATURE" : 293.15}, []),
            (KM.WATER_CONTENT, "NonlinearHeatElement2D4N", bazant, sorption),
            (KM.WATER_CONTENT, "NonlinearHeatElement3D4N", dict(bazant, **CAPILLARY), []),
            (KM.WATER_CONTENT, "NonlinearHeatElement2D4N", dict(CAPILLARY, DIFFUSION_LAW="capillary", INTRINSIC_PERMEABILITY=1.0e-14), []))
        random = np.random.default_rng(3)
        for unknown, name, values, tables in cases:
            for theta, velocity in ((1.0, 0.0), (0.5, 0.0), (1.0, 2.0)):
                if velocity > 0.0 and name[-3:] in ("10N", "D8N", "D6N"): continue
                with self.subTest(element=name, law=values.get("DIFFUSION_LAW", "enthalpy"), theta=theta, velocity=velocity):
                    _, model_part = _create_model(unknown, 303.15)
                    _set_properties(model_part.CreateNewProperties(1), values, tables)
                    points = {
                        "2D3N" : [(0, 0), (1, 0), (0, 1)], "2D4N" : [(0, 0), (1, 0.1), (1.1, 1), (0, 0.9)], "2D6N" : [(0, 0), (1, 0), (0, 1), (0.5, 0), (0.5, 0.5), (0, 0.5)],
                        "2D8N" : [(0, 0), (1, 0), (1, 1), (0, 1), (0.5, 0), (1, 0.5), (0.5, 1), (0, 0.5)], "3D4N" : [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)],
                        "3D8N" : [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1.1), (0, 1, 1)],
                        "10N" : [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (0.5, 0, 0), (0.5, 0.5, 0), (0, 0.5, 0), (0, 0, 0.5), (0.5, 0, 0.5), (0, 0.5, 0.5)]}["10N" if name.endswith("10N") else name[-4:]]
                    for i, point in enumerate(points): model_part.CreateNewNode(i + 1, *(list(map(float, point)) + [0.0] * (3 - len(point))))
                    KM.VariableUtils().AddDof(unknown, KM.REACTION_FLUX, model_part)
                    element = model_part.CreateNewElement(name, 1, list(range(1, len(points) + 1)), model_part.GetProperties(1))
                    model_part.CloneTimeStep(0.1)
                    scale = 1.0 if unknown == KM.TEMPERATURE else 110.0
                    for node in model_part.Nodes:
                        for step in range(2):
                            node.SetSolutionStepValue(unknown, step, scale * random.uniform(0.05, 0.95))
                            node.SetSolutionStepValue(KM.HEAT_FLUX, step, random.uniform())
                            if unknown != KM.TEMPERATURE: node.SetSolutionStepValue(KM.TEMPERATURE, step, 303.15)
                            node.SetSolutionStepValue(CDA.CONVECTION_VELOCITY, step, [velocity, 0.3 * velocity, 0.0])
                    process_info = model_part.ProcessInfo
                    process_info[KM.TIME_INTEGRATION_THETA] = theta
                    _create_strategy(model_part)
                    # Constant conductivity in the cases with velocity, because the stabilisation does not have the derivative of its parameter
                    if velocity > 0.0:
                        if unknown != KM.TEMPERATURE or tables != conductivity: continue
                        model_part.GetProperties(1)[KM.CONDUCTIVITY] = 2.0
                        model_part.GetProperties(1).SetTable(KM.TEMPERATURE, KM.CONDUCTIVITY, _table([[0.0, 2.0], [1.0, 2.0]]))
                    lhs, rhs = KM.Matrix(), KM.Vector()
                    element.CalculateLocalSystem(lhs, rhs, process_info)
                    numerical = np.zeros((len(points), len(points)))
                    for j, node in enumerate(element.GetNodes()):
                        value = node.GetSolutionStepValue(unknown)
                        residuals = []
                        for sign in (1.0, -1.0):
                            node.SetSolutionStepValue(unknown, value + sign * 1.0e-6 * scale)
                            element.CalculateRightHandSide(rhs, process_info)
                            residuals.append(np.array(rhs))
                        node.SetSolutionStepValue(unknown, value)
                        numerical[:, j] = (residuals[1] - residuals[0]) / (2.0e-6 * scale)
                    np.testing.assert_allclose(np.array(lhs), numerical, atol=2.0e-6 * np.abs(numerical).max())

    def test_linear(self):
        """With constant properties and Crank-Nicolson, the decay of a sine"""
        k, capacity = 1.5, 6.0
        errors = []
        for n, steps in ((10, 10), (20, 20)):
            _, model_part = _create_grid([np.linspace(0.0, 1.0, n + 1), [0.0, 0.1]])
            _set_properties(model_part.GetProperties(1), ENTHALPY)
            model_part.ProcessInfo[KM.TIME_INTEGRATION_THETA] = 0.5
            for node in model_part.Nodes:
                for step in range(2): node.SetSolutionStepValue(KM.TEMPERATURE, step, math.sin(math.pi * node.X0))
                if node.X0 in (0.0, 1.0): node.Fix(KM.TEMPERATURE)
            strategy = _create_strategy(model_part, False)
            for step in range(steps):
                model_part.CloneTimeStep(0.4 * (step + 1) / steps)
                self.assertTrue(_solve(strategy))
            x, values = _line(model_part, KM.TEMPERATURE)
            errors.append(np.abs(values - math.exp(-math.pi**2 * k / capacity * 0.4) * np.sin(math.pi * x)).max())
        self.assertLess(errors[1], 1.0e-3)
        self.assertGreater(math.log2(errors[0] / errors[1]), 1.9)

    def test_stefan(self):
        """Solidification of a liquid at the melting temperature, with Stefan number 1: the front is s = 2 L sqrt(a t), with L exp(L^2) erf(L) = 1 / sqrt(pi)"""
        L = 0.62006
        self.assertAlmostEqual(L * math.exp(L**2) * math.erf(L) * math.sqrt(math.pi), 1.0, 4)
        time = (0.6 / (2.0 * L))**2
        for interval, steps, tolerance in ((0.02, 400, 0.005), (0.02, 40, 0.01), (0.02, 4, 0.04), (0.002, 100, 0.005)):
            with self.subTest(interval=interval, steps=steps):
                _, model_part = _create_grid([np.linspace(0.0, 1.0, 101), [0.0, 0.01]])
                _set_properties(model_part.GetProperties(1), {"DENSITY" : 1.0, "SPECIFIC_HEAT" : 1.0, "CONDUCTIVITY" : 1.0, "LATENT_HEAT" : 1.0, "MELT_TEMPERATURE_1" : -interval, "MELT_TEMPERATURE_2" : 0.0})
                _initialise(model_part, KM.TEMPERATURE, 0.0)
                wall = [node for node in model_part.Nodes if node.X0 == 0.0]
                for node in wall:
                    node.Fix(KM.TEMPERATURE)
                    for step in range(2): node.SetSolutionStepValue(KM.TEMPERATURE, step, -1.0)
                strategy = _create_strategy(model_part)
                initial, extracted = CDA.NonlinearHeatUtility.CalculateStoredAmount(model_part), 0.0
                iterations = 0
                for step in range(steps):
                    model_part.CloneTimeStep(time * (step + 1) / steps)
                    self.assertTrue(_solve(strategy))
                    iterations += model_part.ProcessInfo[KM.NL_ITERATION_NUMBER]
                    extracted += sum(node.GetSolutionStepValue(KM.REACTION_FLUX) for node in wall) * time / steps
                # The heat balance is exact with any step
                stored = CDA.NonlinearHeatUtility.CalculateStoredAmount(model_part)
                self.assertAlmostEqual(abs(extracted) / (initial - stored), 1.0, 8)
                x, temperature = _line(model_part, KM.TEMPERATURE)
                # The exact position of the end of the solidification, from the slope of the temperature in the front
                front = np.interp(-interval, temperature, x)
                slope = math.exp(-L**2) / (math.sqrt(math.pi * time) * math.erf(L))
                self.assertLess(abs(front / (0.6 - interval / slope) - 1.0), tolerance)
                exact = np.where(x < 0.6, -1.0 + np.array([math.erf(value) for value in x / (2.0 * math.sqrt(time))]) / math.erf(L), 0.0)
                self.assertLess(np.abs(temperature - exact).max(), tolerance + 0.5 * interval)
                self.assertLess(temperature.max(), 1.0e-9) # Without overshoot

    def test_moving_source(self):
        """Solution of Rosenthal for a point source that moves on a half-space, in the frame of the source. One half with symmetry, and a box around the source with the exact temperature"""
        k, capacity, V, q = 30.0, 4.0e6, 5.0e-3, 1500.0
        a = k / capacity
        def exact(node):
            R = math.sqrt(node.X0**2 + node.Y0**2 + node.Z0**2)
            return q / (2.0 * math.pi * k * R) * math.exp(-V * (R + node.X0) / (2.0 * a))
        errors = []
        for n in (1, 2):
            coordinates = [np.linspace(-0.02, 0.01, 15 * n + 1), np.linspace(0.0, 0.01, 5 * n + 1), np.linspace(-0.01, 0.0, 5 * n + 1)]
            _, model_part = _create_grid(coordinates)
            _set_properties(model_part.GetProperties(1), {"DENSITY" : 8000.0, "SPECIFIC_HEAT" : 500.0, "CONDUCTIVITY" : k})
            model_part.ProcessInfo[KM.STATIONARY] = 1
            free = []
            for node in model_part.Nodes:
                node.SetSolutionStepValue(CDA.CONVECTION_VELOCITY, [-V, 0.0, 0.0])
                near = abs(node.X0) < 0.0041 and node.Y0 < 0.0041 and node.Z0 > -0.0041
                if near or node.X0 in (coordinates[0][0], coordinates[0][-1]) or node.Y0 == 0.01 or node.Z0 == -0.01:
                    node.Fix(KM.TEMPERATURE)
                    node.SetSolutionStepValue(KM.TEMPERATURE, exact(node) if node.X0**2 + node.Y0**2 + node.Z0**2 > 0.0 else 0.0)
                else: free.append(node)
            model_part.CloneTimeStep(1.0)
            strategy = _create_strategy(model_part, False, 1.0e-9, 1.0e-9)
            self.assertTrue(_solve(strategy))
            errors.append(max(abs(node.GetSolutionStepValue(KM.TEMPERATURE) - exact(node)) for node in free) / max(exact(node) for node in free))
        self.assertLess(errors[1], 0.03)
        self.assertLess(errors[1], 0.5 * errors[0])

    def test_convection(self):
        """Exact nodal values in one dimension for a high number of Peclet, without oscillations"""
        _, model_part = _create_grid([np.linspace(0.0, 1.0, 11), [0.0, 0.1]])
        _set_properties(model_part.GetProperties(1), {"DENSITY" : 1.0, "SPECIFIC_HEAT" : 1.0, "CONDUCTIVITY" : 0.01})
        model_part.ProcessInfo[KM.STATIONARY] = 1
        for node in model_part.Nodes:
            node.SetSolutionStepValue(CDA.CONVECTION_VELOCITY, [1.0, 0.0, 0.0])
            if node.X0 in (0.0, 1.0): node.Fix(KM.TEMPERATURE)
            if node.X0 == 1.0: node.SetSolutionStepValue(KM.TEMPERATURE, 1.0)
        model_part.CloneTimeStep(1.0)
        self.assertTrue(_solve(_create_strategy(model_part, False)))
        x, values = _line(model_part, KM.TEMPERATURE)
        np.testing.assert_allclose(values, (np.exp(100.0 * (x - 1.0)) - math.exp(-100.0)) / (1.0 - math.exp(-100.0)), atol=1.0e-9)

    def test_drying_half_space(self):
        """Linear diffusion, against the error function, and the law of Granger against the similarity solution"""
        D, time, initial, surface = 1.0e-10, 1.0e7, 120.0, 50.0
        length = math.sqrt(D * time)
        for exponent in (0.0, 0.03):
            with self.subTest(exponent=exponent):
                x = 12.0 * length * np.linspace(0.0, 1.0, 81)**1.5
                _, model_part = _create_grid([x, [0.0, 0.01]], KM.WATER_CONTENT)
                # D is the value of the initial content
                _set_properties(model_part.GetProperties(1), {"DIFFUSION_LAW" : "granger", "DRYING_DIFFUSIVITY" : D * math.exp(-exponent * initial), "DRYING_EXPONENT" : exponent})
                _initialise(model_part, KM.WATER_CONTENT, initial)
                wall = [node for node in model_part.Nodes if node.X0 == 0.0]
                for node in wall:
                    node.Fix(KM.WATER_CONTENT)
                    node.SetSolutionStepValue(KM.WATER_CONTENT, surface)
                strategy = _create_strategy(model_part, True, 1.0e-10, 1.0e-20)
                before, loss = CDA.NonlinearHeatUtility.CalculateStoredAmount(model_part), 0.0
                steps = 200
                for step in range(steps):
                    times = [time * (i / steps)**2 for i in (step, step + 1)]
                    model_part.CloneTimeStep(times[1])
                    self.assertTrue(_solve(strategy))
                    loss += sum(node.GetSolutionStepValue(KM.REACTION_FLUX) for node in wall) * (times[1] - times[0])
                self.assertAlmostEqual(abs(loss) / (before - CDA.NonlinearHeatUtility.CalculateStoredAmount(model_part)), 1.0, 7)
                positions, content = _line(model_part, KM.WATER_CONTENT)
                eta = positions / length
                if exponent == 0.0: exact = surface + (initial - surface) * np.array([math.erf(0.5 * value) for value in eta])
                else:
                    # (d C')' + eta C' / 2 = 0 with d = exp(b (C - C_0)). Shooting for the flux of the surface, with Runge-Kutta
                    def integrate(flux, h=0.005):
                        function = lambda s, y: np.array([y[1] * math.exp(-exponent * (y[0] - initial)), -0.5 * s * y[1] * math.exp(-exponent * (y[0] - initial))])
                        y, result = np.array([surface, flux]), [surface]
                        for i in range(int(12.0 / h)):
                            s = i * h
                            k1 = function(s, y); k2 = function(s + 0.5 * h, y + 0.5 * h * k1); k3 = function(s + 0.5 * h, y + 0.5 * h * k2); k4 = function(s + h, y + h * k3)
                            y = y + h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
                            result.append(y[0])
                            if y[0] > 2.0 * initial: return [3.0 * initial]
                        return result
                    low, high = 0.0, initial
                    for _ in range(50):
                        middle = 0.5 * (low + high)
                        if integrate(middle)[-1] > initial: high = middle
                        else: low = middle
                    exact = np.interp(eta, 0.005 * np.arange(2401), integrate(low))
                np.testing.assert_allclose(content, exact, atol=0.01 * (initial - surface))

    def test_sorption_curve(self):
        """Formulas of the capillary law, written again"""
        for saturation, temperature in ((0.3, 293.15), (0.6, 313.15), (0.95, 333.15)):
            _, model_part = _create_grid([[0.0, 1.0], [0.0, 1.0]], KM.WATER_CONTENT, temperature=temperature)
            _set_properties(model_part.GetProperties(1), dict(CAPILLARY, DIFFUSION_LAW="capillary", INTRINSIC_PERMEABILITY=1.0e-21))
            n, scale, m = (CAPILLARY[name] for name in ("POROSITY", "CAPILLARY_PRESSURE_SCALE", "CAPILLARY_EXPONENT"))
            _initialise(model_part, KM.WATER_CONTENT, saturation * n * 1000.0)
            pressure = lambda S: scale * (S**(-1.0 / m) - 1.0)**(1.0 - m)
            slope = (pressure(saturation - 1.0e-6) - pressure(saturation + 1.0e-6)) / 2.0e-6
            M_RT = 0.01801528 / (8.31446 * temperature)
            humidity = math.exp(-pressure(saturation) * M_RT / 1000.0)
            saturation_pressure = 610.78 * math.exp(17.27 * (temperature - 273.15) / (temperature - 35.85))
            vapour = 2.17e-5 * (temperature / 273.15)**1.88 * n**(4.0 / 3.0) * (1.0 - saturation)**(10.0 / 3.0) * saturation_pressure * humidity / n * (M_RT / 1000.0)**2 * slope
            viscosity = 2.414e-5 * 10.0**(247.8 / (temperature - 140.0))
            liquid = 1.0e-21 / (n * viscosity) * math.sqrt(saturation) * (1.0 - (1.0 - saturation**(1.0 / m))**m)**2 * slope
            element = model_part.Elements[1]
            self.assertAlmostEqual(element.CalculateOnIntegrationPoints(KM.CONDUCTIVITY, model_part.ProcessInfo)[0] / (liquid + vapour), 1.0, 6)
            CDA.NonlinearHeatUtility.CalculateNodalHumidity(model_part)
            self.assertAlmostEqual(model_part.Nodes[1].GetSolutionStepValue(KM.RELATIVE_HUMIDITY), humidity, 12)

    def test_cylinder(self):
        """Weight loss of a cylinder with the exchange with the air, against an independent calculation"""
        radius, height, initial, time = 0.055, 0.02, 120.0, 2.0e7
        diffusion = {"DIFFUSION_LAW" : "granger", "DRYING_DIFFUSIVITY" : 2.0e-12, "DRYING_EXPONENT" : 0.04}
        diffusivity = lambda c: 2.0e-12 * np.exp(0.04 * c)
        B, air = 1.0e-5, 0.5
        for surface, tables, flux in (
                ({"AMBIENT_RELATIVE_HUMIDITY" : air}, [("WATER_CONTENT", "RELATIVE_HUMIDITY", [[0.0, 0.0], [120.0, 1.0]])], lambda c: B * (c / 120.0 - air)),
                ({"AMBIENT_WATER_CONTENT" : 60.0, "INITIAL_WATER_CONTENT" : initial}, [], lambda c: 0.5 * B * (c - 60.0) * (2.0 * initial - 60.0 - c) / (initial - 60.0)**2)):
            with self.subTest(surface=surface):
                radii = radius * (1.0 - np.linspace(1.0, 0.0, 41)**1.5)
                _, model_part = _create_grid([[0.0, height], radii], KM.WATER_CONTENT, "AxisymmetricNonlinearHeatElement")
                _set_properties(model_part.GetProperties(1), diffusion)
                _set_properties(model_part.CreateNewProperties(2), dict(surface, DRYING_SURFACE_COEFFICIENT=B), tables)
                skin = sorted((node for node in model_part.Nodes if node.Y0 == radii[-1]), key=lambda node: node.X0)
                condition = model_part.CreateNewCondition("AxisymmetricDryingFace2D2N", 1, [node.Id for node in skin], model_part.GetProperties(2))
                _initialise(model_part, KM.WATER_CONTENT, initial)
                volume = math.pi * radius**2 * height
                self.assertAlmostEqual(CDA.NonlinearHeatUtility.CalculateStoredAmount(model_part) / (initial * volume), 1.0, 10)
                strategy = _create_strategy(model_part, True, 1.0e-10, 1.0e-20)
                loss, steps = 0.0, 200
                for step in range(steps):
                    model_part.CloneTimeStep(time * (step + 1) / steps)
                    self.assertTrue(_solve(strategy))
                    outward = CDA.NonlinearHeatUtility.CalculateOutwardFlux(model_part)
                    self.assertGreater(outward, 0.0)
                    loss += outward * time / steps
                mean = CDA.NonlinearHeatUtility.CalculateStoredAmount(model_part) / volume
                self.assertAlmostEqual(loss / volume / (initial - mean), 1.0, 7)
                reference = _solve_radial(radius, diffusivity, flux, initial, time, 200, 200)
                self.assertLess(abs((initial - mean) / (initial - reference) - 1.0), 0.01)
                # Without flux in the equilibrium with the air, and the derivative
                lhs, rhs = KM.Matrix(), KM.Vector()
                for content in (60.0, 75.0, 119.0):
                    for node in skin: node.SetSolutionStepValue(KM.WATER_CONTENT, content)
                    self.assertAlmostEqual(CDA.NonlinearHeatUtility.CalculateOutwardFlux(model_part) / (2.0 * math.pi * radius * height * B), flux(content) / B, 10)
                    condition.CalculateLocalSystem(lhs, rhs, model_part.ProcessInfo)
                    self.assertAlmostEqual(np.array(lhs).sum() / (2.0 * math.pi * radius * height * B), (flux(content + 1.0e-3) - flux(content - 1.0e-3)) / 2.0e-3 / B, 7)

    @KratosUnittest.skipIfApplicationsNotAvailable("StructuralMechanicsApplication", "ConstitutiveLawsApplication", "LinearSolversApplication")
    def test_shrinkage_of_a_wall(self):
        """Temperature, drying and stresses in the analysis: the skin of a wall that dries has tension and the core has compression"""
        from KratosMultiphysics.ConvectionDiffusionApplication.convection_diffusion_analysis import ConvectionDiffusionAnalysis
        E, nu, shrinkage, thickness, height, nx, ny = 3.0e10, 0.2, 1.0e-5, 0.1, 0.5, 20, 25
        x = thickness * (1.0 - np.linspace(1.0, 0.0, nx + 1)**1.5)
        get_id = lambda i, j: 1 + i + j * (nx + 1)
        blocks = {
            "ModelPartData" : [], "Properties 0" : [],
            "Nodes" : ["{} {} {} 0.0".format(get_id(i, j), x[i], height * j / ny) for j in range(ny + 1) for i in range(nx + 1)],
            "Elements SmallDisplacementElement2D4N" : ["{} 0 {} {} {} {}".format(1 + i + j * nx, get_id(i, j), get_id(i + 1, j), get_id(i + 1, j + 1), get_id(i, j + 1)) for j in range(ny) for i in range(nx)],
            "Conditions LineLoadCondition2D2N" : ["{} 0 {} {}".format(1 + j, get_id(nx, j), get_id(nx, j + 1)) for j in range(ny)]}
        text = "".join("Begin {}\n{}\nEnd {}\n\n".format(name, "\n".join(lines), name.split()[0]) for name, lines in blocks.items())
        for name, nodes, elements, conditions in (("Wall", (nx + 1) * (ny + 1), nx * ny, 0), ("Skin", [get_id(nx, j) for j in range(ny + 1)], 0, ny), ("Axis", [get_id(0, j) for j in range(ny + 1)], 0, 0), ("Base", [get_id(i, 0) for i in range(nx + 1)], 0, 0)):
            text += "Begin SubModelPart {}\n".format(name)
            for entity, ids in (("Nodes", nodes), ("Elements", elements), ("Conditions", conditions)):
                text += "Begin SubModelPart{0}\n{1}\nEnd SubModelPart{0}\n".format(entity, "\n".join(map(str, ids if isinstance(ids, list) else range(1, ids + 1))))
            text += "End SubModelPart\n\n"
        materials = {
            "structure" : """{"properties" : [{"model_part_name" : "Structure.Wall", "properties_id" : 1, "Material" : {"constitutive_law" : {"name" : "SmallStrainKelvinChainCreepPlaneStrain2DLaw"}, "Variables" : {
                "DENSITY" : 2400.0, "THICKNESS" : 1.0, "YOUNG_MODULUS" : 3.0e10, "POISSON_RATIO" : 0.2, "KELVIN_COMPLIANCES" : [0.0], "KELVIN_TIMES" : [1.0], "DRYING_SHRINKAGE_COEFFICIENT" : 1.0e-5, "INITIAL_WATER_CONTENT" : 120.0}, "Tables" : {}}}]}""",
            "heat" : """{"properties" : [{"model_part_name" : "Heat.Wall", "properties_id" : 2, "Material" : {"Variables" : {"DENSITY" : 2400.0, "SPECIFIC_HEAT" : 900.0, "CONDUCTIVITY" : 2.0}, "Tables" : {}}}]}""",
            "drying" : """{"properties" : [{"model_part_name" : "DryingModelPart.Wall", "properties_id" : 3, "Material" : {"Variables" : {"DIFFUSION_LAW" : "granger", "DRYING_DIFFUSIVITY" : 5.0e-13, "DRYING_EXPONENT" : 0.05,
                "DRYING_ACTIVATION_TEMPERATURE" : 4700.0, "REFERENCE_TEMPERATURE" : 293.15}, "Tables" : {"Sorption" : {"input_variable" : "WATER_CONTENT", "output_variable" : "RELATIVE_HUMIDITY", "data" : [[0.0, 0.0], [120.0, 1.0]]}}}},
                {"model_part_name" : "DryingModelPart.Skin", "properties_id" : 4, "Material" : {"Variables" : {"DRYING_SURFACE_COEFFICIENT" : 1.0e-6, "AMBIENT_RELATIVE_HUMIDITY" : 0.5},
                "Tables" : {"Sorption" : {"input_variable" : "WATER_CONTENT", "output_variable" : "RELATIVE_HUMIDITY", "data" : [[0.0, 0.0], [120.0, 1.0]]}}}}]}"""}
        parameters = KM.Parameters("""{
            "problem_data" : {"problem_name" : "drying_wall", "parallel_type" : "OpenMP", "start_time" : 0.0, "end_time" : 5.0e6, "echo_level" : 0},
            "solver_settings" : {
                "solver_type" : "ThermoMechanicallyCoupled", "domain_size" : 2, "echo_level" : 0,
                "structural_solver_settings" : {"solver_type" : "Static", "model_part_name" : "Structure", "domain_size" : 2, "echo_level" : 0, "analysis_type" : "non_linear",
                    "model_import_settings" : {"input_type" : "mdpa", "input_filename" : "drying_wall_test"}, "material_import_settings" : {"materials_filename" : "drying_wall_test_structure.json"},
                    "time_stepping" : {"time_step" : 2.5e5}, "convergence_criterion" : "residual_criterion", "residual_relative_tolerance" : 1.0e-8, "residual_absolute_tolerance" : 1.0e-4, "max_iteration" : 10, "rotation_dofs" : false},
                "thermal_solver_settings" : {"solver_type" : "transient", "analysis_type" : "non_linear", "model_part_name" : "Heat", "domain_size" : 2, "echo_level" : 0, "transient_parameters" : {"theta" : 1.0, "dynamic_tau" : 0.0, "cross_wind_stabilization_factor" : 0.0},
                    "element_replace_settings" : {"element_name" : "NonlinearHeatElement", "condition_name" : "ThermalFace"},
                    "model_import_settings" : {"input_type" : "use_input_model_part"}, "material_import_settings" : {"materials_filename" : "drying_wall_test_heat.json"},
                    "convergence_criterion" : "residual_criterion", "residual_relative_tolerance" : 1.0e-9, "residual_absolute_tolerance" : 1.0e-9, "max_iteration" : 20, "time_stepping" : {"time_step" : 2.5e5}},
                "drying_solver_settings" : {"solver_type" : "transient", "analysis_type" : "non_linear", "domain_size" : 2, "echo_level" : 0, "transient_parameters" : {"theta" : 1.0, "dynamic_tau" : 0.0, "cross_wind_stabilization_factor" : 0.0}, "line_search" : true,
                    "element_replace_settings" : {"element_name" : "NonlinearHeatElement", "condition_name" : "DryingFace"},
                    "model_import_settings" : {"input_type" : "use_input_model_part"}, "material_import_settings" : {"materials_filename" : "drying_wall_test_drying.json"},
                    "convergence_criterion" : "residual_criterion", "residual_relative_tolerance" : 1.0e-9, "residual_absolute_tolerance" : 1.0e-16, "max_iteration" : 20, "time_stepping" : {"time_step" : 2.5e5}}},
            "processes" : {"processes" : [
                {"python_module" : "assign_scalar_variable_process", "kratos_module" : "KratosMultiphysics", "Parameters" : {"model_part_name" : "Heat", "variable_name" : "TEMPERATURE", "constrained" : false, "value" : 313.15, "interval" : [0.0, 0.0]}},
                {"python_module" : "assign_scalar_variable_process", "kratos_module" : "KratosMultiphysics", "Parameters" : {"model_part_name" : "DryingModelPart", "variable_name" : "WATER_CONTENT", "constrained" : false, "value" : 120.0, "interval" : [0.0, 0.0]}},
                {"python_module" : "assign_vector_variable_process", "kratos_module" : "KratosMultiphysics", "Parameters" : {"model_part_name" : "Structure.Axis", "variable_name" : "DISPLACEMENT", "value" : [0.0, null, null], "constrained" : [true, false, false]}},
                {"python_module" : "assign_vector_variable_process", "kratos_module" : "KratosMultiphysics", "Parameters" : {"model_part_name" : "Structure.Base", "variable_name" : "DISPLACEMENT", "value" : [null, 0.0, null], "constrained" : [false, true, false]}}]}}""")
        with KratosUnittest.WorkFolderScope(".", __file__):
            files = {"drying_wall_test.mdpa" : text, **{"drying_wall_test_{}.json".format(name) : value for name, value in materials.items()}}
            try:
                for name, value in files.items():
                    with open(name, "w") as file: file.write(value)
                model = KM.Model()
                analysis = ConvectionDiffusionAnalysis(model, parameters)
                analysis.Run()
            finally:
                for name in files: kratos_utilities.DeleteFileIfExisting(name)
        structure, drying = model["Structure"], model["DryingModelPart"]
        content = np.array([structure.Nodes[i + 1].GetSolutionStepValue(KM.WATER_CONTENT) for i in range(nx + 1)])
        self.assertGreater(content[0], 110.0)
        self.assertLess(content[-1], 90.0)
        np.testing.assert_allclose([structure.Nodes[i + 1].GetSolutionStepValue(KM.RELATIVE_HUMIDITY) for i in range(nx + 1)], content / 120.0, rtol=1.0e-12)
        self.assertAlmostEqual(structure.Nodes[1].GetSolutionStepValue(KM.TEMPERATURE), 313.15, 8)
        # The flux has the factor of the temperature of the law of Granger
        element = drying.Elements[1]
        mean = sum(node.GetSolutionStepValue(KM.WATER_CONTENT) for node in element.GetNodes()) / 4.0
        exact = 5.0e-13 * math.exp(0.05 * mean) * 313.15 / 293.15 * math.exp(-4700.0 * (1.0 / 313.15 - 1.0 / 293.15))
        self.assertAlmostEqual(np.mean(element.CalculateOnIntegrationPoints(KM.CONDUCTIVITY, drying.ProcessInfo)) / exact, 1.0, 4)
        # Elastic solution far from the ends, where the sections are plane
        position, content_points, stress, width = [], [], [], []
        for i in range(nx):
            element = structure.Elements[i + 1]
            position.append(0.5 * (x[i] + x[i + 1]))
            width.append(x[i + 1] - x[i])
            content_points.append(0.5 * (content[i] + content[i + 1]))
            stress.append(np.mean([vector[1] for vector in element.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, structure.ProcessInfo)]))
        content_points, width, stress = np.array(content_points), np.array(width), np.array(stress)
        exact = E * shrinkage / (1.0 - nu) * (np.dot(content_points, width) / thickness - content_points)
        self.assertLess(stress[0], 0.0)
        self.assertGreater(stress[-1], 0.0)
        np.testing.assert_allclose(stress, exact, atol=0.02 * exact.max())
        self.assertLess(abs(np.dot(stress, width)) / thickness, 1.0e-3 * exact.max())

    def test_wrong_properties(self):
        for message, unknown, values in (
                ("Unknown DIFFUSION_LAW", KM.TEMPERATURE, {"DIFFUSION_LAW" : "other"}),
                ("CONDUCTIVITY must be positive", KM.TEMPERATURE, {"DENSITY" : 1.0, "SPECIFIC_HEAT" : 1.0}),
                ("MELT_TEMPERATURE_2 must be larger", KM.TEMPERATURE, dict(ENTHALPY, LATENT_HEAT=1.0, MELT_TEMPERATURE_1=1.0, MELT_TEMPERATURE_2=1.0)),
                ("need the sorption curve", KM.WATER_CONTENT, {"DIFFUSION_LAW" : "bazant", "DRYING_DIFFUSIVITY" : 1.0, "DRYING_DIFFUSIVITY_RATIO" : 0.1, "DRYING_EXPONENT" : 6.0, "DRYING_CRITICAL_HUMIDITY" : 0.8})):
            with self.subTest(message=message):
                _, model_part = _create_grid([[0.0, 1.0], [0.0, 1.0]], unknown)
                _set_properties(model_part.GetProperties(1), values)
                with self.assertRaisesRegex(Exception, message): _create_strategy(model_part)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
