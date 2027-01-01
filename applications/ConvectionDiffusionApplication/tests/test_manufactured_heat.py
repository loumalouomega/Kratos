import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.ConvectionDiffusionApplication as CDA
import KratosMultiphysics.kratos_utilities as kratos_utilities

try:
    import sympy as sp
    from KratosMultiphysics import manufactured_solutions as ms
    x, y, z = ms.coordinates
    t = ms.time
    sympy_available = True
except ImportError:
    sympy_available = False


def _create_model_part(dimension):
    model = KM.Model()
    model_part = model.CreateModelPart("Main")
    for variable in (KM.TEMPERATURE, KM.REACTION_FLUX, KM.CONDUCTIVITY, KM.HEAT_FLUX, KM.FACE_HEAT_FLUX, KM.DENSITY, KM.SPECIFIC_HEAT, KM.VELOCITY): model_part.AddNodalSolutionStepVariable(variable)
    model_part.SetBufferSize(2)
    model_part.ProcessInfo[KM.DOMAIN_SIZE] = dimension
    settings = KM.ConvectionDiffusionSettings()
    settings.SetUnknownVariable(KM.TEMPERATURE)
    settings.SetReactionVariable(KM.REACTION_FLUX)
    settings.SetDiffusionVariable(KM.CONDUCTIVITY)
    settings.SetVolumeSourceVariable(KM.HEAT_FLUX)
    settings.SetSurfaceSourceVariable(KM.FACE_HEAT_FLUX)
    settings.SetDensityVariable(KM.DENSITY)
    settings.SetSpecificHeatVariable(KM.SPECIFIC_HEAT)
    settings.SetVelocityVariable(KM.VELOCITY)
    model_part.ProcessInfo[KM.CONVECTION_DIFFUSION_SETTINGS] = settings
    return model, model_part


def _set_values(model_part, variable, values):
    for node, value in zip(model_part.Nodes, values): node.SetSolutionStepValue(variable, float(value))


def _create_strategy(model_part):
    solver = KM.SkylineLUFactorizationSolver()
    if kratos_utilities.CheckIfApplicationsAvailable("LinearSolversApplication"):
        import KratosMultiphysics.LinearSolversApplication as LSA
        solver = LSA.SparseLUSolver()
    strategy = KM.ResidualBasedLinearStrategy(model_part, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.ResidualBasedBlockBuilderAndSolver(solver), False, False, False, False)
    strategy.SetEchoLevel(0)
    return strategy


def _get_points(model_part):
    return np.array([[node.X0, node.Y0, node.Z0] for node in model_part.Nodes])


def _solve_steady(problem, element_name, number_of_nodes, divisions, distortion, condition, conductivity=None):
    """Exact temperature in the boundary, and the exact flux in the face x = 1"""
    _, model_part = _create_model_part(problem.dimension)
    boundary = ms.CreateUnitMesh(model_part, element_name, number_of_nodes, divisions, model_part.CreateNewProperties(1), problem.dimension, distortion, *condition)
    KM.VariableUtils().AddDof(KM.TEMPERATURE, KM.REACTION_FLUX, model_part)
    points = _get_points(model_part)
    _set_values(model_part, KM.CONDUCTIVITY, problem.conductivity(points))
    _set_values(model_part, KM.HEAT_FLUX, problem.source(points))
    _set_values(model_part, KM.FACE_HEAT_FLUX, problem.flux(points)[:, 0])
    exact = problem.value(points)
    for node in boundary:
        node.Fix(KM.TEMPERATURE)
        node.SetSolutionStepValue(KM.TEMPERATURE, float(exact[node.Id - 1]))
    strategy = _create_strategy(model_part)
    strategy.Solve()
    if conductivity is not None:
        # Conductivity of the computed temperature
        for _ in range(12):
            for node in model_part.Nodes: node.SetSolutionStepValue(KM.CONDUCTIVITY, conductivity(node.GetSolutionStepValue(KM.TEMPERATURE)))
            strategy.Solve()
    return ms.CalculateErrors(model_part, KM.TEMPERATURE, problem)


def _solve_transient(problem, element_name, number_of_nodes, divisions, number_of_steps, theta, heat_capacity, source_at_theta=True, final_time=1.0):
    """The source of the element is the one of the new step in all the step, so for a second order scheme the value has to be the one of the instant n + theta"""
    _, model_part = _create_model_part(2)
    boundary = ms.CreateUnitMesh(model_part, element_name, number_of_nodes, divisions, model_part.CreateNewProperties(1), 2)
    KM.VariableUtils().AddDof(KM.TEMPERATURE, KM.REACTION_FLUX, model_part)
    points = _get_points(model_part)
    model_part.ProcessInfo[KM.TIME_INTEGRATION_THETA] = theta
    model_part.ProcessInfo[KM.DYNAMIC_TAU] = 1.0
    h = final_time / number_of_steps
    _set_values(model_part, KM.TEMPERATURE, problem.value(points, 0.0))
    _set_values(model_part, KM.CONDUCTIVITY, problem.conductivity(points))
    for node in model_part.Nodes:
        node.SetSolutionStepValue(KM.DENSITY, 1.0)
        node.SetSolutionStepValue(KM.SPECIFIC_HEAT, heat_capacity)
    for node in boundary: node.Fix(KM.TEMPERATURE)
    strategy = _create_strategy(model_part)
    for step in range(1, number_of_steps + 1):
        time = step * h
        model_part.CloneTimeStep(time)
        model_part.ProcessInfo[KM.DELTA_TIME] = h
        _set_values(model_part, KM.HEAT_FLUX, problem.source(points, time - (1.0 - theta) * h if source_at_theta else time))
        exact = problem.value(points, time)
        for node in boundary: node.SetSolutionStepValue(KM.TEMPERATURE, float(exact[node.Id - 1]))
        strategy.Solve()
    return ms.CalculateErrors(model_part, KM.TEMPERATURE, problem, time)


@KratosUnittest.skipUnless(sympy_available, "SymPy is not available")
class TestManufacturedHeat(KratosUnittest.TestCase):

    def test_steady(self):
        """Conductivity that changes in the space"""
        cases = (("LaplacianElement2D3N", 2, 3, 1, (8, 16), ("FluxCondition2D2N", 2)), ("LaplacianElement3D4N", 3, 4, 1, (4, 8), ("FluxCondition3D3N", 3)),
            ("LaplacianElement3D8N", 3, 8, 1, (4, 8), ("FluxCondition3D4N", 4)), ("LaplacianElement3D27N", 3, 27, 2, (2, 4), (None, None)))
        for name, dimension, nodes, degree, divisions, condition in cases:
            temperature = sp.sin(2 * x + y) * sp.exp(y) + (sp.cos(3 * z) * x if dimension == 3 else 0)
            problem = ms.ManufacturedHeat(temperature, 1 + x / 2 + y * y, dimension=dimension)
            for distortion in (0.0, 0.02):
                errors = np.array([_solve_steady(problem, name, nodes, n, distortion, condition) for n in divisions])
                orders = [ms.CalculateOrders([1.0 / n for n in divisions], errors[:, i])[0] for i in range(2)]
                with self.subTest(element=name, distortion=distortion):
                    self.assertGreater(orders[0], degree + 0.7)
                    self.assertGreater(orders[1], degree - 0.3)

    def test_conductivity_of_the_temperature(self):
        conductivity = lambda temperature: 1 + temperature / 4
        problem = ms.ManufacturedHeat(1 + sp.sin(2 * x + y) * sp.exp(y) / 2, conductivity)
        errors = np.array([_solve_steady(problem, "LaplacianElement2D3N", 3, n, 0.0, ("FluxCondition2D2N", 2), conductivity) for n in (8, 16)])
        self.assertGreater(ms.CalculateOrders([2.0, 1.0], errors[:, 0])[0], 1.8)
        self.assertGreater(ms.CalculateOrders([2.0, 1.0], errors[:, 1])[0], 0.9)

    def test_field_in_the_space(self):
        problem = ms.ManufacturedHeat(1 + 2 * x - 3 * y, 2)
        self.assertLess(max(_solve_steady(problem, "LaplacianElement2D3N", 3, 4, 0.05, ("FluxCondition2D2N", 2))), 1.0e-12)

    def test_wrong_factor(self):
        """The method detects a small error of the equations: with a source 5 % larger there is not convergence"""
        problem = ms.ManufacturedHeat(sp.sin(2 * x + y) * sp.exp(y))
        source = problem.source
        problem.source = lambda *arguments: 1.05 * source(*arguments)
        errors = [_solve_steady(problem, "LaplacianElement2D3N", 3, n, 0.0, (None, None))[0] for n in (8, 16, 32)]
        self.assertLess(ms.CalculateOrders([4.0, 2.0, 1.0], errors)[-1], 1.0)

    def test_transient_in_the_space(self):
        problem = ms.ManufacturedHeat(sp.sin(2 * x + y) * sp.exp(y) * (1 + t), 1, 2.0)
        # Linear in the time, so the integrator is exact
        for name, nodes in (("EulerianConvDiff2D3N", 3), ("EulerianConvDiff2D4N", 4)):
            errors = np.array([_solve_transient(problem, name, nodes, n, 4, 0.5, 2.0) for n in (8, 16)])
            with self.subTest(element=name):
                self.assertGreater(ms.CalculateOrders([2.0, 1.0], errors[:, 0])[0], 1.7)
                self.assertGreater(ms.CalculateOrders([2.0, 1.0], errors[:, 1])[0], 0.7)

    def test_transient_in_the_time(self):
        """Temperature linear in the space, without error of the mesh"""
        problem = ms.ManufacturedHeat((x + 2 * y) * sp.sin(5 * t), 0.1, 2.0)
        for theta, source_at_theta, order in ((0.5, True, 2), (1.0, True, 1), (0.5, False, 1)):
            errors = [_solve_transient(problem, "EulerianConvDiff2D3N", 3, 3, n, theta, 2.0, source_at_theta)[0] for n in (20, 40)]
            with self.subTest(theta=theta, source_at_theta=source_at_theta):
                self.assertAlmostEqual(ms.CalculateOrders([2.0, 1.0], errors)[0], order, delta=0.15)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
