import math
import os

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.energy_balance_process import EnergyBalanceProcess
from KratosMultiphysics.StructuralMechanicsApplication.rotating_body_load_process import RotatingBodyLoadProcess
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis


class _Analysis(StructuralMechanicsAnalysis):
    """The mesh is built by a function, and another one gives the values of each step."""

    def __init__(self, model, settings, build, apply=None):
        self.apply = apply
        super().__init__(model, settings)
        build(model["Structure"])

    def ApplyBoundaryConditions(self):
        super().ApplyBoundaryConditions()
        if self.apply:
            self.apply(self.model["Structure"], self.time)


def _settings(end_time, time_step, dynamic=False, nonlinear=False, dimension=2, processes=(), **others):
    settings = KM.Parameters("""{
        "problem_data" : {"problem_name" : "test", "parallel_type" : "OpenMP", "echo_level" : 0, "start_time" : 0.0, "end_time" : 1.0},
        "solver_settings" : {
            "solver_type" : "static", "analysis_type" : "linear", "model_part_name" : "Structure", "domain_size" : 2, "echo_level" : 0,
            "model_import_settings" : {"input_type" : "use_input_model_part"}, "time_stepping" : {"time_step" : 1.0},
            "residual_relative_tolerance" : 1.0e-12, "residual_absolute_tolerance" : 1.0e-9, "displacement_relative_tolerance" : 1.0e-12, "displacement_absolute_tolerance" : 1.0e-14,
            "max_iteration" : 20, "rotation_dofs" : false
        },
        "processes" : {"list" : []}
    }""")
    solver = settings["solver_settings"]
    settings["problem_data"]["end_time"].SetDouble(end_time - 0.5 * time_step)
    solver["time_stepping"]["time_step"].SetDouble(time_step)
    solver["domain_size"].SetInt(dimension)
    if others.get("temperature"):
        solver.AddValue("auxiliary_variables_list", KM.Parameters("""["TEMPERATURE"]"""))
    if nonlinear:
        solver["analysis_type"].SetString("non_linear")
    if dynamic:
        solver["solver_type"].SetString("dynamic")
        solver.AddString("time_integration_method", "implicit")
        solver.AddString("scheme_type", others.get("scheme", "newmark"))
        solver.AddDouble("rayleigh_alpha", others.get("alpha", 0.0))
        solver.AddDouble("rayleigh_beta", others.get("beta", 0.0))
    for module, parameters in processes:
        process = KM.Parameters("""{"python_module" : "", "kratos_module" : "KratosMultiphysics.StructuralMechanicsApplication", "Parameters" : {}}""")
        process["python_module"].SetString(module)
        process["Parameters"] = KM.Parameters(parameters)
        settings["processes"]["list"].Append(process)
    return settings


def _run(settings, build, apply=None):
    model = KM.Model()
    analysis = _Analysis(model, settings, build, apply)
    analysis.Run()
    return analysis, model["Structure"]


def _create_grid(model_part, element, n_x, n_y, size_x, size_y, origin_x=0.0, **properties):
    values = model_part.CreateNewProperties(1)
    values[KM.YOUNG_MODULUS] = properties.get("young", 1.0e9)
    values[KM.POISSON_RATIO] = properties.get("poisson", 0.3)
    values[KM.DENSITY] = properties.get("density", 1000.0)
    values[KM.CONSTITUTIVE_LAW] = properties.get("law", SMA.LinearElasticPlaneStress2DLaw)()
    if "thickness" in properties:
        values[KM.THICKNESS] = properties["thickness"]
    for j in range(n_y + 1):
        for i in range(n_x + 1):
            model_part.CreateNewNode(j * (n_x + 1) + i + 1, origin_x + size_x * i / n_x, size_y * j / n_y, 0.0)
    for j in range(n_y):
        for i in range(n_x):
            a = j * (n_x + 1) + i + 1
            model_part.CreateNewElement(element, j * n_x + i + 1, [a, a + 1, a + n_x + 2, a + n_x + 1], values)
    return values


class TestRotatingBodyLoad(KratosUnittest.TestCase):
    def _solve_ring(self, inner, outer, n):
        """Thin ring or disc around Y, axisymmetric. Returns the radial positions and the radial and hoop stresses."""
        def build(model_part):
            _create_grid(model_part, "AxisymSmallDisplacementElement2D4N", n, 1, outer - inner, 1.0e-3 * outer, inner, law=SMA.LinearElasticAxisym2DLaw)
            for node in model_part.Nodes:
                if node.Y == 0.0:
                    node.Fix(KM.DISPLACEMENT_Y)
                if node.X == 0.0:
                    node.Fix(KM.DISPLACEMENT_X)
        process = ("rotating_body_load_process", """{"model_part_name" : "Structure", "axis" : [0.0, 2.0, 0.0], "angular_velocity" : 10.0}""")
        _, model_part = _run(_settings(1.0, 1.0, processes=[process]), build)
        result = []
        for element in model_part.Elements:
            stress = element.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, model_part.ProcessInfo)
            result.append((element.GetGeometry().Center().X, sum(s[0] for s in stress) / 4.0, sum(s[2] for s in stress) / 4.0))
        return np.array(result)

    def test_thin_ring(self):
        # rho w^2 r^2
        result = self._solve_ring(1.0, 1.001, 1)
        self.assertLess(abs(result[0, 2] / (1000.0 * 100.0 * 1.0005**2) - 1.0), 1.0e-3)

    def test_solid_disc(self):
        # Center: (3 + nu) / 8 rho w^2 b^2 in both directions
        result = self._solve_ring(0.0, 2.0, 60)
        reference = 1000.0 * 100.0 * 4.0
        r = result[:, 0] / 2.0
        np.testing.assert_allclose(result[:, 1] / reference, 0.4125 * (1.0 - r**2), atol=2.0e-3)
        np.testing.assert_allclose(result[:, 2] / reference, 0.4125 - (1.0 + 3.0 * 0.3) / 8.0 * r**2, atol=2.0e-3)
        self.assertLess(abs(result[0, 1] / reference - 0.4125), 2.0e-3)

    def _create_solid(self, dimension, model):
        model_part = model.CreateModelPart("solid")
        model_part.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
        model_part.AddNodalSolutionStepVariable(KM.VOLUME_ACCELERATION)
        properties = model_part.CreateNewProperties(1)
        properties[KM.DENSITY] = 2.0
        properties[KM.YOUNG_MODULUS] = 100.0
        properties[KM.POISSON_RATIO] = 0.25
        if dimension == 2:
            properties[KM.THICKNESS] = 0.5
            points = [(0.0, 0.0), (2.0, 0.2), (2.1, 1.3), (0.1, 1.0)]
            element, properties[KM.CONSTITUTIVE_LAW] = "SmallDisplacementElement2D4N", SMA.LinearElasticPlaneStress2DLaw()
        else:
            points = [(0.0, 0.0, 0.0), (1.0, 0.1, 0.0), (1.0, 1.0, 0.1), (0.0, 1.1, 0.0), (0.0, 0.0, 1.0), (1.2, 0.0, 1.0), (1.0, 1.0, 1.3), (0.0, 1.0, 1.0)]
            element, properties[KM.CONSTITUTIVE_LAW] = "SmallDisplacementElement3D8N", SMA.LinearElastic3DLaw()
        for i, point in enumerate(points):
            model_part.CreateNewNode(i + 1, *point, *([0.0] if dimension == 2 else []))
        for variable in "XYZ":
            KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + variable), model_part)
        model_part.CreateNewElement(element, 1, list(range(1, len(points) + 1)), properties)
        model_part.ProcessInfo[KM.DELTA_TIME] = 0.1
        return model_part

    def test_condition(self):
        for dimension in (2, 3):
            model = KM.Model()
            model_part = self._create_solid(dimension, model)
            axis = "[0.0, 0.0, 1.0]" if dimension == 2 else "[1.0, 2.0, -2.0]"
            common = """{"model_part_name" : "solid", "angular_velocity" : "3.0 + 2.0 * t", "use_angular_acceleration" : true, "center" : [0.5, -0.3, 0.1], "axis" : %s, "large_displacement" : %s}"""
            # Without displacements it is the same load as the one of the nodes
            nodal = RotatingBodyLoadProcess(model, KM.Parameters(common % (axis, "false")))
            nodal.ExecuteInitialize()
            element = model_part.GetElement(1)
            element.Initialize(model_part.ProcessInfo)
            expected, force, matrix = KM.Vector(), KM.Vector(), KM.Matrix()
            element.CalculateRightHandSide(expected, model_part.ProcessInfo)
            process = RotatingBodyLoadProcess(model, KM.Parameters(common % (axis, "true")))
            process.ExecuteInitialize()
            condition = model["solid.rotating_body_load"].GetCondition(1)
            self.assertEqual(model_part.NumberOfConditions(), 1)
            condition.CalculateLocalSystem(matrix, force, model_part.ProcessInfo)
            # The element uses less points than the exact mass
            total = np.array(expected).reshape(-1, dimension).sum(axis=0)
            np.testing.assert_allclose(np.array(force).reshape(-1, dimension).sum(axis=0), total, rtol=1.0e-9)
            # The matrix is the derivative of the force, which is linear
            for i, node in enumerate(model_part.Nodes):
                for k in range(dimension):
                    variable = KM.KratosGlobals.GetVariable("DISPLACEMENT_" + "XYZ"[k])
                    node.SetSolutionStepValue(variable, 1.0)
                    other = KM.Vector()
                    condition.CalculateRightHandSide(other, model_part.ProcessInfo)
                    node.SetSolutionStepValue(variable, 0.0)
                    np.testing.assert_allclose(np.array(force) - np.array(other), np.array(matrix)[:, dimension * i + k], atol=1.0e-9)
            # Only solids
            with self.assertRaises(Exception):
                RotatingBodyLoadProcess(model, KM.Parameters("""{"model_part_name" : "solid", "axis" : [0.0, 0.0, 0.0]}"""))

    def test_critical_speed(self):
        # A mass on elastic supports: the stiffness is singular when the speed is the frequency without rotation
        model = KM.Model()
        model_part = self._create_solid(2, model)
        element = model_part.GetElement(1)
        element.Initialize(model_part.ProcessInfo)
        condition = SMA.RotatingBodyLoadUtility.CreateConditions(model_part, "load").GetCondition(1)
        matrix, mass, rotation, force = KM.Matrix(), KM.Matrix(), KM.Matrix(), KM.Vector()
        element.CalculateLocalSystem(matrix, force, model_part.ProcessInfo)
        element.CalculateMassMatrix(mass, model_part.ProcessInfo)
        stiffness = np.array(matrix)[4:, 4:]
        frequency = math.sqrt(min(np.linalg.eigvals(np.linalg.solve(np.array(mass)[4:, 4:], stiffness)).real))
        for factor, sign in ((0.9, 1.0), (1.1, -1.0)):
            condition.SetValue(KM.ANGULAR_VELOCITY, KM.Array3([0.0, 0.0, factor * frequency]))
            condition.CalculateLeftHandSide(rotation, model_part.ProcessInfo)
            smallest = min(np.linalg.eigvalsh(stiffness + np.array(rotation)[4:, 4:]))
            self.assertGreater(sign * smallest, 0.0)

    def test_large_displacement(self):
        # Rod in radial direction with large stretches: f' + rho w^2 (X + u) = 0 with f = E A (u' + 3/2 u'^2 + 1/2 u'^3)
        young, density, speed, length = 1000.0, 1.0, 12.0, 1.0
        def build(model_part):
            _create_grid(model_part, "TotalLagrangianElement2D4N", 40, 1, length, 0.01, young=young, density=density, poisson=0.0)
            for node in model_part.Nodes:
                node.Fix(KM.DISPLACEMENT_Y)
                if node.X == 0.0:
                    node.Fix(KM.DISPLACEMENT_X)
        process = ("rotating_body_load_process", """{"model_part_name" : "Structure", "angular_velocity" : "%r * t", "large_displacement" : true}""" % speed)
        analysis, model_part = _run(_settings(1.0, 0.25, nonlinear=True, processes=[process]), build)
        tip = model_part.GetNode(41).GetSolutionStepValue(KM.DISPLACEMENT_X)
        # Shooting with the strain in the axis
        def shoot(strain, n=4000):
            h, u, e = length / n, 0.0, strain
            def derivative(x, u, e):
                return e, -density * speed**2 * (x + u) / (young * (1.0 + 3.0 * e + 1.5 * e**2))
            for i in range(n):
                x = i * h
                k1 = derivative(x, u, e)
                k2 = derivative(x + 0.5 * h, u + 0.5 * h * k1[0], e + 0.5 * h * k1[1])
                u, e = u + h * k2[0], e + h * k2[1]
            return u, e
        low, high = 0.0, 1.0
        for _ in range(60):
            middle = 0.5 * (low + high)
            low, high = (middle, high) if shoot(middle)[1] < 0.0 else (low, middle)
        reference = shoot(low)[0]
        self.assertGreater(reference, 0.04)
        self.assertLess(abs(tip / reference - 1.0), 2.0e-3)
        # Quadratic convergence, and a fast one
        self.assertLessEqual(model_part.ProcessInfo[KM.NL_ITERATION_NUMBER], 6)


class TestEnergyBalance(KratosUnittest.TestCase):
    def _build_cantilever(self, model_part, element="SmallDisplacementElement2D4N"):
        _create_grid(model_part, element, 4, 2, 4.0, 1.0, young=1.0e6, density=100.0, thickness=0.5)
        for node in model_part.Nodes:
            if node.X == 0.0:
                node.Fix(KM.DISPLACEMENT_X)
                node.Fix(KM.DISPLACEMENT_Y)
        model_part.CreateNewCondition("PointLoadCondition2D1N", 1, [5], model_part.GetProperties(1))

    @staticmethod
    def _get_energies(analysis):
        return [process for process in analysis._GetListOfProcesses() if isinstance(process, EnergyBalanceProcess)][0].history

    def _solve_dynamics(self, load=lambda t: -50.0 * t, acceleration=0.0, motion=0.0, **others):
        def apply(model_part, time):
            model_part.GetNode(5).SetSolutionStepValue(SMA.POINT_LOAD, KM.Array3([0.0, load(time), 0.0]))
            for node in model_part.Nodes:
                node.SetSolutionStepValue(KM.VOLUME_ACCELERATION, KM.Array3([0.0, acceleration * time, 0.0]))
                if node.X0 == 0.0:
                    node.SetSolutionStepValue(KM.DISPLACEMENT_Y, motion * time**3)
        element = others.pop("element", "SmallDisplacementElement2D4N")
        file_name = others.pop("file", "")
        settings = _settings(0.5, 0.01, dynamic=True, nonlinear=True, processes=[("energy_balance_process", """{"model_part_name" : "Structure", "output_file" : "%s"}""" % file_name)], **others)
        analysis, model_part = _run(settings, lambda model_part: self._build_cantilever(model_part, element), apply)
        return self._get_energies(analysis), model_part

    def test_elastic_dynamics(self):
        file_name = "energy_balance_test.txt"
        history, model_part = self._solve_dynamics(acceleration=3.0, motion=2.0, file=file_name)
        self.assertEqual(len(history), 50)
        last = history[-1]
        for name in ("kinetic", "strain", "external"):
            self.assertGreater(abs(last[name]), 0.01)
        for values in history:
            self.assertLess(abs(values["residual"]), 1.0e-6 * abs(last["external"]))
            self.assertLess(abs(values["dissipated"]), 1.0e-6 * abs(last["external"]))
        table = np.loadtxt(file_name)
        self.assertEqual(table.shape, (50, 9))
        self.assertAlmostEqual(table[-1, 1], last["kinetic"], 9)
        os.remove(file_name)

    def test_damping(self):
        history, _ = self._solve_dynamics(alpha=0.5, beta=1.0e-3)
        last = history[-1]
        self.assertGreater(last["damping"], 0.01 * last["external"])
        self.assertLess(abs(last["residual"]), 1.0e-3 * last["external"])

    def test_numerical_dissipation(self):
        # Load at the beginning, and free vibration later
        load = lambda t: -500.0 if t < 0.015 else 0.0
        bossak = self._solve_dynamics(load, scheme="bossak")[0]
        newmark = self._solve_dynamics(load)[0]
        # From the second step, with the same forces
        change = [(h[-1]["kinetic"] + h[-1]["internal"]) / (h[3]["kinetic"] + h[3]["internal"]) for h in (bossak, newmark)]
        self.assertLess(change[0], 0.99)
        self.assertLess(abs(change[1] - 1.0), 1.0e-6)
        self.assertLess(bossak[-1]["residual"] - bossak[3]["residual"], 0.0)

    def test_large_displacement(self):
        history, model_part = self._solve_dynamics(lambda t: -4000.0 * t, element="TotalLagrangianElement2D4N")
        self.assertGreater(abs(model_part.GetNode(5).GetSolutionStepValue(KM.DISPLACEMENT_Y)), 0.3)
        last = history[-1]
        self.assertLess(abs(last["residual"]), 1.0e-2 * last["external"])

    def test_contact_column(self):
        # The conditions of the model part of the contact are in their own column
        def build(model_part):
            self._build_cantilever(model_part)
            model_part.CreateSubModelPart("Contact").AddConditions([1])
        def apply(model_part, time):
            model_part.GetNode(5).SetSolutionStepValue(SMA.POINT_LOAD, KM.Array3([0.0, -10.0 * time, 0.0]))
        process = ("energy_balance_process", """{"model_part_name" : "Structure", "contact_model_part_name" : "Structure.Contact"}""")
        analysis, _ = _run(_settings(1.0, 0.5, processes=[process]), build, apply)
        last = self._get_energies(analysis)[-1]
        self.assertEqual(last["external"], 0.0)
        self.assertLess(abs(last["contact"] + last["strain"]), 1.0e-9 * last["strain"])
        self.assertLess(abs(last["residual"]), 1.0e-9 * last["strain"])

    def test_rotating_load(self):
        # The load of the conditions is external
        speed = 5.0
        def build(model_part):
            self._build_cantilever(model_part, "TotalLagrangianElement2D4N")
        def apply(model_part, time):
            model_part.GetNode(5).SetSolutionStepValue(SMA.POINT_LOAD, KM.Array3([2000.0 * time, 0.0, 0.0]))
        processes = [("energy_balance_process", """{"model_part_name" : "Structure"}"""),
                     ("rotating_body_load_process", """{"model_part_name" : "Structure", "large_displacement" : true, "angular_velocity" : "%r * t"}""" % speed)]
        analysis, model_part = _run(_settings(1.0, 0.25, nonlinear=True, processes=processes), build, apply)
        self.assertEqual(model_part.NumberOfConditions(), 9)
        last = self._get_energies(analysis)[-1]
        self.assertGreater(last["strain"], 1.0)
        self.assertLess(abs(last["residual"]), 1.0e-9 * last["external"])


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
