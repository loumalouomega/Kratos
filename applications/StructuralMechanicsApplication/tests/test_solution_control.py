import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.step_controller import EventStepController, Factory
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_load_stepping_analysis import StructuralMechanicsLoadSteppingAnalysis

from test_rotating_body_and_energy import _run, _settings, _create_grid


class SteppingAnalysis(StructuralMechanicsLoadSteppingAnalysis):
    """The mesh is built by a function, and another one gives the values of each attempt. The steps and their iterations are saved."""

    def __init__(self, model, settings, build, apply):
        self.apply = apply
        self.steps = []
        self.iterations = 0
        super().__init__(model, settings)
        build(model["Structure"])

    def ApplyBoundaryConditions(self):
        super().ApplyBoundaryConditions()
        self.apply(self.model["Structure"], self.time)

    def _SolveAttempt(self, step_controller, model_part):
        is_converged = super()._SolveAttempt(step_controller, model_part)
        self.iterations += model_part.ProcessInfo[KM.NL_ITERATION_NUMBER]
        if is_converged:
            self.steps.append((self.time, model_part.ProcessInfo[KM.NL_ITERATION_NUMBER]))
        return is_converged


def _get_references(model_part, variables):
    """References of each equation, with the objects"""
    settings = KM.Parameters("""{"tolerance" : 1.0e-3, "variables" : %s}""" % variables)
    criterion = KM.ReferenceResidualCriteria(settings)
    solver = KM.SkylineLUFactorizationSolver()
    builder = KM.ResidualBasedBlockBuilderAndSolver(solver)
    strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, KM.ResidualBasedIncrementalUpdateStaticScheme(), criterion, builder, 10, False, False, False)
    strategy.Initialize()
    strategy.InitializeSolutionStep()
    references = np.array(criterion.GetReferences())
    by_name = {(dof.Id(), dof.GetVariable().Name()) : references[dof.EquationId] for dof in builder.GetDofSet()}
    names = [name for name in ("DISPLACEMENT_X", "DISPLACEMENT_Y", "DISPLACEMENT_Z", "ROTATION_X", "ROTATION_Y", "ROTATION_Z") if (1, name) in by_name]
    return np.array([by_name[(node.Id, name)] for node in model_part.Nodes for name in names]), criterion, strategy


class TestReferenceResidualCriteria(KratosUnittest.TestCase):
    def _create(self, element, points, connectivities, law, rotations=False, **properties):
        self.model = KM.Model()
        model_part = self.model.CreateModelPart("mesh")
        model_part.SetBufferSize(2)
        for variable in (KM.DISPLACEMENT, KM.ROTATION, KM.VOLUME_ACCELERATION):
            model_part.AddNodalSolutionStepVariable(variable)
        for i, point in enumerate(points):
            model_part.CreateNewNode(i + 1, *map(float, point))
        dimension = 2 if "2D" in element else 3
        for name in "XYZ"[:dimension]:
            KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + name), model_part)
            if rotations: KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable("ROTATION_" + name), model_part)
        values = model_part.CreateNewProperties(1)
        for name, value in {"YOUNG_MODULUS" : 1000.0, "POISSON_RATIO" : 0.2, "DENSITY" : 1.0, **properties}.items():
            values[KM.KratosGlobals.GetVariable(name)] = value
        values[KM.CONSTITUTIVE_LAW] = law
        model_part.ProcessInfo[KM.DOMAIN_SIZE] = dimension
        for i, ids in enumerate(connectivities):
            model_part.CreateNewElement(element, i + 1, ids, values)
        return model_part

    def test_solids(self):
        # Two rectangles in X with sizes a and b. Gradients integrated with the points of the element
        a, b, h, t = 1.0, 3.0, 2.0, 0.5
        points = [(0, 0, 0), (a, 0, 0), (a + b, 0, 0), (0, h, 0), (a, h, 0), (a + b, h, 0)]
        def integral(l):
            total = 0.0
            for x in (-1, 1):
                for y in (-1, 1):
                    x1, y1 = x / math.sqrt(3.0), y / math.sqrt(3.0)
                    total += 0.25 * l * h * math.hypot(0.25 * (1.0 - y1) * 2.0 / l, 0.25 * (1.0 - x1) * 2.0 / h)
            return total
        model_part = self._create("SmallDisplacementElement2D4N", points, [[1, 2, 5, 4], [2, 3, 6, 5]], SMA.LinearElasticPlaneStress2DLaw(), THICKNESS=t)
        references, _, _ = _get_references(model_part, """{"DISPLACEMENT" : {"reference_stress" : 10.0}}""")
        expected = [integral(a), min(integral(a), integral(b)), integral(b)]
        np.testing.assert_allclose(references.reshape(-1, 2)[:, 0], 10.0 * t * np.array(expected * 2), rtol=1.0e-12)
        # A thin triangle of linear functions, exact
        model_part = self._create("SmallDisplacementElement2D3N", [(0, 0, 0), (4, 0, 0), (0, 1, 0)], [[1, 2, 3]], SMA.LinearElasticPlaneStrain2DLaw())
        references, _, _ = _get_references(model_part, """{"DISPLACEMENT" : {"reference_stress" : 1.0}}""")
        np.testing.assert_allclose(references, np.repeat([2.0 * math.hypot(0.25, 1.0), 0.5, 2.0], 2), rtol=1.0e-12)
        # Axisymmetric
        model_part = self._create("AxisymSmallDisplacementElement2D3N", [(3, 0, 0), (6, 0, 0), (3, 1, 0)], [[1, 2, 3]], SMA.LinearElasticAxisym2DLaw(), THICKNESS=7.0)
        references, _, _ = _get_references(model_part, """{"DISPLACEMENT" : {"reference_stress" : 1.0}}""")
        self.assertAlmostEqual(references[2], 2.0 * math.pi * 4.0 * 1.5 / 3.0, 10)

    def test_shells_and_beams(self):
        points = [(0, 0, 0), (2, 0, 0), (2, 2, 0), (0, 2, 0)]
        model_part = self._create("MITCThickShellElement3D4N", points, [[1, 2, 3, 4]], SMA.ReissnerMindlinShellElasticConstitutiveLaw(), True, THICKNESS=0.1)
        both = """{"DISPLACEMENT" : {"reference_stress" : 5.0}, "ROTATION" : {"%s" : %r}}"""
        by_stress = _get_references(model_part, both % ("reference_stress", 5.0))[0].reshape(-1, 6)
        by_moment = _get_references(model_part, both % ("reference_moment", 5.0 * 0.1**2 / 6.0))[0].reshape(-1, 6)
        np.testing.assert_allclose(by_stress, by_moment, rtol=1.0e-12)
        self.assertAlmostEqual(by_stress[0, 3], by_stress[0, 0] * 0.1 / 6.0, 12)
        # Rectangular section of 0.2 x 0.3
        properties = {"CROSS_AREA" : 0.06, "I22" : 0.3 * 0.2**3 / 12.0, "I33" : 0.2 * 0.3**3 / 12.0, "TORSIONAL_INERTIA" : 1.0e-3}
        model_part = self._create("CrLinearBeamElement3D2N", [(0, 0, 0), (1, 2, 2)], [[1, 2]], SMA.LinearElastic3DLaw(), True, **properties)
        references = _get_references(model_part, both % ("reference_stress", 7.0))[0].reshape(-1, 6)
        np.testing.assert_allclose(references, [[0.3] * 3 + [7.0 * 0.2 * 0.3**2 / 6.0] * 3] * 2, rtol=1.0e-12)
        references = _get_references(model_part, both % ("reference_moment", 7.0))[0].reshape(-1, 6)
        np.testing.assert_allclose(references[:, 3:], 7.0, rtol=1.0e-12)

    def test_other_references(self):
        points = [(0, 0, 0), (2, 0, 0), (2, 2, 0), (0, 2, 0)]
        arguments = ("SmallDisplacementElement2D4N", points, [[1, 2, 3, 4]], SMA.LinearElasticPlaneStress2DLaw())
        model_part = self._create(*arguments, THICKNESS=0.5)
        references = _get_references(model_part, """{"DISPLACEMENT_X" : {"reference_force" : 3.0}, "DISPLACEMENT" : {"reference_source" : 2.0}}""")[0]
        np.testing.assert_allclose(references.reshape(-1, 2), [[3.0, 2.0 * 0.5 * 1.0]] * 4, rtol=1.0e-12)
        references = _get_references(model_part, """{"DISPLACEMENT_X" : {"ignore" : true}, "DISPLACEMENT" : {"reference_force" : 2.0}}""")[0]
        np.testing.assert_allclose(references.reshape(-1, 2), [[0.0, 2.0]] * 4)
        # A node with only a spring has the smallest reference
        model_part.CreateNewNode(5, 2.0, 3.0, 0.0)
        for name in "XY":
            KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + name), model_part)
        spring = model_part.CreateNewProperties(2)
        spring[SMA.NODAL_DISPLACEMENT_STIFFNESS] = KM.Array3([1.0, 1.0, 1.0])
        model_part.CreateNewElement("NodalConcentratedElement2D1N", 2, [5], spring)
        references = _get_references(model_part, """{"DISPLACEMENT" : {"reference_stress" : 1.0}}""")[0]
        self.assertAlmostEqual(references[8], references[:8].min(), 12)
        for variables, message in (("{}", "needs the references"), ("""{"ROTATION" : {"reference_force" : 1.0}}""", "needs a reference for DISPLACEMENT"), ("""{"DISPLACEMENT" : {"stress" : 1.0}}""", "is not valid"),
                                   ("""{"DISPLACEMENT" : {"reference_stress" : -1.0}}""", "must be positive"), ("""{"DISPLACEMENT" : {"reference_stress" : 1.0, "reference_force" : 1.0}}""", "exactly one")):
            with self.assertRaisesRegex(Exception, message):
                _get_references(model_part, variables)

    def _solve_cantilever(self, length_unit, stress_unit, criterion):
        """Large displacements. The same cantilever with any unit"""
        def build(model_part):
            _create_grid(model_part, "TotalLagrangianElement2D4N", 8, 2, 4.0 * length_unit, 0.5 * length_unit, young=1.0e6 * stress_unit, thickness=0.5 * length_unit)
            for node in model_part.Nodes:
                if node.X == 0.0:
                    node.Fix(KM.DISPLACEMENT_X)
                    node.Fix(KM.DISPLACEMENT_Y)
            model_part.CreateNewCondition("PointLoadCondition2D1N", 1, [9], model_part.GetProperties(1))
        def apply(model_part, time):
            model_part.GetNode(9).SetSolutionStepValue(SMA.POINT_LOAD, KM.Array3([0.0, -1000.0 * time * stress_unit * length_unit**2, 0.0]))
        settings = _settings(1.0, 0.25, nonlinear=True)
        solver = settings["solver_settings"]
        solver.AddString("convergence_criterion", criterion)
        if criterion == "reference_residual_criterion":
            solver.AddValue("reference_residual_settings", KM.Parameters("""{"tolerance" : 1.0e-4, "variables" : {"DISPLACEMENT" : {"reference_stress" : %r}}}""" % (1.0e5 * stress_unit)))
        else:
            solver["residual_relative_tolerance"].SetDouble(1.0e-20)
            solver["residual_absolute_tolerance"].SetDouble(1.0e-3)
        solver["max_iteration"].SetInt(30)
        iterations = []
        class Process(KM.Process):
            def ExecuteFinalizeSolutionStep(self):
                iterations.append(model_part_of[0].ProcessInfo[KM.NL_ITERATION_NUMBER])
        model_part_of = []
        from test_rotating_body_and_energy import _Analysis
        model = KM.Model()
        analysis = _Analysis(model, settings, build, apply)
        model_part_of.append(model["Structure"])
        analysis.Initialize()
        analysis._GetListOfProcesses().append(Process())
        analysis.RunSolutionLoop()
        return iterations, model["Structure"].GetNode(9).GetSolutionStepValue(KM.DISPLACEMENT_Y) / length_unit

    def test_units(self):
        # N, m and N, mm
        reference, displacement = self._solve_cantilever(1.0, 1.0, "reference_residual_criterion")
        iterations, other = self._solve_cantilever(1000.0, 1.0e-6, "reference_residual_criterion")
        self.assertEqual(iterations, reference)
        self.assertLess(abs(displacement), 2.5)
        self.assertGreater(abs(displacement), 1.0)
        self.assertLess(abs(other / displacement - 1.0), 1.0e-8)
        # The absolute tolerances do not
        self.assertNotEqual(self._solve_cantilever(1.0, 1.0, "residual_criterion")[0], self._solve_cantilever(1.0e3, 1.0, "residual_criterion")[0])

    def test_constraints(self):
        # Two bars joined by constraints. The residual of the slave is the force of the master
        points = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (1, 0, 0), (2, 0, 0), (2, 1, 0), (1, 1, 0)]
        model_part = self._create("SmallDisplacementElement2D4N", points, [[1, 2, 3, 4], [5, 6, 7, 8]], SMA.LinearElasticPlaneStress2DLaw())
        for node in model_part.Nodes:
            node.Fix(KM.DISPLACEMENT_Y)
            if node.X == 0.0: node.Fix(KM.DISPLACEMENT_X)
            if node.X == 2.0:
                node.Fix(KM.DISPLACEMENT_X)
                node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0.1)
        for i, (master, slave) in enumerate(((2, 5), (3, 8))):
            model_part.CreateNewMasterSlaveConstraint("LinearMasterSlaveConstraint", i + 1, model_part.GetNode(master), KM.DISPLACEMENT_X, model_part.GetNode(slave), KM.DISPLACEMENT_X, 1.0, 0.0)
        _, criterion, strategy = _get_references(model_part, """{"DISPLACEMENT" : {"reference_stress" : 1.0}}""")
        strategy.Predict()
        self.assertTrue(strategy.SolveSolutionStep())
        self.assertLess(criterion.GetNormalizedError(), 1.0e-6)
        self.assertAlmostEqual(model_part.GetNode(5).GetSolutionStepValue(KM.DISPLACEMENT_X), 0.05, 10)
        # Without equilibrium it is not zero
        for node_id in (2, 5):
            model_part.GetNode(node_id).SetSolutionStepValue(KM.DISPLACEMENT_X, 0.06)
        self.assertFalse(strategy.IsConverged())


class TestAdaptiveLinearTolerance(KratosUnittest.TestCase):
    def _solve(self, settings):
        def build(model_part):
            properties = model_part.CreateNewProperties(1)
            properties[KM.YOUNG_MODULUS] = 1.0e6
            properties[KM.POISSON_RATIO] = 0.3
            properties[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw("KirchhoffSaintVenant3DLaw").Clone()
            n = (16, 4, 4)
            number = lambda i, j, k: k * (n[0] + 1) * (n[1] + 1) + j * (n[0] + 1) + i + 1
            for k in range(n[2] + 1):
                for j in range(n[1] + 1):
                    for i in range(n[0] + 1):
                        node = model_part.CreateNewNode(number(i, j, k), 4.0 * i / n[0], 0.5 * j / n[1], 0.5 * k / n[2])
                        if i == 0:
                            for name in "XYZ":
                                node.Fix(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + name))
            for k in range(n[2]):
                for j in range(n[1]):
                    for i in range(n[0]):
                        face = lambda m: [number(i, j, m), number(i + 1, j, m), number(i + 1, j + 1, m), number(i, j + 1, m)]
                        model_part.CreateNewElement("TotalLagrangianElement3D8N", model_part.NumberOfElements() + 1, face(k) + face(k + 1), properties)
            self.tip = number(n[0], n[1], n[2])
            model_part.CreateNewCondition("PointLoadCondition3D1N", 1, [self.tip], properties)
        def apply(model_part, time):
            model_part.GetNode(self.tip).SetSolutionStepValue(SMA.POINT_LOAD, KM.Array3([0.0, 0.0, 300.0]))
        parameters = _settings(1.0, 1.0, nonlinear=True, dimension=3)
        solver = parameters["solver_settings"]
        solver["residual_relative_tolerance"].SetDouble(1.0e-8)
        solver.AddValue("linear_solver_settings", KM.Parameters("""{"solver_type" : "amgcl", "tolerance" : 1.0e-10, "max_iteration" : 1000, "krylov_type" : "cg", "smoother_type" : "spai0", "block_size" : 3}"""))
        solver.AddValue("adaptive_linear_tolerance_settings", KM.Parameters(settings))
        analysis, model_part = _run(parameters, build, apply)
        strategy = analysis._GetSolver()._GetSolutionStrategy()
        self.assertEqual(analysis._GetSolver()._GetLinearSolver().GetTolerance(), 1.0e-10)
        return strategy.GetNumberOfLinearIterations(), model_part.ProcessInfo[KM.NL_ITERATION_NUMBER], model_part.GetNode(self.tip).GetSolutionStepValue(KM.DISPLACEMENT_Z)

    def test_tolerances(self):
        constant = self._solve("""{"maximum_tolerance" : 1.0e-10}""")
        self.assertGreater(constant[2], 0.5)
        for settings in ("""{"gamma" : 0.9}""", """{"gamma" : 0.1, "initial_tolerance" : 0.9, "maximum_tolerance" : 0.9, "maximum_reduction" : 0.4}"""):
            adaptive = self._solve(settings)
            self.assertLess(adaptive[0], 0.7 * constant[0])
            self.assertLess(abs(adaptive[2] / constant[2] - 1.0), 1.0e-6)


class _Monitor:
    def __init__(self, event, predicted):
        self.GetEvent, self.PredictIterations = lambda: event, lambda: predicted


class TestEventStepController(KratosUnittest.TestCase):
    def setUp(self):
        self.model = KM.Model()
        self.model_part = self.model.CreateModelPart("mesh")
        self.model_part.SetBufferSize(2)
        self.model_part.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
        self.model_part.AddNodalSolutionStepVariable(KM.TEMPERATURE)
        self.model_part.CreateNewNode(1, 0.0, 0.0, 0.0)

    def _step(self, controller, time, new_time, converged=True, iterations=3):
        self.model_part.ProcessInfo[KM.DELTA_TIME] = new_time - time
        self.model_part.ProcessInfo[KM.NL_ITERATION_NUMBER] = iterations
        accepted = controller.IsAccepted(self.model_part, converged)
        return accepted, controller.GetNextStep(new_time if accepted else time, accepted)

    def test_cut(self):
        controller = Factory(0.0, 10.0, KM.Parameters("""{"type" : "event_step_controller", "delta_t_min" : 0.05}"""))
        self.assertEqual(controller.GetFirstStep(0.0, 10.0), 10.0)
        self.assertEqual(self._step(controller, 0.0, 10.0, False), (False, 5.0))
        controller.SetMonitor(_Monitor("forecast", 40.0), 10)
        self.assertEqual(self._step(controller, 0.0, 5.0, False), (False, 1.25))
        controller.SetMonitor(_Monitor("local_integration", 40.0), 10)
        self.assertEqual(self._step(controller, 0.0, 1.25, False), (False, 0.625))
        controller.SetMonitor(_Monitor("", 1.0e9), 10)
        self.assertEqual(self._step(controller, 0.0, 0.625, False), (False, 0.3125))
        controller.SetMonitor(_Monitor("", 1.0e4), 10)
        with self.assertRaisesRegex(RuntimeError, "less than the minimum"):
            self._step(controller, 0.0, 0.3125, False)

    def test_growth(self):
        controller = Factory(0.0, 100.0, KM.Parameters("""{"type" : "event_step_controller", "delta_t_init" : 1.0, "delta_t_max" : 5.0, "maximum_growth" : 2.0, "number_of_easy_steps" : 2, "target_iterations" : 16}"""))
        time, times = controller.GetFirstStep(0.0, 100.0), []
        previous = 0.0
        while time < 100.0:
            _, new_time = self._step(controller, previous, time, iterations=3)
            previous, time = time, new_time
            times.append(previous)
        self.assertEqual(times[:8], [1.0, 2.0, 4.0, 6.0, 10.0, 14.0, 19.0, 24.0])
        # Many iterations
        controller.SetInterval(0.0, 1000.0)
        controller.delta_time = 4.0
        self.assertAlmostEqual(self._step(controller, 0.0, 4.0, iterations=63)[1], 4.0 + 4.0 * 0.5, 10)
        # The size is kept for the next interval, and the end is exact without short steps
        controller.SetInterval(1000.0, 1005.0)
        self.assertEqual(controller.GetFirstStep(1000.0, 1005.0), 1002.0)
        self.assertEqual(controller.GetNextStep(1002.0, True), 1003.5)
        self.assertEqual(controller.GetNextStep(1003.5, True), 1005.0)

    def test_limits(self):
        settings = KM.Parameters("""{"type" : "event_step_controller", "delta_t_init" : 1.0, "number_of_easy_steps" : 1, "maximum_growth" : 3.0, "limits" : [
            {"variable" : "DISPLACEMENT", "target" : 0.1, "maximum" : 0.2}, {"variable" : "TEMPERATURE", "target" : 10.0}]}""")
        controller = Factory(0.0, 100.0, settings)
        node = self.model_part.GetNode(1)
        def step(displacement, temperature):
            node.SetSolutionStepValue(KM.DISPLACEMENT, KM.Array3([0.6 * displacement, 0.0, -0.8 * displacement]))
            node.SetSolutionStepValue(KM.TEMPERATURE, 1, 20.0)
            node.SetSolutionStepValue(KM.TEMPERATURE, 20.0 - temperature)
            accepted, time = self._step(controller, 0.0, 1.0)
            controller.delta_time = 1.0
            return accepted, round(time - accepted, 10)
        self.assertEqual(step(0.01, 1.0), (True, 3.0))
        self.assertEqual(step(0.05, 1.0), (True, 2.0))
        self.assertEqual(step(0.05, 8.0), (True, 1.25))
        self.assertEqual(step(0.125, 8.0), (True, 0.8))
        self.assertEqual(step(0.25, 8.0), (False, 0.4))
        self.assertEqual(step(0.05, 40.0), (True, 0.25))
        with self.assertRaisesRegex(Exception, "must be \"nodes\""):
            Factory(0.0, 1.0, KM.Parameters("""{"type" : "event_step_controller", "limits" : [{"variable" : "TEMPERATURE", "location" : "elements"}]}"""))

    def _solve_snap(self, storage, criterion="residual_criterion"):
        """Cantilever with a load that is too large for a step."""
        def build(model_part):
            _create_grid(model_part, "TotalLagrangianElement2D4N", 20, 1, 4.0, 0.1, young=1.0e7)
            for node in model_part.Nodes:
                if node.X == 0.0:
                    node.Fix(KM.DISPLACEMENT_X)
                    node.Fix(KM.DISPLACEMENT_Y)
            model_part.CreateNewCondition("PointLoadCondition2D1N", 1, [21], model_part.GetProperties(1))
        def apply(model_part, time):
            model_part.GetNode(21).SetSolutionStepValue(SMA.POINT_LOAD, KM.Array3([0.0, -3000.0 * time, 0.0]))
        settings = _settings(1.0, 1.0, nonlinear=True)
        settings["solver_settings"]["residual_relative_tolerance"].SetDouble(1.0e-7)
        settings["solver_settings"]["max_iteration"].SetInt(15)
        settings["solver_settings"].AddValue("iteration_monitor_settings", KM.Parameters("""{"maximum_growth" : 1.0e6, "normal_iterations" : 8}"""))
        settings.AddValue("step_controller_settings", KM.Parameters("""{"type" : "event_step_controller", "limits" : [{"variable" : "DISPLACEMENT", "target" : 0.5, "maximum" : 1.0}]}"""))
        settings.AddString("state_storage", storage)
        analysis = SteppingAnalysis(KM.Model(), settings, build, apply)
        analysis.Run()
        return analysis

    def test_analysis(self):
        from pathlib import Path
        memory, serializer = self._solve_snap("memory"), self._solve_snap("serializer")
        Path("serialization.rest").unlink(missing_ok=True)
        self.assertGreater(memory.step_controller.number_of_rejected_steps, 0)
        self.assertEqual(memory.steps, serializer.steps)
        self.assertEqual(memory.steps[-1][0], 1.0)
        displacement = [a.model["Structure"].GetNode(21).GetSolutionStepValue(KM.DISPLACEMENT_Y) for a in (memory, serializer)]
        self.assertAlmostEqual(displacement[0], displacement[1], 9)
        self.assertLess(displacement[0], -2.5)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
