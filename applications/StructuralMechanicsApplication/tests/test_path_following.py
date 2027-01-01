import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

from test_arc_length_snap_through import HALF_SPAN, RISE, YOUNG_MODULUS, AREA, REFERENCE_LOAD, AnalyticLoad, TestArcLengthSnapThrough

LIMIT_LOAD = 2.0 / 3.0**1.5 * YOUNG_MODULUS * AREA * RISE**3 / (HALF_SPAN**2 + RISE**2)**1.5
VARIABLES = (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z)
REACTIONS = (KM.REACTION_X, KM.REACTION_Y, KM.REACTION_Z)


def CreateStrategy(model_part, settings, tolerance=1.0e-10):
    """Path-following strategy with the criterion of the residual"""
    parameters = KM.Parameters(settings)
    strategy = KM.PathFollowingStrategy(model_part, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.ResidualCriteria(tolerance, 1.0e-9), KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver()), parameters)
    strategy.Initialize()
    return strategy


def SolveStep(strategy, model_part):
    model_part.CloneTimeStep(model_part.ProcessInfo[KM.TIME] + 1.0)
    strategy.InitializeSolutionStep()
    strategy.Predict()
    is_converged = strategy.SolveSolutionStep()
    strategy.FinalizeSolutionStep()
    return is_converged


class PathAnalysis(StructuralMechanicsAnalysis):
    """The truss of the arc length tests. As the processes do, the load has the reference value at the start of each step"""
    def __init__(self, model, parameters):
        super().__init__(model, parameters)
        self.path = []

    def ApplyBoundaryConditions(self):
        super().ApplyBoundaryConditions()
        self.model["Structure"].GetCondition(1).SetValue(SMA.POINT_LOAD, KM.Vector([0.0, -REFERENCE_LOAD, 0.0]))

    def OutputSolutionStep(self):
        super().OutputSolutionStep()
        model_part = self.model["Structure"]
        self.path.append((-model_part.GetNode(2).GetSolutionStepValue(KM.DISPLACEMENT_Y), -model_part.GetCondition(1).GetValue(SMA.POINT_LOAD)[1]))


class TestPathFollowing(KratosUnittest.TestCase):
    def _run_truss(self, constraint, steps, other="", solver=""):
        parameters = KM.Parameters("""{
            "problem_data"    : {"problem_name" : "snap_through", "parallel_type" : "OpenMP", "echo_level" : 0, "start_time" : 0.0, "end_time" : %f},
            "solver_settings" : {
                "solver_type"               : "Static",
                "model_part_name"           : "Structure",
                "domain_size"               : 3,
                "echo_level"                : 0,
                "analysis_type"             : "non_linear",
                "model_import_settings"     : { "input_type" : "use_input_model_part" },
                "time_stepping"             : { "time_step" : 1.0 },
                "solving_strategy_settings" : {
                    "type"              : "path_following",
                    "advanced_settings" : {"loads_sub_model_part_list" : ["Load"], "loads_variable_list" : ["POINT_LOAD"], "initial_load_factor" : 1.0, "constraint" : %s %s}
                },
                "convergence_criterion"       : "residual_criterion",
                "residual_relative_tolerance" : 1.0e-10,
                "residual_absolute_tolerance" : 1.0e-8,
                "max_iteration"               : 30,
                "linear_solver_settings"      : { "solver_type" : "%s" }
            },
            "processes"        : {},
            "output_processes" : {}
        }""" % (steps - 0.5, constraint, other, solver or "skyline_lu_factorization"))
        analysis = PathAnalysis(KM.Model(), parameters)
        TestArcLengthSnapThrough._FillModelPart(self, analysis.model["Structure"])
        analysis.Run()
        return analysis

    def _check_truss(self, path):
        for deflection, load in path: self.assertAlmostEqual(load, AnalyticLoad(deflection), delta=1.0e-6 * LIMIT_LOAD)
        deflections, loads = np.array(path).T
        self.assertTrue(np.all(np.diff(deflections) > 0.0))
        self.assertGreater(deflections[-1], 2.2 * RISE)
        self.assertGreater(loads[-1], LIMIT_LOAD)
        self.assertLess(loads.min(), -0.9 * LIMIT_LOAD)

    def test_snap_through(self):
        """Each control passes through both limit points of the truss"""
        limits = ', "maximum_step_factor" : 20.0, "maximum_step_growth" : 1.5'
        for constraint in ('{"type" : "arc_length"}', '{"type" : "arc_length", "load_scale" : 1.0e-5}', '{"type" : "arc_length", "variables" : ["DISPLACEMENT_Y"]}',
                           '{"type" : "dof", "terms" : [{"model_part_name" : "Load", "variable" : "DISPLACEMENT_Y", "weight" : -1.0}]}'):
            with self.subTest(constraint=constraint): self._check_truss(self._run_truss(constraint, 60, limits).path)

    def test_solver_without_reused_factorisation(self):
        """An iterative solver gives the same path"""
        constraint, other = '{"type" : "arc_length"}', ', "maximum_step_factor" : 20.0'
        np.testing.assert_allclose(self._run_truss(constraint, 20, other, "amgcl").path, self._run_truss(constraint, 20, other).path, rtol=1.0e-5)

    def test_critical_points(self):
        """The limit points are detected, and the number of negative pivots between them is one"""
        analysis = self._run_truss('{"type" : "arc_length"}', 0.6, ', "detect_critical_points" : true, "maximum_step_factor" : 5.0')
        strategy, model_part = analysis._GetSolver()._GetSolutionStrategy(), analysis.model["Structure"]
        points, limits = [], RISE * (1.0 + np.array([-1.0, 1.0]) / 3.0**0.5)
        while analysis.path[-1][0] < 2.1 * RISE:
            analysis.time = analysis._AdvanceTime()
            analysis.InitializeSolutionStep()
            analysis._GetSolver().Predict()
            self.assertTrue(analysis._GetSolver().SolveSolutionStep())
            analysis.FinalizeSolutionStep()
            analysis.OutputSolutionStep()
            if strategy.GetCriticalPoint(): points.append((strategy.GetCriticalPoint(), strategy.GetNumberOfNegativePivots(), analysis.path[-2][0], analysis.path[-1][0]))
        self.assertEqual([point[:2] for point in points], [("limit_point", 1), ("limit_point", 0)])
        # The detection uses the matrix of the last iteration, so the tolerance is one step
        for limit, (_, _, before, after) in zip(limits, points): self.assertTrue(before - (after - before) < limit < after)

    def _create_column(self, imperfection, elements=8):
        """Cantilever of trusses with diagonals, which buckles as a beam"""
        model = KM.Model()
        model_part = model.CreateModelPart("main")
        self.model = model
        model_part.ProcessInfo[KM.DOMAIN_SIZE] = 2
        for variable in (KM.DISPLACEMENT, KM.REACTION, KM.VOLUME_ACCELERATION, SMA.POINT_LOAD): model_part.AddNodalSolutionStepVariable(variable)
        model_part.SetBufferSize(3)
        properties = model_part.CreateNewProperties(1)
        properties[KM.YOUNG_MODULUS], properties[KM.POISSON_RATIO], properties[KM.THICKNESS] = 1.0e4, 0.0, 1.0
        properties[KM.CONSTITUTIVE_LAW] = SMA.LinearElasticPlaneStress2DLaw()
        length, height = 20.0, 1.0
        rows = 2 * elements + 1
        for i in range(rows):
            for j in range(3): model_part.CreateNewNode(3 * i + j + 1, height * (0.5 * j - 0.5) + imperfection * (1.0 - np.cos(0.5 * np.pi * i / (rows - 1))), length * i / (rows - 1), 0.0)
        for e in range(elements):
            n = lambda i, j: 3 * (2 * e + i) + j + 1
            model_part.CreateNewElement("TotalLagrangianElement2D9N", e + 1, [n(0, 0), n(0, 2), n(2, 2), n(2, 0), n(0, 1), n(1, 2), n(2, 1), n(1, 0), n(1, 1)], properties)
        for variable, reaction in zip(VARIABLES, REACTIONS): KM.VariableUtils().AddDof(variable, reaction, model_part)
        for node in model_part.Nodes:
            node.Fix(KM.DISPLACEMENT_Z)
            if node.Y0 == 0.0:
                node.Fix(KM.DISPLACEMENT_Y)
                node.Fix(KM.DISPLACEMENT_X)
        top = model_part.CreateSubModelPart("top")
        top.AddNodes([3 * (rows - 1) + j for j in (1, 2, 3)])
        for k, (node, load) in enumerate(zip(top.Nodes, (1.0, 4.0, 1.0))):
            top.CreateNewCondition("PointLoadCondition2D1N", k + 1, [node.Id], properties)
            node.SetSolutionStepValue(SMA.POINT_LOAD, [0.0, -load / 6.0, 0.0])
        # Euler, with the shear and the shortening neglected
        return model_part, np.pi**2 * 1.0e4 * height**3 / 12.0 / (4.0 * length**2)

    def test_bifurcation(self):
        """The perfect column has a bifurcation at the load of Euler, and the one with an imperfection does not have critical points"""
        settings = """{"loads_sub_model_part_list" : ["top"], "loads_variable_list" : ["POINT_LOAD"], "initial_load_factor" : %f, "maximum_step_growth" : 1.0, "move_mesh_flag" : true, "detect_critical_points" : true,
            "constraint" : {"type" : "arc_length", "load_scale" : 1.0}}"""
        model_part, critical = self._create_column(0.0)
        strategy = CreateStrategy(model_part, settings % (0.05 * critical))
        points = []
        for _ in range(26):
            previous = strategy.GetLoadFactor()
            self.assertTrue(SolveStep(strategy, model_part))
            if strategy.GetCriticalPoint(): points.append((strategy.GetCriticalPoint(), strategy.GetNumberOfNegativePivots(), previous, strategy.GetLoadFactor()))
        self.assertEqual([point[:2] for point in points], [("bifurcation", 1)])
        self.assertTrue(points[0][2] < critical * 1.01 and points[0][3] > critical * 0.99)

        model_part, critical = self._create_column(0.2)
        strategy = CreateStrategy(model_part, settings.replace('growth" : 1.0', 'growth" : 1.3') % (0.05 * critical))
        path = []
        for _ in range(40):
            self.assertTrue(SolveStep(strategy, model_part))
            path.append((abs(model_part.GetNode(49).GetSolutionStepValue(KM.DISPLACEMENT_X)), strategy.GetLoadFactor() / critical))
            self.assertEqual(strategy.GetCriticalPoint(), "")
        self.assertEqual(strategy.GetNumberOfNegativePivots(), 0)
        # Elastica with an angle of 60 degrees in the free end: K(sin 30) = 1.6858
        displacement, load = 2.0 * 0.5 / 1.68575 * 20.0, (2.0 * 1.68575 / np.pi)**2
        self.assertAlmostEqual(np.interp(displacement, *np.array(path).T), load, delta=0.02)

    def _create_bar(self):
        """Elastic square with a constant load and a proportional one or a prescribed movement"""
        self.model = KM.Model()
        model_part = self.model.CreateModelPart("main")
        model_part.ProcessInfo[KM.DOMAIN_SIZE] = 2
        for variable in (KM.DISPLACEMENT, KM.REACTION, KM.VOLUME_ACCELERATION, SMA.POINT_LOAD): model_part.AddNodalSolutionStepVariable(variable)
        model_part.SetBufferSize(3)
        properties = model_part.CreateNewProperties(1)
        properties[KM.YOUNG_MODULUS], properties[KM.POISSON_RATIO], properties[KM.THICKNESS] = 100.0, 0.0, 1.0
        properties[KM.CONSTITUTIVE_LAW] = SMA.LinearElasticPlaneStress2DLaw()
        for i, point in enumerate(((0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (2, 1))): model_part.CreateNewNode(i + 1, float(point[0]), float(point[1]), 0.0)
        for i in range(2): model_part.CreateNewElement("SmallDisplacementElement2D4N", i + 1, [i + 1, i + 2, i + 5, i + 4], properties)
        for variable, reaction in zip(VARIABLES, REACTIONS): KM.VariableUtils().AddDof(variable, reaction, model_part)
        for node in model_part.Nodes:
            node.Fix(KM.DISPLACEMENT_Z)
            node.Fix(KM.DISPLACEMENT_Y)
            if node.X0 == 0.0: node.Fix(KM.DISPLACEMENT_X)
        for name, nodes in (("middle", [2, 5]), ("end", [3, 6])):
            part = model_part.CreateSubModelPart(name)
            part.AddNodes(nodes)
            for node in nodes: part.CreateNewCondition("PointLoadCondition2D1N", node, [node], properties)
        for node in (2, 5): model_part.GetNode(node).SetSolutionStepValue(SMA.POINT_LOAD, [5.0, 0.0, 0.0])
        return model_part

    def test_constant_loads_and_movements(self):
        """Only the loads of the list are proportional to the load factor. They can be prescribed movements"""
        constraint = '"constraint" : {"type" : "dof", "terms" : [{"model_part_name" : "middle", "variable" : "DISPLACEMENT_X"}]}, "initial_step" : 0.15, "maximum_step_growth" : 1.0'
        # The constant load gives a displacement of 0.1
        model_part = self._create_bar()
        for node in (3, 6): model_part.GetNode(node).SetSolutionStepValue(SMA.POINT_LOAD, [1.0, 0.0, 0.0])
        strategy = CreateStrategy(model_part, '{"loads_sub_model_part_list" : ["end"], "loads_variable_list" : ["POINT_LOAD"], %s}' % constraint)
        for step in (1, 2, 3):
            self.assertTrue(SolveStep(strategy, model_part))
            self.assertAlmostEqual(model_part.GetNode(2).GetSolutionStepValue(KM.DISPLACEMENT_X), 0.15 * step)
            self.assertAlmostEqual(strategy.GetLoadFactor(), (0.15 * step - 0.1) * 100.0 / 2.0)
            self.assertAlmostEqual(model_part.ProcessInfo[KM.PATH_LOAD_FACTOR], strategy.GetLoadFactor())

        # With a movement w at the end, the one of the middle is w / 2 + 10 / 200
        model_part = self._create_bar()
        for node in (3, 6):
            model_part.GetNode(node).Fix(KM.DISPLACEMENT_X)
            model_part.GetNode(node).SetSolutionStepValue(KM.DISPLACEMENT_X, 0.01)
        strategy = CreateStrategy(model_part, '{"loads_sub_model_part_list" : ["end"], "loads_variable_list" : ["DISPLACEMENT_X"], %s}' % constraint)
        for step in (1, 2, 3):
            self.assertTrue(SolveStep(strategy, model_part))
            self.assertAlmostEqual(model_part.GetNode(2).GetSolutionStepValue(KM.DISPLACEMENT_X), 0.15 * step)
            self.assertAlmostEqual(strategy.GetLoadFactor(), (0.15 * step - 0.05) * 2.0 / 0.01)
            self.assertAlmostEqual(model_part.GetNode(3).GetSolutionStepValue(KM.DISPLACEMENT_X), 0.01 * strategy.GetLoadFactor())

    def test_master_slave_constraints(self):
        """The movements of the slaves are in both corrections"""
        constraint = '"constraint" : {"type" : "dof", "terms" : [{"model_part_name" : "end", "variable" : "DISPLACEMENT_X"}]}, "initial_step" : 0.3, "maximum_step_growth" : 1.0'
        model_part = self._create_bar()
        model_part.GetNode(3).SetSolutionStepValue(SMA.POINT_LOAD, [1.0, 0.0, 0.0])
        # The load is only in one of the nodes of the end, and both have the same movement
        for i, (master, slave) in enumerate(((3, 6), (2, 5))): model_part.CreateNewMasterSlaveConstraint("LinearMasterSlaveConstraint", i + 1, model_part.GetNode(master), KM.DISPLACEMENT_X, model_part.GetNode(slave), KM.DISPLACEMENT_X, 1.0, 0.0)
        strategy = CreateStrategy(model_part, '{"loads_sub_model_part_list" : ["end"], "loads_variable_list" : ["POINT_LOAD"], %s}' % constraint)
        for step in (1, 2):
            self.assertTrue(SolveStep(strategy, model_part))
            for node in (3, 6): self.assertAlmostEqual(model_part.GetNode(node).GetSolutionStepValue(KM.DISPLACEMENT_X), 0.3 * step)
            self.assertAlmostEqual(strategy.GetLoadFactor(), (0.3 * step - 0.1) * 100.0 / 2.0)

    def test_restart(self):
        """Another strategy continues the path with the data of the model"""
        settings = """{"loads_sub_model_part_list" : ["top"], "loads_variable_list" : ["POINT_LOAD"], "initial_load_factor" : 0.5, "move_mesh_flag" : true, "constraint" : {"type" : "arc_length", "load_scale" : 1.0}}"""
        results = []
        for restart in (False, True):
            model_part, _ = self._create_column(0.2)
            strategy = CreateStrategy(model_part, settings)
            for step in range(10):
                if restart and step == 5:
                    serializer = KM.StreamSerializer()
                    serializer.Save("Model", self.model)
                    self.model = KM.Model()
                    serializer.Load("Model", self.model)
                    model_part = self.model["main"]
                    model_part.ProcessInfo[KM.IS_RESTARTED] = True
                    # The processes give the reference values again
                    for node, load in zip(model_part.GetSubModelPart("top").Nodes, (1.0, 4.0, 1.0)): node.SetSolutionStepValue(SMA.POINT_LOAD, [0.0, -load / 6.0, 0.0])
                    strategy = CreateStrategy(model_part, settings)
                self.assertTrue(SolveStep(strategy, model_part))
            results.append((strategy.GetLoadFactor(), strategy.GetStepSize(), model_part.GetNode(49).GetSolutionStepValue(KM.DISPLACEMENT_X)))
        np.testing.assert_allclose(results[1], results[0], rtol=1.0e-6)

    def test_wrong_settings(self):
        loads = '"loads_sub_model_part_list" : ["end"], "loads_variable_list" : ["POINT_LOAD"]'
        for settings, message in (('{}', "at least one load"),
                                  ('{%s, "constraint" : {"type" : "other"}}' % loads, "Unknown type of constraint"),
                                  ('{%s, "constraint" : {"type" : "dof"}}' % loads, "needs \"terms\""),
                                  ('{%s, "constraint" : {"type" : "elastic_predictor"}}' % loads, "needs \"initial_step\""),
                                  ('{"loads_sub_model_part_list" : ["end"], "loads_variable_list" : ["NODAL_AREA", "POINT_LOAD"]}', "For each SubModelPart")):
            with self.subTest(message=message), self.assertRaisesRegex(Exception, message): CreateStrategy(self._create_bar(), settings)


if __name__ == '__main__':
    KratosUnittest.main()
