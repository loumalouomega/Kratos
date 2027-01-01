import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

# Other imports
import itertools
import math
import os
import tempfile

class ContactAnalysis(StructuralMechanicsAnalysis):
    """Structural analysis that saves if each step has converged, as the contact solvers do not raise any error otherwise"""
    def __init__(self, model, parameters, create_mesh = None):
        super().__init__(model, parameters)
        self.converged = []
        self.create_mesh = create_mesh
        solver = self._GetSolver()
        solve_solution_step = solver.SolveSolutionStep
        def SolveSolutionStep():
            self.converged.append(solve_solution_step())
            return self.converged[-1]
        solver.SolveSolutionStep = SolveSolutionStep

    def Initialize(self):
        if self.create_mesh is not None:
            self.create_mesh(self.model["Structure"])
        super().Initialize()

def GetSlavePressures(main_model_part):
    """Returns the contact pressure (positive in compression) of the slave nodes that belong to any contact condition"""
    is_uzawa = main_model_part.HasNodalSolutionStepVariable(CSMA.UZAWA_NORMAL_MULTIPLIER)
    variable = CSMA.UZAWA_NORMAL_MULTIPLIER if is_uzawa else CSMA.LAGRANGE_MULTIPLIER_CONTACT_PRESSURE
    factor = 1.0 if is_uzawa else main_model_part.ProcessInfo[KM.SCALE_FACTOR]
    pressures = {}
    for condition in main_model_part.GetSubModelPart("ComputingContact").Conditions:
        for node in condition.GetGeometry().GetGeometryPart(0):
            pressures[node.Id] = - factor * node.GetSolutionStepValue(variable)
    return pressures

class TestUzawaContactBlocks(KratosUnittest.TestCase):
    """Two blocks with guided sides, loaded with an uniform pressure on the top. The base of the next tests

    In 3D the lower block is fixed and wider than the upper one, so the edges of the faces of both sides do not coincide, except
    in the tests with aligned edges.
    """
    young_modulus = 1.0e4
    pressure = 1.0
    height = 0.5
    aligned_edges = False

    def setUp(self):
        KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)

    def _CreateBlock(self, main_model_part, name, element, divisions, origin, width, distortion):
        """Structured mesh of the block. The nodes of the horizontal faces are saved in the submodelparts <name>_bottom and <name>_top"""
        dim = len(divisions)
        size = [width] * (dim - 1) + [self.height]
        quadratic = element.endswith("10N")
        step = 2 if quadratic else 1 # The mid-side nodes are nodes of a grid with half of the size
        grid = [step * n for n in divisions]
        properties = main_model_part.GetProperties()[1]
        coordinates = []
        for i in range(dim):
            vertices = [n/divisions[i] for n in range(divisions[i] + 1)]
            if i < dim - 1: # The horizontal distortion, the sides do not move
                vertices = [x + distortion[i] * x * (1.0 - x) for x in vertices]
            coordinates.append([origin[i] + size[i] * 0.5 * (vertices[n//step] + vertices[(n + step - 1)//step]) for n in range(grid[i] + 1)])
        nodes = {}
        def GetNode(index):
            if index not in nodes:
                x = [coordinates[i][index[i]] for i in range(dim)] + [0.0] * (3 - dim)
                nodes[index] = main_model_part.CreateNewNode(main_model_part.NumberOfNodes() + 1, *x).Id
            return nodes[index]
        def Middle(a, b):
            return tuple((i + j)//2 for i, j in zip(a, b))

        top_faces = []
        bottom_faces = []
        for cell in itertools.product(*[range(n) for n in divisions]):
            def Corner(*offset):
                return tuple(step * (c + o) for c, o in zip(cell, offset))
            if element == "SmallDisplacementElement2D4N":
                cell_elements = [[Corner(0,0), Corner(1,0), Corner(1,1), Corner(0,1)]]
                cell_faces = [[Corner(1,1), Corner(0,1)]]
                cell_bottom_faces = []
            elif element == "SmallDisplacementElement3D8N":
                cell_elements = [[Corner(0,0,0), Corner(1,0,0), Corner(1,1,0), Corner(0,1,0), Corner(0,0,1), Corner(1,0,1), Corner(1,1,1), Corner(0,1,1)]]
                cell_faces = [[Corner(0,0,1), Corner(1,0,1), Corner(1,1,1), Corner(0,1,1)]]
                cell_bottom_faces = []
            else: # Each hexahedron is divided in six tetrahedra
                cell_elements = []
                for path in itertools.permutations(range(3)):
                    corners = [[0,0,0]]
                    for i in path:
                        corners.append(list(corners[-1]))
                        corners[-1][i] = 1
                    even = path in ((0,1,2), (1,2,0), (2,0,1))
                    if not even:
                        corners[1], corners[2] = corners[2], corners[1]
                    tetrahedra = [Corner(*c) for c in corners]
                    if quadratic:
                        tetrahedra += [Middle(tetrahedra[i], tetrahedra[j]) for i, j in ((0,1), (1,2), (2,0), (0,3), (1,3), (2,3))]
                    cell_elements.append(tetrahedra)
                cell_faces = [[Corner(0,0,1), Corner(1,0,1), Corner(1,1,1)], [Corner(0,0,1), Corner(1,1,1), Corner(0,1,1)]]
                cell_bottom_faces = [[Corner(0,0,0), Corner(1,1,0), Corner(1,0,0)], [Corner(0,0,0), Corner(0,1,0), Corner(1,1,0)]]
                if quadratic:
                    cell_faces, cell_bottom_faces = [[f + [Middle(f[0], f[1]), Middle(f[1], f[2]), Middle(f[2], f[0])] for f in faces] for faces in (cell_faces, cell_bottom_faces)]
            for connectivity in cell_elements:
                main_model_part.CreateNewElement(element, main_model_part.NumberOfElements() + 1, [GetNode(i) for i in connectivity], properties)
            if cell[-1] == divisions[-1] - 1:
                top_faces += [[GetNode(i) for i in face] for face in cell_faces]
            if cell[-1] == 0:
                bottom_faces += [[GetNode(i) for i in face] for face in cell_bottom_faces]

        main_model_part.CreateSubModelPart(name).AddNodes(list(nodes.values()))
        main_model_part.CreateSubModelPart(name + "_bottom").AddNodes([Id for index, Id in nodes.items() if index[-1] == 0])
        main_model_part.CreateSubModelPart(name + "_top").AddNodes([Id for index, Id in nodes.items() if index[-1] == grid[-1]])
        return bottom_faces, top_faces

    def _CreateMesh(self, main_model_part, element, lower_divisions, upper_divisions):
        dim = len(lower_divisions)
        properties = main_model_part.CreateNewProperties(1)
        properties.SetValue(KM.YOUNG_MODULUS, self.young_modulus)
        properties.SetValue(KM.POISSON_RATIO, 0.3)
        properties.SetValue(KM.THICKNESS, 1.0)
        law = "LinearElasticPlaneStrain2DLaw" if dim == 2 else "LinearElastic3DLaw"
        properties.SetValue(KM.CONSTITUTIVE_LAW, KM.KratosGlobals.GetConstitutiveLaw(law).Clone())

        lower_width = 1.0 if dim == 2 or self.aligned_edges else 1.3
        distortion = [0.0, 0.0] if self.aligned_edges else [0.3, 0.2]
        _, interface_faces = self._CreateBlock(main_model_part, "lower", element, lower_divisions, [0.5 * (1.0 - lower_width)] * (dim - 1) + [0.0], lower_width, distortion)
        upper_faces, faces = self._CreateBlock(main_model_part, "upper", element, upper_divisions, [0.0] * (dim - 1) + [self.height], 1.0, [0.0, 0.0])
        interface_faces += upper_faces

        # The contact
        contact_model_part = main_model_part.CreateSubModelPart("Contact_Part")
        for name in ("lower_top", "upper_bottom"):
            contact_model_part.AddNodes([node.Id for node in main_model_part.GetSubModelPart(name).Nodes])

        # The mid-side nodes of the quadratic interfaces follow the vertices, the contact conditions are linear
        if element.endswith("10N"):
            quadratic_model_part = main_model_part.CreateSubModelPart("Quadratic_Part")
            quadratic_model_part.AddNodes([node.Id for node in contact_model_part.Nodes])
            for i, face in enumerate(interface_faces):
                quadratic_model_part.CreateNewGeometry("Triangle3D6", i + 1, face)

        # The load
        condition = "LineLoadCondition2D2N" if dim == 2 else f"SurfaceLoadCondition3D{len(faces[0])}N"
        load = KM.Array3()
        load[dim - 1] = - self.pressure
        for i, face in enumerate(faces):
            main_model_part.CreateNewCondition(condition, i + 1, face, properties).SetValue(SMA.LINE_LOAD if dim == 2 else SMA.SURFACE_LOAD, load)

    def _GetParameters(self, dim, contact_settings, solver_settings = "{}", process_settings = "{}"):
        contact_settings = KM.Parameters(contact_settings)
        parameters = KM.Parameters("""{
            "problem_data" : {"problem_name" : "uzawa_patch", "parallel_type" : "OpenMP", "start_time" : 0.0, "end_time" : 1.0, "echo_level" : 0},
            "solver_settings" : {
                "model_part_name"              : "Structure",
                "solver_type"                  : "Static",
                "analysis_type"                : "non_linear",
                "model_import_settings"        : {"input_type" : "use_input_model_part"},
                "time_stepping"                : {"time_step" : 1.1},
                "convergence_criterion"        : "contact_residual_criterion",
                "residual_relative_tolerance"  : 1.0e-12,
                "residual_absolute_tolerance"  : 1.0e-20,
                "max_iteration"                : 10
            },
            "processes" : {
                "contact_process_list" : [{
                    "kratos_module" : "KratosMultiphysics.ContactStructuralMechanicsApplication",
                    "Parameters"    : {
                        "model_part_name"     : "Structure",
                        "contact_model_part"  : {"0" : ["Contact_Part"]},
                        "assume_master_slave" : {"0" : ["upper"]},
                        "contact_type"        : "Frictionless"
                    }
                }]
            }
        }""")
        parameters["solver_settings"].AddInt("domain_size", dim)
        parameters["solver_settings"].AddValue("contact_settings", contact_settings)
        solver_settings = KM.Parameters(solver_settings)
        for name, value in solver_settings.items():
            parameters["solver_settings"].AddValue(name, value)
        contact_process = parameters["processes"]["contact_process_list"][0]
        is_alm = contact_settings["mortar_type"].GetString() == "ALMContactFrictionless"
        contact_process.AddString("python_module", "alm_contact_process" if is_alm else "penalty_contact_process")
        contact_process["Parameters"].AddMissingParameters(KM.Parameters(process_settings))
        return parameters

    def _Run(self, element, lower_divisions, upper_divisions, *settings):
        dim = len(lower_divisions)
        parameters = self._GetParameters(dim, *settings)
        model = KM.Model()
        analysis = ContactAnalysis(model, parameters, lambda model_part: self._CreateMesh(model_part, element, lower_divisions, upper_divisions))
        main_model_part = model["Structure"]
        apply_boundary_conditions = analysis.ApplyBoundaryConditions
        def ApplyBoundaryConditions():
            apply_boundary_conditions()
            directions = (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z)
            for node in main_model_part.GetSubModelPart("lower" if dim == 3 else "lower_bottom").Nodes:
                for direction in directions[:dim] if dim == 3 else directions[1:2]:
                    node.Fix(direction)
            for node in main_model_part.Nodes:
                x = (node.X0, node.Y0, node.Z0)
                for i in range(dim - 1): # The sides are guided
                    if min(abs(x[i]), abs(1.0 - x[i])) < 1.0e-6:
                        node.Fix(directions[i])
        analysis.ApplyBoundaryConditions = ApplyBoundaryConditions
        if element.endswith("10N"): # Needs the INTERFACE flag, assigned by the contact process
            analysis.ModifyBeforeSolutionLoop = lambda: CSMA.PrepareLinearConstraintsForQuadraticContactProcess(main_model_part.GetSubModelPart("Quadratic_Part")).ExecuteInitialize()
        analysis.Run()
        return analysis, main_model_part

class TestUzawaContactPatch(TestUzawaContactBlocks):
    """The contact pressure must be the applied one"""

    def _CheckPatch(self, element, lower_divisions, upper_divisions, uniform_pressure = True):
        _, alm_model_part = self._Run(element, lower_divisions, upper_divisions, '{"mortar_type" : "ALMContactFrictionless"}')
        alm_pressures = GetSlavePressures(alm_model_part)
        for acceleration in ("none", "nesterov"):
            with self.subTest(element = element, acceleration = acceleration):
                analysis, main_model_part = self._Run(element, lower_divisions, upper_divisions, """{
                    "mortar_type"    : "PenaltyContactFrictionless",
                    "uzawa_settings" : {
                        "active"                         : true,
                        "max_outer_iterations"           : 150,
                        "multiplier_relative_tolerance"  : 1.0e-10,
                        "penetration_relative_tolerance" : 1.0e-8,
                        "acceleration"                   : "%s"
                    }
                }""" % acceleration)
                self.assertEqual(analysis.converged, [True])
                pressures = GetSlavePressures(main_model_part)
                self.assertEqual(pressures.keys(), alm_pressures.keys())
                for Id, pressure in pressures.items():
                    if uniform_pressure:
                        self.assertAlmostEqual(pressure, self.pressure, delta = 1.0e-6 * self.pressure)
                    self.assertAlmostEqual(pressure, alm_pressures[Id], delta = 1.0e-6 * self.pressure)
                for node in main_model_part.Nodes:
                    for a, b in zip(node.GetSolutionStepValue(KM.DISPLACEMENT), alm_model_part.GetNode(node.Id).GetSolutionStepValue(KM.DISPLACEMENT)):
                        self.assertAlmostEqual(a, b, delta = 1.0e-6 * self.pressure * self.height/self.young_modulus)

    def test_patch_2D_matching(self):
        self._CheckPatch("SmallDisplacementElement2D4N", (3, 2), (3, 2))

    def test_patch_2D_not_matching(self):
        self._CheckPatch("SmallDisplacementElement2D4N", (4, 2), (3, 2))

    def test_patch_3D_linear(self):
        self._CheckPatch("SmallDisplacementElement3D4N", (2, 2, 1), (3, 3, 1))

    def test_patch_3D_aligned_edges(self):
        self.aligned_edges = True
        self._CheckPatch("SmallDisplacementElement3D4N", (2, 2, 1), (2, 2, 1))
        self._CheckPatch("SmallDisplacementElement3D4N", (2, 2, 1), (3, 3, 1))

    def test_patch_3D_hexahedra(self):
        # NOTE: The contact splits the quadrilaterals into triangles, whose nodal areas are not the ones of the quadrilateral. Then the nodal
        # pressure is not uniform (25% below and 50% above the applied one), also with the ALM, so it is only compared with the ALM
        self._CheckPatch("SmallDisplacementElement3D8N", (2, 2, 1), (3, 3, 1), uniform_pressure = False)

    def test_patch_3D_quadratic(self):
        self._CheckPatch("SmallDisplacementElement3D10N", (2, 2, 1), (3, 3, 1))

    def test_default_settings(self):
        """The default tolerances are less demanding, but the penetration must be much smaller than without the loop"""
        mesh = ("SmallDisplacementElement3D4N", (2, 2, 1), (3, 3, 1))
        penalty_analysis, penalty_model_part = self._Run(*mesh, '{"mortar_type" : "PenaltyContactFrictionless"}')
        self.assertEqual(penalty_analysis.converged, [True])
        analysis, main_model_part = self._Run(*mesh, '{"mortar_type" : "PenaltyContactFrictionless", "uzawa_settings" : {"active" : true}}')
        self.assertEqual(analysis.converged, [True])
        strategy = analysis._GetSolver()._GetSolutionStrategy()
        self.assertGreater(strategy.GetNumberOfOuterIterations(), 1)
        self.assertGreaterEqual(strategy.GetNumberOfInnerIterations(), strategy.GetNumberOfOuterIterations())
        for pressure in GetSlavePressures(main_model_part).values():
            self.assertAlmostEqual(pressure, self.pressure, delta = 1.0e-3 * self.pressure)
        penetration, penalty_penetration = [- min(node.GetSolutionStepValue(CSMA.WEIGHTED_GAP) for node in model_part.GetSubModelPart("upper_bottom").Nodes) for model_part in (main_model_part, penalty_model_part)]
        self.assertGreater(penalty_penetration, 0.0)
        self.assertLess(penetration, 0.1 * penalty_penetration)

    def test_convergence_criteria(self):
        """All the contact criteria must work with the penalty, with and without the loop"""
        mesh = ("SmallDisplacementElement2D4N", (4, 2), (3, 2))
        for active in ("false", "true"):
            contact_settings = '{"mortar_type" : "PenaltyContactFrictionless", "uzawa_settings" : {"active" : %s}}' % active
            # NOTE: The round-off of the residual of this problem is about 1.0e-19
            solver_settings = '{"convergence_criterion" : "%s", "residual_absolute_tolerance" : 1.0e-18}'
            reference_analysis, reference_model_part = self._Run(*mesh, contact_settings, solver_settings % "contact_residual_criterion")
            self.assertEqual(reference_analysis.converged, [True])
            for criterion in ("contact_displacement_criterion", "contact_mixed_criterion", "contact_and_criterion", "contact_or_criterion"):
                with self.subTest(uzawa = active, criterion = criterion):
                    analysis, main_model_part = self._Run(*mesh, contact_settings, solver_settings % criterion)
                    self.assertEqual(analysis.converged, [True])
                    for node in main_model_part.Nodes:
                        for a, b in zip(node.GetSolutionStepValue(KM.DISPLACEMENT), reference_model_part.GetNode(node.Id).GetSolutionStepValue(KM.DISPLACEMENT)):
                            self.assertAlmostEqual(a, b, delta = 1.0e-3 * self.pressure * self.height/self.young_modulus)

    def test_convergence_criteria_alm(self):
        """The combined criteria must use the tolerances of the multiplier given in the settings"""
        mesh = ("SmallDisplacementElement2D4N", (4, 2), (3, 2))
        _, reference_model_part = self._Run(*mesh, '{"mortar_type" : "ALMContactFrictionless"}')
        reference_pressures = GetSlavePressures(reference_model_part)
        # NOTE: The problem is linear, so the first iteration is the solution, and the relative increments are one
        contact_settings = '{"mortar_type" : "ALMContactFrictionless", "contact_displacement_relative_tolerance" : 10.0}'
        solver_settings = '{"convergence_criterion" : "%s", "displacement_relative_tolerance" : 10.0}'
        for criterion in ("contact_and_criterion", "contact_or_criterion"):
            with self.subTest(criterion = criterion):
                analysis, main_model_part = self._Run(*mesh, contact_settings, solver_settings % criterion)
                self.assertEqual(analysis.converged, [True])
                for Id, pressure in GetSlavePressures(main_model_part).items():
                    self.assertAlmostEqual(pressure, reference_pressures[Id], delta = 1.0e-6 * self.pressure)

    def test_disabled_by_default(self):
        analysis, main_model_part = self._Run("SmallDisplacementElement2D4N", (3, 2), (3, 2), '{"mortar_type" : "PenaltyContactFrictionless"}')
        self.assertFalse(main_model_part.HasNodalSolutionStepVariable(CSMA.UZAWA_NORMAL_MULTIPLIER))
        self.assertNotIsInstance(analysis._GetSolver()._GetSolutionStrategy(), CSMA.ResidualBasedNewtonRaphsonUzawaContactStrategy)

    def test_not_converged(self):
        """The strategy must return false if either the outer loop or the inner problem do not converge"""
        mesh = ("SmallDisplacementElement2D4N", (4, 2), (3, 2))
        contact_settings = '{"mortar_type" : "PenaltyContactFrictionless", "uzawa_settings" : {"active" : true, "max_outer_iterations" : %d}}'
        analysis, _ = self._Run(*mesh, contact_settings % 2)
        self.assertEqual(analysis.converged, [False])
        self.assertEqual(analysis._GetSolver()._GetSolutionStrategy().GetNumberOfOuterIterations(), 2)

        analysis, _ = self._Run(*mesh, contact_settings % 25, '{"max_iteration" : 1}')
        self.assertEqual(analysis.converged, [False])
        self.assertEqual(analysis._GetSolver()._GetSolutionStrategy().GetNumberOfOuterIterations(), 1)

    def test_not_compatible_settings(self):
        uzawa = '"uzawa_settings" : {"active" : true}'
        penalty = '"mortar_type" : "PenaltyContactFrictionless"'
        for contact_settings, solver_settings, message in (
            ('{"mortar_type" : "ALMContactFrictionless", %s}' % uzawa, '{}', 'is only available for "mortar_type"'),
            ('{"mortar_type" : "PenaltyContactFrictionalPureSlip", %s}' % uzawa, '{}', 'is only available for "mortar_type"'),
            ('{%s, %s}' % (penalty, uzawa), '{"analysis_type" : "linear"}', '"analysis_type": "non_linear"'),
            ('{%s, %s}' % (penalty, uzawa), '{"solving_strategy_settings" : {"type" : "line_search"}}', '"newton_raphson" solving strategy'),
            ('{%s, %s}' % (penalty, uzawa), '{"convergence_criterion" : "residual_criterion"}', '"contact_*" convergence criteria'),
            ('{%s, %s, "simplified_semi_smooth_newton" : true}' % (penalty, uzawa), '{}', 'simplified_semi_smooth_newton')
            ):
            with self.subTest(message = message):
                with self.assertRaises(ValueError) as context:
                    StructuralMechanicsAnalysis(KM.Model(), self._GetParameters(2, contact_settings, solver_settings))
                self.assertIn(message, str(context.exception))

    def test_wrong_settings(self):
        for name, value in (("acceleration", '"anderson"'), ("penalty_growth_factor", "1.0"), ("max_penalty_factor", "0.5"), ("max_outer_iterations", "0")):
            with self.subTest(name = name):
                with self.assertRaisesRegex(Exception, name):
                    self._Run("SmallDisplacementElement2D4N", (3, 2), (3, 2), '{"mortar_type" : "PenaltyContactFrictionless", "uzawa_settings" : {"active" : true, "%s" : %s}}' % (name, value))

    def test_adaptive_penalty(self):
        """The penalty must be increased to reduce the outer iterations, and recovered after the solution"""
        outer_iterations = []
        for adaptive_penalty in (False, True):
            analysis, main_model_part = self._Run("SmallDisplacementElement3D4N", (2, 2, 1), (3, 3, 1), """{
                "mortar_type"    : "PenaltyContactFrictionless",
                "uzawa_settings" : {"active" : true, "max_outer_iterations" : 100, "multiplier_relative_tolerance" : 1.0e-8, "penetration_relative_tolerance" : 1.0e-6, "adaptive_penalty" : %s}
            }""" % str(adaptive_penalty).lower())
            self.assertEqual(analysis.converged, [True])
            for pressure in GetSlavePressures(main_model_part).values():
                self.assertAlmostEqual(pressure, self.pressure, delta = 1.0e-6 * self.pressure)
            strategy = analysis._GetSolver()._GetSolutionStrategy()
            outer_iterations.append(strategy.GetNumberOfOuterIterations())
            if adaptive_penalty:
                self.assertGreater(strategy.GetPenaltyFactor(), 1.0)
                self.assertLessEqual(strategy.GetPenaltyFactor(), 1.0e3)
                self.assertEqual(main_model_part.ProcessInfo[KM.INITIAL_PENALTY], initial_penalty)
            else:
                self.assertEqual(strategy.GetPenaltyFactor(), 1.0)
                initial_penalty = main_model_part.ProcessInfo[KM.INITIAL_PENALTY]
        self.assertLess(outer_iterations[1], outer_iterations[0])

    def test_inexact_inner_solve(self):
        """The first inner problems are solved with a larger tolerance, but the solution must be the same"""
        inner_iterations = []
        for inexact_inner_solve in (False, True):
            analysis, main_model_part = self._Run("SmallDisplacementElement2D4N", (4, 2), (3, 2), """{
                "mortar_type"    : "PenaltyContactFrictionless",
                "uzawa_settings" : {"active" : true, "max_outer_iterations" : 100, "multiplier_relative_tolerance" : 1.0e-8, "penetration_relative_tolerance" : 1.0e-6, "inexact_inner_solve" : %s}
            }""" % str(inexact_inner_solve).lower())
            self.assertEqual(analysis.converged, [True])
            self.assertEqual(main_model_part.ProcessInfo[CSMA.UZAWA_INNER_TOLERANCE_FACTOR], 1.0)
            for pressure in GetSlavePressures(main_model_part).values():
                self.assertAlmostEqual(pressure, self.pressure, delta = 1.0e-6 * self.pressure)
            inner_iterations.append(analysis._GetSolver()._GetSolutionStrategy().GetNumberOfInnerIterations())
        self.assertLessEqual(inner_iterations[1], inner_iterations[0])

    def test_anti_cycling_settings(self):
        mesh = ("SmallDisplacementElement3D4N", (2, 2, 1), (3, 3, 1))
        for mortar_type in ("ALMContactFrictionless", "PenaltyContactFrictionless"):
            _, main_model_part = self._Run(*mesh, '{"mortar_type" : "%s"}' % mortar_type)
            self.assertFalse(main_model_part.ProcessInfo.Has(CSMA.ACTIVE_SET_ANTI_CYCLING_WINDOW))
            analysis, main_model_part = self._Run(*mesh, '{"mortar_type" : "%s", "active_set_anti_cycling" : {"active" : true}}' % mortar_type)
            self.assertEqual(analysis.converged, [True])
            self.assertEqual(main_model_part.ProcessInfo[CSMA.ACTIVE_SET_ANTI_CYCLING_WINDOW], 3)

        for contact_settings, message in (
            ('"mortar_type" : "PenaltyContactFrictionless", "active_set_anti_cycling" : {"active" : true, "window" : 1}', "must be at least 2"),
            ('"mortar_type" : "PenaltyContactFrictionless", "active_set_anti_cycling" : {"active" : true}, "simplified_semi_smooth_newton" : true', "simplified_semi_smooth_newton"),
            ('"mortar_type" : "ScalarMeshTying", "active_set_anti_cycling" : {"active" : true}', "only available for the ALM and penalty formulations")
            ):
            with self.subTest(message = message):
                with self.assertRaises(ValueError) as context:
                    StructuralMechanicsAnalysis(KM.Model(), self._GetParameters(2, "{%s}" % contact_settings))
                self.assertIn(message, str(context.exception))

class TestUzawaContactFriction(TestUzawaContactBlocks):
    """The upper block is pressed in the first step, and its top is moved in the next ones. The lower block is fixed in its bottom"""

    def _RunFriction(self, mesh, mortar_type, friction_coefficient, displacement, tangent_factor = None, uzawa = True, factors = (0, 1, 2)):
        # The displacement is multiplied by the factor of each step
        dim = len(mesh[1])
        is_alm = mortar_type.startswith("ALM")
        uzawa_settings = "" if is_alm or not uzawa else ', "uzawa_settings" : {"active" : true, "max_outer_iterations" : 60, "acceleration" : "nesterov"}'
        parameters = self._GetParameters(dim, '{"mortar_type" : "%s"%s}' % (mortar_type, uzawa_settings),
            '{"residual_relative_tolerance" : 1.0e-10, "residual_absolute_tolerance" : 1.0e-16, "max_iteration" : 30, "time_stepping" : {"time_step" : 1.0}}',
            '{"friction_coefficients" : {"0" : %f}}' % friction_coefficient)
        parameters["problem_data"]["end_time"].SetDouble(len(factors) - 0.5)
        contact_process = parameters["processes"]["contact_process_list"][0]
        contact_process["python_module"].SetString("alm_contact_process" if is_alm else "penalty_contact_process")
        contact_process["Parameters"]["contact_type"].SetString("Frictional")
        if tangent_factor is not None:
            contact_process["Parameters"].AddDouble("tangent_factor", tangent_factor)
        model = KM.Model()
        analysis = ContactAnalysis(model, parameters, lambda model_part: self._CreateMesh(model_part, *mesh))
        main_model_part = model["Structure"]
        directions = (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z)
        apply_boundary_conditions = analysis.ApplyBoundaryConditions
        def ApplyBoundaryConditions():
            apply_boundary_conditions()
            for node in main_model_part.GetSubModelPart("lower_bottom").Nodes:
                for direction in directions[:dim]:
                    node.Fix(direction)
            for node in main_model_part.GetSubModelPart("upper_top").Nodes:
                for direction, value in zip(directions, displacement):
                    node.Fix(direction)
                    node.SetSolutionStepValue(direction, value * factors[main_model_part.ProcessInfo[KM.STEP] - 1])
        analysis.ApplyBoundaryConditions = ApplyBoundaryConditions
        forces = [] # The force over the lower block in each step
        finalize_solution_step = analysis.FinalizeSolutionStep
        def FinalizeSolutionStep():
            finalize_solution_step()
            nodes = main_model_part.GetSubModelPart("lower_bottom").Nodes
            forces.append([- sum(node.GetSolutionStepValue(reaction) for node in nodes) for reaction in (KM.REACTION_X, KM.REACTION_Y, KM.REACTION_Z)[:dim]])
        analysis.FinalizeSolutionStep = FinalizeSolutionStep
        analysis.Run()
        self.assertEqual(analysis.converged, [True] * len(factors))
        return forces, main_model_part

    def _CheckSlip(self, mesh, friction_coefficient, displacement, tangent_factor):
        forces, main_model_part = self._RunFriction(mesh, "PenaltyContactFrictional", friction_coefficient, displacement, tangent_factor)
        modulus = math.hypot(*displacement)
        for force in forces[1:]:
            self.assertAlmostEqual(force[-1], - self.pressure, delta = 1.0e-6 * self.pressure)
            for component, value in zip(force, displacement): # The friction has the direction of the motion
                self.assertAlmostEqual(component, friction_coefficient * self.pressure * value/modulus, delta = 1.0e-3 * friction_coefficient * self.pressure)

        # The Coulomb law is satisfied in each node
        for node in main_model_part.GetSubModelPart("upper_bottom").Nodes:
            limit = - friction_coefficient * node.GetSolutionStepValue(CSMA.UZAWA_NORMAL_MULTIPLIER)
            self.assertLessEqual(node.GetSolutionStepValue(CSMA.UZAWA_TANGENT_MULTIPLIER).norm_2(), limit * (1.0 + 1.0e-3))

    def _CheckStick(self, mesh, friction_coefficient, displacement, tangent_factor):
        alm_forces, _ = self._RunFriction(mesh, "ALMContactFrictional", friction_coefficient, displacement)
        forces, _ = self._RunFriction(mesh, "PenaltyContactFrictional", friction_coefficient, displacement, tangent_factor)
        for force, alm_force in zip(forces[1:], alm_forces[1:]):
            modulus = math.hypot(*alm_force[:-1])
            for component, alm_component in zip(force, alm_force):
                self.assertAlmostEqual(component, alm_component, delta = 5.0e-3 * modulus)

    def test_slip_2D(self):
        mesh = ("SmallDisplacementElement2D4N", (6, 2), (3, 2))
        for friction_coefficient in (0.1, 0.3):
            with self.subTest(friction_coefficient = friction_coefficient):
                self._CheckSlip(mesh, friction_coefficient, (1.0e-3,), 1.0e-2)

    def test_slip_3D(self):
        mesh = ("SmallDisplacementElement3D4N", (4, 4, 1), (3, 3, 1))
        for friction_coefficient in (0.1, 0.3):
            with self.subTest(friction_coefficient = friction_coefficient):
                self._CheckSlip(mesh, friction_coefficient, (1.0e-3, 5.0e-4), 0.3)

    def test_slip_3D_default_tangent_factor(self):
        """The default tangent factor is too small for the loop, so it is increased during the step. In the first step the nodes stick, and without the increase the loop stops before the friction is developed"""
        mesh = ("SmallDisplacementElement3D4N", (4, 4, 1), (3, 3, 1))
        displacement = (1.0e-3, 5.0e-4)
        self._CheckSlip(mesh, 0.3, displacement, None)
        forces, main_model_part = self._RunFriction(mesh, "PenaltyContactFrictional", 0.3, displacement)
        reference_forces, _ = self._RunFriction(mesh, "PenaltyContactFrictional", 0.3, displacement, 0.3)
        for component, reference in zip(forces[0][:-1], reference_forces[0][:-1]):
            self.assertAlmostEqual(component, reference, delta = 2.0e-2 * abs(reference))
        self.assertAlmostEqual(main_model_part.ProcessInfo[KM.TANGENT_FACTOR], 1.0e-3, delta = 1.0e-12) # The initial value is restored

    def test_reversals_2D(self):
        """With a large coefficient the nodes that open must keep their friction until the multiplier is updated, otherwise the active set of the inner problem cycles"""
        friction_coefficient = 0.4
        limit = friction_coefficient * self.pressure
        for divisions, tangent_factor, factors in (
            (((6, 2), (3, 2)), 1.0e-2, (0, 1, 2, 1.5)),
            (((6, 2), (3, 2)), 1.0e-1, (0, 0.7, 1.4, 1.2, 1.0)),
            (((6, 2), (3, 2)), None, (0, 1, 2, 1.99, 1.98, 1.9)),
            (((4, 2), (4, 2)), 1.0e-1, (0, 0.7, 1.4, 1.2, 1.0))):
            with self.subTest(divisions = divisions, tangent_factor = tangent_factor, factors = factors):
                forces, _ = self._RunFriction(("SmallDisplacementElement2D4N", *divisions), "PenaltyContactFrictional", friction_coefficient, (1.0e-3,), tangent_factor, factors = factors)
                for force in forces:
                    self.assertAlmostEqual(force[-1], - self.pressure, delta = 1.0e-6 * self.pressure)
                for force in forces[1:3]: # The blocks slide
                    self.assertAlmostEqual(force[0], limit, delta = 1.0e-3 * limit)
                for force, previous_force in zip(forces[3:], forces[2:]): # The motion is the opposite one
                    self.assertLess(force[0], previous_force[0])
                    self.assertGreater(force[0], - limit * (1.0 + 1.0e-3))

    def test_stick_2D(self):
        self._CheckStick(("SmallDisplacementElement2D4N", (6, 2), (3, 2)), 10.0, (1.0e-4,), 1.0e-2)

    def test_stick_3D(self):
        """In the last step a part of the contact opens. With the largest coefficients the multiplier oscillates, and a node of the boundary of the contact must not open and close in each outer iteration"""
        mesh = ("SmallDisplacementElement3D4N", (4, 4, 1), (3, 3, 1))
        for friction_coefficient, tangent_factor in ((1.0, 0.3), (3.0, 0.3), (10.0, 1.0), (10.0, 0.1)): # With the last one the tangent factor is increased during the step
            with self.subTest(friction_coefficient = friction_coefficient):
                self._CheckStick(mesh, friction_coefficient, (1.0e-4, 5.0e-5), tangent_factor)

    def _CheckPenaltySlip(self, mesh, displacement):
        """Without the loop the friction force must be also the one of the Coulomb law"""
        modulus = math.hypot(*displacement)
        is_3d = len(displacement) == 2
        for friction_coefficient, tangent_factor in ((0.1, None), (0.3, None), (0.1, 1.0e-1)): # None is the default one of the process
            factors = (0, 1, 2, 1) if is_3d else (0, 1, 2, 1.5) # In the last step the motion is the opposite one
            with self.subTest(friction_coefficient = friction_coefficient, tangent_factor = tangent_factor):
                forces, main_model_part = self._RunFriction(mesh, "PenaltyContactFrictional", friction_coefficient, displacement, tangent_factor, uzawa = False, factors = factors)
                for force, sign in zip(forces[1:], (1.0, 1.0, -1.0)):
                    self.assertAlmostEqual(force[-1], - self.pressure, delta = 1.0e-6 * self.pressure)
                    tolerance = 1.0e-3 if sign > 0.0 else 5.0e-3 # The direction in 3D is not exactly the opposite one, as the blocks are already deformed
                    for component, value in zip(force, displacement):
                        self.assertAlmostEqual(component, sign * friction_coefficient * self.pressure * value/modulus, delta = tolerance * friction_coefficient * self.pressure)
                for node in main_model_part.GetSubModelPart("upper_bottom").Nodes:
                    self.assertTrue(node.Is(KM.SLIP) or node.IsNot(KM.ACTIVE))

    def test_penalty_slip_2D(self):
        for mesh in ((6, 2), (3, 2)), ((4, 2), (4, 2)):
            with self.subTest(mesh = mesh):
                self._CheckPenaltySlip(("SmallDisplacementElement2D4N", *mesh), (1.0e-3,))

    def test_penalty_slip_3D(self):
        self._CheckPenaltySlip(("SmallDisplacementElement3D4N", (4, 4, 1), (3, 3, 1)), (1.0e-3, 5.0e-4))

    def test_penalty_small_reversal(self):
        """If the motion is smaller than the one required to slide in the opposite direction the force is between both Coulomb limits, and the iterations must not cycle"""
        limit = 0.1 * self.pressure
        for mesh in ((6, 2), (3, 2)), ((4, 2), (4, 2)):
            with self.subTest(mesh = mesh):
                forces, _ = self._RunFriction(("SmallDisplacementElement2D4N", *mesh), "PenaltyContactFrictional", 0.1, (1.0e-3,), uzawa = False, factors = (0, 1, 2, 1.95))
                self.assertAlmostEqual(forces[2][0], limit, delta = 1.0e-3 * limit)
                self.assertLess(abs(forces[3][0]), 0.9 * limit)

    def test_penalty_reversals(self):
        """With larger coefficients the increment must be relaxed, as the iterations oscillate without converging with the approximated tangent matrix"""
        mesh = ("SmallDisplacementElement2D4N", (6, 2), (3, 2))
        for friction_coefficient, tangent_factor, factors in (
            (0.2, 1.0e-1, (0, 0.7, 1.4, 1.2, 1.0)),
            (0.3, 1.0e-1, (0, 1, 2, 1.99, 1.98, 1.9)),
            (0.3, 1.0e-2, (0, 1, 2, 1.99, 1.98, 1.9)),
            (0.4, 1.0e-1, (0, 1, 2, 1.5)),
            (0.4, 1.0e-2, (0, 1, 2, 1.5)),
            (0.4, 1.0e-1, (0, 1, 2, 1.99, 1.98, 1.9)),
            (0.4, 1.0e-1, (0, 1, 0.5, 1, 0.5))):
            with self.subTest(friction_coefficient = friction_coefficient, tangent_factor = tangent_factor, factors = factors):
                forces, _ = self._RunFriction(mesh, "PenaltyContactFrictional", friction_coefficient, (1.0e-3,), tangent_factor, uzawa = False, factors = factors)
                limit = friction_coefficient * self.pressure
                for force in forces[1:]:
                    self.assertAlmostEqual(force[-1], - self.pressure, delta = 1.0e-6 * self.pressure)
                    self.assertLessEqual(abs(force[0]), limit * (1.0 + 1.0e-3))
                for i in range(2, len(factors)):
                    if factors[i] < factors[i - 1]: # The motion is the opposite one
                        self.assertLess(forces[i][0], forces[i - 1][0])
                    elif factors[i - 1] < factors[i - 2]: # The initial direction again
                        self.assertGreater(forces[i][0], forces[i - 1][0])

    def test_penalty_stick(self):
        """The stick is regularized without the loop, so the force is close to the one of ALM but not the same"""
        for mesh, displacement, friction_coefficient in (
            (("SmallDisplacementElement2D4N", (6, 2), (3, 2)), (1.0e-4,), 10.0),
            (("SmallDisplacementElement3D4N", (4, 4, 1), (3, 3, 1)), (1.0e-4, 5.0e-5), 1.0)):
            with self.subTest(displacement = displacement):
                alm_forces, _ = self._RunFriction(mesh, "ALMContactFrictional", friction_coefficient, displacement)
                forces, _ = self._RunFriction(mesh, "PenaltyContactFrictional", friction_coefficient, displacement, 1.0e-1, uzawa = False)
                for force, alm_force in zip(forces[1:], alm_forces[1:]):
                    modulus = math.hypot(*alm_force[:-1])
                    for component, alm_component in zip(force, alm_force):
                        self.assertAlmostEqual(component, alm_component, delta = 5.0e-2 * modulus)

    def test_penalty_stick_number_of_steps(self):
        """The traction of the previous step is considered, so the nodes that stick do not move more with more steps, and the force is zero when the motion is removed"""
        displacement = (1.0e-4,)
        for mesh in ((6, 2), (3, 2)), ((4, 2), (4, 2)):
            with self.subTest(mesh = mesh):
                reference = None
                for number_of_steps in (1, 2, 20):
                    factors = [2.0 * i/number_of_steps for i in range(number_of_steps + 1)] + [0.0]
                    forces, _ = self._RunFriction(("SmallDisplacementElement2D4N", *mesh), "PenaltyContactFrictional", 10.0, displacement, uzawa = False, factors = factors)
                    if reference is None: reference = forces[-2][0]
                    self.assertGreater(reference, 0.0)
                    self.assertAlmostEqual(forces[-2][0], reference, delta = 1.0e-2 * reference)
                    self.assertAlmostEqual(forces[-1][0], 0.0, delta = 2.0e-2 * reference)

    def test_penalty_contact_openings(self):
        """In the last step a node of the boundary of the contact is in compression if it is open, and in tension if it is closed, so it is accepted with a small tension and a message is printed"""
        mesh = ("SmallDisplacementElement3D4N", (4, 4, 1), (3, 3, 1))
        for friction_coefficient, tangent_factor, number_of_nodes in ((1.0, 3.0e-2, 1), (10.0, 1.0e-1, 1), (1.0, 1.0e-1, 0)): # In the last one all the nodes have a right state
            with self.subTest(friction_coefficient = friction_coefficient, tangent_factor = tangent_factor), tempfile.TemporaryDirectory() as log_folder:
                log_file_name = os.path.join(log_folder, "warnings.log")
                output = KM.FileLoggerOutput(log_file_name)
                output.SetSeverity(KM.Logger.Severity.WARNING)
                KM.Logger.AddOutput(output)
                try:
                    forces, main_model_part = self._RunFriction(mesh, "PenaltyContactFrictional", friction_coefficient, (1.0e-4, 5.0e-5), tangent_factor, uzawa = False)
                finally:
                    KM.Logger.Flush()
                    KM.Logger.RemoveOutput(output)
                with open(log_file_name, "r") as log_file:
                    warnings = [line for line in log_file if "CONTACT TENSION" in line]
                self.assertEqual(len(warnings), number_of_nodes)

                self.assertAlmostEqual(forces[-1][-1], - self.pressure, delta = 1.0e-6 * self.pressure)
                active_nodes = [node for node in main_model_part.GetSubModelPart("upper_bottom").Nodes if node.Is(KM.ACTIVE)]
                maximum_pressure = max(- node.GetValue(CSMA.AUGMENTED_NORMAL_CONTACT_PRESSURE) for node in active_nodes)
                nodes_in_tension = [node for node in active_nodes if node.GetValue(CSMA.AUGMENTED_NORMAL_CONTACT_PRESSURE) >= 0.0]
                self.assertEqual(len(nodes_in_tension), number_of_nodes)
                for node in nodes_in_tension:
                    self.assertLess(node.GetValue(CSMA.AUGMENTED_NORMAL_CONTACT_PRESSURE), 1.0e-2 * maximum_pressure)
                    self.assertEqual(node.GetValue(CSMA.AUGMENTED_TANGENT_CONTACT_PRESSURE).norm_2(), 0.0)

class TestUzawaContactPressFit(KratosUnittest.TestCase):
    """A tapered block is pushed with large displacements in a channel with the same material. Only one half is modelled.

    The active set changes in most of the steps, and the inner problem of the Uzawa loop cycles between two sets in some of them.
    """

    def setUp(self):
        KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)

    def _CreateGrid(self, main_model_part, name, divisions, coordinates):
        nx, ny = divisions
        nodes = {(i, j) : main_model_part.CreateNewNode(main_model_part.NumberOfNodes() + 1, *coordinates(i/nx, j/ny), 0.0).Id for j in range(ny + 1) for i in range(nx + 1)}
        for i, j in itertools.product(range(nx), range(ny)):
            connectivity = [nodes[i, j], nodes[i + 1, j], nodes[i + 1, j + 1], nodes[i, j + 1]]
            main_model_part.CreateNewElement("TotalLagrangianElement2D4N", main_model_part.NumberOfElements() + 1, connectivity, main_model_part.GetProperties()[1])
        main_model_part.CreateSubModelPart(name).AddNodes(list(nodes.values()))
        for side, is_side in (("left", lambda i, j: i == 0), ("right", lambda i, j: i == nx), ("top", lambda i, j: j == ny)):
            main_model_part.CreateSubModelPart(name + "_" + side).AddNodes([Id for index, Id in nodes.items() if is_side(*index)])

    def _CreateMesh(self, main_model_part):
        properties = main_model_part.CreateNewProperties(1)
        properties.SetValue(KM.YOUNG_MODULUS, 1.0e3)
        properties.SetValue(KM.POISSON_RATIO, 0.3)
        properties.SetValue(KM.THICKNESS, 1.0)
        properties.SetValue(KM.CONSTITUTIVE_LAW, KM.KratosGlobals.GetConstitutiveLaw("HyperElasticPlaneStrain2DLaw").Clone())
        self._CreateGrid(main_model_part, "block", (5, 16), lambda a, b: (a * (0.45 + 0.1 * min(1.0, b/0.25)), 2.0 + 1.6 * b))
        self._CreateGrid(main_model_part, "channel", (4, 20), lambda a, b: (0.5 + 0.06 * max(0.0, (b - 0.8)/0.2)**2 + 0.5 * a, 2.05 * b))
        contact_model_part = main_model_part.CreateSubModelPart("Contact_Part")
        for name in ("block_right", "channel_left"):
            contact_model_part.AddNodes([node.Id for node in main_model_part.GetSubModelPart(name).Nodes])

    def _Run(self, friction_coefficient, is_uzawa, process_settings):
        """Returns the vertical force of each step"""
        number_of_steps = 40
        suffix = "Frictional" if friction_coefficient > 0.0 else "Frictionless"
        parameters = KM.Parameters("""{
            "problem_data" : {"problem_name" : "press_fit", "parallel_type" : "OpenMP", "start_time" : 0.0, "end_time" : 1.0, "echo_level" : 0},
            "solver_settings" : {
                "model_part_name"              : "Structure",
                "solver_type"                  : "Static",
                "analysis_type"                : "non_linear",
                "domain_size"                  : 2,
                "model_import_settings"        : {"input_type" : "use_input_model_part"},
                "time_stepping"                : {"time_step" : 1.0},
                "convergence_criterion"        : "contact_residual_criterion",
                "residual_relative_tolerance"  : 1.0e-8,
                "residual_absolute_tolerance"  : 1.0e-12,
                "max_iteration"                : 30,
                "contact_settings"             : {}
            },
            "processes" : {
                "contact_process_list" : [{
                    "kratos_module" : "KratosMultiphysics.ContactStructuralMechanicsApplication",
                    "Parameters"    : {
                        "model_part_name"     : "Structure",
                        "contact_model_part"  : {"0" : ["Contact_Part"]},
                        "assume_master_slave" : {"0" : ["block"]}
                    }
                }]
            }
        }""")
        parameters["problem_data"]["end_time"].SetDouble(1.0 - 0.5/number_of_steps)
        parameters["solver_settings"]["time_stepping"]["time_step"].SetDouble(1.0/number_of_steps)
        contact_settings = parameters["solver_settings"]["contact_settings"]
        contact_settings.AddString("mortar_type", ("PenaltyContact" if is_uzawa else "ALMContact") + suffix)
        contact_process = parameters["processes"]["contact_process_list"][0]
        contact_process.AddString("python_module", "penalty_contact_process" if is_uzawa else "alm_contact_process")
        contact_process["Parameters"].AddString("contact_type", suffix)
        contact_process["Parameters"].AddMissingParameters(KM.Parameters(process_settings))
        if friction_coefficient > 0.0:
            contact_process["Parameters"].AddValue("friction_coefficients", KM.Parameters('{"0" : %f}' % friction_coefficient))
        if is_uzawa:
            contact_settings.AddValue("uzawa_settings", KM.Parameters('{"active" : true, "echo_level" : 0}'))
            contact_settings.AddValue("active_set_anti_cycling", KM.Parameters('{"active" : true}'))

        model = KM.Model()
        analysis = ContactAnalysis(model, parameters, self._CreateMesh)
        main_model_part = model["Structure"]
        apply_boundary_conditions = analysis.ApplyBoundaryConditions
        def ApplyBoundaryConditions():
            apply_boundary_conditions()
            for name, directions in (("channel_right", (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y)), ("block_left", (KM.DISPLACEMENT_X,)), ("block_top", (KM.DISPLACEMENT_Y,))):
                for node in main_model_part.GetSubModelPart(name).Nodes:
                    for direction in directions:
                        node.Fix(direction)
            for node in main_model_part.GetSubModelPart("block_top").Nodes:
                node.SetSolutionStepValue(KM.DISPLACEMENT_Y, - 1.2 * main_model_part.ProcessInfo[KM.TIME])
        analysis.ApplyBoundaryConditions = ApplyBoundaryConditions
        forces = []
        finalize_solution_step = analysis.FinalizeSolutionStep
        def FinalizeSolutionStep():
            finalize_solution_step()
            self.assertTrue(analysis.converged[-1], f"Step {len(analysis.converged)} did not converge")
            forces.append(- sum(node.GetSolutionStepValue(KM.REACTION_Y) for node in main_model_part.GetSubModelPart("block_top").Nodes))
        analysis.FinalizeSolutionStep = FinalizeSolutionStep
        analysis.Run()
        self.assertEqual(len(forces), number_of_steps)
        return forces

    def _CheckForces(self, forces, alm_forces):
        for force, alm_force in zip(forces, alm_forces):
            self.assertAlmostEqual(force, alm_force, delta = 1.0e-3 * max(alm_forces))

    @KratosUnittest.skipIfApplicationsNotAvailable("ConstitutiveLawsApplication")
    def test_frictionless(self):
        # NOTE: By default the ALM only updates the normals once per step, and then the force depends on the size of the step. The Uzawa loop updates them in each outer iteration
        alm_forces = self._Run(0.0, False, '{"normal_variation" : "no_derivatives_computation_with_normal_update"}')
        self._CheckForces(self._Run(0.0, True, "{}"), alm_forces)

    @KratosUnittest.skipIfApplicationsNotAvailable("ConstitutiveLawsApplication")
    def test_frictional(self):
        # NOTE: The ALM does not converge in all the steps with the default tangent factor and slip augmentation
        alm_forces = self._Run(0.2, False, '{"tangent_factor" : 1.0, "slip_augmentation_coefficient" : 1.0, "advanced_ALM_parameters" : {"stiffness_factor" : 0.1}}')
        self._CheckForces(self._Run(0.2, True, '{"tangent_factor" : 0.1, "advanced_ALM_parameters" : {"stiffness_factor" : 0.1}}'), alm_forces)

class TestUzawaContactHertz(KratosUnittest.TestCase):
    """Hertz problems of the ALM tests, compared with the ALM and with the analytical solution"""

    def setUp(self):
        KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)

    def _Run(self, file_name, is_uzawa):
        with KratosUnittest.WorkFolderScope(".", __file__):
            with open(file_name + "_parameters.json", "r") as parameter_file:
                parameters = KM.Parameters(parameter_file.read())
            parameters["processes"].RemoveValue("json_check_process") # Results of the ALM
            if is_uzawa:
                contact_settings = parameters["solver_settings"]["contact_settings"]
                contact_settings["mortar_type"].SetString("PenaltyContactFrictionless")
                contact_settings.AddValue("uzawa_settings", KM.Parameters('{"active" : true}'))
                parameters["processes"]["contact_process_list"][0]["python_module"].SetString("penalty_contact_process")
            model = KM.Model()
            analysis = ContactAnalysis(model, parameters)
            analysis.Run()
            self.assertTrue(all(analysis.converged))
            return model["Structure"], model

    def _CheckHertz(self, file_name, load, radius, flexibility, check_maximum_pressure):
        alm_model_part, _alm_model = self._Run(file_name, False)
        alm_pressures = GetSlavePressures(alm_model_part)
        main_model_part, _model = self._Run(file_name, True)
        pressures = GetSlavePressures(main_model_part)

        # The resultant of the contact pressure in each node
        areas = dict.fromkeys(pressures, 0.0)
        for condition in main_model_part.GetSubModelPart("ComputingContact").Conditions:
            pair_area = condition.Calculate(CSMA.PAIR_NODAL_AREA, main_model_part.ProcessInfo)
            for node, area in zip(condition.GetGeometry().GetGeometryPart(0), pair_area):
                areas[node.Id] += area
        forces = {Id : areas[Id] * pressure for Id, pressure in pressures.items()}
        force = sum(forces.values())
        self.assertAlmostEqual(force, load, delta = 1.0e-3 * load)

        # The half-width of an elliptical distribution, from the second moment of the forces
        half_width = 2.0 * math.sqrt(sum(f * main_model_part.GetNode(Id).X**2 for Id, f in forces.items())/force)

        # Analytical solution
        analytical_half_width = math.sqrt(4.0 * load * radius * flexibility/math.pi)
        analytical_pressure = 2.0 * load/(math.pi * analytical_half_width)

        maximum_pressure = max(pressures.values())
        self.assertAlmostEqual(half_width, analytical_half_width, delta = 0.02 * analytical_half_width)
        if check_maximum_pressure:
            self.assertAlmostEqual(maximum_pressure, analytical_pressure, delta = 0.02 * analytical_pressure)

        # The ALM
        alm_maximum_pressure = max(alm_pressures.values())
        self.assertAlmostEqual(maximum_pressure, alm_maximum_pressure, delta = 0.01 * alm_maximum_pressure)
        self.assertEqual(pressures.keys(), alm_pressures.keys())
        for Id, pressure in pressures.items():
            self.assertAlmostEqual(pressure, alm_pressures[Id], delta = 0.01 * alm_maximum_pressure)

    def test_hertz_simple(self):
        """Cylinder (radius 8) against a rigid plane"""
        self._CheckHertz("ALM_frictionless_contact_test_2D/hertz_simple_test", 0.2 * 1.001 * 16.0, 8.0, 0.91/200.0, True)

    def test_hertz_complete(self):
        """Two equal cylinders (radius 8), one of them supported only by the contact, with multipoint constraints"""
        # NOTE: The maximum pressure is 2.15% above the analytical one with this mesh, also with the ALM, so it is only compared with the ALM
        self._CheckHertz("ALM_frictionless_contact_test_2D/hertz_complete_test", 0.5/1.1 * 16.0, 4.0, 2.0 * 0.91/200.0, False)

if __name__ == "__main__":
    KratosUnittest.main()
