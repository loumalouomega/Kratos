import json

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.kratos_utilities import CheckIfApplicationsAvailable, DeleteFileIfExisting
from KratosMultiphysics.StructuralMechanicsApplication.stability_check_process import StabilityCheckProcess
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_load_stepping_analysis import StructuralMechanicsLoadSteppingAnalysis

VARIABLES = (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z)
REACTIONS = (KM.REACTION_X, KM.REACTION_Y, KM.REACTION_Z)
ROTATIONS = (KM.ROTATION_X, KM.ROTATION_Y, KM.ROTATION_Z)
MOMENTS = (KM.REACTION_MOMENT_X, KM.REACTION_MOMENT_Y, KM.REACTION_MOMENT_Z)


def _sparse(values):
    values = np.asarray(values, dtype=float)
    matrix = KM.CompressedMatrix(*values.shape)
    for i, j in zip(*np.nonzero(values)): matrix[int(i), int(j)] = float(values[i, j])
    return matrix


def _create_model_part(dimension=3):
    model = KM.Model()
    model_part = model.CreateModelPart("main")
    model_part.ProcessInfo[KM.DOMAIN_SIZE] = dimension
    for variable in (KM.DISPLACEMENT, KM.REACTION, KM.ROTATION, KM.REACTION_MOMENT, KM.VOLUME_ACCELERATION, SMA.POINT_LOAD, KM.POSITIVE_FACE_PRESSURE, KM.NEGATIVE_FACE_PRESSURE,
            SMA.LINE_LOAD, SMA.SURFACE_LOAD, SMA.POINT_MOMENT): model_part.AddNodalSolutionStepVariable(variable)
    model_part.SetBufferSize(2)
    return model, model_part


def _add_dofs(model_part, rotations=False):
    for pair in list(zip(VARIABLES, REACTIONS)) + (list(zip(ROTATIONS, MOMENTS)) if rotations else []): KM.VariableUtils().AddDof(*pair, model_part)


def _strategy(model_part, move_mesh=False):
    strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.ResidualCriteria(1.0e-9, 1.0e-9),
        KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver()), 50, True, False, move_mesh)
    strategy.SetEchoLevel(0)
    strategy.Initialize()
    return strategy


def _solve(strategy, model_part, process=None):
    """One step, with the process where the analysis calls it"""
    model_part.ProcessInfo[KM.STEP] += 1
    model_part.CloneTimeStep(model_part.ProcessInfo[KM.TIME] + 1.0)
    if process: process.ExecuteInitializeSolutionStep()
    strategy.InitializeSolutionStep()
    strategy.Predict()
    is_converged = strategy.SolveSolutionStep()
    if process: process.ExecuteBeforeFinalizeSolutionStep()
    strategy.FinalizeSolutionStep()
    return is_converged


def _process(model, formulation, other=""):
    return StabilityCheckProcess(model, KM.Parameters("""{"model_part_name" : "main", "formulation" : "%s" %s}""" % (formulation, other)))


YOUNG_MODULUS, LENGTH, HEIGHT = 1.0e4, 20.0, 1.0
EULER = np.pi**2 * YOUNG_MODULUS * HEIGHT**3 / 12.0 / (4.0 * LENGTH**2)


class TestStabilityCheck(KratosUnittest.TestCase):
    def _create_column(self, element, elements=8, shift=0.0):
        """Cantilever of elements with nine nodes"""
        model, model_part = _create_model_part(dimension=2)
        properties = model_part.CreateNewProperties(1)
        properties[KM.YOUNG_MODULUS], properties[KM.POISSON_RATIO], properties[KM.THICKNESS] = YOUNG_MODULUS, 0.0, 1.0
        properties[KM.CONSTITUTIVE_LAW] = SMA.LinearElasticPlaneStress2DLaw()
        rows = 2 * elements + 1
        for i in range(rows):
            for j in range(3): model_part.CreateNewNode(3 * i + j + 1, HEIGHT * (0.5 * j - 0.5), LENGTH * i / (rows - 1), 0.0)
        for e in range(elements):
            n = lambda i, j: 3 * (2 * e + i) + j + 1
            model_part.CreateNewElement(element, e + 1, [n(0, 0), n(0, 2), n(2, 2), n(2, 0), n(0, 1), n(1, 2), n(2, 1), n(1, 0), n(1, 1)], properties)
        _add_dofs(model_part)
        for node in model_part.Nodes:
            node.Fix(KM.DISPLACEMENT_Z)
            if node.Y0 == 0.0:
                node.Fix(KM.DISPLACEMENT_X)
                node.Fix(KM.DISPLACEMENT_Y)
        self.top = [3 * (rows - 1) + j for j in (1, 2, 3)]
        for k, node in enumerate(self.top): model_part.CreateNewCondition("PointLoadCondition2D1N", k + 1, [node], properties)
        return model, model_part

    def _load_column(self, model_part, load):
        for node, factor in zip(self.top, (1.0, 4.0, 1.0)): model_part.GetNode(node).SetSolutionStepValue(SMA.POINT_LOAD, [0.0, -load * factor / 6.0, 0.0])

    def test_inertia(self):
        """Matrices with known eigenvalues: differences of second order, moved by a shift, and with multipliers"""
        n = 40
        eigenvalues = 2.0 - 2.0 * np.cos(np.pi * np.arange(1, n + 1) / (n + 1))
        laplacian = 2.0 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)
        for shift in (-0.1, 0.05, 1.03, 3.99, 5.0):
            matrix = _sparse(laplacian - shift * np.eye(n))
            expected = int(np.sum(eigenvalues < shift))
            self.assertEqual(SMA.StabilityAnalysisUtility.CountNegativePivots(matrix)[0], expected)
            if CheckIfApplicationsAvailable("LinearSolversApplication"):
                from KratosMultiphysics.LinearSolversApplication import CalculateSymmetricMatrixInertia
                self.assertEqual(CalculateSymmetricMatrixInertia(matrix)[:2], (expected, 0))
        # Each independent constraint adds one negative pivot
        constraints = np.zeros((2, n))
        constraints[0, [3, 7]], constraints[1, 20] = (1.0, -1.0), 1.0
        matrix = _sparse(np.block([[laplacian, constraints.T], [constraints, np.zeros((2, 2))]]))
        self.assertEqual(SMA.StabilityAnalysisUtility.CountNegativePivots(matrix)[0], 2)

    def test_elastic_column(self):
        """The factor multiplied by the load is always the load of Euler"""
        model, model_part = self._create_column("SmallDisplacementElement2D9N", 24)
        strategy, process = _strategy(model_part), _process(model, "small_displacements", ', "always_calculate_modes" : true, "number_of_modes" : 2')
        loads = EULER * np.array([0.25, 0.5, 0.9, 1.1, 2.0, 8.0, 10.0])
        for load in loads:
            self._load_column(model_part, load)
            self.assertTrue(_solve(strategy, model_part, process))
        factors = np.array([result["factors"] for result in process.results])
        buckling = factors * loads[:, None]
        np.testing.assert_allclose(buckling, buckling[:1] * np.ones((len(loads), 1)), rtol=1.0e-6)
        # With the shear strain the load is a little smaller
        self.assertAlmostEqual(buckling[0, 0] / EULER, 1.0 / (1.0 + 1.2 * EULER / (0.5 * YOUNG_MODULUS)), delta=1.0e-3)
        self.assertAlmostEqual(buckling[0, 1] / EULER, 9.0 / (1.0 + 9.0 * 1.2 * EULER / (0.5 * YOUNG_MODULUS)), delta=0.03)
        self.assertEqual([result["number_of_unstable_modes"] for result in process.results], [0, 0, 0, 1, 1, 1, 2])
        # The mode is the one of the cantilever
        for node in model_part.Nodes: self.assertAlmostEqual(abs(node.GetValue(KM.DISPLACEMENT_X)), 1.0 - np.cos(0.5 * np.pi * node.Y0 / LENGTH), delta=2.0e-3)
        # A tension does not buckle it
        self._load_column(model_part, -EULER)
        _solve(strategy, model_part, process)
        self.assertEqual(process.results[-1]["number_of_unstable_modes"], 0)

    def test_constraints(self):
        """The slaves are not in the count. A rigid top with constraints gives the same load"""
        model, model_part = self._create_column("SmallDisplacementElement2D9N")
        first = self.top[0]
        for k, node in enumerate(self.top[1:]):
            model_part.CreateNewMasterSlaveConstraint("LinearMasterSlaveConstraint", k + 1, model_part.GetNode(first), KM.DISPLACEMENT_X, model_part.GetNode(node), KM.DISPLACEMENT_X, 1.0, 0.0)
        strategy, process = _strategy(model_part), _process(model, "small_displacements", ', "always_calculate_modes" : true')
        for load in (0.5 * EULER, 1.5 * EULER):
            self._load_column(model_part, load)
            _solve(strategy, model_part, process)
        self.assertEqual([result["number_of_unstable_modes"] for result in process.results], [0, 1])
        self.assertAlmostEqual(process.results[0]["factors"][0], 2.0, delta=0.01)
        self.assertAlmostEqual(model_part.GetNode(self.top[1]).GetValue(KM.DISPLACEMENT_X), model_part.GetNode(first).GetValue(KM.DISPLACEMENT_X), delta=1.0e-12)

    def test_geometric_stiffness(self):
        """With an initial stress and without displacements, it is the difference of the stiffness of the total Lagrangian elements with and without the stress"""
        quadrilateral = [(1.0, 0.0), (2.2, 0.1), (2.0, 1.3), (0.9, 1.0)]
        hexahedron = [(x, y, 0.0) for x, y in quadrilateral] + [(x + 0.1, y - 0.1, 1.2 + 0.1 * x) for x, y in quadrilateral]
        cases = (("SmallDisplacementElement2D4N", "TotalLagrangianElement2D4N", SMA.LinearElasticPlaneStress2DLaw, quadrilateral, [3.0, -2.0, 1.5]),
                 ("SmallDisplacementElement3D8N", "TotalLagrangianElement3D8N", SMA.LinearElastic3DLaw, hexahedron, [3.0, -2.0, 1.0, 1.5, -0.7, 0.4]),
                 ("AxisymSmallDisplacementElement2D4N", "AxisymTotalLagrangianElement2D4N", SMA.LinearElasticAxisym2DLaw, quadrilateral, [3.0, -2.0, 5.0, 1.5]))

        def stiffness(element, law, nodes, stress, formulation):
            _, model_part = _create_model_part(dimension=len(nodes[0]))
            properties = model_part.CreateNewProperties(1)
            properties[KM.YOUNG_MODULUS], properties[KM.POISSON_RATIO], properties[KM.THICKNESS] = 100.0, 0.3, 1.0
            properties[KM.CONSTITUTIVE_LAW] = law()
            for k, node in enumerate(nodes): model_part.CreateNewNode(k + 1, *node, *([0.0] if len(node) == 2 else []))
            model_part.CreateNewElement(element, 1, list(range(1, len(nodes) + 1)), properties)
            _add_dofs(model_part)
            _strategy(model_part)
            dimension = len(nodes[0])
            process = KM.SetInitialStateProcess2D if dimension == 2 else KM.SetInitialStateProcess3D
            process(model_part, KM.Vector([0.0] * len(stress)), KM.Vector(stress), KM.Matrix(np.eye(dimension))).ExecuteInitializeSolutionStep()
            utility = SMA.StabilityAnalysisUtility(model_part, formulation)
            utility.Update()
            matrix, tangent = (np.array([[item[i, j] for j in range(item.Size2())] for i in range(item.Size1())]) for item in (utility.GetMatrix(), utility.GetTangent()))
            used = np.abs(tangent).max(axis=1) > 0.0
            return matrix[np.ix_(used, used)], tangent[np.ix_(used, used)]

        for small, large, law, nodes, stress in cases:
            matrix, tangent = stiffness(small, law, nodes, stress, "small_displacements")
            expected = stiffness(large, law, nodes, stress, "large_displacements")[0] - stiffness(large, law, nodes, [0.0] * len(stress), "large_displacements")[0]
            self.assertGreater(np.abs(expected).max(), 0.5)
            np.testing.assert_allclose(matrix - tangent, expected, atol=1.0e-10, err_msg=small)

    def test_other_unknowns(self):
        """The unknowns that are not displacements add negative pivots also in a stable state"""
        model, model_part = _create_model_part(dimension=2)
        model_part.AddNodalSolutionStepVariable(KM.VOLUMETRIC_STRAIN)
        properties = model_part.CreateNewProperties(1)
        properties[KM.YOUNG_MODULUS], properties[KM.POISSON_RATIO], properties[KM.THICKNESS] = YOUNG_MODULUS, 0.3, 1.0
        properties[KM.CONSTITUTIVE_LAW] = SMA.LinearElasticPlaneStrain2DLaw()
        n = 3
        for i in range(n + 1):
            for j in range(n + 1): model_part.CreateNewNode(i * (n + 1) + j + 1, i / n, j / n, 0.0)
        for i in range(n):
            for j in range(n):
                a = i * (n + 1) + j + 1
                model_part.CreateNewElement("SmallDisplacementMixedVolumetricStrainElement2D4N", i * n + j + 1, [a, a + n + 1, a + n + 2, a + 1], properties)
        _add_dofs(model_part)
        KM.VariableUtils().AddDof(KM.VOLUMETRIC_STRAIN, model_part)
        for node in model_part.Nodes:
            node.Fix(KM.DISPLACEMENT_Z)
            if node.Y0 == 0.0:
                node.Fix(KM.DISPLACEMENT_X)
                node.Fix(KM.DISPLACEMENT_Y)
        _strategy(model_part)
        process = _process(model, "small_displacements")
        result = process.Calculate()
        self.assertEqual(process.utility.GetNumberOfSecondaryDofs(), (n + 1)**2)
        self.assertEqual((result["applies"], result["number_of_unstable_modes"]), (True, 0))

    def test_plastic_column(self):
        """Cantilever with a round section: the critical stress has the tangent modulus after the yield"""
        if not CheckIfApplicationsAvailable("ConstitutiveLawsApplication"): self.skipTest("It needs the ConstitutiveLawsApplication")
        import KratosMultiphysics.ConstitutiveLawsApplication as CLA
        young, tangent, yield_stress, radius, length = 210000.0, 70000.0, 4.0, 10.0, 1000.0
        model, model_part = _create_model_part()
        material = model_part.CreateNewProperties(2)
        material[KM.YOUNG_MODULUS], material[KM.POISSON_RATIO], material[KM.YIELD_STRESS], material[KM.DENSITY] = young, 0.3, yield_stress, 1.0
        material[KM.KratosGlobals.GetVariable("ISOTROPIC_HARDENING_MODULUS")] = young * tangent / (young - tangent)
        material[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw("UniaxialChabocheLaw").Clone()
        properties = model_part.CreateNewProperties(1)
        properties.AddSubProperties(material)
        fibers = []
        rings, sectors = 20, 40
        for i in range(rings):
            # Area and second moment of each ring
            inner, outer = radius * i / rings, radius * (i + 1) / rings
            area, mean = np.pi * (outer**2 - inner**2), np.sqrt(0.5 * (outer**2 + inner**2))
            for j in range(sectors):
                angle = 2.0 * np.pi * (j + 0.5) / sectors
                fibers.append([mean * np.cos(angle), mean * np.sin(angle), area / sectors, 2])
        settings = KM.Parameters("""{"name" : "FiberSectionConstitutiveLaw", "section" : {"fibers" : []}}""")
        for fiber in fibers: settings["section"]["fibers"].Append(KM.Parameters(json.dumps([float(value) for value in fiber[:3]] + [2])))
        area = np.pi * radius**2
        properties[KM.YOUNG_MODULUS], properties[KM.POISSON_RATIO], properties[KM.DENSITY] = young, 0.3, 1.0
        properties[SMA.CROSS_AREA], properties[SMA.I33], properties[SMA.I22], properties[SMA.TORSIONAL_INERTIA] = area, 0.25 * area * radius**2, 0.25 * area * radius**2, 0.5 * area * radius**2
        properties[SMA.AREA_EFFECTIVE_Y] = properties[SMA.AREA_EFFECTIVE_Z] = 0.9 * area
        properties[KM.CONSTITUTIVE_LAW] = SMA.FiberSectionConstitutiveLaw().Create(settings)
        n = 25
        for i in range(n + 1): model_part.CreateNewNode(i + 1, length * i / n, 0.0, 0.0)
        for i in range(n): model_part.CreateNewElement("LinearTimoshenkoBeamElement3D2N", i + 1, [i + 1, i + 2], properties)
        model_part.CreateNewCondition("PointLoadCondition3D1N", 1, [n + 1], properties)
        _add_dofs(model_part, True)
        for variable in VARIABLES + ROTATIONS: model_part.GetNode(1).Fix(variable)
        KM.VariableUtils().ApplyFixity(KM.ROTATION_X, True, model_part.Nodes)
        strategy, process = _strategy(model_part), _process(model, "small_displacements", ', "always_calculate_modes" : true')
        for stress in (2.0, 3.9, 4.2, 4.4):
            model_part.GetNode(n + 1).SetSolutionStepValue(SMA.POINT_LOAD, [-stress * area, 0.0, 0.0])
            self.assertTrue(_solve(strategy, model_part, process))
            critical = process.results[-1]["factors"][0] * stress
            self.assertAlmostEqual(critical, 12.95 if stress < yield_stress else 4.318, delta=0.01 if stress < yield_stress else 0.003)
        self.assertEqual([result["is_stable"] for result in process.results], [True, True, True, False])
        # The two bending modes of a round section
        self.assertEqual(process.results[-1]["number_of_unstable_modes"], 2)

    def test_plate(self):
        """Square plate with simple supports and compression in one direction: the coefficient of the load is 4"""
        side, thickness, n = 1.0, 0.01, 12
        for element, tolerance in (("ShellThickElement3D4N", 0.03), ("ShellThinElement3D3N", 0.04)):
            model, model_part = _create_model_part()
            properties = model_part.CreateNewProperties(1)
            properties[KM.YOUNG_MODULUS], properties[KM.POISSON_RATIO], properties[KM.THICKNESS], properties[KM.DENSITY] = 2.0e11, 0.3, thickness, 1.0
            properties[KM.CONSTITUTIVE_LAW] = SMA.ReissnerMindlinShellElasticConstitutiveLaw() if element == "ShellThickElement3D4N" else SMA.LinearElasticPlaneStress2DLaw()
            # An inclined plate
            rotation = np.array([[0.6, 0.0], [0.0, 1.0], [0.8, 0.0]])
            index = lambda i, j: i * (n + 1) + j + 1
            for i in range(n + 1):
                for j in range(n + 1): model_part.CreateNewNode(index(i, j), *(rotation @ np.array([side * i / n, side * j / n])))
            counter = 0
            for i in range(n):
                for j in range(n):
                    nodes = [index(i, j), index(i + 1, j), index(i + 1, j + 1), index(i, j + 1)]
                    for connectivity in ([nodes] if element.endswith("4N") else [nodes[:3], [nodes[0], nodes[2], nodes[3]]]):
                        counter += 1
                        model_part.CreateNewElement(element, counter, connectivity, properties)
            _add_dofs(model_part, True)
            load = 1.0e5
            strategy, process = None, _process(model, "small_displacements", ', "always_calculate_modes" : true')
            for i in range(n + 1):
                for j in range(n + 1):
                    node = model_part.GetNode(index(i, j))
                    if i in (0, n) or j in (0, n):
                        # Only the movement in the plane is free
                        if i == 0:
                            node.Fix(KM.DISPLACEMENT_X), node.Fix(KM.DISPLACEMENT_Z)
                        else:
                            model_part.CreateNewMasterSlaveConstraint("LinearMasterSlaveConstraint", node.Id, node, KM.DISPLACEMENT_X, node, KM.DISPLACEMENT_Z, 0.8 / 0.6, 0.0)
                    if i == n:
                        model_part.CreateNewCondition("PointLoadCondition3D1N", node.Id, [node.Id], properties)
                        force = -load * side / n * (0.5 if j in (0, n) else 1.0)
                        node.SetSolutionStepValue(SMA.POINT_LOAD, list(force * rotation[:, 0]))
            model_part.GetNode(1).Fix(KM.DISPLACEMENT_Y)
            strategy = _strategy(model_part)
            _solve(strategy, model_part, process)
            reference = 4.0 * np.pi**2 * 2.0e11 * thickness**3 / 12.0 / (1.0 - 0.09) / side**2
            self.assertAlmostEqual(process.results[0]["factors"][0] * load / reference, 1.0, delta=tolerance)

    def test_branch_and_intervals(self):
        """With large displacements the perfect column goes on along the axis, or follows the bent path if the mode is added"""
        model, model_part = self._create_column("TotalLagrangianElement2D9N")
        name = "stability_check.dat"
        self.addCleanup(DeleteFileIfExisting, name)
        loads = EULER * np.array([0.5, 0.9, 1.05, 1.1, 1.2, 1.3152])
        for amplitude in (0.0, 1.0):
            model, model_part = self._create_column("TotalLagrangianElement2D9N")
            strategy = _strategy(model_part, True)
            process = _process(model, "large_displacements", ', "branch_amplitude" : %f, "output_file_name" : "%s"' % (amplitude, name))
            counts = []
            for load in loads:
                self._load_column(model_part, load)
                self.assertTrue(_solve(strategy, model_part, process))
                counts.append(process.results[-1]["number_of_unstable_modes"])
            deflection = abs(model_part.GetNode(self.top[1]).GetSolutionStepValue(KM.DISPLACEMENT_X))
            if amplitude == 0.0:
                self.assertEqual(counts, [0, 0, 1, 1, 1, 1])
                self.assertLess(deflection, 1.0e-6)
                # The lowest value is negative in the first unstable step
                self.assertLess(process.results[2]["factors"][0], 0.0)
            else:
                self.assertEqual(counts, [0, 0, 1, 0, 0, 0])
                # Elastica with 60 degrees in the free end: P / P_E = (2 K / pi)^2 = 1.1518 and a deflection of 0.5932 L. The load is corrected by the shortening and the shear
                points = [(2.0 * np.arcsin(k), k) for k in np.linspace(0.3, 0.9, 200)]
                elliptic = lambda k: np.mean(1.0 / np.sqrt(1.0 - (k * np.sin((np.arange(2000) + 0.5) * np.pi / 4000.0))**2)) * np.pi / 2.0
                curve = np.array([((2.0 * elliptic(k) / np.pi)**2, 2.0 * k / elliptic(k)) for _, k in points])
                self.assertAlmostEqual(deflection / LENGTH, np.interp(1.3152, *curve.T), delta=0.01)
        with open(name) as output: self.assertEqual(len(output.readlines()), len(loads) + 1)
        for other, number in ((', "step_interval" : 2', 2), (', "time_interval" : 3.0', 2)):
            model, model_part = self._create_column("TotalLagrangianElement2D9N")
            strategy, process = _strategy(model_part, True), _process(model, "large_displacements", other)
            for load in loads[:5]:
                self._load_column(model_part, 0.1 * load)
                _solve(strategy, model_part, process)
            self.assertEqual(len(process.results), number)

    def _run_truss(self, analysis_type, other_process):
        """Two bars in an angle, with a vertical load that grows linearly"""
        half_span, rise, young, area = 10.0, 1.0, 1.0e5, 1.0
        limit = 2.0 / 3.0**1.5 * young * area * rise**3 / (half_span**2 + rise**2)**1.5
        mdpa, materials = "stability_check_truss", "stability_check_truss.json"
        with open(mdpa + ".mdpa", "w") as output:
            output.write("Begin Properties 1\nEnd Properties\nBegin Nodes\n1 0 0 0\n2 %f %f 0\n3 %f 0 0\nEnd Nodes\nBegin Elements TotalLagrangianTrussElement2D2N\n1 1 1 2\n2 1 2 3\nEnd Elements\n" % (half_span, rise, 2.0 * half_span))
            output.write("Begin Conditions PointLoadCondition2D1N\n1 1 2\nEnd Conditions\nBegin SubModelPart supports\nBegin SubModelPartNodes\n1\n3\nEnd SubModelPartNodes\nEnd SubModelPart\n")
            output.write("Begin SubModelPart load\nBegin SubModelPartNodes\n2\nEnd SubModelPartNodes\nBegin SubModelPartConditions\n1\nEnd SubModelPartConditions\nEnd SubModelPart\n")
        with open(materials, "w") as output:
            output.write("""{"properties" : [{"model_part_name" : "Structure", "properties_id" : 1, "Material" : {"constitutive_law" : {"name" : "TrussConstitutiveLaw"},
                "Variables" : {"YOUNG_MODULUS" : %f, "CROSS_AREA" : %f, "DENSITY" : 1.0, "TRUSS_PRESTRESS_PK2" : 0.0}, "Tables" : {}}}]}""" % (young, area))
        for name in (mdpa + ".mdpa", mdpa + ".time", materials): self.addCleanup(DeleteFileIfExisting, name)
        parameters = KM.Parameters("""{
            "problem_data"    : {"problem_name" : "truss", "parallel_type" : "OpenMP", "echo_level" : 0, "start_time" : 0.0, "end_time" : 2.0},
            "solver_settings" : {
                "solver_type" : "Static", "model_part_name" : "Structure", "domain_size" : 2, "echo_level" : 0, "analysis_type" : "non_linear",
                "model_import_settings" : {"input_type" : "mdpa", "input_filename" : "%s"}, "material_import_settings" : {"materials_filename" : "%s"},
                "time_stepping" : {"time_step" : 0.25}, "move_mesh_flag" : true, "max_iteration" : 30,
                "convergence_criterion" : "residual_criterion", "residual_relative_tolerance" : 1e-9, "residual_absolute_tolerance" : 1e-9
            },
            "processes" : {
                "constraints" : [{"python_module" : "assign_vector_variable_process", "kratos_module" : "KratosMultiphysics",
                    "Parameters" : {"model_part_name" : "Structure.supports", "variable_name" : "DISPLACEMENT", "constrained" : [true, true, true], "value" : [0.0, 0.0, 0.0], "interval" : [0.0, "End"]}},
                    {"python_module" : "assign_vector_variable_process", "kratos_module" : "KratosMultiphysics",
                    "Parameters" : {"model_part_name" : "Structure.load", "variable_name" : "DISPLACEMENT", "constrained" : [false, false, true], "value" : [null, null, 0.0], "interval" : [0.0, "End"]}}],
                "loads" : [{"python_module" : "assign_vector_by_direction_to_condition_process", "kratos_module" : "KratosMultiphysics",
                    "Parameters" : {"model_part_name" : "Structure.load", "variable_name" : "POINT_LOAD", "modulus" : "%.12g*t", "direction" : [0.0, -1.0, 0.0], "interval" : [0.0, "End"]}}],
                "checks" : [{"python_module" : "stability_check_process", "kratos_module" : "KratosMultiphysics.StructuralMechanicsApplication",
                    "Parameters" : {"model_part_name" : "Structure", "formulation" : "large_displacements" %s}}]
            },
            "output_processes" : {}
        }""" % (mdpa, materials, 0.9 * limit, other_process))
        analysis = analysis_type(KM.Model(), parameters)
        analysis.Run()
        process = [item for item in analysis._GetListOfProcesses() if isinstance(item, StabilityCheckProcess)][0]
        return analysis, process

    def test_snap_through(self):
        """The lowest value goes to zero in the limit point, and it is the stiffness of the theory"""
        # Without the control, the structure has jumped to another stable position
        analysis, process = self._run_truss(StructuralMechanicsAnalysis, ', "always_calculate_modes" : true')
        self.assertLess(analysis.model["Structure"].GetNode(2).GetSolutionStepValue(KM.DISPLACEMENT_Y), -2.0)
        factors = [result["factors"][0] for result in process.results]
        self.assertTrue(factors[0] > factors[1] > factors[2] > factors[3] > 0.0)
        # Vertical stiffness E A / L^3 (3 z^2 - h^2), for small strains
        for result, factor in zip(process.results[:4], factors):
            load = 0.9 * result["TIME"] * 2.0 / 3.0**1.5
            z = max(root.real for root in np.roots([1.0, 0.0, -1.0, load]))
            self.assertAlmostEqual(factor, 1.0e5 / (101.0)**1.5 * (3.0 * z**2 - 1.0), delta=1.0e-2 * factors[0])

    def test_column_with_cut_steps(self):
        """The steps are cut until the critical load of the column, and the analysis stops"""
        outer = self

        class ColumnAnalysis(StructuralMechanicsLoadSteppingAnalysis):
            def ApplyBoundaryConditions(self):
                super().ApplyBoundaryConditions()
                outer._load_column(self.model["main"], EULER * self.model["main"].ProcessInfo[KM.TIME])

        results = {}
        for formulation, element, stop in (("small_displacements", "SmallDisplacementElement2D9N", True), ("large_displacements", "TotalLagrangianElement2D9N", True), ("large_displacements", "TotalLagrangianElement2D9N", False)):
            model, model_part = self._create_column(element)
            parameters = KM.Parameters("""{
                "problem_data"    : {"problem_name" : "column", "parallel_type" : "OpenMP", "echo_level" : 0, "start_time" : 0.0, "end_time" : 3.0},
                "solver_settings" : {
                    "solver_type" : "Static", "model_part_name" : "main", "domain_size" : 2, "echo_level" : 0, "analysis_type" : "non_linear", "model_import_settings" : {"input_type" : "use_input_model_part"},
                    "time_stepping" : {"time_step" : 0.6}, "move_mesh_flag" : %s, "max_iteration" : 30, "rotation_dofs" : true,
                    "convergence_criterion" : "residual_criterion", "residual_relative_tolerance" : 1e-9, "residual_absolute_tolerance" : 1e-9
                },
                "processes" : {"checks" : [{"python_module" : "stability_check_process", "kratos_module" : "KratosMultiphysics.StructuralMechanicsApplication",
                    "Parameters" : {"model_part_name" : "main", "formulation" : "%s", "cut_step" : true, "minimum_time_step" : 1.0e-4, "stop_when_unstable" : %s}}]},
                "output_processes" : {}, "step_controller_settings" : {"type" : "event_step_controller"}
            }""" % (str(formulation[0] == "l").lower(), formulation, str(stop).lower()))
            for node in model_part.Nodes:
                for variable in ROTATIONS: node.Fix(variable)
            analysis = ColumnAnalysis(model, parameters)
            analysis.Run()
            process = [item for item in analysis._GetListOfProcesses() if isinstance(item, StabilityCheckProcess)][0]
            times = [result["TIME"] for result in process.results]
            unstable = [k for k, result in enumerate(process.results) if not result["is_stable"]]
            self.assertLessEqual(times[unstable[0]] - times[unstable[0] - 1], 1.0e-4 * (1.0 + 1.0e-6))
            results[formulation, stop] = times[unstable[0]]
            self.assertLess(len(times), 16)
            if stop:
                self.assertEqual(unstable, [len(times) - 1])
            else:
                # The steps have their previous size after the critical point
                self.assertAlmostEqual(times[-1], 3.0)
        self.assertAlmostEqual(results["small_displacements", True], 1.0 / (1.0 + 1.2 * EULER / (0.5 * YOUNG_MODULUS)), delta=1.0e-3)
        self.assertAlmostEqual(results["large_displacements", True], 1.0, delta=0.01)
        self.assertEqual(results["large_displacements", True], results["large_displacements", False])

    def test_irreversible_bar(self):
        """Bar in tension with damage a and its gradient. In the homogeneous state the long bars are unstable

        Energy: E (1 - a)^2 e^2 / 2 + w (a + l^2 a'^2). The second variation with the displacement of equilibrium (fixed ends) is the integral of 2 w l^2 b'^2 + E e^2 b^2 - 4 E e^2 (b^2 - mean(b)^2), and its
        minimum with b >= 0 has support in a part of the bar if it is long
        """
        n = 120
        strain_energy = 2.0  # E e^2, and w = 1 from the criterion of damage at a = 0
        young, width, ell = 1.0, 1.0, 1.0
        strain = np.sqrt(strain_energy / young)

        def matrices(length):
            h = length / n
            size = 2 * (n + 1)
            stiffness = np.zeros((size, size))
            for e in range(n):
                u, a = [e, e + 1], [n + 1 + e, n + 2 + e]
                derivative = np.array([-1.0, 1.0]) / h
                stiffness[np.ix_(u, u)] += young * h * np.outer(derivative, derivative)
                stiffness[np.ix_(u, a)] += -2.0 * young * strain * h * np.outer(derivative, [0.5, 0.5])
                stiffness[np.ix_(a, u)] += -2.0 * young * strain * h * np.outer([0.5, 0.5], derivative)
                stiffness[np.ix_(a, a)] += strain_energy * h * np.outer([0.5, 0.5], [0.5, 0.5]) + 2.0 * width * ell**2 * h * np.outer(derivative, derivative)
            for i in (0, n):
                stiffness[i, :] = stiffness[:, i] = 0.0
                stiffness[i, i] = 1.0
            return stiffness

        equations = list(range(n + 1, 2 * n + 2))
        signs = {}
        for length in (1.0, 2.0, 4.0, 6.0, 8.0):
            value, vector = SMA.StabilityAnalysisUtility.CalculateIrreversibleStability(_sparse(matrices(length)), equations)
            self.assertGreaterEqual(min(vector), 0.0)
            signs[length] = value
            # The condensed matrix with the same rate gives the same value, and no other positive rate has a lower one
            full = matrices(length)
            u, a = list(range(n + 1)), equations
            reduced = full[np.ix_(a, a)] - full[np.ix_(a, u)] @ np.linalg.solve(full[np.ix_(u, u)], full[np.ix_(u, a)])
            self.assertAlmostEqual(np.array(vector) @ reduced @ np.array(vector), value, delta=1.0e-9)
            x = np.linspace(0.0, 1.0, n + 1)
            for part in np.linspace(0.1, 1.0, 19):
                trial = np.where(x < part, 1.0 + np.cos(np.pi * x / part), 0.0)
                self.assertLessEqual(value, trial @ reduced @ trial / (trial @ trial) * (1.0 + 1.0e-6) + 1.0e-9)
        self.assertGreater(signs[1.0], 0.0)
        self.assertLess(signs[8.0], 0.0)
        values = [signs[key] for key in sorted(signs)]
        self.assertEqual(sorted(np.sign(values), reverse=True), list(np.sign(values)))

    def test_wrong_cases(self):
        """There is a warning and no result if the stiffness is not symmetric, here because of a pressure that follows a free face"""
        with self.assertRaisesRegex(Exception, "formulation"): _process(self._create_column("SmallDisplacementElement2D9N")[0], "other")
        with self.assertRaisesRegex(Exception, "minimum_time_step"): _process(self._create_column("SmallDisplacementElement2D9N")[0], "large_displacements", ', "cut_step" : true')
        model, model_part = self._create_column("TotalLagrangianElement2D9N")
        for i in range(8): model_part.CreateNewCondition("LineLoadCondition2D3N", 100 + i, [6 * i + 7, 6 * i + 1, 6 * i + 4], model_part.GetProperties()[1])
        for node in model_part.Nodes: node.SetSolutionStepValue(KM.POSITIVE_FACE_PRESSURE, 0.01)
        strategy, process = _strategy(model_part, True), _process(model, "large_displacements")
        self.assertTrue(_solve(strategy, model_part, process))
        self.assertFalse(process.results[0]["applies"])
        self.assertIsNone(process.results[0]["is_stable"])


if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
