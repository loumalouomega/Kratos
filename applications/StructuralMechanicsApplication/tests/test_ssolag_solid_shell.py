import KratosMultiphysics
import KratosMultiphysics.StructuralMechanicsApplication as StructuralMechanicsApplication
import KratosMultiphysics.KratosUnittest as KratosUnittest

# The section numbers are the ones of F.G. Flores, Comput. Methods Appl. Mech. Engrg. 303 (2016) 260-287

def CreateModelPart(model, lower_nodes, thickness, quadrilaterals, young_modulus, poisson_ratio):
    """Creates a mesh with one element across the thickness. The nodes of the upper face are numbered after the ones of the lower face"""
    model_part = model.CreateModelPart("Structure", 2)
    model_part.ProcessInfo[KratosMultiphysics.DOMAIN_SIZE] = 3
    model_part.AddNodalSolutionStepVariable(KratosMultiphysics.DISPLACEMENT)
    model_part.AddNodalSolutionStepVariable(KratosMultiphysics.REACTION)
    model_part.AddNodalSolutionStepVariable(StructuralMechanicsApplication.POINT_LOAD)

    properties = model_part.CreateNewProperties(0)
    properties[KratosMultiphysics.YOUNG_MODULUS] = young_modulus
    properties[KratosMultiphysics.POISSON_RATIO] = poisson_ratio
    properties[KratosMultiphysics.DENSITY] = 1.0
    properties[KratosMultiphysics.CONSTITUTIVE_LAW] = StructuralMechanicsApplication.LinearElastic3DLaw()

    number_of_nodes = len(lower_nodes)
    for index, (x, y) in enumerate(lower_nodes):
        model_part.CreateNewNode(index + 1, x, y, -0.5 * thickness)
        model_part.CreateNewNode(index + 1 + number_of_nodes, x, y, 0.5 * thickness)
    for index, quadrilateral in enumerate(quadrilaterals):
        nodes = [node + 1 for node in quadrilateral] + [node + 1 + number_of_nodes for node in quadrilateral]
        model_part.CreateNewElement("SolidShellElementSsolag3D8N", index + 1, nodes, properties)

    for component in "XYZ":
        displacement = KratosMultiphysics.KratosGlobals.GetVariable("DISPLACEMENT_" + component)
        reaction = KratosMultiphysics.KratosGlobals.GetVariable("REACTION_" + component)
        KratosMultiphysics.VariableUtils().AddDof(displacement, reaction, model_part)

    return model_part

def CreateStrategy(model_part, relative_tolerance):
    max_iterations = 30
    compute_reactions = False
    reform_dofs = False
    move_mesh = True
    strategy = KratosMultiphysics.ResidualBasedNewtonRaphsonStrategy(
        model_part,
        KratosMultiphysics.ResidualBasedIncrementalUpdateStaticScheme(),
        KratosMultiphysics.ResidualCriteria(relative_tolerance, 1.0e-12),
        KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(KratosMultiphysics.SkylineLUFactorizationSolver()),
        max_iterations, compute_reactions, reform_dofs, move_mesh)
    strategy.SetEchoLevel(0)
    strategy.Initialize()
    strategy.Check()
    return strategy

class TestSsolagPatch(KratosUnittest.TestCase):
    """Patch tests of section 4.1, for displacements 1000 times smaller to compare with the linear solution"""

    scale = 1.0e-3

    def _solve(self, displacement, is_fixed):
        nodes = [(0.0, 0.0), (0.24, 0.0), (0.24, 0.12), (0.0, 0.12), (0.04, 0.02), (0.18, 0.03), (0.16, 0.08), (0.08, 0.08)]
        quadrilaterals = [(0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7), (4, 5, 6, 7)]
        model_part = CreateModelPart(self.model, nodes, 0.001, quadrilaterals, 1.0e6, 0.25)
        strategy = CreateStrategy(model_part, 1.0e-9)

        model_part.CloneTimeStep(1.0)
        for node in model_part.Nodes:
            values = displacement(node.X0, node.Y0, node.Z0)
            for component, value in zip("XYZ", values):
                if is_fixed(node, component):
                    variable = KratosMultiphysics.KratosGlobals.GetVariable("DISPLACEMENT_" + component)
                    node.Fix(variable)
                    node.SetSolutionStepValue(variable, self.scale * value)
        strategy.InitializeSolutionStep()
        strategy.Predict()
        self.assertTrue(strategy.SolveSolutionStep())
        strategy.FinalizeSolutionStep()
        return model_part

    def _check_stresses(self, model_part, expected_lower_stress, expected_upper_stress, tolerance):
        for element in model_part.Elements:
            stresses = element.CalculateOnIntegrationPoints(KratosMultiphysics.CAUCHY_STRESS_VECTOR, model_part.ProcessInfo)
            self.assertEqual(len(stresses), 8)
            for index, stress in enumerate(stresses):
                expected_stress = expected_lower_stress if index < 4 else expected_upper_stress
                for value, expected_value in zip(stress, expected_stress):
                    self.assertAlmostEqual(value / self.scale, expected_value, delta=tolerance)

    def setUp(self):
        self.model = KratosMultiphysics.Model()

    def test_membrane(self):
        def displacement(x, y, z):
            return 1.0e-3 * (x + 0.5 * y), 1.0e-3 * (y + 0.5 * x), 0.0

        def is_fixed(node, component):
            is_external = (node.Id - 1) % 8 < 4
            return is_external if component != "Z" else node.Id <= 8

        model_part = self._solve(displacement, is_fixed)
        expected_stress = [4000.0 / 3.0, 4000.0 / 3.0, 0.0, 400.0, 0.0, 0.0]
        self._check_stresses(model_part, expected_stress, expected_stress, 1.0e-2)

    def test_bending(self):
        def displacement(x, y, z):
            return -1.0e-3 * (x + 0.5 * y) * z, -1.0e-3 * (y + 0.5 * x) * z, 0.5e-3 * (x**2 + x * y + y**2)

        def is_fixed(node, component):
            is_external = (node.Id - 1) % 8 < 4
            return is_external and (component != "Z" or node.Id <= 8)

        model_part = self._solve(displacement, is_fixed)
        expected_stress = [0.3849, 0.3849, 0.0, 0.1155, 0.0, 0.0]
        self._check_stresses(model_part, expected_stress, [-value for value in expected_stress], 1.0e-3 * 0.3849)

class TestSsolagCantilever(KratosUnittest.TestCase):
    """Cantilever of 10 x 1 x 0.1 with a tip load, section 4.3. The results of the paper correspond to a load of 4, not to 40"""

    def _tip_displacement(self, poisson_ratio, lower_side, upper_side, relative_tolerance):
        number_of_divisions = 16
        number_of_steps = 10
        total_load = 4.0
        model = KratosMultiphysics.Model()
        nodes = [(x, 0.0) for x in lower_side] + [(x, 1.0) for x in upper_side]
        offset = number_of_divisions + 1
        quadrilaterals = [(i, i + 1, i + 1 + offset, i + offset) for i in range(number_of_divisions)]
        model_part = CreateModelPart(model, nodes, 0.1, quadrilaterals, 1.0e6, poisson_ratio)

        tip_nodes = [node for node in model_part.Nodes if node.X0 > 10.0 - 1.0e-6]
        for index, node in enumerate(tip_nodes):
            model_part.CreateNewCondition("PointLoadCondition3D1N", index + 1, [node.Id], model_part.GetProperties()[0])
        for node in model_part.Nodes:
            if node.X0 < 1.0e-6:
                node.Fix(KratosMultiphysics.DISPLACEMENT_X)
                node.Fix(KratosMultiphysics.DISPLACEMENT_Y)
                node.Fix(KratosMultiphysics.DISPLACEMENT_Z)

        strategy = CreateStrategy(model_part, relative_tolerance)
        for step in range(1, number_of_steps + 1):
            model_part.CloneTimeStep(float(step))
            for node in tip_nodes:
                node.SetSolutionStepValue(StructuralMechanicsApplication.POINT_LOAD_Z, total_load * step / number_of_steps / len(tip_nodes))
            strategy.InitializeSolutionStep()
            strategy.Predict()
            self.assertTrue(strategy.SolveSolutionStep(), msg="Step {} did not converge".format(step))
            strategy.FinalizeSolutionStep()

        return sum(node.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_Z) for node in tip_nodes) / len(tip_nodes)

    def test_uniform_mesh(self):
        side = [10.0 * i / 16 for i in range(17)]
        # The lowest residual that can be reached is proportional to the bulk modulus
        for poisson_ratio, expected_displacement, tolerance in ((0.0, 7.05, 1.0e-6), (0.3, 7.03, 1.0e-6), (0.4999, 7.00, 1.0e-4)):
            with self.subTest(poisson_ratio=poisson_ratio):
                self.assertAlmostEqual(self._tip_displacement(poisson_ratio, side, side, tolerance), expected_displacement, delta=0.01 * expected_displacement)

    def test_distorted_mesh(self):
        # Measured in Fig. 4(a) of the paper
        def side(end_length, central_length):
            points = [0.0]
            for length in [end_length] * 4 + [central_length] * 8 + [end_length] * 4:
                points.append(points[-1] + length)
            return points
        self.assertAlmostEqual(self._tip_displacement(0.4999, side(0.875, 0.375), side(0.375, 0.875), 1.0e-4), 6.58, delta=0.02 * 6.58)

if __name__ == '__main__':
    KratosUnittest.main()
