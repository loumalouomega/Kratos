import KratosMultiphysics
import KratosMultiphysics.StructuralMechanicsApplication as StructuralMechanicsApplication
import KratosMultiphysics.KratosUnittest as KratosUnittest

class TestSprismConvergence(KratosUnittest.TestCase):

    def test_large_rotation_cantilever(self):
        """Cantilever of 10 x 1 x 0.1 with a tip load. The Newton strategy must converge in each load step"""
        number_of_divisions = 16
        number_of_steps = 10
        total_load = 4.0

        model = KratosMultiphysics.Model()
        model_part = model.CreateModelPart("Structure", 2)
        model_part.ProcessInfo[KratosMultiphysics.DOMAIN_SIZE] = 3
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.DISPLACEMENT)
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.REACTION)
        model_part.AddNodalSolutionStepVariable(StructuralMechanicsApplication.POINT_LOAD)

        properties = model_part.CreateNewProperties(0)
        properties[KratosMultiphysics.YOUNG_MODULUS] = 1.0e6
        properties[KratosMultiphysics.POISSON_RATIO] = 0.3
        properties[KratosMultiphysics.DENSITY] = 1.0
        properties[KratosMultiphysics.CONSTITUTIVE_LAW] = StructuralMechanicsApplication.LinearElastic3DLaw()

        def node_id(i, j, k):
            return 1 + i + (number_of_divisions + 1) * (j + 2 * k)

        for k in range(2):
            for j in range(2):
                for i in range(number_of_divisions + 1):
                    model_part.CreateNewNode(node_id(i, j, k), 10.0 * i / number_of_divisions, 1.0 * j, 0.1 * k)

        element_id = 0
        for i in range(number_of_divisions):
            a, b, c, d = (i, 0), (i + 1, 0), (i + 1, 1), (i, 1)
            for triangle in ((a, b, c), (a, c, d)):
                element_id += 1
                nodes = [node_id(*point, k) for k in range(2) for point in triangle]
                model_part.CreateNewElement("SolidShellElementSprism3D6N", element_id, nodes, properties)

        tip_nodes = [node_id(number_of_divisions, j, k) for j in range(2) for k in range(2)]
        for index, tip_node in enumerate(tip_nodes):
            model_part.CreateNewCondition("PointLoadCondition3D1N", index + 1, [tip_node], properties)

        for component in "XYZ":
            displacement = KratosMultiphysics.KratosGlobals.GetVariable("DISPLACEMENT_" + component)
            reaction = KratosMultiphysics.KratosGlobals.GetVariable("REACTION_" + component)
            KratosMultiphysics.VariableUtils().AddDof(displacement, reaction, model_part)
            for j in range(2):
                for k in range(2):
                    model_part.GetNode(node_id(0, j, k)).Fix(displacement)

        StructuralMechanicsApplication.PrismNeighboursProcess(model_part).Execute()

        max_iterations = 15
        compute_reactions = False
        reform_dofs = False
        move_mesh = True
        strategy = KratosMultiphysics.ResidualBasedNewtonRaphsonStrategy(
            model_part,
            KratosMultiphysics.ResidualBasedIncrementalUpdateStaticScheme(),
            KratosMultiphysics.ResidualCriteria(1.0e-6, 1.0e-9),
            KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(KratosMultiphysics.SkylineLUFactorizationSolver()),
            max_iterations, compute_reactions, reform_dofs, move_mesh)
        strategy.SetEchoLevel(0)
        strategy.Initialize()

        for step in range(1, number_of_steps + 1):
            model_part.CloneTimeStep(float(step))
            nodal_load = KratosMultiphysics.Array3([0.0, 0.0, total_load * step / number_of_steps / len(tip_nodes)])
            for tip_node in tip_nodes:
                model_part.GetNode(tip_node).SetSolutionStepValue(StructuralMechanicsApplication.POINT_LOAD, nodal_load)
            strategy.InitializeSolutionStep()
            strategy.Predict()
            self.assertTrue(strategy.SolveSolutionStep(), msg="Step {} did not converge".format(step))
            strategy.FinalizeSolutionStep()

        # The solution for the elastica (inextensible beam) is 7.063
        tip_displacement = model_part.GetNode(tip_nodes[0]).GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_Z)
        self.assertAlmostEqual(tip_displacement, 7.063, delta=0.01 * 7.063)

if __name__ == '__main__':
    KratosUnittest.main()
