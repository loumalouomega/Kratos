import KratosMultiphysics
import KratosMultiphysics.ConstitutiveLawsApplication
import KratosMultiphysics.StructuralMechanicsApplication
import KratosMultiphysics.KratosUnittest as KratosUnittest

# Two divisions of the unit square in each direction
DIVISIONS = 2


class TestPlaneStrainPlasticityElements(KratosUnittest.TestCase):
    """A plane strain square and a cube with fixed thickness must give the same results"""

    def _solve(self, dimension, law_name):
        """Clamps one side and displaces the opposite one. Returns the displacements, the reaction and the iterations of each step"""
        model = KratosMultiphysics.Model()
        model_part = model.CreateModelPart("Main", 2)
        model_part.ProcessInfo[KratosMultiphysics.DOMAIN_SIZE] = dimension
        for variable in (KratosMultiphysics.DISPLACEMENT, KratosMultiphysics.REACTION, KratosMultiphysics.VOLUME_ACCELERATION):
            model_part.AddNodalSolutionStepVariable(variable)
        KratosMultiphysics.ReadMaterialsUtility(model).ReadMaterials(KratosMultiphysics.Parameters('''{
            "properties" : [{
                "model_part_name" : "Main",
                "properties_id"   : 1,
                "Material"        : {
                    "constitutive_law" : {"name" : "''' + law_name + '''"},
                    "Variables"        : {
                        "YOUNG_MODULUS"                   : 1000.0,
                        "POISSON_RATIO"                   : 0.3,
                        "THICKNESS"                       : 1.0,
                        "YIELD_STRESS"                    : 1.0,
                        "FRACTURE_ENERGY"                 : 1.0e6,
                        "HARDENING_CURVE"                 : 3,
                        "KINEMATIC_HARDENING_TYPE"        : 0,
                        "KINEMATIC_PLASTICITY_PARAMETERS" : [100.0],
                        "TANGENT_OPERATOR_ESTIMATION"     : 2
                    },
                    "Tables"           : {}
                }
            }]
        }'''))
        properties = model_part.GetProperties(1)

        n = DIVISIONS + 1
        def node_id(i, j, k):
            return 1 + i + n * (j + n * k)
        for k in range(dimension - 1):
            for j in range(n):
                for i in range(n):
                    model_part.CreateNewNode(node_id(i, j, k), i / DIVISIONS, j / DIVISIONS, float(k))
        for j in range(DIVISIONS):
            for i in range(DIVISIONS):
                nodes = [node_id(i, j, 0), node_id(i + 1, j, 0), node_id(i + 1, j + 1, 0), node_id(i, j + 1, 0)]
                if dimension == 3:
                    nodes += [node + n * n for node in nodes]
                name = "SmallDisplacementElement" + ("3D8N" if dimension == 3 else "2D4N")
                model_part.CreateNewElement(name, 1 + i + DIVISIONS * j, nodes, properties)

        for component in "XYZ":
            KratosMultiphysics.VariableUtils().AddDof(
                KratosMultiphysics.KratosGlobals.GetVariable("DISPLACEMENT_" + component),
                KratosMultiphysics.KratosGlobals.GetVariable("REACTION_" + component), model_part)
        for node in model_part.Nodes:
            node.Fix(KratosMultiphysics.DISPLACEMENT_Z)
            if node.X0 in (0.0, 1.0):
                node.Fix(KratosMultiphysics.DISPLACEMENT_X)
                node.Fix(KratosMultiphysics.DISPLACEMENT_Y)

        strategy = KratosMultiphysics.ResidualBasedNewtonRaphsonStrategy(
            model_part,
            KratosMultiphysics.ResidualBasedIncrementalUpdateStaticScheme(),
            KratosMultiphysics.ResidualCriteria(1.0e-8, 1.0e-10),
            KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(KratosMultiphysics.SkylineLUFactorizationSolver()),
            30, True, False, False)
        strategy.SetEchoLevel(0)
        strategy.Check()
        strategy.Initialize()

        iterations = []
        for step in range(1, 11):
            model_part.CloneTimeStep(float(step))
            model_part.ProcessInfo[KratosMultiphysics.STEP] = step
            for node in model_part.Nodes:
                if node.X0 == 1.0:
                    node.SetSolutionStepValue(KratosMultiphysics.DISPLACEMENT, [5.0e-4 * step, 2.0e-4 * step, 0.0])
            strategy.InitializeSolutionStep()
            strategy.Predict()
            self.assertTrue(strategy.SolveSolutionStep())
            strategy.FinalizeSolutionStep()
            iterations.append(model_part.ProcessInfo[KratosMultiphysics.NL_ITERATION_NUMBER])

        displacements = [model_part.GetNode(1 + i).GetSolutionStepValue(variable) for i in range(n * n)
                         for variable in (KratosMultiphysics.DISPLACEMENT_X, KratosMultiphysics.DISPLACEMENT_Y)]
        reaction = [sum(node.GetSolutionStepValue(variable) for node in model_part.Nodes if node.X0 == 1.0)
                    for variable in (KratosMultiphysics.REACTION_X, KratosMultiphysics.REACTION_Y)]
        return displacements, reaction, iterations

    def test_plane_strain_as_3d(self):
        for hardening in ("Isotropic", "Kinematic"):
            with self.subTest(hardening=hardening):
                law_name = "SmallStrain" + hardening + "Plasticity{}VonMisesVonMises"
                displacements, reaction, iterations = self._solve(2, law_name.format("PlaneStrain"))
                displacements_3d, reaction_3d, iterations_3d = self._solve(3, law_name.format("3D"))
                self.assertVectorAlmostEqual(displacements, displacements_3d, 9)
                self.assertVectorAlmostEqual(reaction, reaction_3d, 6)
                self.assertEqual(iterations, iterations_3d)


if __name__ == '__main__':
    KratosUnittest.main()
