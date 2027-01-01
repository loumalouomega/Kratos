import KratosMultiphysics
import KratosMultiphysics.StructuralMechanicsApplication as StructuralMechanicsApplication
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as kratos_utilities

if kratos_utilities.CheckIfApplicationsAvailable("LinearSolversApplication"):
    import KratosMultiphysics.LinearSolversApplication as LinearSolversApplication

@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestArcLengthFollowerPressure(KratosUnittest.TestCase):
    """Cantilever with a pressure that follows its upper side, until the tip rotates more than 90 degrees"""

    def _create_model_part(self, model):
        model_part = model.CreateModelPart("Structure", 2)
        model_part.ProcessInfo[KratosMultiphysics.DOMAIN_SIZE] = 2
        for variable in (KratosMultiphysics.DISPLACEMENT, KratosMultiphysics.REACTION, KratosMultiphysics.VOLUME_ACCELERATION,
                         KratosMultiphysics.NEGATIVE_FACE_PRESSURE):
            model_part.AddNodalSolutionStepVariable(variable)

        properties = model_part.CreateNewProperties(1)
        properties[KratosMultiphysics.YOUNG_MODULUS] = 1.0e6
        properties[KratosMultiphysics.POISSON_RATIO] = 0.0
        properties[KratosMultiphysics.THICKNESS] = 1.0
        properties[KratosMultiphysics.CONSTITUTIVE_LAW] = StructuralMechanicsApplication.LinearElasticPlaneStrain2DLaw()

        length, height, divisions = 10.0, 0.1, 20
        ids = {}
        for i in range(2 * divisions + 1):
            for j in range(3):
                if i % 2 == 0 or j % 2 == 0:
                    ids[i, j] = len(ids) + 1
                    model_part.CreateNewNode(ids[i, j], 0.5 * length * i / divisions, 0.5 * height * j, 0.0)

        load_model_part = model_part.CreateSubModelPart("load")
        offsets = [(0, 0), (2, 0), (2, 2), (0, 2), (1, 0), (2, 1), (1, 2), (0, 1)]
        for e in range(divisions):
            model_part.CreateNewElement("TotalLagrangianElement2D8N", e + 1, [ids[2 * e + di, j] for di, j in offsets], properties)
            load_model_part.AddNodes([ids[2 * e + di, 2] for di in range(3)])
            load_model_part.CreateNewCondition("LineLoadCondition2D3N", e + 1, [ids[2 * e + 2, 2], ids[2 * e, 2], ids[2 * e + 1, 2]], properties)

        clamped_model_part = model_part.CreateSubModelPart("clamped")
        clamped_model_part.AddNodes([ids[0, j] for j in range(3)])
        for component in "XY":
            displacement = KratosMultiphysics.KratosGlobals.GetVariable("DISPLACEMENT_" + component)
            reaction = KratosMultiphysics.KratosGlobals.GetVariable("REACTION_" + component)
            KratosMultiphysics.VariableUtils().AddDof(displacement, reaction, model_part)
            KratosMultiphysics.VariableUtils().ApplyFixity(displacement, True, clamped_model_part.Nodes)

        return model_part, model_part.GetNode(ids[2 * divisions, 2])

    def _create_strategy(self, model_part, load_variable_name=None):
        arguments = [
            model_part,
            KratosMultiphysics.ResidualBasedIncrementalUpdateStaticScheme(),
            KratosMultiphysics.ResidualCriteria(1.0e-9, 1.0e-9),
            KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(LinearSolversApplication.SparseLUSolver())]
        if load_variable_name is None:
            strategy = KratosMultiphysics.ResidualBasedNewtonRaphsonStrategy(*arguments, 30, False, False, True)
        else:
            settings = KratosMultiphysics.Parameters("""{
                "max_iteration"             : 15,
                "compute_reactions"         : false,
                "reform_dofs_at_each_step"  : false,
                "move_mesh_flag"            : true,
                "desired_iterations"        : 5,
                "max_radius_factor"         : 1.0,
                "loads_sub_model_part_list" : ["load"]
            }""")
            settings.AddStringArray("loads_variable_list", [load_variable_name])
            strategy = KratosMultiphysics.ArcLengthStrategy(*arguments, settings)
        strategy.SetEchoLevel(0)
        strategy.Initialize()
        return strategy

    def _set_pressure(self, load_model_part, variable, pressure):
        if variable == KratosMultiphysics.PRESSURE:
            KratosMultiphysics.VariableUtils().SetNonHistoricalVariable(variable, pressure, load_model_part.Conditions)
        else:
            KratosMultiphysics.VariableUtils().SetVariable(variable, pressure, load_model_part.Nodes)

    def _get_pressure(self, load_model_part, variable):
        if variable == KratosMultiphysics.PRESSURE:
            return next(iter(load_model_part.Conditions)).GetValue(variable)
        return next(iter(load_model_part.Nodes)).GetSolutionStepValue(variable)

    def _solve_step(self, strategy):
        strategy.InitializeSolutionStep()
        strategy.Predict()
        self.assertTrue(strategy.SolveSolutionStep())
        strategy.FinalizeSolutionStep()

    def _test_follower_pressure(self, variable):
        model = KratosMultiphysics.Model()
        model_part, tip = self._create_model_part(model)
        load_model_part = model_part.GetSubModelPart("load")
        strategy = self._create_strategy(model_part, variable.Name())

        for step in range(1, 101):
            model_part.CloneTimeStep(float(step))
            self._set_pressure(load_model_part, variable, 0.02) # The processes set the load in each step
            self._solve_step(strategy)
            self.assertLessEqual(model_part.ProcessInfo[KratosMultiphysics.NL_ITERATION_NUMBER], 8)
            if tip.X < 2.0:
                break
        self.assertLess(tip.X, 2.0)

        # Newton's method must stay in the same solution with the same pressure
        displacement = tip.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT)
        arc_length_displacement = [displacement[0], displacement[1]]
        pressure = self._get_pressure(load_model_part, variable)
        newton_strategy = self._create_strategy(model_part)
        model_part.CloneTimeStep(step + 1.0)
        self._set_pressure(load_model_part, variable, pressure)
        self._solve_step(newton_strategy)
        self.assertVectorAlmostEqual(list(tip.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT))[:2], arc_length_displacement, 6)

    def test_pressure_of_conditions(self):
        self._test_follower_pressure(KratosMultiphysics.PRESSURE)

    def test_pressure_of_nodes(self):
        self._test_follower_pressure(KratosMultiphysics.NEGATIVE_FACE_PRESSURE)

if __name__ == '__main__':
    KratosUnittest.main()
