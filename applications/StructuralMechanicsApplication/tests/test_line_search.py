import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA


class TestLineSearch(KratosUnittest.TestCase):
    """Two horizontal bars with a small initial tension and a transverse load. The stiffness grows with the deflection, so the first increment of Newton is much larger than the solution."""

    load = 100.0

    def _strategy(self, max_iteration, line_search_iterations, tolerance):
        self.model = KM.Model()
        model_part = self.model_part = self.model.CreateModelPart("Main")
        for variable in (KM.DISPLACEMENT, KM.REACTION, KM.VOLUME_ACCELERATION, SMA.POINT_LOAD): model_part.AddNodalSolutionStepVariable(variable)
        model_part.ProcessInfo[KM.DOMAIN_SIZE] = 2
        properties = model_part.CreateNewProperties(1)
        for variable, value in ((KM.YOUNG_MODULUS, 2.0e11), (KM.DENSITY, 0.0), (SMA.CROSS_AREA, 1.0e-4), (SMA.TRUSS_PRESTRESS_PK2, 1.0e6)): properties[variable] = value
        properties[KM.CONSTITUTIVE_LAW] = SMA.TrussConstitutiveLaw()
        for i in range(3): model_part.CreateNewNode(i + 1, float(i), 0.0, 0.0)
        for i in (1, 2): model_part.CreateNewElement("TotalLagrangianTrussElement2D2N", i, [i, i + 1], properties)
        model_part.CreateNewCondition("PointLoadCondition2D1N", 1, [2], properties)
        for component in ("X", "Y"): KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + component), KM.KratosGlobals.GetVariable("REACTION_" + component), model_part)
        for i in (1, 3):
            for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y): model_part.Nodes[i].Fix(variable)
        model_part.Nodes[2].SetSolutionStepValue(SMA.POINT_LOAD_Y, self.load)
        settings = KM.Parameters("""{"reform_dofs_at_each_step" : false, "compute_reactions" : true, "move_mesh_flag" : true, "min_alpha" : 1.0e-6, "max_alpha" : 2.0}""")
        settings.AddInt("max_iteration", max_iteration)
        settings.AddInt("max_line_search_iterations", line_search_iterations)
        settings.AddDouble("line_search_tolerance", tolerance)
        builder = KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver())
        strategy = KM.LineSearchStrategy(model_part, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.ResidualCriteria(1.0e-10, 1.0e-10), builder, settings)
        strategy.SetEchoLevel(0)
        return strategy

    def _force(self):
        """Transverse force of the bars"""
        return sum(-self.model_part.Nodes[i].GetSolutionStepValue(KM.REACTION_Y) for i in (1, 3))

    def test_one_direction(self):
        # There is only one unknown, so a precise search finds the solution in the first iteration. The point of the trial steps is far away from the solution
        strategy = self._strategy(1, 60, 1.0e-6)
        strategy.Solve()
        self.assertAlmostEqual(self._force() / self.load, 1.0, 5)

    def test_convergence(self):
        strategy = self._strategy(20, 10, 0.1)
        strategy.Solve()
        self.assertTrue(strategy.IsConverged())
        self.assertLess(self.model_part.ProcessInfo[KM.NL_ITERATION_NUMBER], 8)
        self.assertAlmostEqual(self._force() / self.load, 1.0, 8)


if __name__ == '__main__':
    KratosUnittest.main()
