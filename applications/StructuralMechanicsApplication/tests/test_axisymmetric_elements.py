import KratosMultiphysics

import KratosMultiphysics.StructuralMechanicsApplication as StructuralMechanicsApplication
import KratosMultiphysics.KratosUnittest as KratosUnittest

class TestAxisymmetricElements(KratosUnittest.TestCase):
    """Thick-walled cylinder with internal pressure in plane strain, compared with the analytical solution of Lame"""

    def setUp(self):
        self.inner_radius = 1.0
        self.outer_radius = 2.0
        self.young_modulus = 2.0e5
        self.poisson_ratio = 0.3
        self.pressure = 0.2 # Small enough to compare the large displacement elements with the linear solution

    def _create_model_part(self, model, element_name, radial_divisions):
        mp = model.CreateModelPart("Structure", 2)
        mp.ProcessInfo[KratosMultiphysics.DOMAIN_SIZE] = 2
        mp.AddNodalSolutionStepVariable(KratosMultiphysics.DISPLACEMENT)
        mp.AddNodalSolutionStepVariable(KratosMultiphysics.REACTION)
        mp.AddNodalSolutionStepVariable(KratosMultiphysics.VOLUME_ACCELERATION)

        properties = mp.GetProperties()[1]
        properties.SetValue(KratosMultiphysics.YOUNG_MODULUS, self.young_modulus)
        properties.SetValue(KratosMultiphysics.POISSON_RATIO, self.poisson_ratio)
        properties.SetValue(KratosMultiphysics.THICKNESS, 0.1) # It must not affect the solution
        properties.SetValue(KratosMultiphysics.DENSITY, 1.0)
        properties.SetValue(KratosMultiphysics.CONSTITUTIVE_LAW, StructuralMechanicsApplication.LinearElasticAxisym2DLaw())

        size = (self.outer_radius - self.inner_radius) / radial_divisions
        for i in range(radial_divisions + 1):
            radius = self.inner_radius + i * size
            mp.CreateNewNode(2 * i + 1, radius, 0.0, 0.0)
            mp.CreateNewNode(2 * i + 2, radius, size, 0.0)
        for i in range(radial_divisions):
            mp.CreateNewElement(element_name, i + 1, [2 * i + 1, 2 * i + 3, 2 * i + 4, 2 * i + 2], properties)
        mp.CreateNewCondition("AxisymLineLoadCondition2D2N", 1, [1, 2], properties)

        KratosMultiphysics.VariableUtils().AddDof(KratosMultiphysics.DISPLACEMENT_X, KratosMultiphysics.REACTION_X, mp)
        KratosMultiphysics.VariableUtils().AddDof(KratosMultiphysics.DISPLACEMENT_Y, KratosMultiphysics.REACTION_Y, mp)
        KratosMultiphysics.VariableUtils().AddDof(KratosMultiphysics.DISPLACEMENT_Z, KratosMultiphysics.REACTION_Z, mp)
        KratosMultiphysics.VariableUtils().ApplyFixity(KratosMultiphysics.DISPLACEMENT_Y, True, mp.Nodes)
        KratosMultiphysics.VariableUtils().ApplyFixity(KratosMultiphysics.DISPLACEMENT_Z, True, mp.Nodes)

        return mp

    def _solve(self, mp, number_of_steps):
        strategy = KratosMultiphysics.ResidualBasedNewtonRaphsonStrategy(
            mp,
            KratosMultiphysics.ResidualBasedIncrementalUpdateStaticScheme(),
            KratosMultiphysics.ResidualCriteria(1.0e-10, 1.0e-12),
            KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(KratosMultiphysics.SkylineLUFactorizationSolver()),
            10,    # Max iterations
            True,  # Compute reactions
            True,  # Reform DoFs at each step
            True)  # Move mesh
        strategy.SetEchoLevel(0)
        strategy.Initialize()
        strategy.Check()

        for step in range(1, number_of_steps + 1):
            mp.CloneTimeStep(float(step))
            load = self.pressure * step / number_of_steps
            mp.GetCondition(1).SetValue(StructuralMechanicsApplication.LINE_LOAD, [load, 0.0, 0.0])
            strategy.Solve()

    def _check_results(self, mp):
        a = self.inner_radius
        b = self.outer_radius
        nu = self.poisson_ratio
        coefficient = self.pressure * a**2 / (b**2 - a**2)

        for node in mp.Nodes:
            radius = node.X0
            reference = (1.0 + nu) / self.young_modulus * coefficient * ((1.0 - 2.0 * nu) * radius + b**2 / radius)
            self.assertAlmostEqual(node.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_X) / reference, 1.0, delta=1.0e-3)

        for element in mp.Elements:
            stresses = element.CalculateOnIntegrationPoints(KratosMultiphysics.CAUCHY_STRESS_VECTOR, mp.ProcessInfo)
            coordinates = element.GetIntegrationPoints()
            # The mean value in the element is compared, as the stress is more accurate there than in the Gauss points
            radius = sum(point[0] for point in coordinates) / len(coordinates)
            reference = [coefficient * (1.0 - b**2 / radius**2), 2.0 * nu * coefficient, coefficient * (1.0 + b**2 / radius**2), 0.0]
            for i in range(4):
                mean_stress = sum(stress[i] for stress in stresses) / len(stresses)
                self.assertAlmostEqual(mean_stress, reference[i], delta=5.0e-3 * self.pressure)

    def _execute_cylinder_test(self, element_name):
        model = KratosMultiphysics.Model()
        mp = self._create_model_part(model, element_name, 40)
        self._solve(mp, 2)
        self._check_results(mp)

    def test_axisym_small_displacement_cylinder(self):
        self._execute_cylinder_test("AxisymSmallDisplacementElement2D4N")

    def test_axisym_total_lagrangian_cylinder(self):
        self._execute_cylinder_test("AxisymTotalLagrangianElement2D4N")

    def test_axisym_updated_lagrangian_cylinder(self):
        self._execute_cylinder_test("AxisymUpdatedLagrangianElement2D4N")

if __name__ == '__main__':
    KratosUnittest.main()
