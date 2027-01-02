# Importing the Kratos Library
import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.LinearSolversApplication
import KratosMultiphysics.PoromechanicsApplication as Poro

# Other imports
import numpy as np

class TestJointFlow(KratosUnittest.TestCase):
    """Flow along a joint with its sides, with the elements of zero thickness"""
    length, viscosity, stiffness = 2.0, 1.0e-3, 1.0e10

    def _Create(self, width, divisions=1, law="ElasticCohesive2DLaw", element="UPlSmallStrainInterfaceElement2D4N", angle=0.0, **others):
        self.model = KM.Model()
        model_part = self.model.CreateModelPart("joint")
        for variable in (KM.DISPLACEMENT, KM.REACTION, KM.VELOCITY, KM.ACCELERATION, KM.VOLUME_ACCELERATION, Poro.INITIAL_STRESS_TENSOR, Poro.LIQUID_PRESSURE, Poro.REACTION_LIQUID_PRESSURE, Poro.DT_LIQUID_PRESSURE): model_part.AddNodalSolutionStepVariable(variable)
        direction = [np.cos(angle), np.sin(angle)]
        for row in range(2):
            for i in range(divisions + 1): model_part.CreateNewNode(row * (divisions + 1) + i + 1, *(self.length * i / divisions * np.array(direction)), 0.0)
        for node in model_part.Nodes: node.SetSolutionStepValue(Poro.INITIAL_STRESS_TENSOR, KM.Matrix(2, 2, 0.0))
        properties = model_part.CreateNewProperties(1)
        parameters = {"INITIAL_JOINT_WIDTH": width, "TRANSVERSAL_PERMEABILITY_COEFFICIENT": 1.0e-10, "BIOT_COEFFICIENT": 1.0, "POROSITY": 0.3, "DENSITY_SOLID": 2000.0, "DENSITY_LIQUID": 1000.0, "BULK_MODULUS_SOLID": 1.0e12, "BULK_MODULUS_LIQUID": 2.0e9, "DYNAMIC_VISCOSITY_LIQUID": self.viscosity,
            "THICKNESS": 1.0, "YOUNG_MODULUS": 1.0e10, "POISSON_RATIO": 0.0, "NORMAL_STIFFNESS": self.stiffness, "SHEAR_STIFFNESS": self.stiffness, "PENALTY_STIFFNESS": 1.0}
        parameters.update(others)
        for name, value in parameters.items(): properties.SetValue(KM.KratosGlobals.GetVariable(name), value)
        properties.SetValue(KM.CONSTITUTIVE_LAW, KM.KratosGlobals.GetConstitutiveLaw(law).Clone())
        for i in range(divisions): model_part.CreateNewElement(element, i + 1, [i + 1, i + 2, divisions + i + 3, divisions + i + 2], properties)
        process_info = model_part.ProcessInfo
        process_info[KM.DOMAIN_SIZE] = 2
        process_info[Poro.VELOCITY_COEFFICIENT] = process_info[Poro.DT_LIQUID_PRESSURE_COEFFICIENT] = 0.0
        KM.EntitiesUtilities.InitializeAllEntities(model_part)
        for variable, reaction in ((KM.DISPLACEMENT_X, KM.REACTION_X), (KM.DISPLACEMENT_Y, KM.REACTION_Y), (Poro.LIQUID_PRESSURE, Poro.REACTION_LIQUID_PRESSURE)): KM.VariableUtils().AddDof(variable, reaction, model_part)
        return model_part

    def _Solve(self, model_part, upstream, downstream, has_coupling, maximum_iterations=20):
        """Returns the flow that goes into the joint, and the number of iterations. The lower side is fixed, and the upper one too if there is no coupling"""
        number = model_part.NumberOfNodes() // 2
        for node in model_part.Nodes:
            if node.Id <= number or not has_coupling:
                node.Fix(KM.DISPLACEMENT_X); node.Fix(KM.DISPLACEMENT_Y)
            position = (node.Id - 1) % number
            if position in (0, number - 1):
                node.Fix(Poro.LIQUID_PRESSURE)
            # A linear pressure, because with a jump in the first element the first iteration would close the joint
            node.SetSolutionStepValue(Poro.LIQUID_PRESSURE, upstream + (downstream - upstream) * position / (number - 1))
        # The initialisation of a strategy resets the state of the joint
        if getattr(self, "strategy_model_part", None) is not model_part: self._CreateStrategy(model_part, maximum_iterations)
        model_part.ProcessInfo[KM.STEP] += 1
        self.strategy.Solve()
        self.assertTrue(self.strategy.IsConverged())
        return abs(sum(node.GetSolutionStepValue(Poro.REACTION_LIQUID_PRESSURE) for node in model_part.Nodes if (node.Id - 1) % number == 0)), model_part.ProcessInfo[KM.NL_ITERATION_NUMBER]

    def _CreateStrategy(self, model_part, maximum_iterations):
        builder = KM.ResidualBasedEliminationBuilderAndSolver(KM.LinearSolverFactory().Create(KM.Parameters("""{"solver_type" : "LinearSolversApplication.sparse_lu"}""")))
        strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.DisplacementCriteria(1.0e-10, 1.0e-16), builder, maximum_iterations, True, False, False)
        strategy.SetEchoLevel(0)
        self.strategy, self.strategy_model_part = strategy, model_part

    def test_cubic_law(self):
        """q = w^3 / (12 mu) dp/dx"""
        for width in (1.0e-4, 1.0e-3):
            flow, _ = self._Solve(self._Create(width, 4), 1.0e5, 2.0e4, False)
            self.assertAlmostEqual(flow / (width**3 / (12.0 * self.viscosity) * 8.0e4 / self.length), 1.0, 10)

    def test_closed_joint(self):
        """There is almost no flow through a closed joint: only the one of its residual width"""
        width, residual = 1.0e-4, 1.0e-6
        model_part = self._Create(width, 4, RESIDUAL_JOINT_WIDTH=residual)
        for node in model_part.Nodes:
            if node.Id > 5: node.SetSolutionStepValue(KM.DISPLACEMENT_Y, -width)
        flow, _ = self._Solve(model_part, 1.0e5, 0.0, False)
        self.assertAlmostEqual(flow / (residual**3 / (12.0 * self.viscosity) * 1.0e5 / self.length), 1.0, 10)

    def test_two_way_coupling(self):
        """The upper side is only held by the stiffness of the joint, so the width is w_0 + p / K and the flow is K (w_1^4 - w_2^4) / (48 mu L)"""
        width, upstream, downstream = 1.0e-4, 1.0e6, 1.0e5
        flow, iterations = self._Solve(self._Create(width, 100), upstream, downstream, True)
        widths = [width + pressure / self.stiffness for pressure in (upstream, downstream)]
        exact = self.stiffness * (widths[0]**4 - widths[1]**4) / (48.0 * self.viscosity * self.length)
        self.assertAlmostEqual(flow / exact, 1.0, 3)
        self.assertGreater(exact, 2.0 * width**3 / (12.0 * self.viscosity) * (upstream - downstream) / self.length)
        # Quadratic convergence, because the matrix has the derivative of the flow with respect to the width
        self.assertLessEqual(iterations, 8)

    def test_matrix(self):
        """Against finite differences, in an inclined joint with gravity"""
        generator = np.random.default_rng(1)
        for element_name in ("UPlSmallStrainInterfaceElement2D4N", "UPlSmallStrainLinkInterfaceElement2D4N"):
            # The scales of the displacement and of the pressure are similar
            model_part = self._Create(0.1, element=element_name, angle=0.5, NORMAL_STIFFNESS=10.0, SHEAR_STIFFNESS=5.0, YOUNG_MODULUS=10.0, BULK_MODULUS_LIQUID=2.0, BULK_MODULUS_SOLID=5.0, DYNAMIC_VISCOSITY_LIQUID=1.0e-3, DENSITY_LIQUID=1.0, DENSITY_SOLID=0.0, POROSITY=1.0e-12, TRANSVERSAL_PERMEABILITY_COEFFICIENT=1.0e-3)
            values = np.zeros(12)
            values[:] = 0.02 * generator.random(12)
            for i in range(4): values[3 * i + 2] *= 100.0
            values[[7, 10]] += 0.05
            element = model_part.GetElement(1)
            for node in model_part.Nodes: node.SetSolutionStepValue(KM.VOLUME_ACCELERATION, [0.0, -9.81, 0.0])
            order = [1, 2, 4, 3]
            def evaluate(vector, matrix=False):
                for i, node_id in enumerate(order):
                    node = model_part.GetNode(node_id)
                    node.SetSolutionStepValue(KM.DISPLACEMENT, [vector[3 * i], vector[3 * i + 1], 0.0])
                    node.SetSolutionStepValue(Poro.LIQUID_PRESSURE, vector[3 * i + 2])
                lhs, rhs = KM.Matrix(), KM.Vector()
                element.CalculateLocalSystem(lhs, rhs, model_part.ProcessInfo)
                return np.array(lhs) if matrix else np.array(rhs)
            matrix, numerical = evaluate(values, True), np.zeros((12, 12))
            for i in range(12):
                step = np.zeros(12); step[i] = 1.0e-6
                numerical[:, i] = -(evaluate(values + step) - evaluate(values - step)) / 2.0e-6
            flow = [2, 5, 8, 11]
            np.testing.assert_allclose(matrix[flow], numerical[flow], atol=1.0e-6 * np.abs(numerical[flow]).max())
            displacements = [i for i in range(12) if i not in flow]
            # The weight of the liquid in the joint also changes with the width, and the matrix does not have it
            np.testing.assert_allclose(matrix[np.ix_(displacements, flow)], numerical[np.ix_(displacements, flow)], atol=1.0e-6 * np.abs(numerical).max())

    def test_hydrostatic_pressure(self):
        """There is no flow with the hydrostatic pressure, for any inclination of the joint"""
        for angle in (0.0, 0.6, 0.5 * np.pi):
            model_part = self._Create(1.0e-3, 4, angle=angle)
            for node in model_part.Nodes: node.SetSolutionStepValue(KM.VOLUME_ACCELERATION, [0.0, -10.0, 0.0])
            number = 5
            head = 1.0e4 * self.length * np.sin(angle)
            flow, _ = self._Solve(model_part, 5.0e4, 5.0e4 - head, False)
            self.assertLess(flow, 1.0e-6 * 1.0e-9 / (12.0 * self.viscosity) * 1.0e4)
            # The pressures also have the weight of the liquid in the width, 10 Pa
            for node in model_part.Nodes: self.assertAlmostEqual(node.GetSolutionStepValue(Poro.LIQUID_PRESSURE) / (5.0e4 - 1.0e4 * node.Y), 1.0, 3)

@KratosUnittest.skipIfApplicationsNotAvailable("ConstitutiveLawsApplication")
class TestGroutedJointFlow(TestJointFlow):
    """The same with the joint law of ConstitutiveLawsApplication, and its construction events"""
    def setUp(self): import KratosMultiphysics.ConstitutiveLawsApplication

    def _Create(self, *args, **others):
        parameters = {"COHESIVE_NORMAL_STIFFNESS": others.get("NORMAL_STIFFNESS", self.stiffness), "COHESIVE_SHEAR_STIFFNESS": others.get("SHEAR_STIFFNESS", self.stiffness), "FRICTION_ANGLE": 30.0}
        return super()._Create(*args, law="FrictionalJoint2DLaw", **{**parameters, **others})

    def test_two_way_coupling(self):
        """It has no stiffness when it is open, so this law only keeps its sides together with a bond"""
        bond = {"COHESIVE_NORMAL_STRENGTH": 1.0e8, "CRITICAL_JOINT_OPENING": 0.1, "COHESION": 1.0e9, "CRITICAL_JOINT_SLIP": 1.0}
        create = self._Create
        self._Create = lambda *args, **others: create(*args, **{**bond, **others})
        super().test_two_way_coupling()

    def test_grouting(self):
        """After the grouting there is no flow, and the sawing opens it again"""
        opening, residual, sawing = 1.0e-3, 1.0e-6, 2.0e-3
        model_part = self._Create(0.0, 4, RESIDUAL_JOINT_WIDTH=residual, JOINT_GROUTING_TIME=2.0, JOINT_SAWING_TIME=3.0, JOINT_SAWING_WIDTH=sawing)
        for node in model_part.Nodes:
            if node.Id > 5: node.SetSolutionStepValue(KM.DISPLACEMENT_Y, opening)
        flows = []
        for time in (1.0, 2.0, 2.5, 3.0, 3.5):
            model_part.ProcessInfo[KM.TIME] = time
            flows.append(self._Solve(model_part, 1.0e5, 0.0, False)[0])
        calculate = lambda width: width**3 / (12.0 * self.viscosity) * 1.0e5 / self.length
        # The element has the change of the width of the events in the following step
        for flow, width in zip(flows, (opening, opening, residual, residual, sawing)): self.assertAlmostEqual(flow / calculate(width), 1.0, 8)

if __name__ == "__main__":
    KratosUnittest.main()
