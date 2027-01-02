# Importing the Kratos Library
import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.PoromechanicsApplication as Poro
import KratosMultiphysics.DamApplication

# Other imports
import numpy as np

@KratosUnittest.skipIfApplicationsNotAvailable("ConstitutiveLawsApplication")
class TestDamFrictionalJoint(KratosUnittest.TestCase):
    """The joint law FrictionalJoint2DLaw in the interface element of this application"""
    def setUp(self):
        import KratosMultiphysics.ConstitutiveLawsApplication
        self.model = KM.Model()
        self.model_part = self.model.CreateModelPart("joint")
        for variable in (KM.DISPLACEMENT, KM.REACTION, KM.VOLUME_ACCELERATION, KM.WATER_PRESSURE): self.model_part.AddNodalSolutionStepVariable(variable)
        for i, point in enumerate(((0.0, 0.0), (2.0, 0.0), (2.0, 0.0), (0.0, 0.0))): self.model_part.CreateNewNode(i + 1, *point, 0.0)
        properties = self.model_part.CreateNewProperties(1)
        for name, value in {"COHESIVE_NORMAL_STIFFNESS": 2.0e10, "COHESIVE_SHEAR_STIFFNESS": 1.0e10, "FRICTION_ANGLE": 45.0, "JOINT_UPLIFT_COEFFICIENT": 1.0, "INITIAL_JOINT_WIDTH": 0.0, "THICKNESS": 1.0, "DENSITY": 0.0}.items(): properties.SetValue(KM.KratosGlobals.GetVariable(name), value)
        properties.SetValue(KM.CONSTITUTIVE_LAW, KM.KratosGlobals.GetConstitutiveLaw("FrictionalJoint2DLaw").Clone())
        self.element = self.model_part.CreateNewElement("SmallDisplacementInterfaceElement2D4N", 1, [1, 2, 3, 4], properties)
        KM.EntitiesUtilities.InitializeAllEntities(self.model_part)

    def _Evaluate(self, displacements):
        for node, value in zip(self.model_part.Nodes, np.reshape(displacements, (4, 2))): node.SetSolutionStepValue(KM.DISPLACEMENT, [value[0], value[1], 0.0])
        lhs, rhs = KM.Matrix(), KM.Vector()
        self.element.CalculateLocalSystem(lhs, rhs, self.model_part.ProcessInfo)
        return np.array(lhs), np.array(rhs)

    def test_friction_with_uplift(self):
        """The pressure of the water takes away a part of the compression, and the friction is the one of the effective stress"""
        for node in self.model_part.Nodes: node.SetSolutionStepValue(KM.WATER_PRESSURE, 5.0e5)
        _, forces = self._Evaluate([0.0] * 4 + [1.0e-3, -1.0e-4] * 2)
        np.testing.assert_allclose(forces, [2.0e6, -2.5e6] * 2 + [-2.0e6, 2.5e6] * 2, rtol=1.0e-10)

    def test_matrix(self):
        displacements = np.array([0.0] * 4 + [1.0e-3, -1.0e-4, 1.0e-4, -2.0e-4])
        matrix, _ = self._Evaluate(displacements)
        numerical = np.zeros((8, 8))
        for i in range(8):
            step = np.zeros(8)
            step[i] = 1.0e-8
            numerical[:, i] = -(self._Evaluate(displacements + step)[1] - self._Evaluate(displacements - step)[1]) / 2.0e-8
        np.testing.assert_allclose(matrix, numerical, atol=1.0e-5 * np.abs(matrix).max())

if __name__ == "__main__":
    KratosUnittest.main()
