import KratosMultiphysics as KM
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
import KratosMultiphysics.KratosUnittest as KratosUnittest

class TestALMFrictionlessComponentsCriteria(KratosUnittest.TestCase):
    """Without friction the vector multiplier must be normal to the surface, also after the normals are computed again."""

    def setUp(self):
        self.model = KM.Model()
        self.model_part = self.model.CreateModelPart("Structure")
        for variable in (KM.NORMAL, KM.DISPLACEMENT, KM.VECTOR_LAGRANGE_MULTIPLIER, CSMA.WEIGHTED_GAP):
            self.model_part.AddNodalSolutionStepVariable(variable)
        self.model_part.ProcessInfo[KM.DOMAIN_SIZE] = 2
        contact_model_part = self.model_part.CreateSubModelPart("Contact")
        self.model_part.CreateSubModelPart("ComputingContact")
        contact_model_part.CreateNewNode(1, 0.0, 0.0, 0.0)
        contact_model_part.CreateNewNode(2, 1.0, 0.0, 0.0)
        contact_model_part.CreateNewCondition("LineCondition2D2N", 1, [1, 2], self.model_part.CreateNewProperties(1))
        KM.VariableUtils().SetFlag(KM.SLAVE, True, contact_model_part.Nodes)
        self.criteria = CSMA.ALMFrictionlessComponentsMortarConvergenceCriteria()

        # The multiplier is normal to the initial surface, and then the surface rotates 45 degrees
        for node in self.model_part.Nodes:
            node.SetSolutionStepValue(KM.VECTOR_LAGRANGE_MULTIPLIER, [0.0, 2.0, 0.0])
        self.model_part.GetNode(2).X = 0.5
        self.model_part.GetNode(2).Y = 0.5

    def _check_multiplier(self):
        for node in self.model_part.Nodes:
            # The normal part (2 cos 45) is conserved
            self.assertVectorAlmostEqual(node.GetSolutionStepValue(KM.VECTOR_LAGRANGE_MULTIPLIER), [-1.0, 1.0, 0.0], 12)

    def test_initialize_solution_step(self):
        self.criteria.InitializeSolutionStep(self.model_part, KM.DofsArrayType(), KM.CompressedMatrix(1, 1), KM.Vector(1), KM.Vector(1))
        self._check_multiplier()

    def test_normal_update_in_iterations(self):
        self.model_part.ProcessInfo[CSMA.CONSIDER_NORMAL_VARIATION] = CSMA.NormalDerivativesComputation.NO_DERIVATIVES_COMPUTATION_WITH_NORMAL_UPDATE
        self.criteria.PreCriteria(self.model_part, KM.DofsArrayType(), KM.CompressedMatrix(1, 1), KM.Vector(1), KM.Vector(1))
        self._check_multiplier()

if __name__ == '__main__':
    KratosUnittest.main()
