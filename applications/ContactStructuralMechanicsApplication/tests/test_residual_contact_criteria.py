import KratosMultiphysics as KM
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
import KratosMultiphysics.KratosUnittest as KratosUnittest

class TestResidualContactCriteria(KratosUnittest.TestCase):
    """With ensure_contact the criteria throw an error if there are no active nodes, but not if the residual is zero."""

    def _post_criteria(self, criteria, frictional, active):
        model = KM.Model()
        model_part = model.CreateModelPart("Structure")
        multiplier = KM.VECTOR_LAGRANGE_MULTIPLIER_Y if frictional else CSMA.LAGRANGE_MULTIPLIER_CONTACT_PRESSURE
        for variable in (KM.NORMAL, KM.DISPLACEMENT, KM.VECTOR_LAGRANGE_MULTIPLIER, CSMA.LAGRANGE_MULTIPLIER_CONTACT_PRESSURE):
            model_part.AddNodalSolutionStepVariable(variable)
        node = model_part.CreateNewNode(1, 0.0, 0.0, 0.0)
        node.SetSolutionStepValue(KM.NORMAL, [0.0, -1.0, 0.0])
        node.Set(KM.SLAVE, True)
        node.Set(KM.SLIP, frictional)
        node.Set(KM.ACTIVE, active)
        dof_set = KM.DofsArrayType()
        for equation_id, variable in enumerate((KM.DISPLACEMENT_Y, multiplier)):
            node.AddDof(variable)
            dof = node.GetDof(variable)
            dof.EquationId = equation_id
            dof_set.append(dof)
        matrix = KM.CompressedMatrix(2, 2)
        zero_vector = KM.Vector(2, 0.0)
        criteria.Initialize(model_part)
        criteria.InitializeSolutionStep(model_part, dof_set, matrix, zero_vector, zero_vector)
        return criteria.PostCriteria(model_part, dof_set, matrix, zero_vector, zero_vector)

    def _check_criteria(self, create_criteria, frictional):
        self.assertTrue(self._post_criteria(create_criteria(), frictional, True))
        with self.assertRaisesRegex(RuntimeError, "CONTACT LOST"):
            self._post_criteria(create_criteria(), frictional, False)

    def test_frictionless_criteria(self):
        # Relative and absolute tolerances of the displacement, rotation and multiplier
        tolerances = [1.0e-4, 1.0e-9] * 3
        self._check_criteria(lambda: CSMA.DisplacementLagrangeMultiplierResidualContactCriteria(*tolerances, True), False)

    def test_frictional_criteria(self):
        # Relative and absolute tolerances of the displacement, rotation, normal, stick and slip multiplier, and normal/tangent ratio
        tolerances = [1.0e-4, 1.0e-9] * 5 + [1.0e-4]
        self._check_criteria(lambda: CSMA.DisplacementLagrangeMultiplierResidualFrictionalContactCriteria(*tolerances, True), True)

if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
