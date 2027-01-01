import KratosMultiphysics as KM
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
import KratosMultiphysics.KratosUnittest as KratosUnittest

class TestResidualContactCriteria(KratosUnittest.TestCase):
    """The criteria are called directly, with one slave node and the residual given by the test."""

    def _post_criteria(self, criteria, frictional, active, multiplier_residuals = [0.0]):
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
        for multiplier_residual in multiplier_residuals:
            residual = KM.Vector(2, 0.0)
            residual[1] = multiplier_residual
            converged = criteria.PostCriteria(model_part, dof_set, matrix, zero_vector, residual)
        return converged

    def _check_criteria(self, create_criteria, frictional):
        # With ensure_contact there is an error if there are no active nodes, but not if the residual is zero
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

    def _check_parameters(self, criteria_type, frictional):
        # The criteria compare the square of the norms, so the ratio of the second iteration is 1.0e-4
        for relative_tolerance, converged in ((1.0e-3, True), (1.0e-5, False)):
            parameters = KM.Parameters("""{"contact_residual_absolute_tolerance" : 1.0e-20}""")
            parameters.AddDouble("contact_residual_relative_tolerance", relative_tolerance)
            self.assertEqual(self._post_criteria(criteria_type(parameters), frictional, True, [1.0, 1.0e-2]), converged)

    def test_frictionless_criteria_parameters(self):
        self._check_parameters(CSMA.DisplacementLagrangeMultiplierResidualContactCriteria, False)

    def test_frictional_criteria_parameters(self):
        self._check_parameters(CSMA.DisplacementLagrangeMultiplierResidualFrictionalContactCriteria, True)

if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
