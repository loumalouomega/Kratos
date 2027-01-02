import KratosMultiphysics as KM
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
import KratosMultiphysics.KratosUnittest as KratosUnittest

class TestDisplacementContactCriteria(KratosUnittest.TestCase):
    """The criteria which compare the increment of the solution are called directly, with one slave node."""

    def _post_criteria(self, criteria, frictional, slip, increment, friction_coefficient = 0.0):
        model = KM.Model()
        model_part = model.CreateModelPart("Structure")
        for variable in (KM.NORMAL, KM.DISPLACEMENT, KM.VECTOR_LAGRANGE_MULTIPLIER, CSMA.LAGRANGE_MULTIPLIER_CONTACT_PRESSURE):
            model_part.AddNodalSolutionStepVariable(variable)
        node = model_part.CreateNewNode(1, 0.0, 0.0, 0.0)
        node.SetSolutionStepValue(KM.NORMAL, [0.0, -1.0, 0.0])
        node.Set(KM.SLAVE, True)
        node.Set(KM.ACTIVE, True)
        node.Set(KM.SLIP, slip)
        node.SetValue(KM.FRICTION_COEFFICIENT, friction_coefficient)
        multipliers = [KM.VECTOR_LAGRANGE_MULTIPLIER_X, KM.VECTOR_LAGRANGE_MULTIPLIER_Y] if frictional else [CSMA.LAGRANGE_MULTIPLIER_CONTACT_PRESSURE]
        variables = [KM.DISPLACEMENT_Y] + multipliers
        size = len(variables)
        dof_set = KM.DofsArrayType()
        for equation_id, variable in enumerate(variables):
            node.SetSolutionStepValue(variable, 1.0)
            node.AddDof(variable)
            dof = node.GetDof(variable)
            dof.EquationId = equation_id
            dof_set.append(dof)
        matrix = KM.CompressedMatrix(size, size)
        residual = KM.Vector(size, 0.0)
        increment_vector = KM.Vector(increment) if isinstance(increment, list) else KM.Vector(size, increment)
        criteria.Initialize(model_part)
        criteria.InitializeSolutionStep(model_part, dof_set, matrix, increment_vector, residual)
        return criteria.PostCriteria(model_part, dof_set, matrix, increment_vector, residual)

    def _check_criteria(self, criteria_type, frictional, slip = False):
        # The solution is 1, so the ratio is the increment. A zero increment is also converged
        for increment, converged in ((1.0e-2, False), (1.0e-5, True), (1.0e-9, True), (0.0, True)):
            with self.subTest(increment = increment):
                self.assertEqual(self._post_criteria(criteria_type(KM.Parameters("""{}""")), frictional, slip, increment), converged)

    def test_displacement_criteria(self):
        self._check_criteria(CSMA.DisplacementContactCriteria, False)

    def test_frictionless_criteria(self):
        self._check_criteria(CSMA.DisplacementLagrangeMultiplierContactCriteria, False)

    def test_frictionless_mixed_criteria(self):
        self._check_criteria(CSMA.DisplacementLagrangeMultiplierMixedContactCriteria, False)

    def test_frictional_criteria(self):
        for slip in (False, True):
            self._check_criteria(CSMA.DisplacementLagrangeMultiplierFrictionalContactCriteria, True, slip)

    def test_frictional_mixed_criteria(self):
        for slip in (False, True):
            self._check_criteria(CSMA.DisplacementLagrangeMultiplierMixedFrictionalContactCriteria, True, slip)

    def test_frictional_tangent_tolerances(self):
        # Only the tangent multiplier changes, and only one of the tolerances is larger than this increment
        names = ["stick_relative", "stick_absolute", "slip_relative", "slip_absolute"]
        for criteria_type in (CSMA.DisplacementLagrangeMultiplierFrictionalContactCriteria, CSMA.DisplacementLagrangeMultiplierMixedFrictionalContactCriteria):
            for slip in (False, True):
                for i_tolerance, name in enumerate(names):
                    with self.subTest(criteria = criteria_type.__name__, slip = slip, tolerance = name):
                        tolerances = [1.0e-3 if i == i_tolerance else 1.0e-12 for i in range(4)]
                        criteria = criteria_type(1.0e-4, 1.0e-9, 1.0e-4, 1.0e-9, 1.0e-4, 1.0e-9, *tolerances, 1.0e-4)
                        self.assertEqual(self._post_criteria(criteria, True, slip, [0.0, 1.0e-5, 0.0], 0.5), name.startswith("slip") == slip)

    def test_frictional_mixed_parameters(self):
        parameters = KM.Parameters("""{"frictional_slip_contact_displacement_relative_tolerance" : 1.0e-12, "frictional_slip_contact_residual_absolute_tolerance" : 1.0e-3}""")
        criteria = CSMA.DisplacementLagrangeMultiplierMixedFrictionalContactCriteria(parameters)
        self.assertTrue(self._post_criteria(criteria, True, True, [0.0, 1.0e-5, 0.0], 0.5))

if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
