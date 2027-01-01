import KratosMultiphysics as KM
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.ContactStructuralMechanicsApplication import auxiliary_methods_solvers
from KratosMultiphysics.ContactStructuralMechanicsApplication import contact_convergence_criteria_factory

from unittest import mock

class TestContactConvergenceCriteriaFactory(KratosUnittest.TestCase):
    def _frictional_tolerances(self, convergence_criterion, criterion_class):
        """Returns the stick and slip tolerances given to the frictional criterion, all the settings being different."""
        model_part = KM.Model().CreateModelPart("Main")
        contact_settings = auxiliary_methods_solvers.AuxiliaryContactSettings()["contact_settings"]
        contact_settings["mortar_type"].SetString("ALMContactFrictional")
        contact_settings["fancy_convergence_criterion"].SetBool(False)
        value = 0.0
        for state in ("stick", "slip"):
            for magnitude in ("displacement", "residual"):
                for tolerance in ("relative", "absolute"):
                    value += 1.0
                    contact_settings["frictional_" + state + "_contact_" + magnitude + "_" + tolerance + "_tolerance"].SetDouble(value)
        settings = KM.Parameters("""{
            "convergence_criterion"           : "",
            "rotation_dofs"                   : false,
            "echo_level"                      : 0,
            "displacement_relative_tolerance" : 1.0e-4,
            "displacement_absolute_tolerance" : 1.0e-9,
            "residual_relative_tolerance"     : 1.0e-4,
            "residual_absolute_tolerance"     : 1.0e-9
        }""")
        settings["convergence_criterion"].SetString(convergence_criterion)
        parameters = auxiliary_methods_solvers.AuxiliaryCreateConvergenceParameters(model_part, settings, contact_settings)

        # The criteria do not give access to their tolerances, so the arguments of the constructor are checked
        with mock.patch.object(CSMA, criterion_class) as criterion, mock.patch.object(CSMA, "MortarAndConvergenceCriteria"):
            contact_convergence_criteria_factory.ContactConvergenceCriteriaFactory(model_part, parameters)
        return list(criterion.call_args[0][6:10])

    # Order of the values: stick displacement 1 (relative) and 2 (absolute), stick residual 3 and 4, slip displacement 5 and 6, slip residual 7 and 8
    def test_frictional_displacement_criterion(self):
        self.assertEqual(self._frictional_tolerances("contact_displacement_criterion", "DisplacementLagrangeMultiplierFrictionalContactCriteria"), [1.0, 2.0, 5.0, 6.0])

    def test_frictional_residual_criterion(self):
        self.assertEqual(self._frictional_tolerances("contact_residual_criterion", "DisplacementLagrangeMultiplierResidualFrictionalContactCriteria"), [3.0, 4.0, 7.0, 8.0])

if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
