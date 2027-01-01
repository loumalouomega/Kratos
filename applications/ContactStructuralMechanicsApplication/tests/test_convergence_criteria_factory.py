from unittest import mock

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.ContactStructuralMechanicsApplication import auxiliary_methods_solvers
from KratosMultiphysics.ContactStructuralMechanicsApplication import contact_convergence_criteria_factory

class TestContactConvergenceCriteriaFactory(KratosUnittest.TestCase):
    """Each criterion must be created with the tolerances of the quantity that it measures"""

    def _CheckFrictionalTolerances(self, convergence_criterion, criterion_class, prefix, multiplier):
        names = [f"{block}_{kind}_tolerance" for block in (
            prefix, "rotation_residual" if prefix == "residual" else "rotation", f"contact_{multiplier}",
            f"frictional_stick_contact_{multiplier}", f"frictional_slip_contact_{multiplier}") for kind in ("relative", "absolute")]

        # All the tolerances are different
        settings = auxiliary_methods_solvers.AuxiliaryContactSettings()["contact_settings"]
        for name in ("displacement", "residual"):
            for kind in ("relative", "absolute"):
                settings.AddDouble(f"{name}_{kind}_tolerance", 0.0)
        tolerances = [name for name in settings.keys() if name.endswith("_tolerance")]
        for i, name in enumerate(tolerances):
            settings[name].SetDouble(1.0e-3 * (i + 1))
        settings.AddInt("echo_level", 0)
        settings.AddString("convergence_criterion", convergence_criterion)
        settings["mortar_type"].SetString("ALMContactFrictionalPureSlip")
        settings["frictional_decomposed"].SetBool(True)

        model = KM.Model()
        with mock.patch.object(CSMA, criterion_class, side_effect = getattr(CSMA, criterion_class)) as criterion:
            contact_convergence_criteria_factory.ContactConvergenceCriteriaFactory(model.CreateModelPart("Main"), settings)
        criterion.assert_called_once()
        self.assertEqual(list(criterion.call_args.args[:10]), [settings[name].GetDouble() for name in names])

    def test_frictional_displacement(self):
        self._CheckFrictionalTolerances("contact_displacement_criterion", "DisplacementLagrangeMultiplierFrictionalContactCriteria", "displacement", "displacement")

    def test_frictional_residual(self):
        self._CheckFrictionalTolerances("contact_residual_criterion", "DisplacementLagrangeMultiplierResidualFrictionalContactCriteria", "residual", "residual")

    def test_frictional_mixed(self):
        # The residual of the displacement and the increment of the multiplier
        self._CheckFrictionalTolerances("contact_mixed_criterion", "DisplacementLagrangeMultiplierMixedFrictionalContactCriteria", "residual", "displacement")

if __name__ == "__main__":
    KratosUnittest.main()
