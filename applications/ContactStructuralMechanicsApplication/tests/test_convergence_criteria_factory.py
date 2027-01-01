from unittest import mock

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.ContactStructuralMechanicsApplication import auxiliary_methods_solvers
from KratosMultiphysics.ContactStructuralMechanicsApplication import contact_convergence_criteria_factory

class TestContactConvergenceCriteriaFactory(KratosUnittest.TestCase):
    """Each criterion must be created with the tolerances of the quantity that it measures"""

    def _CheckTolerances(self, mortar_type, convergence_criterion, criterion_class, prefix, multiplier):
        blocks = [prefix, "rotation_residual" if prefix == "residual" else "rotation", f"contact_{multiplier}"]
        if "Frictional" in mortar_type:
            blocks += [f"frictional_stick_contact_{multiplier}", f"frictional_slip_contact_{multiplier}"]
        names = [f"{block}_{kind}_tolerance" for block in blocks for kind in ("relative", "absolute")]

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
        settings["mortar_type"].SetString(mortar_type)
        settings["frictional_decomposed"].SetBool(True)

        model = KM.Model()
        with mock.patch.object(CSMA, criterion_class, side_effect = getattr(CSMA, criterion_class)) as criterion:
            contact_convergence_criteria_factory.ContactConvergenceCriteriaFactory(model.CreateModelPart("Main"), settings)
        criterion.assert_called_once()
        self.assertEqual(list(criterion.call_args.args[:len(names)]), [settings[name].GetDouble() for name in names])

    def test_frictionless_displacement(self):
        self._CheckTolerances("ALMContactFrictionless", "contact_displacement_criterion", "DisplacementLagrangeMultiplierContactCriteria", "displacement", "displacement")

    def test_frictionless_residual(self):
        self._CheckTolerances("ALMContactFrictionless", "contact_residual_criterion", "DisplacementLagrangeMultiplierResidualContactCriteria", "residual", "residual")

    def test_frictionless_mixed(self):
        # The residual of the displacement and the increment of the multiplier
        self._CheckTolerances("ALMContactFrictionless", "contact_mixed_criterion", "DisplacementLagrangeMultiplierMixedContactCriteria", "residual", "displacement")

    def test_frictional_displacement(self):
        self._CheckTolerances("ALMContactFrictionalPureSlip", "contact_displacement_criterion", "DisplacementLagrangeMultiplierFrictionalContactCriteria", "displacement", "displacement")

    def test_frictional_residual(self):
        self._CheckTolerances("ALMContactFrictionalPureSlip", "contact_residual_criterion", "DisplacementLagrangeMultiplierResidualFrictionalContactCriteria", "residual", "residual")

    def test_frictional_mixed(self):
        # The residual of the displacement and the increment of the multiplier
        self._CheckTolerances("ALMContactFrictionalPureSlip", "contact_mixed_criterion", "DisplacementLagrangeMultiplierMixedFrictionalContactCriteria", "residual", "displacement")

if __name__ == "__main__":
    KratosUnittest.main()
