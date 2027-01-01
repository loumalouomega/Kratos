import os
import tempfile

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

class TestFrictionDirection(KratosUnittest.TestCase):
    """The upper block of the patch is pressed and moved over the lower one, so the friction pushes the lower block in the direction of the movement"""

    def _GetParameters(self):
        with open("ALM_frictional_contact_test_2D/hyper_simple_patch_test_parameters.json", "r") as parameter_file:
            parameters = KM.Parameters(parameter_file.read())
        parameters["processes"].RemoveValue("json_check_process")
        parameters["solver_settings"].AddValue("compute_reactions", KM.Parameters("true"))
        return parameters

    def _Run(self, direction = 1.0, friction_coefficient = 0.01, contact_settings = "{}"):
        """Returns if the step converged, the reaction of the support of the lower block, and the warnings of the friction"""
        with KratosUnittest.WorkFolderScope(".", __file__), tempfile.TemporaryDirectory() as log_folder:
            parameters = self._GetParameters()
            parameters["solver_settings"]["contact_settings"].AddMissingParameters(KM.Parameters(contact_settings))
            displacement = parameters["processes"]["constraints_process_list"][2]["Parameters"]["value"]
            displacement[0].SetDouble(direction * displacement[0].GetDouble())
            parameters["processes"]["contact_process_list"][0]["Parameters"]["friction_coefficients"]["0"].SetDouble(friction_coefficient)

            model = KM.Model()
            analysis = StructuralMechanicsAnalysis(model, parameters)
            converged = []
            solver = analysis._GetSolver()
            solve_solution_step = solver.SolveSolutionStep
            def SolveSolutionStep():
                converged.append(solve_solution_step())
                return converged[-1]
            solver.SolveSolutionStep = SolveSolutionStep

            log_file_name = os.path.join(log_folder, "warnings.log")
            output = KM.FileLoggerOutput(log_file_name)
            output.SetSeverity(KM.Logger.Severity.WARNING)
            KM.Logger.AddOutput(output)
            try:
                analysis.Run()
            finally:
                KM.Logger.Flush()
                KM.Logger.RemoveOutput(output)
            with open(log_file_name, "r") as log_file:
                warnings = [line for line in log_file if "WRONG FRICTION" in line]

            main_model_part = model["Structure"]
            reaction = [sum(main_model_part.GetNode(Id).GetSolutionStepValue(variable) for Id in (1, 2)) for variable in (KM.REACTION_X, KM.REACTION_Y)]
            return converged == [True], reaction, warnings

    def test_warning(self):
        converged, _reaction, warnings = self._Run()
        self.assertTrue(converged)
        self.assertEqual(len(warnings), 1)
        self.assertIn("in 2 nodes", warnings[0])
        self.assertIn("correct_friction_direction", warnings[0])

        # No warning if the friction is opposed to the slip, or without friction
        for friction_coefficient in (0.05, 0.0):
            converged, _reaction, warnings = self._Run(friction_coefficient = friction_coefficient)
            self.assertTrue(converged)
            self.assertEqual(warnings, [])

    def test_correction(self):
        friction_coefficient = 0.01
        for direction in (1.0, -1.0):
            _converged, frictionless_reaction, _warnings = self._Run(direction, 0.0)
            converged, reaction, warnings = self._Run(direction, friction_coefficient, '{"correct_friction_direction" : true}')
            self.assertTrue(converged)
            self.assertEqual(warnings, [])
            # The support is opposed to the friction. The contact rotates slightly, so it is not exactly the friction coefficient by the vertical force
            friction = direction * (frictionless_reaction[0] - reaction[0])
            self.assertAlmostEqual(friction / (friction_coefficient * reaction[1]), 1.0, delta = 0.1)

    def test_settings(self):
        for settings, message in (
            ('"mortar_type" : "ALMContactFrictionalPureSlip"', "only available for \"mortar_type\": \"ALMContactFrictional\""),
            ('"mortar_type" : "PenaltyContactFrictional"', "only available for \"mortar_type\": \"ALMContactFrictional\""),
            ('"mortar_type" : "ALMContactFrictional"', "requires one of the \"contact_*\" convergence criteria")):
            with KratosUnittest.WorkFolderScope(".", __file__):
                parameters = self._GetParameters()
            solver_settings = parameters["solver_settings"]
            solver_settings["contact_settings"] = KM.Parameters('{%s, "correct_friction_direction" : true}' % settings)
            if "requires" in message:
                solver_settings["convergence_criterion"].SetString("residual_criterion")
            with self.assertRaisesRegex(ValueError, message.replace("*", r"\*")):
                StructuralMechanicsAnalysis(KM.Model(), parameters)

if __name__ == "__main__":
    KratosUnittest.main()
