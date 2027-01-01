import KratosMultiphysics as KM
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

class TestALMPureSlip(KratosUnittest.TestCase):
    """The upper block slides from the first step, as pure slip has no solution if the surfaces do not slide."""

    def setUp(self):
        KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)

    def _check_pure_slip(self, file_name):
        with KratosUnittest.WorkFolderScope(".", __file__):
            with open(file_name + "_parameters.json", 'r') as parameter_file:
                parameters = KM.Parameters(parameter_file.read())
            parameters["problem_data"]["end_time"].SetDouble(0.98)
            parameters["solver_settings"]["contact_settings"]["mortar_type"].SetString("ALMContactFrictionalPureSlip")
            contact_parameters = parameters["processes"]["contact_process_list"][0]["Parameters"]
            contact_parameters["contact_type"].SetString("FrictionalPureSlip")
            friction_coefficient = contact_parameters["friction_coefficients"]["0"].GetDouble()
            parameters["processes"].RemoveValue("json_check_process")
            constraints = parameters["processes"]["constraints_process_list"]
            constraints[2]["Parameters"]["value"][0].SetString("1.0*t/8.0")
            constraints[3]["Parameters"]["value"].SetString("1.0*t/8.0")

            model = KM.Model()
            analysis = StructuralMechanicsAnalysis(model, parameters)
            analysis.Initialize()
            solver = analysis._GetSolver()
            model_part = model["Structure"]
            slave_nodes = [node for node in model["Structure.CONTACT_Contact_Auto1"].Nodes if node.Is(KM.SLAVE)]
            while analysis.KeepAdvancingSolutionLoop():
                analysis.time = solver.AdvanceInTime(analysis.time)
                analysis.InitializeSolutionStep()
                solver.Predict()
                self.assertTrue(solver.SolveSolutionStep())
                analysis.FinalizeSolutionStep()

                scale_factor = model_part.ProcessInfo[KM.SCALE_FACTOR]
                for node in slave_nodes:
                    self.assertTrue(node.Is(KM.ACTIVE))
                    multiplier = scale_factor * node.GetSolutionStepValue(KM.VECTOR_LAGRANGE_MULTIPLIER)
                    normal = node.GetSolutionStepValue(KM.NORMAL)
                    # The multiplier is the traction on the slave side
                    normal_pressure = sum(multiplier[i] * normal[i] for i in range(3))
                    self.assertLess(normal_pressure, 0.0)
                    friction = multiplier - normal_pressure * normal
                    self.assertAlmostEqual(friction.norm_2() / (- friction_coefficient * normal_pressure), 1.0, 5)
                    # The block moves in the positive direction
                    self.assertLess(friction[0], 0.0)
            analysis.Finalize()

    def test_pure_slip_matching(self):
        self._check_pure_slip("ALM_frictional_contact_test_2D/mesh_moving_matching_test")

    def test_pure_slip_not_matching(self):
        self._check_pure_slip("ALM_frictional_contact_test_2D/mesh_moving_notmatching_test")

if __name__ == '__main__':
    KratosUnittest.main()
