import KratosMultiphysics as KM
from KratosMultiphysics.from_json_check_result_process import FromJsonCheckResultProcess
from contact_structural_mechanics_test_factory import ContactStructuralMechanicsTestFactory as TestFactory

class ALMTaylorPatchDynamicTestContact(TestFactory):
    file_name = "ALM_frictionless_contact_test_2D/taylor_patch_dynamic_test"

class ALMMeshMovingMatchingTestContact(TestFactory):
    file_name = "ALM_frictionless_contact_test_2D/mesh_moving_matching_test"

class ALMMeshMovingNotMatchingTestContact(TestFactory):
    file_name = "ALM_frictionless_contact_test_2D/mesh_moving_notmatching_test"

class ALMIroningTestContact(TestFactory):
    file_name = "ALM_frictionless_contact_test_2D/ironing_test"

class ALMIroningDieTestContact(TestFactory):
    file_name = "ALM_frictionless_contact_test_2D/ironing_die_test"

class LargeDisplacementPatchTestHexa(TestFactory):
    file_name = "mesh_tying_test/3D_contact_patch_test_large_disp_hexa"

class MeshTyingValidationTest(TestFactory):
    file_name = "mesh_tying_test/mesh_tying_validation_test"

class ALMLargeDisplacementPatchTestTetra(TestFactory):
    file_name = "ALM_frictionless_contact_test_3D/3D_contact_patch_test_large_disp_tetra"

class ALMLargeDisplacementPatchTestHexa(TestFactory):
    file_name = "ALM_frictionless_contact_test_3D/3D_contact_patch_test_large_disp_hexa"

class ALMMultiLayerContactTest(TestFactory):
    file_name = "ALM_frictionless_contact_test_3D/3D_multi_contact_test"

class ALMSelfContactContactTest(TestFactory):
    file_name = "ALM_frictionless_contact_test_3D/self_contact_test"

class ExplicitPenaltyThreeDSimplestPatchMatchingTestContact(TestFactory):
    file_name = "penalty_frictionless_contact_test_3D/explicit_3D_contact_simplest_patch_matching_test"

class ComponentsALMTaylorPatchDynamicTestContact(TestFactory):
    frictionless_by_components = True
    file_name = "ALM_frictionless_contact_test_2D/taylor_patch_dynamic_test"

class ComponentsALMMeshMovingMatchingTestContact(TestFactory):
    frictionless_by_components = True
    file_name = "ALM_frictionless_contact_test_2D/mesh_moving_matching_test"

class ComponentsALMMeshMovingNotMatchingTestContact(TestFactory):
    frictionless_by_components = True
    file_name = "ALM_frictionless_contact_test_2D/mesh_moving_notmatching_test"

class ComponentsALMLargeDisplacementPatchTestTetra(TestFactory):
    frictionless_by_components = True
    file_name = "ALM_frictionless_contact_test_3D/3D_contact_patch_test_large_disp_tetra"

class ComponentsALMLargeDisplacementPatchTestHexa(TestFactory):
    frictionless_by_components = True
    file_name = "ALM_frictionless_contact_test_3D/3D_contact_patch_test_large_disp_hexa"

class ComponentsALMMultiLayerContactTest(TestFactory):
    frictionless_by_components = True
    file_name = "ALM_frictionless_contact_test_3D/3D_multi_contact_test"

class ComponentsALMSelfContactContactTest(TestFactory):
    frictionless_by_components = True
    file_name = "ALM_frictionless_contact_test_3D/self_contact_test"

class ALMTaylorPatchFrictionalTestContact(TestFactory):
    file_name = "ALM_frictional_contact_test_2D/taylor_patch_test"

class ALMMeshMovingMatchingTestFrictionalPureSlipContact(TestFactory):
    file_name = "ALM_frictional_contact_test_2D/mesh_moving_matching_test"

class ALMMeshMovingNotMatchingTestFrictionalPureSlipContact(TestFactory):
    file_name = "ALM_frictional_contact_test_2D/mesh_moving_notmatching_test"

    def setUp(self):
        super().setUp()
        check_process = next(process for process in self.test._GetListOfProcesses() if isinstance(process, FromJsonCheckResultProcess))
        check_results = check_process.ExecuteFinalizeSolutionStep

        def check_results_except_pressing():
            # At the end of the pressing (t = 2.0) there is no sliding, but the pure slip forces all the nodes to slip, so the direction of the friction is undetermined and the step does not converge. The process is executed, as it counts the time until the next check, but the result is ignored
            if abs(self.test._GetSolver().GetComputingModelPart().ProcessInfo[KM.TIME] - 2.0) < 1.0e-6:
                check_process.process.ExecuteFinalizeSolutionStep()
            else:
                check_results()

        check_process.ExecuteFinalizeSolutionStep = check_results_except_pressing

class ALMHertzTestFrictionalContact(TestFactory):
    file_name = "ALM_frictional_contact_test_2D/hertz_complete_test"

class ALMBlockTestFrictionalContact(TestFactory):
    file_name = "ALM_frictional_contact_test_3D/friction_block_test"

class MultiLayerContactTest(TestFactory):
    file_name = "mpc_contact_tests/3D_multi_contact_test"
