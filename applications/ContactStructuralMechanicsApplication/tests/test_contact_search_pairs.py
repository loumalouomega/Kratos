import json
import os

# Importing the Kratos Library
import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis as structural_mechanics_analysis

from contact_structural_mechanics_test_factory import controlledExecutionScope

_FILE = "penalty_frictionless_contact_test_3D/{}3D_contact_simplest_patch_matching_test_parameters.json"
_STEPS = 5

class _PairsAnalysis(structural_mechanics_analysis.StructuralMechanicsAnalysis):
    """A patch test with a contact search in each step, it stores the pairs and the displacements of the interface"""

    def __init__(self, prefix, time_step, slave, check_gap):
        with open(_FILE.format(prefix), "r") as parameter_file:
            parameters = json.load(parameter_file)
        parameters["processes"].pop("json_check_process")
        parameters["problem_data"]["end_time"] = (_STEPS - 0.5) * time_step
        settings = parameters["processes"]["contact_process_list"][0]["Parameters"]
        settings["assume_master_slave"] = {"0" : slave}
        settings["search_parameters"] = {"check_gap" : check_gap}
        super().__init__(KM.Model(), KM.Parameters(json.dumps(parameters)))
        self.pairs = []
        self.displacements = []

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        structure = self.model["Structure"]
        geometries = [condition.GetGeometry() for condition in structure.GetSubModelPart("ComputingContact").Conditions]
        self.pairs.append([tuple(tuple(node.Id for node in geometry.GetGeometryPart(i)) for i in range(2)) for geometry in geometries])
        self.displacements.append([value for node in structure.GetSubModelPart("Contact").Nodes for value in node.GetSolutionStepValue(KM.DISPLACEMENT)])

class TestContactSearchPairs(KratosUnittest.TestCase):
    """Checks that the pairs already in contact are not created again in each search"""

    def setUp(self):
        self.severity = KM.Logger.GetDefaultOutput().GetSeverity()
        KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)

    def tearDown(self):
        KM.Logger.GetDefaultOutput().SetSeverity(self.severity)

    def _CheckPairs(self, prefix, time_step):
        reference = None
        for slave in (["Parts_Parts_Auto2"], []):
            for check_gap in ("check_mapping", "no_check", "direct_check"):
                with self.subTest(slave=slave, check_gap=check_gap), controlledExecutionScope(os.path.dirname(os.path.realpath(__file__))):
                    analysis = _PairsAnalysis(prefix, time_step, slave, check_gap)
                    analysis.Run()
                    self.assertEqual(len(analysis.pairs), _STEPS)
                    for pairs in analysis.pairs:
                        self.assertEqual(len(pairs), len(set(pairs)))
                    if reference is None:
                        reference = analysis.displacements
                    for displacements, reference_displacements in zip(analysis.displacements, reference):
                        self.assertVectorAlmostEqual(displacements, reference_displacements, delta=1.0e-6 * max(map(abs, reference_displacements)))

    def test_pairs_implicit_penalty_3D(self):
        self._CheckPairs("", 1.0)

    def test_pairs_explicit_penalty_3D(self):
        self._CheckPairs("explicit_", 1.0e-7)

if __name__ == '__main__':
    KratosUnittest.main()
