import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

import os

class TestMPCContactCriteria(KratosUnittest.TestCase):
    """The criterion is called directly, with the displacements and the reactions given by the test."""

    def setUp(self):
        KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)

    def _create_model(self, contact_type, stiffness_factor):
        with KratosUnittest.WorkFolderScope(".", __file__):
            with open("mpc_contact_tests/3D_contact_simplest_patch_matching_test_parameters.json", 'r') as parameter_file:
                parameters = KM.Parameters(parameter_file.read())
            parameters["solver_settings"]["mpc_contact_settings"]["contact_type"].SetString(contact_type)
            contact_parameters = parameters["processes"]["contact_process_list"][0]["Parameters"]
            if contact_parameters.Has("contact_type"):
                contact_parameters.RemoveValue("contact_type")
            contact_parameters.AddString("contact_type", contact_type)
            contact_parameters.AddDouble("reaction_check_stiffness_factor", stiffness_factor)
            for name in list(parameters["processes"].keys()):
                if "json" in name:
                    parameters["processes"].RemoveValue(name)
            self.model = KM.Model()
            self.analysis = StructuralMechanicsAnalysis(self.model, parameters)
            self.analysis.Initialize()
            self.analysis.time = self.analysis._GetSolver().AdvanceInTime(self.analysis.time)
            self.analysis.InitializeSolutionStep()
        self.model_part = self.model["Structure"]
        self.model_part.ProcessInfo[KM.NL_ITERATION_NUMBER] = 1
        self.contact_model_part = self.model["Structure.Contact"]
        self.slave_nodes = [node for node in self.contact_model_part.Nodes if node.Is(KM.SLAVE)]
        self.master_nodes = [node for node in self.contact_model_part.Nodes if node.Is(KM.MASTER)]
        self.young_modulus = max(properties[KM.YOUNG_MODULUS] for properties in self.model_part.Properties if properties.Has(KM.YOUNG_MODULUS))
        # The meshes do not coincide exactly
        normal = self.slave_nodes[0].GetSolutionStepValue(KM.NORMAL)
        self.initial_gap = sum(component * (master - slave) for component, master, slave in zip(normal, self.master_nodes[0].GetInitialPosition(), self.slave_nodes[0].GetInitialPosition()))
        self.criteria = CSMA.MPCContactCriteria()
        KM.VariableUtils().SetFlag(KM.ACTIVE, True, self.contact_model_part.Nodes)

    def _set_state(self, pressure, gaps):
        """Uniform normal pressure (negative in compression) and gap of each slave node. The other displacements are zero."""
        for node in self.model_part.Nodes:
            node.SetSolutionStepValue(KM.REACTION, [0.0, 0.0, 0.0])
            node.SetSolutionStepValue(KM.DISPLACEMENT, [0.0, 0.0, 0.0])
        normal = self.slave_nodes[0].GetSolutionStepValue(KM.NORMAL)
        # The meshes match, so the nodal area is the same in both sides. The criterion changes the sign of the reaction of the master
        nodal_area = self.slave_nodes[0].GetValue(KM.NODAL_MAUX)
        for node in self.master_nodes:
            node.SetSolutionStepValue(KM.REACTION, [- pressure * nodal_area * component for component in normal])
        for node, gap in zip(self.slave_nodes, gaps):
            displacement = self.initial_gap - gap
            node.SetSolutionStepValue(KM.DISPLACEMENT, [displacement * component for component in normal])
        KM.VariableUtils().UpdateCurrentPosition(self.model_part.Nodes)

    def _post_criteria(self):
        dof_set = self.analysis._GetSolver()._GetBuilderAndSolver().GetDofSet()
        matrix = KM.CompressedMatrix(1, 1)
        vector = KM.Vector(1)
        self.criteria.PreCriteria(self.model_part, dof_set, matrix, vector, vector)
        return self.criteria.PostCriteria(self.model_part, dof_set, matrix, vector, vector)

    def _check_active(self, active):
        for node in self.slave_nodes:
            self.assertEqual(node.Is(KM.ACTIVE), active)
        for constraint in self.model_part.MasterSlaveConstraints:
            self.assertEqual(constraint.Is(KM.ACTIVE), active)

    def _check_penetration_activates(self):
        """The constraint is active again, and the slave nodes are placed on the master surface."""
        self._set_state(0.0, [-1.0e-3] * 4)
        self.assertFalse(self._post_criteria())
        self._check_active(True)
        normal = self.slave_nodes[0].GetSolutionStepValue(KM.NORMAL)
        for node in self.slave_nodes:
            self.assertVectorAlmostEqual(node.GetSolutionStepValue(KM.DISPLACEMENT), [self.initial_gap * component for component in normal], 12)

    def test_tying_rounding_gap(self):
        self._create_model("MeshTying", 1.0e-3)
        self._set_state(0.0, [1.0e-15, -1.0e-15, 1.0e-15, -1.0e-15])
        self.assertTrue(self._post_criteria())
        self._check_active(True)

    def test_tying_release(self):
        self._create_model("MeshTying", 1.0e-3)
        # Traction below the limit
        self._set_state(0.5e-3 * self.young_modulus, [0.0] * 4)
        self.assertTrue(self._post_criteria())
        self._check_active(True)
        # Traction above the limit
        self._set_state(2.0e-3 * self.young_modulus, [0.0] * 4)
        self.assertFalse(self._post_criteria())
        self._check_active(False)
        # Once released there is no pressure, and the nodes remain open
        self._set_state(0.0, [1.0e-3] * 4)
        self.assertTrue(self._post_criteria())
        self._check_active(False)
        self._check_penetration_activates()

    def test_contact_rounding_gap(self):
        self._create_model("Frictionless", 1.0e-10)
        # In contact without compression the nodes are released, with any sign of the rounding error
        self._set_state(0.0, [1.0e-15, -1.0e-15, 1.0e-15, -1.0e-15])
        self.assertFalse(self._post_criteria())
        self._check_active(False)
        self._check_penetration_activates()
        self._set_state(-1.0e-3 * self.young_modulus, [0.0] * 4)
        self.assertTrue(self._post_criteria())
        self._check_active(True)

if __name__ == '__main__':
    KratosUnittest.main()
