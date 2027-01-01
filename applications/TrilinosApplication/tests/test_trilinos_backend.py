import os
import subprocess
import sys

import KratosMultiphysics
import KratosMultiphysics.mpi as KratosMPI
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.TrilinosApplication as KratosTrilinos

class TestTrilinosBackend(KratosUnittest.TestCase):

    def setUp(self):
        self.backend = KratosTrilinos.GetTrilinosBackend()
        self.data_comm = KratosMultiphysics.Testing.GetDefaultDataCommunicator()

    def test_backend_selection(self):
        requested_backend = os.environ.get("KRATOS_TRILINOS_BACKEND")
        if requested_backend:
            self.assertEqual(self.backend, requested_backend)
        else:
            self.assertIn(self.backend, ("tpetra", "epetra"))

    def test_wrong_backend(self):
        # The backend is selected once per process, hence another one is needed. It runs without MPI
        environment = {name : value for name, value in os.environ.items() if not name.startswith(("OMPI_", "PMIX_", "PMI_", "I_MPI_", "MPI_"))}
        environment["KRATOS_TRILINOS_BACKEND"] = "wrong_backend"
        result = subprocess.run([sys.executable, "-c", "import KratosMultiphysics.TrilinosApplication"], env=environment, capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("wrong_backend", result.stdout + result.stderr)

    def test_communicator(self):
        communicator = KratosTrilinos.CreateTrilinosCommunicator(self.data_comm)
        self.assertEqual(communicator.MyPID(), self.data_comm.Rank())
        self.assertEqual(communicator.NumProc(), self.data_comm.Size())
        expected_class = "Teuchos_MpiComm" if self.backend == "tpetra" else "Epetra_MpiComm"
        self.assertEqual(type(communicator).__name__, expected_class)

        # The deprecated functions return the same type
        self.assertIs(type(KratosTrilinos.CreateCommunicator()), type(communicator))
        self.assertIs(type(KratosTrilinos.CreateEpetraCommunicator(self.data_comm)), type(communicator))

    def test_serial_data_communicator(self):
        with self.assertRaisesRegex(Exception, "Only distributed DataCommunicators can be used!"):
            KratosTrilinos.CreateTrilinosCommunicator(KratosMultiphysics.ParallelEnvironment.GetDataCommunicator("Serial"))

    def test_vector_outlives_communicator(self):
        space = KratosTrilinos.TrilinosSparseSpace()
        vector = space.CreateEmptyVectorPointer(KratosTrilinos.CreateTrilinosCommunicator(self.data_comm))
        space.ResizeVector(vector, 10)
        space.Set(vector.GetReference(), 2.0)
        self.assertEqual(space.Size(vector.GetReference()), 10)
        self.assertAlmostEqual(space.TwoNorm(vector.GetReference()), 40.0**0.5)

    def test_experimental_names(self):
        if self.backend == "tpetra":
            self.assertIs(KratosTrilinos.TrilinosExperimentalBlockBuilderAndSolver, KratosTrilinos.TrilinosBlockBuilderAndSolver)
            self.assertIs(KratosTrilinos.ExperimentalTrilinosSparseSpace, KratosTrilinos.TrilinosSparseSpace)
        else:
            self.assertFalse(hasattr(KratosTrilinos, "TrilinosExperimentalBlockBuilderAndSolver"))
        self.assertFalse(hasattr(KratosTrilinos, "ExperimentalNameThatDoesNotExist"))

    def test_linear_solver_factory(self):
        factory = KratosTrilinos.TrilinosLinearSolverFactory()
        self.assertTrue(factory.Has("amgcl"))
        for solver_class, old_name in (("BelosSolver", "aztec"), ("Amesos2Solver", "klu"), ("MueLuSolver", "multi_level")):
            if self.backend == "tpetra" and hasattr(KratosTrilinos, solver_class):
                self.assertTrue(factory.Has(old_name))

    @KratosUnittest.skipUnless(hasattr(KratosTrilinos, "TrilinosCuttingApplication"), "The cutting utilities require Epetra")
    def test_cutting_application(self):
        # This utility only works with Epetra, but it has to be available whichever the active backend is
        rank = self.data_comm.Rank()
        size = self.data_comm.Size()

        # Each rank has a tetrahedron, which is not connected to the other ones
        model = KratosMultiphysics.Model()
        model_part = model.CreateModelPart("Main")
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.PARTITION_INDEX)
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.TEMPERATURE)
        KratosMPI.ModelPartCommunicatorUtilities.SetMPICommunicator(model_part, self.data_comm)
        node_ids = [4 * rank + i for i in range(1, 5)]
        for node_id, (x, y, z) in zip(node_ids, ((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))):
            node = model_part.CreateNewNode(node_id, x + 2.0 * rank, y, z)
            node.SetSolutionStepValue(KratosMultiphysics.PARTITION_INDEX, rank)
            node.SetSolutionStepValue(KratosMultiphysics.TEMPERATURE, 10.0 * z)
        model_part.CreateNewElement("Element3D4N", rank + 1, node_ids, model_part.CreateNewProperties(1))
        KratosMPI.ParallelFillCommunicator(model_part, self.data_comm).Execute()

        cut_model_part = model.CreateModelPart("Cut")
        cutting_application = KratosTrilinos.TrilinosCuttingApplication(self.data_comm)
        cutting_application.FindSmallestEdge(model_part)
        cutting_application.AddVariablesToCutModelPart(model_part, cut_model_part)
        cutting_application.GenerateCut(model_part, cut_model_part, KratosMultiphysics.Array3([0.0, 0.0, 1.0]), KratosMultiphysics.Array3([0.0, 0.0, 0.25]), 1, 0.01)
        cutting_application.UpdateCutData(cut_model_part, model_part)

        # One triangle for each tetrahedron
        self.assertEqual(self.data_comm.SumAll(cut_model_part.NumberOfConditions()), size)
        for node in cut_model_part.Nodes:
            self.assertAlmostEqual(node.Z, 0.25)
            self.assertAlmostEqual(node.GetSolutionStepValue(KratosMultiphysics.TEMPERATURE), 2.5)

if __name__ == '__main__':
    KratosMultiphysics.Logger.GetDefaultOutput().SetSeverity(KratosMultiphysics.Logger.Severity.WARNING)
    KratosUnittest.main()
