import os
import subprocess
import sys

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest


class TestParallelUtilities(KratosUnittest.TestCase):

    def setUp(self):
        self.original_num_threads = KM.ParallelUtilities.GetNumThreads()

    def tearDown(self):
        KM.ParallelUtilities.SetNumThreads(self.original_num_threads)

    def test_backend_name(self):
        self.assertIn(KM.ParallelUtilities.GetBackendName(), ["OpenMP", "C++11", "TBB", "Kokkos", "None"])

    def test_num_threads(self):
        self.assertGreaterEqual(KM.ParallelUtilities.GetNumThreads(), 1)
        self.assertGreaterEqual(KM.ParallelUtilities.GetNumProcs(), 1)

        for num_threads in [1, 2, 3]:
            KM.ParallelUtilities.SetNumThreads(num_threads)
            if KM.ParallelUtilities.GetBackendName() == "None": # there is always one thread
                self.assertEqual(KM.ParallelUtilities.GetNumThreads(), 1)
            elif KM.ParallelUtilities.GetBackendName() == "Kokkos": # cannot be increased after the first parallel loop
                self.assertLessEqual(KM.ParallelUtilities.GetNumThreads(), num_threads)
            else:
                self.assertEqual(KM.ParallelUtilities.GetNumThreads(), num_threads)

    def test_invalid_num_threads(self):
        with self.assertRaisesRegex(Exception, "Attempting to set NumThreads to <= 0. This is not allowed"):
            KM.ParallelUtilities.SetNumThreads(0)

    def test_num_threads_from_environment(self):
        script = "import KratosMultiphysics as KM; print('NumThreads:', KM.ParallelUtilities.GetNumThreads())"
        environment = {key : value for key, value in os.environ.items() if key != "KRATOS_NUM_THREADS"}
        environment["OMP_NUM_THREADS"] = "3"
        output = subprocess.run([sys.executable, "-c", script], env=environment, check=True, capture_output=True, text=True).stdout

        expected_num_threads = 1 if KM.ParallelUtilities.GetBackendName() == "None" else 3
        self.assertIn(f"NumThreads: {expected_num_threads}", output)


if __name__ == "__main__":
    KratosUnittest.main()
