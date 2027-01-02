import KratosMultiphysics
import KratosMultiphysics.SandboxApplication  # noqa: F401
import KratosMultiphysics.KratosUnittest as KratosUnittest

from generalTests import TestSandboxApplicationImport
from test_compare_laplacian import TestCompareLaplacian
from test_permutations import TestGeometryPermutations
from test_poisson_mms import TestPoissonMMS
from test_elasticity import TestLinearElasticity
from test_nonlinear_tangent import TestNonlinearTangentAndNewton
from test_neumann_robin import TestNeumannAndRobinConditions
from test_transient_heat import TestTransientHeatAndCoefficients
from test_restart import TestSerializationAndRestart
from test_mpi_cache import TestCompileCacheAndRobustness
from test_stokes_ns import TestStabilisedFlow
from test_sympy_backend import TestSymPyBackend
from test_sandbox_analysis import TestSandboxAnalysisAndBatch
from test_extended_spaces import TestExtendedSpacesAndFeatures
from test_cpp_exporter import TestCppExporter
from test_native_dsl import TestNativeBSDPipeline
from test_stabilization import TestStabilizationAndVMS
from test_dynamics_future import TestDynamicsAndFutureCompatibility
from test_postprocessing import TestPostprocessingAndVtk
from test_constitutive_law_bridge import TestConstitutiveLawBridge
from test_sensitivities import TestAdjointAndSensitivities
from test_batched_builder import TestBatchedBuilderAndSolver
from test_ale_fsi import TestUpdatedLagrangianALEAndFSI
from test_cutfem_mortar import TestCutFEMAndMortar
from test_field_split import TestFieldSplitAndSchur
from test_aot_cache import TestAOTAndCacheManagement
from test_benchmark_and_ci import TestBenchmarkAndCIWorkflow
from test_gpu_codegen import TestGPUKernelCodegen
from test_higher_order_serendipity_nurbs import TestHigherOrderSerendipityAndNURBS
from test_cutfem_mortar_3d import TestCutFEMAndMortar3D
from test_gpu_runtime import TestGPURuntimeAssembly


def AssembleTestSuites():
    """Populate the SandboxApplication test suites (small, nightly, validation, all)."""
    suites = KratosUnittest.KratosSuites

    small_suite = suites['small']
    small_suite.addTests(
        KratosUnittest.TestLoader().loadTestsFromTestCases([
            TestSandboxApplicationImport,
            TestCompareLaplacian,
            TestGeometryPermutations,
            TestPoissonMMS,
            TestLinearElasticity,
            TestNonlinearTangentAndNewton,
            TestNeumannAndRobinConditions,
            TestTransientHeatAndCoefficients,
            TestSerializationAndRestart,
            TestCompileCacheAndRobustness,
            TestStabilisedFlow,
            TestSymPyBackend,
            TestSandboxAnalysisAndBatch,
            TestExtendedSpacesAndFeatures,
            TestCppExporter,
            TestNativeBSDPipeline,
            TestStabilizationAndVMS,
            TestDynamicsAndFutureCompatibility,
            TestPostprocessingAndVtk,
            TestConstitutiveLawBridge,
            TestAdjointAndSensitivities,
            TestBatchedBuilderAndSolver,
            TestUpdatedLagrangianALEAndFSI,
            TestCutFEMAndMortar,
            TestFieldSplitAndSchur,
            TestAOTAndCacheManagement,
            TestBenchmarkAndCIWorkflow,
            TestGPUKernelCodegen,
            TestHigherOrderSerendipityAndNURBS,
            TestCutFEMAndMortar3D,
            TestGPURuntimeAssembly,
        ])
    )

    night_suite = suites['nightly']
    night_suite.addTests(small_suite)

    validation_suite = suites['validation']
    validation_suite.addTests(night_suite)

    all_suite = suites['all']
    all_suite.addTests(validation_suite)

    return suites


if __name__ == '__main__':
    KratosUnittest.runTests(AssembleTestSuites())
