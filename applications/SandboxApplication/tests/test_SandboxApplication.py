import KratosMultiphysics
import KratosMultiphysics.SandboxApplication  # noqa: F401
import KratosMultiphysics.KratosUnittest as KratosUnittest

from generalTests import TestSandboxApplicationImport
from test_compare_laplacian import TestCompareLaplacian


def AssembleTestSuites():
    """Populate the SandboxApplication test suites (small, nightly, validation, all)."""
    suites = KratosUnittest.KratosSuites

    small_suite = suites['small']
    small_suite.addTests(
        KratosUnittest.TestLoader().loadTestsFromTestCases([
            TestSandboxApplicationImport,
            TestCompareLaplacian,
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
