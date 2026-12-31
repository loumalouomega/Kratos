import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as KratosUtilities
import KratosMultiphysics.FluidDynamicsApplication.cfd_utils as cfd_utils
from KratosMultiphysics.FluidDynamicsApplication.vectorized_cfd_stage import VectorizedCFDStage
from KratosMultiphysics.FluidDynamicsApplication.vectorized_thermal_stage import VectorizedThermalStage

from vectorized_thermal_test_utilities import (
    HAS_CUPY, HAS_COMPILER, BackendScope, KernelShimScope, SimplicialMesh, CreateThermalSolver, AdvanceThermal, Report, Slopes)

SSPRK3 = VectorizedCFDStage.GetButcherTableau("SSPRK3")


def RotatingHill(n, settings, cfl=0.5, slotted_disc=False):
    """One revolution of a cosine hill (or a slotted disc) of radius 0.15. Returns the extrema over time and the L2 error."""
    mesh = SimplicialMesh((n, n), (1.0, 1.0))
    x = mesh.X
    r = np.hypot(x[:, 0] - 0.5, x[:, 1] - 0.75) / 0.15
    if slotted_disc:
        T_ini = ((r <= 1.0) & ~((np.abs(x[:, 0] - 0.5) < 0.025) & (x[:, 1] < 0.85))).astype(float)
    else:
        T_ini = 0.5 * (1.0 + np.cos(np.pi * np.minimum(r, 1.0)))
    solver = CreateThermalSolver(mesh, k=0.0, settings=settings)
    solver.SetTemperature(T_ini)
    walls = np.unique(np.concatenate([mesh.BoundaryNodes(a, s) for a in (0, 1) for s in (0, 1)]))
    solver.SetDirichlet(walls, np.zeros(len(walls)), np.zeros(len(walls)))
    u = 2.0 * np.pi * np.stack([0.5 - x[:, 1], x[:, 0] - 0.5], axis=1)
    u_el = cfd_utils.xp.asarray(u[mesh.conn])
    dt = min(cfl / float(solver.ComputeConvectiveSpectralRadius(u_el).max()), solver.ComputeDiffusiveDeltaTime(u_el))
    n_steps = int(np.ceil(1.0 / dt))
    minima, maxima = [], []
    def Monitor(s):
        minima.append(float(s.T.min()))
        maxima.append(float(s.T.max()))
    T = AdvanceThermal(solver, u, 1.0 / n_steps, n_steps, SSPRK3, Monitor)
    capacity = cfd_utils.asnumpy(solver.lumped_capacity)
    return min(minima), max(maxima), T.max(), np.sqrt(np.sum(capacity * (T - T_ini)**2))


class _FCTTests:
    def setUp(self):
        self._scope = BackendScope(self.parallel_type, "float64")
        self._scope.__enter__()

    def tearDown(self):
        self._scope.__exit__(None, None, None)

    def test_fct_rotating_hill(self):
        minimum, maximum, peak, error = RotatingHill(64, '{"fct": true}')
        Report("FCT hill: minimum, maximum, final peak, L2 error", (minimum, maximum, peak, error))
        self.assertGreaterEqual(minimum, -1.0e-6)
        self.assertLessEqual(maximum, 1.0 + 1.0e-6)

    def test_fct_slotted_disc(self):
        minimum, maximum, peak, error = RotatingHill(48, '{"fct": true}', slotted_disc=True)
        Report("FCT disc: minimum, maximum, final peak, L2 error", (minimum, maximum, peak, error))
        self.assertGreaterEqual(minimum, -1.0e-6)
        self.assertLessEqual(maximum, 1.0 + 1.0e-6)

    def test_fct_conserves_energy(self):
        for divisions in ((15, 15), (5, 5, 5)):
            mesh = SimplicialMesh(divisions, (1.0,) * len(divisions))
            solver = CreateThermalSolver(mesh, rho=1.2, cp=5.0, k=0.01, settings='{"fct": true}')
            x = mesh.X
            solver.SetTemperature((x[:, 0] < 0.4).astype(float))
            u = np.stack([np.sin(np.pi * x[:, a]) * np.cos(np.pi * x[:, a - 1] + a) for a in range(mesh.dim)], axis=1)
            for a in range(mesh.dim):
                u[mesh.BoundaryNodes(a, 0), a] = 0.0
                u[mesh.BoundaryNodes(a, 1), a] = 0.0
            energies = [solver.ComputeThermalEnergy()]
            AdvanceThermal(solver, u, 2.0e-3, 20, SSPRK3, lambda s: energies.append(s.ComputeThermalEnergy()))
            self.assertLess(np.abs(np.diff(energies)).max() / energies[0], 1.0e-12)

    def test_fct_diffusion_accuracy(self):
        # Without convection the corrected scheme must keep the second order of T1, also next to the fixed nodes
        mode = lambda x: np.sin(np.pi * x[..., 0]) * np.sin(np.pi * x[..., 1])
        decay = np.exp(-2.0 * np.pi**2 * 0.02)
        sizes, errors = np.array([12, 24, 48]), []
        for n in sizes:
            mesh = SimplicialMesh((n, n), (1.0, 1.0))
            solver = CreateThermalSolver(mesh, settings='{"fct": true}')
            solver.SetTemperature(mode(mesh.X))
            walls = np.unique(np.concatenate([mesh.BoundaryNodes(a, s) for a in (0, 1) for s in (0, 1)]))
            solver.SetDirichlet(walls, np.zeros(len(walls)), np.zeros(len(walls)))
            n_steps = int(np.ceil(0.02 / (0.1 / n**2)))
            T = AdvanceThermal(solver, None, 0.02 / n_steps, n_steps, SSPRK3)
            errors.append(mesh.L2Error(T, lambda x: decay * mode(x)))
        slopes = Slopes(errors, 1.0 / sizes)
        Report("FCT diffusion: L2 errors, slopes", (errors, slopes))
        self.assertGreaterEqual(slopes.min(), 1.9)

    def test_fct_time_dependent_fixed_values(self):
        # Uniform heating with the walls following it: T = t is reproduced exactly
        mesh = SimplicialMesh((6, 5), (1.0, 1.0))
        solver = CreateThermalSolver(mesh, rho=2.0, cp=3.0, settings='{"fct": true}')
        solver.SetTemperature(np.zeros(mesh.n_nodes))
        solver.SetSource(np.full(mesh.n_nodes, 6.0))
        wall = mesh.BoundaryNodes(0, 0)
        solver.SetDirichlet(wall, np.zeros(len(wall)), np.full(len(wall), 0.01))
        T = AdvanceThermal(solver, None, 1.0e-3, 10, SSPRK3)
        np.testing.assert_allclose(T, 0.01, rtol=1e-12)

    def test_invalid_settings(self):
        mesh = SimplicialMesh((2, 2), (1.0, 1.0))
        with self.assertRaises(ValueError):
            CreateThermalSolver(mesh, settings='{"fct": true, "discontinuity_capturing": true}')
        solver = CreateThermalSolver(mesh, settings='{"fct": true}')
        with self.assertRaises(ValueError):
            solver.BeginSubstep(None, 1.0e-3, 1.0, 1.0, VectorizedCFDStage.GetButcherTableau("RK4"))


class TestVectorizedThermalFCTOpenMP(_FCTTests, KratosUnittest.TestCase):
    parallel_type = "open_mp"


@KratosUnittest.skipUnless(HAS_CUPY, "CuPy not available")
class TestVectorizedThermalFCTGPU(_FCTTests, KratosUnittest.TestCase):
    parallel_type = "gpu"


class TestVectorizedThermalDiscontinuityCapturing(KratosUnittest.TestCase):
    @KratosUnittest.expectedFailure
    def test_dc_rotating_hill(self):
        # Known failure, see PHASE_2.md: the largest undershoot is the wake that the dispersion of the lumped mass
        # leaves along the streamlines, where the crosswind dissipation does not act
        with BackendScope():
            minimum, maximum, peak, error = RotatingHill(64, '{"discontinuity_capturing": true}')
        Report("DC hill: minimum, maximum, final peak, L2 error", (minimum, maximum, peak, error))
        self.assertGreaterEqual(minimum, -0.01)


class TestVectorizedThermalFCTStage(KratosUnittest.TestCase):
    def test_rotating_hill_example(self):
        with BackendScope():
            cfd_utils.reset() # The stage configures the backend by itself
            with KratosUnittest.WorkFolderScope("vectorized_thermal_test", __file__):
                with open("rotating_hill_parameters.json", 'r') as f:
                    parameters = KM.Parameters(f.read())
                model = KM.Model()
                VectorizedThermalStage(model, parameters).Run()
                KratosUtilities.DeleteFileIfExisting("unit_square_10x10.time")
        nodes = model["ThermalModelPart"].Nodes
        T = np.array([node.GetSolutionStepValue(KM.TEMPERATURE) for node in nodes])
        self.assertGreaterEqual(T.min(), -1.0e-6)
        self.assertLessEqual(T.max(), 1.0 + 1.0e-6)
        # After one revolution the hill is back at (0.5, 0.7), damped by the coarse mesh
        center = max(nodes, key=lambda node: node.GetSolutionStepValue(KM.TEMPERATURE))
        self.assertGreater(T.max(), 0.3)
        self.assertLess(np.hypot(center.X - 0.5, center.Y - 0.7), 0.15)


def _RunParityCase(parallel_type, divisions, settings):
    with BackendScope(parallel_type, "float64"):
        mesh = SimplicialMesh(divisions, (1.0,) * len(divisions))
        rng = np.random.RandomState(17)
        solver = CreateThermalSolver(mesh, rho=1.5, cp=2.0, k=0.002, settings=settings)
        solver.SetTemperature(rng.rand(mesh.n_nodes))
        fixed = mesh.BoundaryNodes(0, 0)
        solver.SetDirichlet(fixed, np.zeros(len(fixed)), np.ones(len(fixed)))
        solver.AddFaces(*mesh.BoundaryFaces(0, 1), convection_coefficient=1.0, ambient_temperature=0.5)
        return AdvanceThermal(solver, rng.randn(mesh.n_nodes, mesh.dim), 1.0e-3, 5, SSPRK3)


@KratosUnittest.skipUnless(HAS_CUPY, "CuPy not available")
class TestVectorizedThermalBoundednessParityGPU(KratosUnittest.TestCase):
    def test_cpu_gpu_parity(self):
        for divisions in ((8, 8), (4, 4, 4)):
            for option in ("fct", "discontinuity_capturing"):
                settings = '{"%s": true}' % option
                difference = _RunParityCase("open_mp", divisions, settings) - _RunParityCase("gpu", divisions, settings)
                self.assertLess(np.abs(difference).max(), 1.0e-10)


class TestVectorizedThermalBoundednessKernels(KratosUnittest.TestCase):
    def test_crosswind_diffusion_reference(self):
        with BackendScope():
            rng = np.random.RandomState(4)
            for dim in (2, 3):
                DN, grad, u, k = rng.randn(6, dim + 1, dim), rng.randn(6, dim), rng.randn(6, dim), rng.rand(6)
                u[0] = 0.0 # Without velocity there is no direction to remove
                norm = np.linalg.norm(u, axis=1)
                unit = u / np.maximum(norm, 1e-300)[:, None]
                projector = np.eye(dim) - np.einsum("ei,ej->eij", unit, unit)
                reference = np.einsum("e,eik,ekl,el->ei", k, DN, projector, grad)
                result = cfd_utils.CFDUtils().ComputeCrosswindDiffusion(DN, grad, u, k)
                np.testing.assert_allclose(result, reference, atol=1e-13)

    def test_transport_matrix_matches_residual(self):
        # K·(T - T_ref) must be the Galerkin part of the matrix-free residual
        with BackendScope():
            for divisions in ((4, 3), (2, 3, 2)):
                mesh = SimplicialMesh(divisions, (1.0,) * len(divisions))
                rng = np.random.RandomState(8)
                T, u_el = rng.randn(mesh.n_nodes), rng.randn(mesh.n_nodes, mesh.dim)[mesh.conn]
                solver = CreateThermalSolver(mesh, rho=2.0, k=0.3, settings='{"fct": true, "reference_temperature": 0.5}')
                galerkin = CreateThermalSolver(mesh, rho=2.0, k=0.3, settings='{"reference_temperature": 0.5}')
                galerkin.tau[:] = 0.0
                high, _ = solver.cfd_utils.ComputeFCTLowOrderRate(solver.fct_graph, solver._ComputeFCTOperator(u_el), T - 0.5)
                np.testing.assert_allclose(high, galerkin.ComputeResidual(T, u_el, np.empty(mesh.n_nodes)), atol=1e-12)

    @KratosUnittest.skipUnless(HAS_COMPILER, "g++ not available")
    def test_kernel_sources(self):
        # Logic check of the CUDA sources without a GPU: compile them for the CPU and compare with NumPy
        for precision, tolerance in (("float64", 1e-12), ("float32", 1e-4)):
            with BackendScope("open_mp", precision):
                rng = np.random.RandomState(2)
                random = lambda *shape: rng.randn(*shape).astype(precision)
                for divisions in ((4, 3), (2, 2, 2)):
                    mesh = SimplicialMesh(divisions, (1.0,) * len(divisions))
                    solver = CreateThermalSolver(mesh, k=0.1, settings='{"fct": true}')
                    utils, graph, K, M_c = solver.cfd_utils, solver.fct_graph, random(*solver.fct_capacity.shape), solver.fct_capacity
                    a, grad, u, c, k = random(*mesh.DN.shape), random(solver.n_elem, mesh.dim), random(solver.n_elem, mesh.dim), random(solver.n_elem), random(solver.n_elem)
                    T, rate, T_low, C_dt = (random(mesh.n_nodes) for _ in range(4))
                    calls = {
                        "crosswind": lambda: utils.ComputeCrosswindDiffusion(solver.DN, grad, u, k),
                        "matrix": lambda: utils.ComputeTransportMatrix(solver.DN, a, c, k, True),
                        "non-conservative matrix": lambda: utils.ComputeTransportMatrix(solver.DN, a, c, k, False),
                        "low order": lambda: np.stack(utils.ComputeFCTLowOrderRate(graph, K, T)),
                        "correction": lambda: utils.ComputeFCTCorrection(graph, K, M_c, T, rate, T_low, np.abs(C_dt))}
                    for name, call in calls.items():
                        reference = call()
                        with KernelShimScope():
                            result = call()
                        np.testing.assert_allclose(result, reference, atol=tolerance, rtol=tolerance, err_msg=name)


if __name__ == '__main__':
    KratosUnittest.main()
