import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as KratosUtilities
import KratosMultiphysics.FluidDynamicsApplication.cfd_utils as cfd_utils
from KratosMultiphysics.FluidDynamicsApplication.vectorized_cfd_stage import VectorizedCFDStage
from KratosMultiphysics.FluidDynamicsApplication.vectorized_thermal_stage import VectorizedThermalStage

from vectorized_thermal_test_utilities import (
    HAS_CUPY, HAS_COMPILER, BackendScope, KernelShimScope, SimplicialMesh, CreateThermalSolver, AdvanceThermal, Slopes)

RK_ORDERS = {"FE": 1, "RK2": 2, "SSPRK3": 3, "RK4": 4}


def Report(name, value):
    KM.Logger.PrintInfo("VectorizedThermalTests", f"{name}: {value}")


class _ThermalSolverTests:
    """T1-T4. The float64 tests run on both backends through the derived classes below."""

    def setUp(self):
        self._scope = BackendScope(self.parallel_type, "float64")
        self._scope.__enter__()

    def tearDown(self):
        self._scope.__exit__(None, None, None)

    # ------------------------------------------------------------------
    # T1: decay of a sine mode
    # ------------------------------------------------------------------
    def _SineDecay(self, n, scheme, dt, n_steps, m=1, l=2, alpha=0.5):
        mesh = SimplicialMesh((n, n), (1.0, 1.0))
        mode = lambda x: np.sin(m * np.pi * x[..., 0]) * np.sin(l * np.pi * x[..., 1])
        solver = CreateThermalSolver(mesh, rho=2.0, cp=3.0, k=6.0 * alpha)
        solver.SetTemperature(mode(mesh.X))
        walls = np.unique(np.concatenate([mesh.BoundaryNodes(a, s) for a in (0, 1) for s in (0, 1)]))
        solver.SetDirichlet(walls, np.zeros(len(walls)), np.zeros(len(walls)))
        T = AdvanceThermal(solver, None, dt, n_steps, VectorizedCFDStage.GetButcherTableau(scheme))
        decay = np.exp(-alpha * np.pi**2 * (m**2 + l**2) * dt * n_steps)
        return T, mesh.L2Error(T, lambda x: mode(x) * decay)

    def test_T1_diffusion_spatial_order(self):
        sizes = np.array([10, 20, 40, 80])
        t_end = 0.02
        errors = []
        for n in sizes:
            n_steps = int(np.ceil(t_end / (0.1 / n**2 / 0.5)))
            errors.append(self._SineDecay(n, "RK4", t_end / n_steps, n_steps)[1])
        slopes = Slopes(errors, 1.0 / sizes)
        Report("T1 L2 errors, slopes", (errors, slopes))
        self.assertGreaterEqual(slopes.min(), 1.9)

    def test_T1_diffusion_temporal_order(self):
        for scheme, order in RK_ORDERS.items():
            steps = np.array([25, 50, 100])
            t_end = 0.02
            reference = self._SineDecay(10, "RK4", t_end / 1600, 1600)[0]
            errors = [np.abs(self._SineDecay(10, scheme, t_end / s, s)[0] - reference).max() for s in steps]
            slopes = Slopes(errors, t_end / steps)
            Report(f"T1 temporal errors, slopes ({scheme})", (errors, slopes))
            self.assertGreaterEqual(slopes.min(), order - 0.2, msg=scheme)

    # ------------------------------------------------------------------
    # T2: Gaussian hill (Donea and Huerta, 5.6.1)
    # ------------------------------------------------------------------
    def _GaussianHill(self, n, dynamic_subscales):
        # The Kratos example page prints sigma = sqrt(1 + 4kl^2) and k = exp(-3). The former does not satisfy the
        # equation; with the latter the hill reaches the boundaries, so the free-space solution does not apply.
        x0, l, k, v, t_end = 2.0 / 15.0, 7.0 * np.sqrt(2.0) / 300.0, 1.0e-3, 1.0, 0.6
        def exact(x, t):
            sigma = np.sqrt(1.0 + 4.0 * k * t / l**2)
            return 5.0 / (7.0 * sigma) * np.exp(-((x[..., 0] - x0 - v * t) / (l * sigma))**2)
        mesh = SimplicialMesh((n, 2), (1.0, 2.0 / n))
        solver = CreateThermalSolver(mesh, k=k, settings='{"dynamic_subscales": %s}' % str(dynamic_subscales).lower())
        solver.SetTemperature(exact(mesh.X, 0.0))
        inlet = mesh.BoundaryNodes(0, 0)
        solver.SetDirichlet(inlet, np.zeros(len(inlet)), np.zeros(len(inlet)))
        u = np.zeros((mesh.n_nodes, 2))
        u[:, 0] = v
        n_steps = int(np.ceil(t_end / min(0.2 / n, 0.1 / n**2 / k)))
        T = AdvanceThermal(solver, u, t_end / n_steps, n_steps, VectorizedCFDStage.GetButcherTableau("RK4"))
        # Normalize by the strip width: the reference problem is one-dimensional
        return mesh.L2Error(T, lambda x: exact(x, t_end)) / np.sqrt(2.0 / n)

    def _CheckGaussianHill(self, dynamic_subscales):
        # The coarsest mesh is the h = 1/150 of the book. Coarser ones do not resolve the initial hill (l = 0.033)
        sizes = np.array([150, 200, 300, 400])
        errors = [self._GaussianHill(n, dynamic_subscales) for n in sizes]
        slopes = Slopes(errors, 1.0 / sizes)
        Report(f"T2 L2 errors, slopes (dynamic subscales: {dynamic_subscales})", (errors, slopes))
        self.assertGreaterEqual(slopes.min(), 1.8)
        # Reported by the Kratos explicit example with the DOSS element, which does not state its mesh size
        self.assertLess(errors[-1], 1.05 * 0.001575)

    def test_T2_gaussian_hill_quasi_static(self):
        self._CheckGaussianHill(False)

    def test_T2_gaussian_hill_dynamic(self):
        self._CheckGaussianHill(True)

    # ------------------------------------------------------------------
    # T3: energy conservation in a closed adiabatic box
    # ------------------------------------------------------------------
    def _MaximumDriftPerStep(self, divisions):
        mesh = SimplicialMesh(divisions, (1.0,) * len(divisions))
        solver = CreateThermalSolver(mesh, rho=1.2, cp=5.0, k=0.01)
        x = mesh.X
        solver.SetTemperature(1.0 + np.exp(-30.0 * np.sum((x - 0.4)**2, axis=1)))
        # Impermeable but, on purpose, not divergence-free, as the stage velocities of the coupled problem
        u = np.stack([np.sin(np.pi * x[:, a]) * np.cos(np.pi * x[:, a - 1] + a) for a in range(mesh.dim)], axis=1)
        for a in range(mesh.dim):
            u[mesh.BoundaryNodes(a, 0), a] = 0.0
            u[mesh.BoundaryNodes(a, 1), a] = 0.0
        energies = [solver.ComputeThermalEnergy()]
        AdvanceThermal(solver, u, 2.0e-3, 50, VectorizedCFDStage.GetButcherTableau("SSPRK3"),
                       lambda s: energies.append(s.ComputeThermalEnergy()))
        return np.abs(np.diff(energies)).max() / energies[0]

    def test_T3_energy_conservation_float64(self):
        for divisions in ((20, 20), (6, 6, 6)):
            drift = self._MaximumDriftPerStep(divisions)
            Report(f"T3 drift per step float64 {len(divisions)}D", drift)
            self.assertLess(drift, 1.0e-12)

    def test_T3_energy_conservation_float32(self):
        with BackendScope(self.parallel_type, "float32"):
            for divisions in ((20, 20), (6, 6, 6)):
                drift = self._MaximumDriftPerStep(divisions)
                Report(f"T3 drift per step float32 {len(divisions)}D", drift)
                self.assertLess(drift, 1.0e-6)

    # ------------------------------------------------------------------
    # T4: Robin slab and radiative cooling
    # ------------------------------------------------------------------
    def test_T4_robin_slab(self):
        # -k T'' = Q with convection at both ends (different coefficients and ambient temperatures)
        k, Q, h_0, h_1, T_0, T_1 = 2.0, 30.0, 5.0, 12.0, 20.0, 35.0
        mesh = SimplicialMesh((20, 2), (1.0, 0.1))
        solver = CreateThermalSolver(mesh, k=k)
        solver.AddFaces(*mesh.BoundaryFaces(0, 0), convection_coefficient=h_0, ambient_temperature=T_0)
        solver.AddFaces(*mesh.BoundaryFaces(0, 1), convection_coefficient=h_1, ambient_temperature=T_1)
        solver.SetSource(np.full(mesh.n_nodes, Q))
        solver.SetTemperature(np.full(mesh.n_nodes, 25.0))
        # T = a + b x - Q x^2/(2k), k T'(0) = h_0 (T(0) - T_0), -k T'(1) = h_1 (T(1) - T_1)
        a, b = np.linalg.solve([[h_0, -k], [h_1, k + h_1]], [h_0 * T_0, h_1 * T_1 + Q + 0.5 * h_1 * Q / k])
        exact = a + b * mesh.X[:, 0] - 0.5 * Q * mesh.X[:, 0]**2 / k
        dt = solver.ComputeDiffusiveDeltaTime()
        T = AdvanceThermal(solver, None, dt, int(6.0 / dt), VectorizedCFDStage.GetButcherTableau("FE"))
        error = np.max(np.abs(T - exact) / np.abs(exact))
        Report("T4 Robin slab maximum relative error", error)
        self.assertLess(error, 5.0e-3)

    def test_T4_imposed_flux_slab(self):
        # Outward positive flux: with T = 0 at x = 0 and -k dT/dn = q at x = 1 the solution is T = -q x/k
        k, q = 2.0, 7.0
        mesh = SimplicialMesh((10, 2), (1.0, 0.2))
        solver = CreateThermalSolver(mesh, k=k)
        fixed = mesh.BoundaryNodes(0, 0)
        solver.SetDirichlet(fixed, np.zeros(len(fixed)), np.zeros(len(fixed)))
        solver.AddFaces(*mesh.BoundaryFaces(0, 1), heat_flux=q)
        dt = solver.ComputeDiffusiveDeltaTime()
        T = AdvanceThermal(solver, None, dt, int(8.0 / dt), VectorizedCFDStage.GetButcherTableau("FE"))
        np.testing.assert_allclose(T, -q * mesh.X[:, 0] / k, atol=1e-6)
        # The heat that leaves through x = 1 enters through the fixed nodes
        reactions = cfd_utils.asnumpy(solver.ComputeReactions(None, 1.0))
        self.assertAlmostEqual(reactions.sum(), q * 0.2, delta=1e-6)

    def test_T4_radiation_lumped_cooling(self):
        from scipy.integrate import solve_ivp
        rho, cp, eps, T_inf, T_ini, L = 2700.0, 900.0, 0.8, 300.0, 1000.0, 0.01
        mesh = SimplicialMesh((4, 4), (L, L))
        solver = CreateThermalSolver(mesh, rho=rho, cp=cp, k=200.0)
        for axis in (0, 1):
            for side in (0, 1):
                solver.AddFaces(*mesh.BoundaryFaces(axis, side), emissivity=eps, ambient_temperature=T_inf)
        solver.SetTemperature(np.full(mesh.n_nodes, T_ini))
        t_end = 200.0
        factor = eps * 5.670374419e-8 * 4.0 * L / (rho * cp * L**2)
        ode = solve_ivp(lambda t, T: -factor * (T**4 - T_inf**4), (0.0, t_end), [T_ini], rtol=1e-10, atol=1e-10)
        dt = solver.ComputeDiffusiveDeltaTime()
        n_steps = int(np.ceil(t_end / dt))
        T = AdvanceThermal(solver, None, t_end / n_steps, n_steps, VectorizedCFDStage.GetButcherTableau("RK2"))
        error = np.max(np.abs(T - ode.y[0, -1])) / ode.y[0, -1]
        Report("T4 radiation error (T end)", (error, ode.y[0, -1]))
        self.assertLess(error, 5.0e-3)

    # ------------------------------------------------------------------
    # Building blocks
    # ------------------------------------------------------------------
    def test_residual_matches_einsum_reference(self):
        for divisions in ((3, 4), (2, 3, 2)):
            for conservative in (True, False):
                mesh = SimplicialMesh(divisions, (1.0,) * len(divisions))
                rng = np.random.RandomState(3)
                rho_cp, k, T_ref = 6.0, 0.3, 0.7
                T, u = rng.randn(mesh.n_nodes), rng.randn(mesh.n_nodes, mesh.dim)
                solver = CreateThermalSolver(mesh, rho=2.0, cp=3.0, k=k, settings=
                    '{"reference_temperature": 0.7, "conservative_form": %s}' % str(conservative).lower())
                solver.SetTemperature(T)
                xp = cfd_utils.xp
                u_el = xp.asarray(u[mesh.conn])
                solver.BeginSubstep(u_el, 1.0e-3, 1.0, 1.0, VectorizedCFDStage.GetButcherTableau("FE"))
                residual = cfd_utils.asnumpy(solver.ComputeResidual(solver.T, u_el, xp.empty(mesh.n_nodes)))

                nn = mesh.dim + 1
                M = (np.ones((nn, nn)) + np.eye(nn)) / (nn * (nn + 1))
                T_e, u_e, DN, V = T[mesh.conn], u[mesh.conn], mesh.DN, mesh.vol
                grad = np.einsum("ei,eik->ek", T_e, DN)
                conv = rho_cp * np.einsum("eik,ek->ei", u_e, grad)
                lumped = np.zeros(mesh.n_nodes)
                np.add.at(lumped, mesh.conn, V[:, None] / nn * np.ones(nn))
                xi = np.zeros(mesh.n_nodes)
                np.add.at(xi, mesh.conn, np.einsum("e,ij,ej->ei", V, M, conv))
                xi /= lumped
                speed = np.abs(np.einsum("ek,eik->ei", u_e.mean(axis=1), DN)).max(axis=1)
                tau = 1.0 / np.maximum(2.0 * rho_cp * speed + 4.0 * k / mesh.h**2, 1e-3 * rho_cp / 1.0e-3)
                res = -k * np.einsum("eik,ek->ei", DN, grad)
                res -= rho_cp * tau[:, None] * np.einsum("eik,ejk,jm,em->ei", DN, u_e, M, conv - xi[mesh.conn])
                res -= conv @ M
                if conservative:
                    res -= rho_cp * np.einsum("ejk,ejk->e", DN, u_e)[:, None] * ((T_e - T_ref) @ M)
                reference = np.zeros(mesh.n_nodes)
                np.add.at(reference, mesh.conn, res * V[:, None])
                np.testing.assert_allclose(residual, reference, atol=1e-11)
                self.assertFalse(any(solver.pool.Status()))

    def test_dynamic_subscales_tend_to_quasi_static(self):
        mesh = SimplicialMesh((5, 5), (1.0, 1.0))
        rng = np.random.RandomState(5)
        T, u = rng.randn(mesh.n_nodes), rng.randn(mesh.n_nodes, 2)
        results = []
        for dynamic in ("false", "true"):
            solver = CreateThermalSolver(mesh, k=0.1, settings='{"dynamic_subscales": %s}' % dynamic)
            solver.SetTemperature(T)
            u_el = cfd_utils.xp.asarray(u[mesh.conn])
            solver.BeginSubstep(u_el, 1.0e10, 1.0, 1.0, VectorizedCFDStage.GetButcherTableau("FE"))
            results.append(cfd_utils.asnumpy(solver.ComputeResidual(solver.T, u_el, cfd_utils.xp.empty(mesh.n_nodes))))
        np.testing.assert_allclose(results[0], results[1], rtol=1e-8, atol=1e-10)

    def test_bound_check(self):
        mesh = SimplicialMesh((2, 2), (1.0, 1.0))
        solver = CreateThermalSolver(mesh)
        T = np.linspace(0.0, 1.0, mesh.n_nodes)
        solver.SetTemperature(T)
        solver.InitializeBounds()
        xp = cfd_utils.xp
        for value, valid in ((1.09, True), (1.11, False), (-0.09, True), (-0.11, False), (np.nan, False)):
            T_new = T.copy()
            T_new[4] = value
            self.assertEqual(solver.IsValid(xp.asarray(T_new)), valid, msg=str(value))
        # A source can legitimately heat the domain: only finiteness is checked
        solver.SetSource(np.ones(mesh.n_nodes))
        solver.InitializeBounds()
        self.assertTrue(solver.IsValid(xp.asarray(T + 10.0)))
        self.assertFalse(solver.IsValid(xp.asarray(T * np.nan)))


class TestVectorizedThermalSolverOpenMP(_ThermalSolverTests, KratosUnittest.TestCase):
    parallel_type = "open_mp"


@KratosUnittest.skipUnless(HAS_CUPY, "CuPy not available")
class TestVectorizedThermalSolverGPU(_ThermalSolverTests, KratosUnittest.TestCase):
    parallel_type = "gpu"


def _RunParityCase(parallel_type, divisions, dynamic_subscales):
    """A few steps with every phase 1 term active."""
    with BackendScope(parallel_type, "float64"):
        mesh = SimplicialMesh(divisions, (1.0,) * len(divisions))
        rng = np.random.RandomState(11)
        solver = CreateThermalSolver(mesh, rho=1.5, cp=2.0, k=0.02, settings=
            '{"reference_temperature": 0.4, "dynamic_subscales": %s}' % str(dynamic_subscales).lower())
        solver.SetTemperature(rng.rand(mesh.n_nodes))
        solver.SetSource(rng.rand(mesh.n_nodes))
        solver.AddFaces(*mesh.BoundaryFaces(0, 1), heat_flux=0.3, convection_coefficient=1.0, emissivity=1.0e6, ambient_temperature=0.5)
        fixed = mesh.BoundaryNodes(0, 0)
        solver.SetDirichlet(fixed, np.zeros(len(fixed)), np.ones(len(fixed)))
        u = rng.randn(mesh.n_nodes, mesh.dim)
        T = AdvanceThermal(solver, u, 1.0e-3, 5, VectorizedCFDStage.GetButcherTableau("RK4"))
        u_el = cfd_utils.xp.asarray(u[mesh.conn])
        return T, cfd_utils.asnumpy(solver.ComputeReactions(u_el, 1.0))


@KratosUnittest.skipUnless(HAS_CUPY, "CuPy not available")
class TestVectorizedThermalParityGPU(KratosUnittest.TestCase):
    def test_cpu_gpu_parity(self):
        for divisions in ((8, 8), (4, 4, 4)):
            for dynamic_subscales in (False, True):
                cpu = _RunParityCase("open_mp", divisions, dynamic_subscales)
                gpu = _RunParityCase("gpu", divisions, dynamic_subscales)
                for a, b in zip(cpu, gpu):
                    self.assertLess(np.abs(a - b).max(), 1.0e-10)


@KratosUnittest.skipUnless(HAS_COMPILER, "g++ not available")
class TestVectorizedThermalKernelSources(KratosUnittest.TestCase):
    """Logic check of the CUDA sources without a GPU: compile them for the CPU and compare with NumPy."""

    def test_scalar_kernels(self):
        for precision, tolerance in (("float64", 1e-12), ("float32", 1e-5)):
            with BackendScope("open_mp", precision):
                rng = np.random.RandomState(2)
                for dim in (2, 3):
                    DN = rng.randn(7, dim + 1, dim).astype(precision)
                    a = rng.randn(7, dim + 1, dim).astype(precision)
                    s = rng.randn(7, dim + 1).astype(precision)
                    grad = rng.randn(7, dim).astype(precision)
                    utils = cfd_utils.CFDUtils()
                    calls = {
                        "stabilization": lambda: utils.ComputeScalarStabilization(DN, a, s),
                        "laplacian": lambda: utils.ApplyLaplacian(DN, s),
                        "gradient": lambda: utils.ComputeElementalGradient(DN, s),
                        "convective operator": lambda: utils.ComputeElementalConvectiveOperator(a, grad),
                        "mass matrix": lambda: utils.ComputeConvectiveContribution(s),
                        "mean": lambda: utils.ComputeElementalMean(a)}
                    for name, call in calls.items():
                        reference = call().copy()
                        with KernelShimScope():
                            result = call()
                        np.testing.assert_allclose(result, reference, atol=tolerance, rtol=tolerance, err_msg=name)


class TestVectorizedThermalStage(KratosUnittest.TestCase):
    def _RunHeatedSlab(self, max_fourier_number=None):
        with BackendScope():
            cfd_utils.reset() # The stage configures the backend by itself
            with KratosUnittest.WorkFolderScope("vectorized_thermal_test", __file__):
                with open("heated_slab_parameters.json", 'r') as f:
                    parameters = KM.Parameters(f.read())
                if max_fourier_number is not None:
                    parameters["solver_settings"]["thermal_settings"].AddDouble("max_fourier_number", max_fourier_number)
                model = KM.Model()
                stage = VectorizedThermalStage(model, parameters)
                stage.Run()
                KratosUtilities.DeleteFileIfExisting("unit_square_10x10.time")
        return model, stage

    def test_heated_slab_example(self):
        # Conduction between T = 400 and a convective end: q = (400 - 300)/(L/k + 1/h)
        model, _ = self._RunHeatedSlab()
        q = 100.0 / (1.0 / 2.0 + 1.0 / 8.0)
        for node in model["ThermalModelPart"].Nodes:
            self.assertAlmostEqual(node.GetSolutionStepValue(KM.TEMPERATURE), 400.0 - 0.5 * q * node.X, delta=1e-3)
        reaction = sum(node.GetSolutionStepValue(KM.REACTION_FLUX) for node in model["ThermalModelPart.Left"].Nodes)
        self.assertAlmostEqual(reaction, q, delta=1e-2)

    def test_rejection_recovers_from_unstable_fourier_number(self):
        # Fo = 1 is unstable: the bound check must reject the substeps until the time step is stable
        model, stage = self._RunHeatedSlab(max_fourier_number=1.0)
        self.assertLess(stage.dt_scale, 1.0)
        for node in model["ThermalModelPart"].Nodes:
            T = node.GetSolutionStepValue(KM.TEMPERATURE)
            self.assertTrue(300.0 - 10.1 <= T <= 400.0 + 10.1)


class TestButcherTableaus(KratosUnittest.TestCase):
    def test_tableaus_are_consistent(self):
        # Regression: the RK2 tableau had a float in place of a one-element row, so RK2 could not run at all
        for scheme in RK_ORDERS:
            A, b, c = VectorizedCFDStage.GetButcherTableau(scheme)
            self.assertAlmostEqual(sum(b), 1.0, places=14)
            for i, row in enumerate(A):
                self.assertLessEqual(len(row), i)
                self.assertAlmostEqual(sum(row), c[i], places=14)


if __name__ == '__main__':
    KratosUnittest.main()
