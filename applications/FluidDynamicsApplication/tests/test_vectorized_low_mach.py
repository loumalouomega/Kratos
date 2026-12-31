import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as KratosUtilities
import KratosMultiphysics.FluidDynamicsApplication.cfd_utils as cfd_utils
from KratosMultiphysics.FluidDynamicsApplication.vectorized_cfd_stage import VectorizedCFDStage

from vectorized_thermal_test_utilities import HAS_CUPY, BackendScope, SimplicialMesh, MeshCFDStage, Report

R, GAMMA, P_0, T_0, PRANDTL, G = 287.0, 1.4, 101325.0, 600.0, 0.71, 9.81
CP = GAMMA * R / (GAMMA - 1.0)


def Walls(mesh):
    return np.unique(np.concatenate([mesh.BoundaryNodes(a, s) for a in range(mesh.dim) for s in (0, 1)]))


def CreateGasStage(mesh, mu, k, time_step, low_mach=None, solver_settings=None, **thermal_settings):
    stage = MeshCFDStage(mesh, {
        "time_scheme": "SSPRK3",
        "time_stepping": {"time_step": time_step, "max_fourier_number": 0.2},
        "thermal_settings": {
            "enabled": True, "conservative_form": False, "reference_temperature": T_0,
            "low_mach": {"enabled": True, "thermodynamic_pressure": P_0, "gas_constant": R, **(low_mach or {})}, **thermal_settings},
        **(solver_settings or {})}, rho=P_0 / (R * T_0), mu=mu, cp=CP, k=k)
    stage.Initialize()
    return stage


def Sutherland(T):
    return 1.68e-5 * (T / 273.0)**1.5 * 383.5 / (T + 110.5)


class LowMachCavity:
    """Differentially heated cavity of Le Quere et al. (2005): Ra = Pr·g·rho_0^2·(T_h - T_c)·L^3/(T_0·mu_0^2)."""

    def __init__(self, Ra, n, stretching, epsilon=0.6, sutherland=False, fourier=0.2, time_step=0.0025):
        mu_ref, law = 1.68e-5, {}
        self.mu_0 = Sutherland(T_0) if sutherland else mu_ref
        if sutherland:
            law = {"law": "sutherland", "reference_temperature": 273.0, "sutherland_constant": 110.5}
        rho_0 = P_0 / (R * T_0)
        self.L = (Ra * self.mu_0**2 / (PRANDTL * G * rho_0**2 * 2.0 * epsilon))**(1.0 / 3.0)
        self.k_0 = self.mu_0 * CP / PRANDTL
        self.T_h, self.T_c = T_0 * (1.0 + epsilon), T_0 * (1.0 - epsilon)
        self.diffusion_time = self.L**2 * rho_0 * CP / self.k_0
        grading = lambda x: 0.5 * (1.0 + np.tanh(stretching * (2.0 * x - 1.0)) / np.tanh(stretching))
        self.mesh = mesh = SimplicialMesh((n, n), (self.L, self.L), grading)
        self.stage = CreateGasStage(mesh, mu_ref, mu_ref * CP / PRANDTL, time_step * self.diffusion_time,
            {"mean_density": rho_0}, {"viscosity_settings": {"temperature_law": law}},
            gravity=[0.0, -G, 0.0], conductivity_law=law, max_fourier_number=fourier)
        self.stage.Set(KM.TEMPERATURE, self.T_h + (self.T_c - self.T_h) * mesh.X[:, 0] / self.L)
        for side, T in ((0, self.T_h), (1, self.T_c)):
            self.stage.Set(KM.TEMPERATURE, T, mesh.BoundaryNodes(0, side), fix=True)
        for variable in (KM.VELOCITY_X, KM.VELOCITY_Y):
            self.stage.Set(variable, 0.0, Walls(mesh), fix=True)
        self.stage.Set(KM.PRESSURE, 0.0, [0], fix=True)

    def InitializeFrom(self, coarse):
        """Interpolate the solution of another cavity, bilinearly in its structured mesh."""
        axes = [np.unique(np.round(coarse.mesh.X[:, d] / coarse.L, 12)) for d in range(2)]
        x = self.mesh.X / self.L
        cells = [np.clip(np.searchsorted(a, x[:, d], side="right") - 1, 0, len(a) - 2) for d, a in enumerate(axes)]
        weights = [(x[:, d] - a[c]) / (a[c + 1] - a[c]) for d, (a, c) in enumerate(zip(axes, cells))]
        for variable in (KM.TEMPERATURE, KM.VELOCITY_X, KM.VELOCITY_Y, KM.PRESSURE):
            values = coarse.stage.Get(variable).reshape([len(a) for a in axes])
            self.stage.Set(variable, sum(
                (weights[0] if i else 1.0 - weights[0]) * (weights[1] if j else 1.0 - weights[1]) * values[cells[0] + i, cells[1] + j]
                for i in (0, 1) for j in (0, 1)))

    def Nusselt(self):
        reactions = self.stage.Get(KM.REACTION_FLUX)
        return [sign * reactions[self.mesh.BoundaryNodes(0, side)].sum() / (self.k_0 * (self.T_h - self.T_c)) for side, sign in ((0, 1.0), (1, -1.0))]

    def SolveToSteadyState(self, tolerance=1.0e-3, max_steps=1000, callback=None):
        """Stop when both Nu and P/P_0 change less than the tolerance per diffusion time."""
        previous = None
        for step in range(max_steps):
            t_old = self.stage.time
            self.stage.Step()
            values = np.array([*self.Nusselt(), self.stage.gas.P / P_0])
            if callback is not None:
                callback(self, values)
            if previous is not None and np.abs(values - previous).max() < tolerance * (self.stage.time - t_old) / self.diffusion_time:
                return True
            previous = values
        return False


class TestVectorizedLowMach(KratosUnittest.TestCase):
    def setUp(self):
        self._scope = BackendScope()
        self._scope.__enter__()

    def tearDown(self):
        self._scope.__exit__(None, None, None)

    def test_heated_closed_box(self):
        # Uniform source in an adiabatic box: heating at constant volume, rho·cv·dT/dt = Q, without flow
        mesh = SimplicialMesh((4, 4), (1.0, 1.0))
        stage = CreateGasStage(mesh, 1.0e-3, 1.0, 0.1)
        rho, Q = P_0 / (R * T_0), 1.0e4
        stage.Set(KM.TEMPERATURE, T_0)
        stage.Set(KM.HEAT_FLUX, Q)
        for variable in (KM.VELOCITY_X, KM.VELOCITY_Y):
            stage.Set(variable, 0.0, Walls(mesh), fix=True)
        stage.Set(KM.PRESSURE, 0.0, [0], fix=True)
        for _ in range(10):
            stage.Step()
        T = T_0 + Q * 1.0 / (rho * (CP - R))
        np.testing.assert_allclose(stage.Get(KM.TEMPERATURE), T, rtol=1.0e-9)
        self.assertAlmostEqual(stage.gas.P / (rho * R * T), 1.0, places=9)
        self.assertLess(np.abs(stage.Get(KM.VELOCITY_X)).max(), 1.0e-6)

    def _HeatedChannel(self, n):
        """Channel with slip walls and uniform source: rho·u is constant, so T and u grow linearly with x."""
        mesh = SimplicialMesh((n, 4), (1.0, 0.25))
        U, Q = 1.0, 3.0e5
        G_mass = P_0 / (R * T_0) * U
        stage = CreateGasStage(mesh, 1.0e-3, 1.0e-3, 0.02, {"closed_domain": False})
        T = T_0 + Q * mesh.X[:, 0] / (G_mass * CP)
        u = U * T / T_0
        inlet = mesh.BoundaryNodes(0, 0)
        stage.Set(KM.TEMPERATURE, T_0)
        stage.Set(KM.TEMPERATURE, T_0, inlet, fix=True)
        stage.Set(KM.HEAT_FLUX, Q)
        stage.Set(KM.VELOCITY_X, U)
        stage.Set(KM.VELOCITY_X, U, inlet, fix=True)
        stage.Set(KM.VELOCITY_Y, 0.0, np.concatenate([inlet, mesh.BoundaryNodes(1, 0), mesh.BoundaryNodes(1, 1)]), fix=True)
        stage.Set(KM.PRESSURE, 0.0, mesh.BoundaryNodes(0, 1), fix=True)
        for _ in range(150):
            stage.Step()
        # Momentum: p(0) - p(1) = rho·u·(u(1) - u(0)) + viscous normal stress, which is constant
        pressure_drop = stage.Get(KM.PRESSURE)[inlet].mean() / (G_mass * (u.max() - U))
        return np.abs(stage.Get(KM.TEMPERATURE) / T - 1.0).max(), np.abs(stage.Get(KM.VELOCITY_X) / u - 1.0).max(), abs(pressure_drop - 1.0)

    def test_heated_channel(self):
        errors = np.array([self._HeatedChannel(n) for n in (10, 20)])
        Report("Heated channel, relative errors of T, u and the pressure drop with 10 and 20 elements", errors)
        self.assertLess(errors.max(), 0.002)
        self.assertGreater(np.log2(errors[0, 0] / errors[1, 0]), 1.9)

    def test_divergence_source(self):
        # Arbitrary temperature with fixed values changing in time: the source is compatible and the mass is conserved
        mesh = SimplicialMesh((6, 6), (1.0, 1.0))
        stage = CreateGasStage(mesh, 1.0e-2, 10.0, 1.0e-3, {"mean_density": 0.5})
        stage.Set(KM.TEMPERATURE, 300.0 + 500.0 * np.random.RandomState(1).rand(mesh.n_nodes))
        nodes = mesh.BoundaryNodes(0, 0)
        stage.Set(KM.TEMPERATURE, 700.0, nodes, fix=True)
        for variable in (KM.VELOCITY_X, KM.VELOCITY_Y):
            stage.Set(variable, 0.0, Walls(mesh), fix=True)
        stage.Set(KM.PRESSURE, 0.0, [0], fix=True)
        stage.Step()
        gas, solver = stage.gas, stage.thermal.solver
        S = gas.ComputeDivergenceSource(solver.T, np.zeros_like(mesh.DN), np.full(len(nodes), 1.0e3))
        self.assertGreater(np.abs(S).max(), 1.0)
        self.assertLess(abs(stage.M @ S), 1.0e-12 * (stage.M @ np.abs(S)))
        self.assertAlmostEqual(stage.M @ gas.rho, 0.5)

    def test_boussinesq_limit(self):
        # With a small temperature difference the result must be that of the Boussinesq problem, Nu = 1.118 for Ra = 1e3
        cavity = LowMachCavity(1.0e3, 12, 0.5, epsilon=0.005, time_step=0.02)
        self.assertTrue(cavity.SolveToSteadyState(tolerance=1.0e-3))
        Report("Boussinesq limit, Ra = 1e3: Nu hot, Nu cold", cavity.Nusselt())
        for Nu in cavity.Nusselt():
            self.assertAlmostEqual(Nu, 1.118, delta=0.02 * 1.118)

    def test_low_mach_cavity_example(self):
        cfd_utils.reset() # The stage configures the backend by itself
        with KratosUnittest.WorkFolderScope("vectorized_thermal_test", __file__):
            with open("low_mach_cavity_parameters.json", 'r') as f:
                parameters = KM.Parameters(f.read())
            model = KM.Model()
            stage = VectorizedCFDStage(model, parameters)
            stage.Run()
            KratosUtilities.DeleteFileIfExisting("unit_square_10x10.time")
        heat = [sum(node.GetSolutionStepValue(KM.REACTION_FLUX) for node in model[f"FluidModelPart.{side}"].Nodes) for side in ("Left", "Right")]
        self.assertGreater(heat[0], 0.0)
        # The energy is not conserved exactly by the non-conservative form: the difference is 5% in this coarse mesh, see PHASE_6.md
        self.assertAlmostEqual(heat[0], -heat[1], delta=0.06 * heat[0])
        self.assertAlmostEqual(float(stage.M @ stage.gas.ComputeDensity(stage.thermal.solver.T)), 101325.0 / (287.0 * 600.0), places=8)

    def test_hierarchy_refresh_frequency(self):
        mesh = SimplicialMesh((3, 3), (1.0, 1.0))
        stage = CreateGasStage(mesh, 1.0e-3, 1.0, 1.0e-3, solver_settings={"linear_solver_settings": {"hierarchy_refresh_frequency": 3}})
        stage.Set(KM.TEMPERATURE, T_0)
        for variable in (KM.VELOCITY_X, KM.VELOCITY_Y):
            stage.Set(variable, 0.0, Walls(mesh), fix=True)
        stage.Set(KM.PRESSURE, 0.0, [0], fix=True)
        rebuilds = []
        for _ in range(7): # The CPU solver ignores the preconditioner: only the flag is checked
            stage.Step()
            stage.preconditioner = "not used"
            rebuilds.append(stage.construct_precond)
        self.assertEqual(rebuilds, [True, False, False, True, False, False, True])

    def test_invalid_combinations(self):
        mesh = SimplicialMesh((2, 2), (1.0, 1.0))
        for thermal in ({"conservative_form": True}, {"coupling_scheme": "staggered"}, {"fct": True}, {"reference_temperature": 0.0}):
            with self.assertRaises(ValueError):
                CreateGasStage(mesh, 1.0, 1.0, 0.1, **thermal)
        for settings in ({"scalar_settings": {"scalars": [{"variable_name": "DISTANCE"}]}}, {"dynamic_subscales": True}):
            with self.assertRaises(ValueError):
                CreateGasStage(mesh, 1.0, 1.0, 0.1, solver_settings=settings)


class TestVectorizedLowMachValidation(KratosUnittest.TestCase):
    """Le Quere et al. (2005), Ra = 1e6 and epsilon = 0.6. About an hour each on CPU."""

    def _CheckCavity(self, name, Nu, pressure, sutherland, sizes):
        with BackendScope():
            coarse = None
            for n in sizes: # Each mesh starts from the solution of the previous one
                cavity = LowMachCavity(1.0e6, n, 1.5, sutherland=sutherland, time_step=0.001)
                if coarse is not None:
                    cavity.InitializeFrom(coarse)
                is_steady = cavity.SolveToSteadyState(tolerance=1.0e-3 if n == sizes[-1] else 1.0e-2)
                coarse = cavity
            self.assertTrue(is_steady)
            hot, cold = cavity.Nusselt()
            ratio = cavity.stage.gas.P / P_0
        Report(f"Low-Mach cavity {name}: Nu hot, Nu cold, P/P_0", (hot, cold, ratio))
        self.assertAlmostEqual(hot, Nu, delta=0.01 * Nu)
        self.assertAlmostEqual(cold, Nu, delta=0.01 * Nu)
        self.assertAlmostEqual(ratio, pressure, delta=0.0005 * pressure)

    def test_T1_constant_properties(self):
        # With n = 48 the difference of P/P_0 is 0.0506%, slightly above the requirement
        self._CheckCavity("T1", 8.85978, 0.856338, False, (32, 64))

    def test_T2_sutherland(self):
        self._CheckCavity("T2", 8.6866, 0.924487, True, (24, 32, 48))


@KratosUnittest.skipUnless(HAS_CUPY, "CuPy not available")
class TestVectorizedLowMachParityGPU(KratosUnittest.TestCase):
    def test_cpu_gpu_parity(self):
        results = []
        for parallel_type in ("open_mp", "gpu"):
            with BackendScope(parallel_type):
                cavity = LowMachCavity(1.0e4, 8, 1.0, sutherland=True, time_step=0.001)
                cavity.stage.pressure_tolerance = 1.0e-13
                for _ in range(3):
                    cavity.stage.Step()
                results.append([cavity.stage.Get(v) for v in (KM.TEMPERATURE, KM.VELOCITY_X, KM.VELOCITY_Y)] + [cavity.stage.gas.P])
        for cpu, gpu in zip(*results):
            np.testing.assert_allclose(gpu, cpu, atol=1.0e-9 * np.abs(cpu).max())


if __name__ == '__main__':
    KratosUnittest.main()
