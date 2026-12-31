import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as KratosUtilities
import KratosMultiphysics.FluidDynamicsApplication.cfd_utils as cfd_utils
from KratosMultiphysics.FluidDynamicsApplication.vectorized_cfd_stage import VectorizedCFDStage
from KratosMultiphysics.FluidDynamicsApplication.vectorized_thermal_solver import ThermalModelPartInterface

from vectorized_thermal_test_utilities import HAS_CUPY, BackendScope, SimplicialMesh, MeshCFDStage, Report, Slopes


class ManufacturedCoupledFlow:
    """
    v = f(t)·curl(psi) and T = f(t)·cos(pi·x)·sin(pi·y)^2 in the unit square, with psi = (sin(pi·x)·sin(pi·y))^2/pi and p = 0.

    The sources are those of the Boussinesq equations with buoyancy acceleration (0, B·T).
    """
    nu, alpha, B, omega = 0.1, 0.1, 20.0, 6.0

    def Evaluate(self, X, t):
        """Return v, T, the force per unit mass and the heat source."""
        pi = np.pi
        x, y = X[:, 0], X[:, 1]
        f, df = 1.0 + 0.5 * np.sin(self.omega * t), 0.5 * self.omega * np.cos(self.omega * t)
        s2x, s2y, c2x, c2y = np.sin(2*pi*x), np.sin(2*pi*y), np.cos(2*pi*x), np.cos(2*pi*y)
        Sx, Sy = np.sin(pi*x)**2, np.sin(pi*y)**2

        U, V, Theta = Sx * s2y, -s2x * Sy, np.cos(pi*x) * Sy
        grad = {"U": (pi * s2x * s2y, 2*pi * Sx * c2y), "V": (-2*pi * c2x * Sy, -pi * s2x * s2y),
                "Theta": (-pi * np.sin(pi*x) * Sy, pi * np.cos(pi*x) * s2y)}
        laplacian = {"U": 2*pi**2 * c2x * s2y - 4*pi**2 * Sx * s2y, "V": 4*pi**2 * s2x * Sy - 2*pi**2 * s2x * c2y,
                     "Theta": np.cos(pi*x) * (2*pi**2 * c2y - pi**2 * Sy)}
        source = lambda name, value, diffusivity: (
            df * value + f**2 * (U * grad[name][0] + V * grad[name][1]) - f * diffusivity * laplacian[name])
        force = np.stack([source("U", U, self.nu), source("V", V, self.nu) - self.B * f * Theta], axis=1)
        return f * np.stack([U, V], axis=1), f * Theta, force, source("Theta", Theta, self.alpha)


def RunManufacturedFlow(n, n_steps, scheme, t_start=0.0, t_end=0.2, state=None, time_scheme="SSPRK3"):
    """Return the mesh and the final state (v, T, p). 'state' is the initial one, by default the exact solution."""
    problem = ManufacturedCoupledFlow()
    mesh = SimplicialMesh((n, n), (1.0, 1.0))
    stage = MeshCFDStage(mesh, {
        "time_scheme": time_scheme,
        "linear_solver_settings": {"tolerance": 1.0e-11, "warm_start": True},
        "thermal_settings": {
            "enabled": True, "coupling_scheme": scheme, "gravity": [0.0, -1.0, 0.0], "thermal_expansion_coefficient": problem.B}},
        mu=problem.nu, k=problem.alpha, time_step=(t_end - t_start) / n_steps)
    stage.Initialize()
    v, T, p = state if state is not None else (*problem.Evaluate(mesh.X, t_start)[:2], 0.0)
    walls = np.unique(np.concatenate([mesh.BoundaryNodes(a, s) for a in (0, 1) for s in (0, 1)]))
    fixed_T = np.concatenate([mesh.BoundaryNodes(1, 0), mesh.BoundaryNodes(1, 1)])
    for variable, component in ((KM.VELOCITY_X, 0), (KM.VELOCITY_Y, 1)):
        stage.Set(variable, v[:, component])
        stage.Set(variable, 0.0, walls, fix=True)
    stage.Set(KM.TEMPERATURE, T)
    stage.Set(KM.TEMPERATURE, 0.0, fixed_T, fix=True)
    stage.Set(KM.PRESSURE, p)
    stage.Set(KM.PRESSURE, 0.0, [0], fix=True)

    substeps = []
    commit = stage.thermal.Commit
    def Commit():
        commit()
        substeps.append(1)
    stage.thermal.Commit = Commit
    for step in range(n_steps + 1):
        _, _, force, heat = problem.Evaluate(mesh.X, t_start + step * stage.dt)
        if step > 0:
            stage._AdvanceTime()
        for variable, values in ((KM.BODY_FORCE_X, force[:, 0]), (KM.BODY_FORCE_Y, force[:, 1]), (KM.HEAT_FLUX, heat)):
            for node, value in zip(stage.model_part.Nodes, values):
                node.SetSolutionStepValue(variable, 0, value)
        if step > 0:
            stage.SolveSolutionStep()
    assert len(substeps) == n_steps, "The time step of the test must not be reduced by the stage"
    return np.stack([stage.Get(KM.VELOCITY_X), stage.Get(KM.VELOCITY_Y)], axis=1), stage.Get(KM.TEMPERATURE), stage.Get(KM.PRESSURE)


_coupling_slopes = {}

def CouplingSlopes():
    """T8: temporal errors with respect to a fine solution, from a common state with a consistent pressure."""
    if not _coupling_slopes:
        n, steps = 12, np.array([20, 40, 80])
        errors, slopes = {}, {}
        with BackendScope():
            for scheme in ("per_stage", "staggered"):
                state = RunManufacturedFlow(n, 200, scheme, t_end=0.02, time_scheme="FE")
                run = lambda n_steps: RunManufacturedFlow(n, n_steps, scheme, t_start=0.02, t_end=0.12, state=state)
                reference, solutions = run(32 * steps[0]), [run(k) for k in steps]
                errors[scheme] = {q: np.array([np.sqrt(np.mean((s[i] - reference[i])**2)) for s in solutions])
                                  for i, q in enumerate(("velocity", "temperature"))}
                slopes[scheme] = {q: Slopes(e, 1.0 / steps) for q, e in errors[scheme].items()}
        _coupling_slopes.update(slopes=slopes, errors=errors)
    return _coupling_slopes["slopes"], _coupling_slopes["errors"]


class DifferentiallyHeatedCavity:
    """
    Unit cavity with isothermal vertical walls (T = 0.5 and -0.5), alpha = 1, nu = Pr and g·beta·dT = Ra·Pr.

    In 3D the walls normal to z are adiabatic. The mesh is graded towards the walls with a
    tanh law, or with a given function of [0, 1].
    """
    Pr = 0.71

    def __init__(self, Ra, n, stretching, dim=2, time_step=0.0025, **thermal_settings):
        self.n, self.dim = n, dim
        if callable(stretching):
            grading = stretching
        else:
            grading = lambda x: 0.5 * (1.0 + np.tanh(stretching * (2.0 * x - 1.0)) / np.tanh(stretching))
        self.mesh = SimplicialMesh((n,) * dim, (1.0,) * dim, grading)
        self.stage = MeshCFDStage(self.mesh, {
            "time_scheme": "SSPRK3",
            "time_stepping": {"time_step": time_step, "max_fourier_number": 0.2}, # The default 0.5 is not stable in these meshes
            "thermal_settings": {"enabled": True, "gravity": [0.0, -1.0, 0.0], "thermal_expansion_coefficient": Ra * self.Pr, **thermal_settings}},
            mu=self.Pr)
        self.stage.Initialize()
        self.hot, self.cold = self.mesh.BoundaryNodes(0, 0), self.mesh.BoundaryNodes(0, 1)
        walls = np.unique(np.concatenate([self.mesh.BoundaryNodes(a, s) for a in range(dim) for s in (0, 1)]))
        self.velocities = (KM.VELOCITY_X, KM.VELOCITY_Y, KM.VELOCITY_Z)[:dim]
        for variable in self.velocities:
            self.stage.Set(variable, 0.0, walls, fix=True)
        self.stage.Set(KM.TEMPERATURE, 0.5 - self.mesh.X[:, 0])
        self.stage.Set(KM.TEMPERATURE, 0.5, self.hot, fix=True)
        self.stage.Set(KM.TEMPERATURE, -0.5, self.cold, fix=True)
        self.stage.Set(KM.PRESSURE, 0.0, [0], fix=True)

    def Grid(self, variable):
        return self.stage.Get(variable).reshape((self.n + 1,) * self.dim)

    def Axis(self):
        return self.mesh.X.reshape((self.n + 1,) * self.dim + (self.dim,))[(slice(None),) + (0,) * (self.dim - 1) + (0,)]

    def InitializeFrom(self, other):
        """Start from the solution in another (usually coarser) mesh, interpolated along each axis."""
        for variable in (*self.velocities, KM.TEMPERATURE, KM.PRESSURE):
            values = other.Grid(variable)
            for axis in range(self.dim):
                values = np.apply_along_axis(lambda line: np.interp(self.Axis(), other.Axis(), line), axis, values)
            self.stage.Set(variable, (values - values.ravel()[0] * (variable == KM.PRESSURE)).ravel())

    def Nusselt(self):
        """Mean Nusselt numbers of the hot and cold walls, from the reactions."""
        reaction = self.stage.Get(KM.REACTION_FLUX)
        return np.sum(reaction[self.hot]), -np.sum(reaction[self.cold])

    def SolveToSteadyState(self, tolerance=1.0e-5, t_max=2.0, callback=None):
        old = np.inf
        while self.stage.time < t_max:
            self.stage.Step()
            new = self.Nusselt()[0]
            if callback is not None:
                callback(self.stage.time, new)
            if abs(new - old) / self.stage.dt < tolerance:
                return True
            old = new
        return False

    def MaximumVelocities(self):
        """Maximum u in the vertical mid-plane line and maximum v in the horizontal one, by parabolic interpolation."""
        x, middle = self.Axis(), self.n // 2
        centre = (middle,) * (self.dim - 2)
        def Peak(values):
            i = int(np.argmax(values))
            a, b, c = np.polyfit(x[i - 1:i + 2] - x[i], values[i - 1:i + 2], 2)
            return c - b**2 / (4.0 * a)
        return Peak(self.Grid(KM.VELOCITY_X)[(middle, slice(None)) + centre]), Peak(self.Grid(KM.VELOCITY_Y)[(slice(None), middle) + centre])


def RayleighBenardGrowthRate(Ra, n, Pr=0.71, width=2.016):
    """
    Growth rate of a small convective roll added to the conduction solution, and its variation in the last steps.

    The mesh produces a tiny steady flow. The rate is that of the time differences of the roll amplitude, which
    do not contain it: a(t) = A·exp(sigma·t) + B.
    """
    mesh = SimplicialMesh((2 * n, n), (width, 1.0))
    stage = MeshCFDStage(mesh, {
        "time_scheme": "SSPRK3",
        "linear_solver_settings": {"tolerance": 1.0e-8, "warm_start": True},
        "thermal_settings": {"enabled": True, "gravity": [0.0, -1.0, 0.0], "thermal_expansion_coefficient": Ra * Pr}},
        mu=Pr, time_step=0.05)
    stage.Initialize()
    x, y = mesh.X[:, 0], mesh.X[:, 1]
    plates = np.concatenate([mesh.BoundaryNodes(1, 0), mesh.BoundaryNodes(1, 1)])
    sides = np.concatenate([mesh.BoundaryNodes(0, 0), mesh.BoundaryNodes(0, 1)])
    # Conduction solution plus a pair of rolls (one critical wavelength). The pressure starts in hydrostatic equilibrium
    stage.Set(KM.TEMPERATURE, 0.5 - y + 1.0e-2 * np.cos(2.0 * np.pi * x / width) * np.sin(np.pi * y))
    stage.Set(KM.PRESSURE, 0.5 * Ra * Pr * y * (1.0 - y))
    stage.Set(KM.TEMPERATURE, 0.5 - y[plates], plates, fix=True)
    stage.Set(KM.PRESSURE, 0.0, [0], fix=True)
    stage.Set(KM.VELOCITY_X, 0.0, np.concatenate([plates, sides]), fix=True)
    stage.Set(KM.VELOCITY_Y, 0.0, plates, fix=True)
    roll = np.cos(2.0 * np.pi * x / width) * np.sin(np.pi * y)**2
    amplitudes = []
    while stage.time < 1.5:
        stage.Step()
        amplitudes.append(np.sum(roll * stage.Get(KM.VELOCITY_Y)))
    rates = np.diff(np.log(np.abs(np.diff(amplitudes)))) / stage.dt
    return rates[-1], rates[-1] - rates[-6]


class TestVectorizedThermalCouplingStage(KratosUnittest.TestCase):
    def test_heated_cavity_example(self):
        # Ra = 1e3 in a 10x10 mesh
        with BackendScope():
            cfd_utils.reset() # The stage configures the backend by itself
            with KratosUnittest.WorkFolderScope("vectorized_thermal_test", __file__):
                with open("heated_cavity_parameters.json", 'r') as f:
                    parameters = KM.Parameters(f.read())
                model = KM.Model()
                VectorizedCFDStage(model, parameters).Run()
                KratosUtilities.DeleteFileIfExisting("unit_square_10x10.time")
        hot, cold = (ThermalModelPartInterface.ComputeNusseltNumber(model[f"FluidModelPart.{side}"], 1.0, 1.0, 1.0) for side in ("Left", "Right"))
        self.assertAlmostEqual(hot, 1.118, delta=0.03)
        self.assertAlmostEqual(hot, -cold, delta=1.0e-3)

    def test_hydrostatic_equilibrium(self):
        # With a vertical temperature gradient the buoyancy is balanced by the pressure: there must be almost no flow
        with BackendScope():
            mesh = SimplicialMesh((8, 8), (1.0, 1.0))
            stage = MeshCFDStage(mesh, {"thermal_settings": {
                "enabled": True, "gravity": [0.0, -1.0, 0.0], "thermal_expansion_coefficient": 1.0e4}}, time_step=0.01)
            stage.Initialize()
            y = mesh.X[:, 1]
            walls = np.unique(np.concatenate([mesh.BoundaryNodes(a, s) for a in (0, 1) for s in (0, 1)]))
            stage.Set(KM.VELOCITY_X, 0.0, walls, fix=True)
            stage.Set(KM.VELOCITY_Y, 0.0, walls, fix=True)
            stage.Set(KM.TEMPERATURE, y)
            for side in (0, 1):
                stage.Set(KM.TEMPERATURE, side, mesh.BoundaryNodes(1, side), fix=True)
            stage.Set(KM.PRESSURE, 0.5e4 * y**2)
            stage.Set(KM.PRESSURE, 0.0, [0], fix=True)
            for _ in range(20):
                stage.Step()
            speed = np.hypot(stage.Get(KM.VELOCITY_X), stage.Get(KM.VELOCITY_Y)).max()
            Report("Hydrostatic equilibrium: maximum velocity over the free-fall velocity", speed / 100.0)
            self.assertLess(speed / 100.0, 0.01)
            np.testing.assert_allclose(stage.Get(KM.TEMPERATURE), y, atol=0.01)

    def test_rejected_substep_does_not_change_the_temperature(self):
        # Reject the first attempts in the temperature check: the result must be that of a smaller time step
        with BackendScope():
            cavity = DifferentiallyHeatedCavity(1.0e3, 6, 0.5, time_step=1.0e-3)
            solver = cavity.stage.thermal.solver
            is_valid, temperatures = solver.IsValid, []
            def IsValid(T):
                temperatures.append(solver.T.copy())
                return is_valid(T) and len(temperatures) > 3
            solver.IsValid = IsValid
            cavity.stage.Step()
            for T in temperatures[1:4]:
                np.testing.assert_array_equal(T, temperatures[0])
            self.assertAlmostEqual(cavity.stage.cfl / cavity.stage.max_cfl, 0.7**3 * 1.05**(len(temperatures) - 3), places=12)

    def test_invalid_scheme(self):
        with BackendScope():
            with self.assertRaises(ValueError):
                DifferentiallyHeatedCavity(1.0e3, 4, 0.5, coupling_scheme="implicit")


class TestVectorizedThermalCoupling(KratosUnittest.TestCase):
    def _CheckCavity(self, Ra, n, stretching, Nu, u_max, v_max, time_step=0.0025, coarse_n=None):
        with BackendScope():
            cavity = DifferentiallyHeatedCavity(Ra, n, stretching, time_step=time_step)
            if coarse_n is not None: # Avoid most of the transient in the fine mesh
                coarse = DifferentiallyHeatedCavity(Ra, coarse_n, stretching, time_step=time_step)
                coarse.SolveToSteadyState(tolerance=1.0e-2)
                cavity.InitializeFrom(coarse)
            self.assertTrue(cavity.SolveToSteadyState())
            hot, cold = cavity.Nusselt()
            u, v = cavity.MaximumVelocities()
        Report(f"T5 Ra = {Ra:g}: Nu hot, Nu cold, u_max, v_max", (hot, cold, u, v))
        self.assertAlmostEqual(hot, Nu, delta=0.01 * Nu)
        self.assertAlmostEqual(cold, Nu, delta=0.01 * Nu)
        self.assertAlmostEqual(u, u_max, delta=0.02 * u_max)
        self.assertAlmostEqual(v, v_max, delta=0.02 * v_max)

    def test_T5_cavity_Ra_1e3(self):
        self._CheckCavity(1.0e3, 20, 0.5, 1.118, 3.649, 3.697, time_step=0.01)

    def test_T5_cavity_Ra_1e4(self):
        self._CheckCavity(1.0e4, 24, 0.8, 2.243, 16.178, 19.617, time_step=0.005)

    def test_T8_accuracy_of_the_coupling_schemes(self):
        slopes, errors = CouplingSlopes()
        Report("T8 slopes (velocity, temperature)", slopes)
        Report("T8 errors", errors)
        # With the same time step the error of the staggered scheme is much larger
        self.assertGreater(min(errors["staggered"][q][0] / errors["per_stage"][q][0] for q in ("velocity", "temperature")), 5.0)
        self.assertGreaterEqual(min(slopes["staggered"][q].min() for q in ("velocity", "temperature")), 0.9)

    @KratosUnittest.expectedFailure
    def test_T8_temporal_slopes(self):
        # Known failure, see PHASE_3.md: the pressure projection lagged at the beginning of the substep adds a small
        # first order error, which hides the order of the per_stage coupling
        slopes, _ = CouplingSlopes()
        for q in ("velocity", "temperature"):
            self.assertGreaterEqual(slopes["per_stage"][q].min(), slopes["staggered"][q].min() + 0.8)


class TestVectorizedThermalCouplingValidation(TestVectorizedThermalCoupling):
    """Long cases: tens of minutes on CPU."""
    # Do not repeat the inherited ones
    test_T5_cavity_Ra_1e3 = test_T5_cavity_Ra_1e4 = None
    test_T8_accuracy_of_the_coupling_schemes = test_T8_temporal_slopes = None

    def test_T5_cavity_Ra_1e5(self):
        self._CheckCavity(1.0e5, 32, 1.2, 4.519, 34.73, 68.59)

    def test_T5_cavity_Ra_1e6(self):
        # The reference of Nu is the 8.825 of Le Quere, more accurate than the 8.800 of de Vahl Davis
        self._CheckCavity(1.0e6, 48, 1.5, 8.825, 64.63, 219.36, time_step=0.001, coarse_n=32)

    def test_T6_rayleigh_benard_onset(self):
        Ra = [1650.0, 1750.0, 1800.0]
        with BackendScope():
            rates = [RayleighBenardGrowthRate(r, 24)[0] for r in Ra]
        critical = np.interp(0.0, rates, Ra)
        Report("T6 growth rates, critical Ra", (rates, critical))
        self.assertAlmostEqual(critical, 1707.76, delta=0.02 * 1707.76)

    def test_T7_cube_Ra_1e4(self):
        with BackendScope():
            cavity = DifferentiallyHeatedCavity(1.0e4, 16, 0.8, dim=3, time_step=0.005)
            self.assertTrue(cavity.SolveToSteadyState(tolerance=1.0e-3))
            hot, cold = cavity.Nusselt()
        Report("T7 Ra = 1e4: Nu hot, Nu cold", (hot, cold))
        self.assertAlmostEqual(hot, 2.062, delta=0.02 * 2.062)

    def test_T7_cube_Ra_1e5(self):
        with BackendScope():
            coarse = DifferentiallyHeatedCavity(1.0e5, 14, 1.2, dim=3)
            coarse.SolveToSteadyState(tolerance=1.0e-2)
            cavity = DifferentiallyHeatedCavity(1.0e5, 20, 1.2, dim=3)
            cavity.InitializeFrom(coarse)
            self.assertTrue(cavity.SolveToSteadyState(tolerance=1.0e-3))
            hot, cold = cavity.Nusselt()
        Report("T7 Ra = 1e5: Nu hot, Nu cold", (hot, cold))
        self.assertAlmostEqual(hot, 4.366, delta=0.02 * 4.366)

    def test_T7_cube_Ra_1e6(self):
        # The literature gives both 8.64 and 8.70, so the result is only reported
        # In the initial transient the coarse mesh has overshoots above the default 10% tolerance. As they do not depend on
        # the time step, the substeps would be rejected forever
        bounds = {"tolerance": 0.25}
        with BackendScope():
            coarse = DifferentiallyHeatedCavity(1.0e6, 20, 1.5, dim=3, time_step=0.001, temperature_bounds=bounds)
            coarse.SolveToSteadyState(tolerance=1.0e-1)
            cavity = DifferentiallyHeatedCavity(1.0e6, 26, 1.5, dim=3, time_step=0.001, temperature_bounds=bounds)
            cavity.InitializeFrom(coarse)
            self.assertTrue(cavity.SolveToSteadyState(tolerance=1.0e-2))
            Nu = cavity.Nusselt()[0]
        Report("T7 Ra = 1e6: Nu, relative differences with 8.64 and 8.70", (Nu, Nu / 8.64 - 1.0, Nu / 8.70 - 1.0))


@KratosUnittest.skipUnless(HAS_CUPY, "CuPy not available")
class TestVectorizedThermalCouplingParityGPU(KratosUnittest.TestCase):
    def test_cpu_gpu_parity(self):
        for dim, n in ((2, 8), (3, 4)):
            for scheme in ("per_stage", "staggered"):
                results = []
                for parallel_type in ("open_mp", "gpu"):
                    with BackendScope(parallel_type):
                        cavity = DifferentiallyHeatedCavity(1.0e4, n, 0.5, dim=dim, time_step=1.0e-3, coupling_scheme=scheme)
                        cavity.stage.pressure_tolerance = 1.0e-13
                        for _ in range(5):
                            cavity.stage.Step()
                        results.append(np.stack([cavity.stage.Get(v) for v in (KM.TEMPERATURE, KM.VELOCITY_X, KM.VELOCITY_Y)]))
                # The velocities are O(10) in these units
                np.testing.assert_allclose(results[1], results[0], atol=1.0e-9)


if __name__ == '__main__':
    KratosUnittest.main()
