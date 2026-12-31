import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as KratosUtilities
import KratosMultiphysics.FluidDynamicsApplication.cfd_utils as cfd_utils
from KratosMultiphysics.FluidDynamicsApplication.vectorized_cfd_stage import VectorizedCFDStage
from KratosMultiphysics.FluidDynamicsApplication.vectorized_material_laws import TemperatureLaw

from vectorized_thermal_test_utilities import (
    HAS_CUPY, BackendScope, SimplicialMesh, MeshCFDStage, CreateThermalSolver, AdvanceThermal, Report)
from test_vectorized_thermal_coupling import DifferentiallyHeatedCavity

SSPRK3 = VectorizedCFDStage.GetButcherTableau("SSPRK3")


def FixWalls(stage, x_velocity=0.0, y_velocity=0.0):
    mesh = stage.mesh
    walls = np.unique(np.concatenate([mesh.BoundaryNodes(a, s) for a in (0, 1) for s in (0, 1)]))
    for variable, value in ((KM.VELOCITY_X, x_velocity), (KM.VELOCITY_Y, y_velocity)):
        stage.Set(variable, np.broadcast_to(value, mesh.n_nodes)[walls], walls, fix=True)
    stage.Set(KM.PRESSURE, 0.0, [0], fix=True)


class TestVectorizedThermalProperties(KratosUnittest.TestCase):
    def setUp(self):
        self._scope = BackendScope()
        self._scope.__enter__()

    def tearDown(self):
        self._scope.__exit__(None, None, None)

    def test_temperature_laws(self):
        T = np.array([273.0, 300.0, 600.0])
        Law = lambda settings: TemperatureLaw(KM.Parameters(settings), 1.68e-5)
        np.testing.assert_allclose(Law('{}').Compute(T), 1.68e-5)
        np.testing.assert_allclose(Law('{"law": "linear", "slope": 0.01, "reference_temperature": 300.0}').Compute(T), 1.68e-5 * (1.0 + 0.01 * (T - 300.0)))
        np.testing.assert_allclose(Law('{"law": "sutherland"}').Compute(T), 1.68e-5 * (T / 273.0)**1.5 * 383.5 / (T + 110.5))
        with self.assertRaises(ValueError):
            Law('{"law": "quadratic"}')

    def test_linear_conductivity(self):
        # Slab between T = 0 and T = 1 with k = 1 + 2T: T + T^2 = 2x
        mesh = SimplicialMesh((20, 2), (1.0, 0.1))
        solver = CreateThermalSolver(mesh, settings='{"conductivity_law": {"law": "linear", "slope": 2.0, "reference_temperature": 0.0}}')
        x = mesh.X[:, 0]
        solver.SetTemperature(x)
        fixed = np.concatenate([mesh.BoundaryNodes(0, 0), mesh.BoundaryNodes(0, 1)])
        solver.SetDirichlet(fixed, x[fixed], x[fixed])
        dt = solver.ComputeDiffusiveDeltaTime()
        T = AdvanceThermal(solver, None, dt, int(1.0 / dt), SSPRK3)
        np.testing.assert_allclose(T, 0.5 * (np.sqrt(1.0 + 8.0 * x) - 1.0), atol=1.0e-3)
        heat = solver.ComputeReactions(None, dt)[mesh.BoundaryNodes(0, 1)].sum() / 0.1
        self.assertAlmostEqual(heat, 2.0, delta=1.0e-3)

    def test_linear_specific_heat(self):
        # Uniform heating with cp = 1 + T: T + T^2/2 = Q·t
        for fct in ("false", "true"):
            mesh = SimplicialMesh((3, 3), (1.0, 1.0))
            solver = CreateThermalSolver(mesh, settings=
                '{"fct": %s, "specific_heat_law": {"law": "linear", "slope": 1.0, "reference_temperature": 0.0}}' % fct)
            solver.SetSource(np.full(mesh.n_nodes, 1.0))
            T = AdvanceThermal(solver, None, 0.01, 100, SSPRK3)
            np.testing.assert_allclose(T, np.sqrt(3.0) - 1.0, atol=1.0e-6)

    def test_couette_flow_with_variable_viscosity(self):
        # T = y and mu = 1 + 4T: u = ln(1 + 4y)/ln(5). The Laplacian form of the viscous term would also give it
        errors = []
        for n in (12, 24):
            mesh = SimplicialMesh((n, n), (1.0, 1.0))
            y = mesh.X[:, 1]
            u = np.log(1.0 + 4.0 * y) / np.log(5.0)
            stage = MeshCFDStage(mesh, {
                "time_scheme": "SSPRK3", "time_stepping": {"time_step": 0.05, "max_fourier_number": 0.2},
                "viscosity_settings": {"temperature_law": {"law": "linear", "slope": 4.0, "reference_temperature": 0.0}},
                "thermal_settings": {"enabled": True}})
            stage.Initialize()
            stage.Set(KM.VELOCITY_X, u)
            stage.Set(KM.TEMPERATURE, y)
            FixWalls(stage, x_velocity=u)
            for side in (0, 1):
                stage.Set(KM.TEMPERATURE, side, mesh.BoundaryNodes(1, side), fix=True)
            for _ in range(3):
                stage.Step()
            errors.append(np.abs(stage.Get(KM.VELOCITY_X) - u).max())
        Report("Couette flow with variable viscosity, errors", errors)
        self.assertLess(errors[1], 1.0e-3)
        self.assertGreater(np.log2(errors[0] / errors[1]), 1.7)

    def test_viscous_stress_of_a_rigid_rotation(self):
        # The symmetric form does not produce stresses, whatever the viscosity
        mesh = SimplicialMesh((3, 3), (1.0, 1.0))
        utils = CreateThermalSolver(mesh).cfd_utils
        v = np.stack([-mesh.X[:, 1], mesh.X[:, 0]], axis=1)[mesh.conn]
        mu = np.random.RandomState(3).rand(len(mesh.conn))
        np.testing.assert_allclose(utils.ComputeViscousStress(mesh.DN, utils.ComputeElementalGradient(mesh.DN, v), mu), 0.0, atol=1e-13)

    def test_composite_wall(self):
        # Three layers in series between T = 1 and T = 0
        mesh = SimplicialMesh((12, 2), (1.0, 0.1))
        centre = mesh.X[mesh.conn][:, :, 0].mean(axis=1)
        layer = np.digitize(centre, [0.25, 0.75])
        k, rho, cp = np.array([1.0, 0.2, 5.0]), np.array([1.0, 2.0, 0.5]), np.array([1.0, 0.5, 4.0])
        solver = CreateThermalSolver(mesh, rho=rho[layer], cp=cp[layer], k=k[layer])
        x = mesh.X[:, 0]
        solver.SetTemperature(1.0 - x)
        fixed = np.concatenate([mesh.BoundaryNodes(0, 0), mesh.BoundaryNodes(0, 1)])
        solver.SetDirichlet(fixed, 1.0 - x[fixed], 1.0 - x[fixed])
        dt = solver.ComputeDiffusiveDeltaTime()
        T = AdvanceThermal(solver, None, dt, int(20.0 / dt), SSPRK3)
        q = 1.0 / (0.25 / 1.0 + 0.5 / 0.2 + 0.25 / 5.0)
        exact = np.interp(x, [0.0, 0.25, 0.75, 1.0], [1.0, 1.0 - 0.25 * q, 0.05 * q, 0.0])
        error = np.abs(T - exact).max()
        heat = solver.ComputeReactions(None, dt)[mesh.BoundaryNodes(0, 0)].sum() / 0.1
        Report("Composite wall: temperature error, heat flux error", (error, heat / q - 1.0))
        self.assertLess(error, 0.005)
        self.assertAlmostEqual(heat, q, delta=0.005 * q)


class CavityWithSolid(DifferentiallyHeatedCavity):
    """Differentially heated cavity with a solid in the elements selected by is_solid(centres)."""

    def __init__(self, is_solid, conductivity, *args, **kwargs):
        initialize = MeshCFDStage._PrepareModelPart
        def _PrepareModelPart(stage):
            initialize(stage)
            centres = stage.mesh.X[stage.mesh.conn].mean(axis=1)
            stage.model_part.CreateSubModelPart("Solid").AddGeometries([int(e) + 1 for e in np.where(is_solid(centres))[0]])
        MeshCFDStage._PrepareModelPart = _PrepareModelPart
        try:
            super().__init__(*args, solid_regions=[{"model_part_name": "Fluid.Solid", "conductivity": conductivity}], **kwargs)
        finally:
            MeshCFDStage._PrepareModelPart = initialize


class TestVectorizedConjugateHeatTransfer(KratosUnittest.TestCase):
    def test_fluid_and_solid_layers_at_rest(self):
        # Without gravity: conduction through a fluid layer and a wall in series
        with BackendScope():
            cavity = CavityWithSolid(lambda c: c[:, 0] > 0.5, 4.0, 0.0, 8, 0.01, time_step=0.05)
            for _ in range(20):
                cavity.stage.Step()
            hot, cold = cavity.Nusselt()
            self.assertAlmostEqual(hot, 1.0 / (0.5 + 0.125), delta=0.005 * 1.6)
            self.assertAlmostEqual(cold, hot, delta=1.0e-3)
            self.assertEqual(np.abs(cavity.stage.Get(KM.VELOCITY_Y)).max(), 0.0)

    def test_cavity_with_wall_example(self):
        # Air-like fluid (Sutherland viscosity and conductivity) next to a conducting wall
        with BackendScope():
            cfd_utils.reset() # The stage configures the backend by itself
            with KratosUnittest.WorkFolderScope("vectorized_thermal_test", __file__):
                with open("cavity_with_wall_parameters.json", 'r') as f:
                    parameters = KM.Parameters(f.read())
                model = KM.Model()
                VectorizedCFDStage(model, parameters).Run()
                KratosUtilities.DeleteFileIfExisting("cavity_with_wall_10x8.time")
        heat = [sum(node.GetSolutionStepValue(KM.REACTION_FLUX) for node in model[f"FluidModelPart.{side}"].Nodes) for side in ("Left", "Right")]
        self.assertAlmostEqual(heat[0], -heat[1], delta=1.0e-3 * heat[0])
        # Conduction only gives 100/(1/k + 0.25/4), with k close to 1: convection must increase it slightly
        self.assertGreater(heat[0], 1.02 * 100.0 / (1.0 + 0.25 / 4.0))
        for node in model["FluidModelPart.Solid"].Nodes:
            self.assertEqual(node.GetSolutionStepValue(KM.VELOCITY_Y), 0.0)

    def test_subcycling(self):
        # A very conductive solid: the fluid keeps its time step and the steady state does not change
        solutions, n_substeps = [], []
        with BackendScope():
            for subcycling in (False, True):
                cavity = CavityWithSolid(lambda c: c[:, 0] > 0.75, 20.0, 1.0e3, 8, 0.01, time_step=0.05,
                                         coupling_scheme="staggered", thermal_subcycling=subcycling)
                commits, commit = [], cavity.stage.thermal.Commit
                def Commit():
                    commit()
                    commits.append(1)
                cavity.stage.thermal.Commit = Commit
                for _ in range(16):
                    cavity.stage.Step()
                solutions.append(cavity.stage.Get(KM.TEMPERATURE))
                n_substeps.append(len(commits))
        Report("Fluid substeps without and with thermal subcycling", n_substeps)
        self.assertLess(3 * n_substeps[1], n_substeps[0])
        np.testing.assert_allclose(solutions[1], solutions[0], atol=2.0e-3)

    def test_subcycling_requires_staggered_scheme(self):
        with BackendScope():
            with self.assertRaises(ValueError):
                DifferentiallyHeatedCavity(1.0e3, 4, 0.5, thermal_subcycling=True)


def GradingWithBody(x):
    """Refine both the walls and the surface of the body at 0.25 and 0.75. n must be a multiple of 4."""
    layer = lambda s: 0.125 * (1.0 + np.tanh(1.2 * (2.0 * s - 1.0)) / np.tanh(1.2)) # maps [0, 1] into [0, 0.25]
    return np.where(x < 0.25, layer(4.0 * x), np.where(x > 0.75, 1.0 - layer(4.0 * (1.0 - x)), x))


class TestVectorizedConjugateHeatTransferValidation(KratosUnittest.TestCase):
    def test_cavity_with_conducting_body(self):
        # House, Beckermann and Smith (1990), Ra = 1e5, body of size L/2. The reference values are those of the
        # specification of this test: the paper was not available to check them
        with BackendScope():
            for conductivity, Nu in ((0.2, 4.6257), (1.0, 4.5061), (5.0, 4.3221)):
                cavity = CavityWithSolid(lambda c: np.abs(c - 0.5).max(axis=1) < 0.25, conductivity, 1.0e5, 32, GradingWithBody)
                self.assertTrue(cavity.SolveToSteadyState())
                hot, cold = cavity.Nusselt()
                Report(f"Conducting body, k ratio {conductivity}: Nu hot, Nu cold", (hot, cold))
                self.assertAlmostEqual(hot, Nu, delta=0.02 * Nu)


@KratosUnittest.skipUnless(HAS_CUPY, "CuPy not available")
class TestVectorizedThermalPropertiesParityGPU(KratosUnittest.TestCase):
    def test_cpu_gpu_parity(self):
        results = []
        for parallel_type in ("open_mp", "gpu"):
            with BackendScope(parallel_type):
                cavity = CavityWithSolid(lambda c: c[:, 0] > 0.5, 3.0, 1.0e4, 8, 0.01, time_step=1.0e-3,
                    conductivity_law={"law": "linear", "slope": 0.2, "reference_temperature": 0.0},
                    specific_heat_law={"law": "linear", "slope": 0.1, "reference_temperature": 0.0})
                cavity.stage.pressure_tolerance = 1.0e-13
                for _ in range(5):
                    cavity.stage.Step()
                results.append(np.stack([cavity.stage.Get(v) for v in (KM.TEMPERATURE, KM.VELOCITY_X, KM.VELOCITY_Y)]))
        np.testing.assert_allclose(results[1], results[0], atol=1.0e-9)


if __name__ == '__main__':
    KratosUnittest.main()
