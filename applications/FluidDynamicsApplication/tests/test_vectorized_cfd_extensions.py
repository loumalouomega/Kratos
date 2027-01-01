import json

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as KratosUtilities
import KratosMultiphysics.FluidDynamicsApplication.cfd_utils as cfd_utils
from KratosMultiphysics.FluidDynamicsApplication.vectorized_material_laws import ElementalViscosity

from KratosMultiphysics.FluidDynamicsApplication.vectorized_cfd_stage import VectorizedCFDStage
from KratosMultiphysics.FluidDynamicsApplication.vectorized_scalar_transport import VectorizedScalarTransport

from vectorized_thermal_test_utilities import (
    HAS_CUPY, BackendScope, SimplicialMesh, MeshCFDStage, CreateThermalSolver, AdvanceThermal, Report)


def FixVelocity(stage, values, nodes, components=(0, 1)):
    variables = (KM.VELOCITY_X, KM.VELOCITY_Y, KM.VELOCITY_Z)
    for d in components:
        stage.Set(variables[d], np.broadcast_to(values[d], stage.mesh.n_nodes)[nodes], nodes, fix=True)


def Walls(mesh):
    return np.unique(np.concatenate([mesh.BoundaryNodes(a, s) for a in range(mesh.dim) for s in (0, 1)]))


def CreateFlow(mesh, velocity, solver_settings, body_force=0.0, time_step=0.05, mu=1.0, **kwargs):
    """Flow with the given velocity as initial and boundary condition, and a uniform body force along x."""
    stage = MeshCFDStage(mesh, {
        "time_scheme": "SSPRK3", "time_stepping": {"time_step": time_step, "max_fourier_number": 0.2}, **solver_settings}, mu=mu, **kwargs)
    stage.Initialize()
    for d, variable in enumerate((KM.VELOCITY_X, KM.VELOCITY_Y, KM.VELOCITY_Z)[:mesh.dim]):
        stage.Set(variable, velocity[d])
    stage.Set(KM.BODY_FORCE_X, body_force)
    FixVelocity(stage, velocity, Walls(mesh), range(mesh.dim))
    stage.Set(KM.PRESSURE, 0.0, [0], fix=True)
    return stage


class TestVectorizedTurbulenceModels(KratosUnittest.TestCase):
    def _TurbulentViscosity(self, model, gradient, dtype=np.float64):
        """nu_t/delta^2 for a given gradient."""
        gradient = np.array([gradient], dtype=dtype)
        dim = gradient.shape[1]
        viscosity = ElementalViscosity(KM.Parameters('{"turbulence_model": "%s"}' % model),
                                       np.zeros((1, dim + 1, dim), dtype=dtype), np.ones(1, dtype=dtype), 1.0, 1.0)
        return viscosity.ComputeTurbulentViscosity(gradient)[0]

    def test_analytic_gradients(self):
        with BackendScope():
            shear = [[0.0, 3.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
            rotation = [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
            stretching = np.diag([2.0, -1.0, -1.0])
            for model in ("smagorinsky", "wale", "vreman"):
                self.assertEqual(self._TurbulentViscosity(model, np.zeros((3, 3))), 0.0)
            # Pure shear: only Smagorinsky produces viscosity next to a laminar wall
            self.assertAlmostEqual(self._TurbulentViscosity("smagorinsky", shear), 0.17**2 * 3.0)
            self.assertAlmostEqual(self._TurbulentViscosity("wale", shear), 0.0)
            self.assertAlmostEqual(self._TurbulentViscosity("vreman", shear), 0.0)
            self.assertAlmostEqual(self._TurbulentViscosity("smagorinsky", rotation), 0.0)
            # Axisymmetric strain: S:S = 6, Sd:Sd = 18 - 36/3 = 6 and B = 4 + 4 + 1 = 9
            self.assertAlmostEqual(self._TurbulentViscosity("smagorinsky", stretching), 0.17**2 * np.sqrt(12.0))
            self.assertAlmostEqual(self._TurbulentViscosity("wale", stretching), 0.325**2 * 6.0**1.5 / (6.0**2.5 + 6.0**1.25))
            self.assertAlmostEqual(self._TurbulentViscosity("vreman", stretching), 2.5 * 0.17**2 * np.sqrt(9.0 / 6.0))

    def test_float32_range(self):
        # The powers of WALE would underflow or overflow without the normalization
        gradient = np.random.RandomState(1).rand(3, 3)
        with BackendScope(precision="float32"):
            for model in ("smagorinsky", "wale", "vreman"):
                reference = self._TurbulentViscosity(model, gradient)
                for scale in (1.0e-12, 1.0e12):
                    value = self._TurbulentViscosity(model, scale * gradient, np.float32)
                    self.assertAlmostEqual(value / (scale * reference), 1.0, places=5)

    def test_uniform_flow(self):
        mesh = SimplicialMesh((4, 4), (1.0, 1.0))
        for model in ("smagorinsky", "wale", "vreman"):
            with BackendScope():
                stage = CreateFlow(mesh, (1.0, 0.5), {"viscosity_settings": {"turbulence_model": model}})
                stage.Step()
                self.assertLess(np.abs(stage.viscosity.nu_t).max(), 1.0e-10)
                np.testing.assert_allclose(stage.Get(KM.VELOCITY_X), 1.0, atol=1.0e-10)

    def test_turbulent_conductivity(self):
        # Extensional flow u = (x, -y): |S| = 2, so nu_t is uniform with a uniform filter width
        mesh = SimplicialMesh((4, 4), (1.0, 1.0))
        with BackendScope():
            stage = CreateFlow(mesh, (mesh.X[:, 0], -mesh.X[:, 1]), {
                "viscosity_settings": {"turbulence_model": "smagorinsky"}, "thermal_settings": {"enabled": True, "turbulent_prandtl_number": 0.5}},
                time_step=1.0e-4)
            stage.Step()
            nu_t = 0.17**2 * mesh.vol[0] * 2.0
            np.testing.assert_allclose(stage.mu_el, 1.0 + nu_t, rtol=1.0e-3)
            np.testing.assert_allclose(stage.thermal.solver.k, 1.0 + 2.0 * nu_t, rtol=1.0e-3)

    def test_taylor_green_dissipation(self):
        # Decay of the Taylor-Green vortex with a very low viscosity: the models must dissipate energy
        mesh = SimplicialMesh((8, 8, 8), (np.pi, np.pi, np.pi))
        x, y, z = mesh.X.T
        energy = {}
        for model in ("reference", "smagorinsky", "wale", "vreman"):
            settings = {} if model == "reference" else {"turbulence_model": model}
            with BackendScope():
                stage = MeshCFDStage(mesh, {"time_scheme": "SSPRK3", "viscosity_settings": settings}, mu=1.0e-4, time_step=0.1)
                stage.Initialize()
                velocity = (np.sin(x) * np.cos(y) * np.cos(z), -np.cos(x) * np.sin(y) * np.cos(z), np.zeros_like(x))
                for d, variable in enumerate((KM.VELOCITY_X, KM.VELOCITY_Y, KM.VELOCITY_Z)):
                    stage.Set(variable, velocity[d])
                    nodes = np.concatenate([mesh.BoundaryNodes(d, 0), mesh.BoundaryNodes(d, 1)]) # Symmetry planes
                    stage.Set(variable, 0.0, nodes, fix=True)
                stage.Set(KM.PRESSURE, 0.0, [0], fix=True)
                for _ in range(10):
                    stage.Step()
                v = np.stack([stage.Get(variable) for variable in (KM.VELOCITY_X, KM.VELOCITY_Y, KM.VELOCITY_Z)], axis=1)
                energy[model] = float(stage.M @ (v**2).sum(axis=1))
        Report("Taylor-Green energy at t = 1", energy)
        for model in ("smagorinsky", "wale", "vreman"):
            self.assertLess(energy[model], energy["reference"])


class TestVectorizedNonNewtonian(KratosUnittest.TestCase):
    def _Poiseuille(self, n, velocity, force, rheology, n_steps):
        mesh = SimplicialMesh((n, n), (1.0, 1.0))
        exact = velocity(np.abs(mesh.X[:, 1] - 0.5))
        with BackendScope():
            stage = CreateFlow(mesh, (exact, 0.0), {"viscosity_settings": {"rheology": rheology}}, body_force=force)
            for _ in range(n_steps):
                stage.Step()
            return np.abs(stage.Get(KM.VELOCITY_X) - exact).max() / exact.max()

    def test_power_law_poiseuille(self):
        # u = n/(n+1)·(G/K)^(1/n)·((1/2)^(1+1/n) - |y|^(1+1/n)), shear thinning and shear thickening
        for index, force in ((0.5, 4.0), (1.5, 4.0)):
            velocity = lambda y: index / (index + 1.0) * force**(1.0 / index) * (0.5**(1.0 + 1.0 / index) - y**(1.0 + 1.0 / index))
            errors = [self._Poiseuille(n, velocity, force, {"law": "power_law", "flow_index": index, "maximum_viscosity": 10.0}, 4) for n in (8, 16)]
            Report(f"Power law Poiseuille, n = {index}: relative errors", errors)
            self.assertLess(errors[1], 0.01)
            # The solution is not smooth in the centreline, so the order is lower than 2 in these meshes
            self.assertGreater(np.log2(errors[0] / errors[1]), 1.3)

    def test_bingham_poiseuille(self):
        # Plug of half width tau_y/G = 0.2
        G, tau_y = 10.0, 2.0
        def velocity(y):
            y = np.maximum(y, tau_y / G)
            return 0.5 * G * (0.25 - y**2) - tau_y * (0.5 - y)
        error = self._Poiseuille(12, velocity, G, {"law": "bingham", "yield_stress": tau_y, "regularization_time": 100.0, "maximum_viscosity": 50.0}, 4)
        Report("Bingham Poiseuille: relative error", error)
        self.assertLess(error, 0.02)

    def test_bingham_couette(self):
        # Annulus 1 < r < 2 with the inner wall moving. The outer part is below the yield stress, so its viscosity is the
        # maximum one. The diffusive limit of SSPRK3 for (∇w,mu(∇u+∇u^T)) is half of the one of the Laplacian form: if it
        # is exceeded there is a spurious radial velocity (7e-3), which reduces the viscosity of the outer part
        n_r, n_theta, maximum_viscosity = 6, 30, 20.0
        mesh = SimplicialMesh((n_r, n_theta), (1.0, 1.0))
        r, theta = 1.0 + mesh.X[:, 0], 2.0 * np.pi * mesh.X[:, 1]
        # Join both ends of the strip
        unique = mesh.X[:, 1] < 1.0 - 1.0e-9
        ids = np.cumsum(unique) - 1
        for i in np.where(~unique)[0]:
            ids[i] = ids[np.where((mesh.X[:, 1] < 1.0e-9) & (np.abs(mesh.X[:, 0] - mesh.X[i, 0]) < 1.0e-9))[0][0]]
        mesh.X[:, 0], mesh.X[:, 1] = r * np.cos(theta), r * np.sin(theta)
        mesh.X, mesh.conn, mesh.n_nodes, r = mesh.X[unique], ids[mesh.conn], np.count_nonzero(unique), r[unique]

        v_theta = 2.0 / r - 1.0
        velocity = (-mesh.X[:, 1] * v_theta / r, mesh.X[:, 0] * v_theta / r)
        with BackendScope():
            stage = MeshCFDStage(mesh, {
                "time_scheme": "SSPRK3", "time_stepping": {"time_step": 0.02, "max_fourier_number": 0.2},
                "viscosity_settings": {"rheology": {"law": "bingham", "yield_stress": 4.555, "maximum_viscosity": maximum_viscosity}}}, mu=1.0)
            stage.Initialize()
            for variable, values in zip((KM.VELOCITY_X, KM.VELOCITY_Y), velocity):
                stage.Set(variable, values)
            FixVelocity(stage, velocity, np.where((r < 1.0 + 1.0e-9) | (r > 2.0 - 1.0e-9))[0])
            stage.Set(KM.PRESSURE, 0.0, [0], fix=True)
            for _ in range(5):
                stage.Step()
            v_r = (mesh.X[:, 0] * stage.Get(KM.VELOCITY_X) + mesh.X[:, 1] * stage.Get(KM.VELOCITY_Y)) / r
            outer = np.linalg.norm(mesh.X[mesh.conn].mean(axis=1)[:, :2], axis=1) > 1.6
            viscosity = cfd_utils.asnumpy(stage.mu_el)[outer].min()
            Report("Bingham Couette: radial velocity and minimum viscosity of the plug", [np.abs(v_r).max(), viscosity])
            self.assertLess(np.abs(v_r).max(), 1.0e-3)
            self.assertAlmostEqual(viscosity, maximum_viscosity)

    def test_rejection_reduces_the_fourier_number(self):
        # A rejected substep must be repeated with a lower time step also if the viscosity is what limits it
        mesh = SimplicialMesh((8, 8), (1.0, 1.0))
        with BackendScope():
            stage = CreateFlow(mesh, (0.0, 0.0), {"viscosity_settings": {"rheology": {"law": "bingham", "yield_stress": 1.0, "maximum_viscosity": 5.0}}})
            stage.Step()
            stage.is_startup = False
            rho_conv = np.zeros(len(mesh.conn))
            _, dt = stage._ComputeDeltaTime(rho_conv)
            self.assertAlmostEqual(dt / stage.dt_fourier, 1.0)
            stage.cfl *= 0.7
            _, reduced_dt = stage._ComputeDeltaTime(rho_conv)
            self.assertAlmostEqual(reduced_dt / dt, 0.7)

    def test_maximum_viscosity_is_required(self):
        with BackendScope():
            with self.assertRaises(ValueError):
                ElementalViscosity(KM.Parameters('{"rheology": {"law": "power_law"}}'), np.zeros((1, 3, 2)), np.ones(1), 1.0, 1.0)


class TestVectorizedPorousMedia(KratosUnittest.TestCase):
    def test_brinkman_channel(self):
        # u = G·K/mu·(1 - cosh(y/sqrt(K))/cosh(1/(2·sqrt(K))))
        G, K, errors = 50.0, 0.01, []
        for n in (20, 40): # The width of the boundary layer is 0.1
            mesh = SimplicialMesh((n, n), (1.0, 1.0))
            exact = G * K * (1.0 - np.cosh((mesh.X[:, 1] - 0.5) / np.sqrt(K)) / np.cosh(0.5 / np.sqrt(K)))
            with BackendScope():
                stage = CreateFlow(mesh, (exact, 0.0), {"porous_regions": [{"model_part_name": "Fluid", "permeability": K}]}, body_force=G)
                for _ in range(6):
                    stage.Step()
                errors.append(np.abs(stage.Get(KM.VELOCITY_X) - exact).max() / exact.max())
        Report("Brinkman channel: relative errors", errors)
        self.assertLess(errors[1], 0.005)
        self.assertGreater(np.log2(errors[0] / errors[1]), 1.7)

    def _PressureDrop(self, permeability, C_F, time_step, n_steps):
        """Uniform flow U = 2 through a channel with slip walls and porous medium in its second half."""
        mesh = SimplicialMesh((16, 4), (2.0, 0.5))
        porous = np.where(mesh.X[mesh.conn].mean(axis=1)[:, 0] > 1.0)[0]
        with BackendScope():
            stage = MeshCFDStage(mesh, {
                "time_scheme": "SSPRK3", "linear_solver_settings": {"tolerance": 1.0e-10, "warm_start": True},
                "porous_regions": [{"model_part_name": "Fluid.Porous", "permeability": permeability, "forchheimer_coefficient": C_F}]},
                rho=1.5, mu=0.1, time_step=time_step, regions={"Porous": porous})
            stage.Initialize()
            stage.Set(KM.VELOCITY_X, 2.0)
            FixVelocity(stage, (2.0, 0.0), mesh.BoundaryNodes(0, 0))
            FixVelocity(stage, (0.0, 0.0), np.concatenate([mesh.BoundaryNodes(1, 0), mesh.BoundaryNodes(1, 1)]), components=(1,))
            stage.Set(KM.PRESSURE, 0.0, mesh.BoundaryNodes(0, 1), fix=True)
            for _ in range(n_steps):
                stage.Step()
            pressure = stage.Get(KM.PRESSURE)[mesh.BoundaryNodes(0, 0)]
            return pressure.mean(), np.abs(stage.Get(KM.VELOCITY_X) - 2.0).max()

    def test_forchheimer_pressure_drop(self):
        K, C_F, U = 0.02, 0.5, 2.0
        exact = 0.1 / K * U + 1.5 * C_F / np.sqrt(K) * U**2
        pressure, velocity_error = self._PressureDrop(K, C_F, 0.02, 100)
        Report("Forchheimer: pressure drop, exact value, velocity error", (pressure, exact, velocity_error))
        self.assertAlmostEqual(pressure, exact, delta=0.01 * exact)
        self.assertLess(velocity_error, 0.01 * U)

    def test_drag_does_not_limit_the_time_step(self):
        # dt·sigma/rho = 667: an explicit drag would be unstable
        K = 1.0e-6
        pressure, velocity_error = self._PressureDrop(K, 0.0, 0.01, 100)
        Report("Low permeability: relative error of the pressure drop, velocity error", (pressure / (0.1 / K * 2.0) - 1.0, velocity_error))
        self.assertAlmostEqual(pressure * K / 0.2, 1.0, delta=0.01)
        self.assertLess(velocity_error, 0.02)


class TestVectorizedDynamicSubscales(KratosUnittest.TestCase):
    def _Cavity(self, dynamic, n_steps):
        """Lid-driven cavity with Re = 100."""
        mesh = SimplicialMesh((12, 12), (1.0, 1.0))
        lid = (mesh.X[:, 1] == 1.0).astype(float)
        stage = CreateFlow(mesh, (lid, 0.0), {"dynamic_subscales": dynamic, "porous_regions": [{"model_part_name": "Fluid", "permeability": 1.0e30}]},
                           mu=0.01, time_step=0.1)
        for _ in range(n_steps):
            stage.Step()
        return stage

    def test_steady_state(self):
        # In a steady state the dynamic subscales are the quasi-static ones. During the transient they are different
        for n_steps, compare in ((5, self.assertGreater), (400, self.assertLess)):
            with BackendScope():
                velocities = [self._Cavity(dynamic, n_steps).Get(KM.VELOCITY_X) for dynamic in (False, True)]
            difference = np.abs(velocities[1] - velocities[0]).max()
            Report(f"Dynamic subscales: difference with the quasi-static ones after {n_steps} steps", difference)
            compare(difference, 1.0e-5)

    def test_quasi_static_limit(self):
        with BackendScope():
            stage = self._Cavity(True, 3)
            convective, projection = np.random.RandomState(2).rand(2, *stage.DN.shape)
            stage.substep_dt = 1.0e20
            stage._ComputeSubscale(convective, projection)
            np.testing.assert_allclose(stage.subscale_new, -stage.tau_1[:, None, None] * (convective - projection), rtol=1.0e-12)


class TestVectorizedScalarTransport(KratosUnittest.TestCase):
    def _CheckBatch(self, fct, scheme, dim):
        """Each scalar of the batch must be the temperature computed by the thermal solver with rho·cp = 1 and k = D."""
        mesh = SimplicialMesh((6,) * dim, (1.0,) * dim)
        random = np.random.RandomState(5)
        x, u = mesh.X, np.zeros((mesh.n_nodes, dim))
        u[:, 0], u[:, 1] = 1.0 + x[:, 1], 0.5 * x[:, 0]**2 # It is not divergence-free in the discrete problem
        nu_t = 0.01 * random.rand(len(mesh.conn))
        diffusivities = (0.0, 0.05, 0.3)
        c_0 = random.rand(mesh.n_nodes, 3)
        inlets = [mesh.BoundaryNodes(0, 0), mesh.BoundaryNodes(1, 0), np.zeros(0, dtype=int)]
        is_fixed = np.zeros((mesh.n_nodes, 3), dtype=bool)
        for s, nodes in enumerate(inlets):
            is_fixed[nodes, s] = True
        dt, tableau = 1.0e-3, VectorizedCFDStage.GetButcherTableau(scheme)
        scalars = [{"diffusivity": D, "reference_value": 0.1 * s} for s, D in enumerate(diffusivities)]

        with BackendScope() as xp:
            transport = VectorizedScalarTransport(KM.Parameters(json.dumps({"fct": fct, "conservative_form": True, "turbulent_schmidt_number": 0.7, "scalars": scalars})),
                                                  mesh.DN, mesh.vol, mesh.conn, mesh.h, mesh.n_nodes)
            transport.nu_t = nu_t
            transport.SetScalars(c_0)
            transport.SetDirichlet(is_fixed, c_0, c_0 + 0.5)
            u_el = u[mesh.conn]
            max_dt = transport.ComputeMaximumDeltaTime(u_el)
            for step in range(5):
                transport.BeginSubstep(u_el, dt, step / 5, (step + 1) / 5, tableau)
                for i in range(len(tableau[1])):
                    transport.ComputeStage(i)
                    transport.EvaluateStage(i, u_el)
                self.assertTrue(transport.FinalizeSubstep())
                transport.Commit()

            thermal_dt = []
            for s, D in enumerate(diffusivities):
                solver = CreateThermalSolver(mesh, k=D, settings='{"fct": %s, "reference_temperature": %g}' % (str(fct).lower(), 0.1 * s))
                solver.alpha_turbulent = nu_t / 0.7
                solver.SetTemperature(c_0[:, s])
                solver.SetDirichlet(inlets[s], c_0[inlets[s], s], c_0[inlets[s], s] + 0.5)
                thermal_dt.append(solver.ComputeDiffusiveDeltaTime(u_el))
                T = AdvanceThermal(solver, u, dt, 5, tableau)
                np.testing.assert_allclose(transport.c[:, s], T, atol=1.0e-12)
            self.assertAlmostEqual(max_dt / min(thermal_dt), 1.0)

    def test_batch_is_equivalent_to_the_thermal_solver(self):
        for dim in (2, 3):
            self._CheckBatch(True, "SSPRK3", dim)
            self._CheckBatch(False, "SSPRK3", dim)
            self._CheckBatch(False, "RK4", dim)

    def test_bounds_and_conservation_in_a_cavity(self):
        # Step stirred by a lid with Re = 1000. The lid velocity is zero in the corners, so there is no flow through the walls
        mesh = SimplicialMesh((20, 20), (1.0, 1.0))
        lid = np.where(mesh.X[:, 1] == 1.0, np.sin(np.pi * mesh.X[:, 0])**2, 0.0)
        ranges, drifts = {}, {}
        for fct, conservative in ((True, True), (True, False), (False, True)):
            with BackendScope():
                stage = CreateFlow(mesh, (lid, 0.0), {"scalar_settings": {"fct": fct, "conservative_form": conservative, "scalars": [
                    {"variable_name": "TEMPERATURE", "diffusivity": 1.0e-6}, {"variable_name": "DISTANCE", "diffusivity": 1.0e-2}]}}, mu=0.001, time_step=0.05)
                step = (mesh.X[:, 0] > 0.5).astype(float)
                stage.Set(KM.TEMPERATURE, step)
                stage.Set(KM.DISTANCE, step)
                for _ in range(40):
                    stage.Step()
                c = np.stack([stage.Get(KM.TEMPERATURE), stage.Get(KM.DISTANCE)], axis=1)
                ranges[fct, conservative] = (c.min(), c.max())
                drifts[fct, conservative] = np.abs(stage.M @ c / (stage.M @ step) - 1.0).max()
        Report("Scalars in a cavity, range for each (fct, conservative_form)", ranges)
        Report("Scalars in a cavity, relative change of the mass for each (fct, conservative_form)", drifts)
        self.assertGreaterEqual(ranges[True, False][0], -1.0e-12)
        self.assertLessEqual(ranges[True, False][1], 1.0 + 1.0e-12)
        self.assertLess(drifts[True, True], 1.0e-12)
        self.assertLess(drifts[False, True], 1.0e-12)
        self.assertLess(ranges[False, True][0], -0.01) # OSS is not bounded


class TestVectorizedExtensionsStage(KratosUnittest.TestCase):
    def test_cavity_with_extensions_example(self):
        # All the extensions at the same time
        with BackendScope():
            cfd_utils.reset() # The stage configures the backend by itself
            with KratosUnittest.WorkFolderScope("vectorized_thermal_test", __file__):
                with open("cavity_with_extensions_parameters.json", 'r') as f:
                    parameters = KM.Parameters(f.read())
                model = KM.Model()
                VectorizedCFDStage(model, parameters).Run()
                KratosUtilities.DeleteFileIfExisting("unit_square_10x10.time")
        nodes = model["FluidModelPart"].Nodes
        self.assertGreater(max(abs(node.GetSolutionStepValue(KM.VELOCITY_Y)) for node in nodes), 0.1)
        for node in nodes:
            for variable in (KM.DISTANCE, KM.DENSITY):
                self.assertGreaterEqual(node.GetSolutionStepValue(variable), -1.0e-12)
                self.assertLessEqual(node.GetSolutionStepValue(variable), 1.0 + 1.0e-12)


@KratosUnittest.skipUnless(HAS_CUPY, "CuPy not available")
class TestVectorizedExtensionsParityGPU(KratosUnittest.TestCase):
    def test_cpu_gpu_parity(self):
        mesh = SimplicialMesh((6, 6, 6), (1.0, 1.0, 1.0))
        lid = (mesh.X[:, 2] == 1.0).astype(float)
        cases = [{"viscosity_settings": {"turbulence_model": model}} for model in ("smagorinsky", "wale", "vreman")]
        cases += [{"viscosity_settings": {"rheology": {"law": "power_law", "flow_index": 0.7, "maximum_viscosity": 1.0}}},
                  {"viscosity_settings": {"rheology": {"law": "bingham", "yield_stress": 0.01, "regularization_time": 10.0, "maximum_viscosity": 1.0}}},
                  {"porous_regions": [{"model_part_name": "Fluid", "permeability": 0.01, "forchheimer_coefficient": 0.5}]},
                  {"dynamic_subscales": True}]
        cases += [{"scalar_settings": {"fct": fct, "scalars": [{"variable_name": "TEMPERATURE", "diffusivity": 1.0e-3}]}} for fct in (True, False)]
        for settings in cases:
            results = []
            for parallel_type in ("open_mp", "gpu"):
                with BackendScope(parallel_type):
                    stage = CreateFlow(mesh, (lid, 0.0, 0.0), settings, mu=0.01, time_step=0.01)
                    stage.pressure_tolerance = 1.0e-13
                    if "scalar_settings" in settings:
                        stage.Set(KM.TEMPERATURE, mesh.X[:, 0])
                    for _ in range(3):
                        stage.Step()
                    results.append(np.stack([stage.Get(KM.VELOCITY_X), stage.Get(KM.VELOCITY_Z)] + ([stage.Get(KM.TEMPERATURE)] if "scalar_settings" in settings else [])))
            np.testing.assert_allclose(results[1], results[0], atol=1.0e-10)


if __name__ == '__main__':
    KratosUnittest.main()
