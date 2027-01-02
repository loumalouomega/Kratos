import os

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.GeoMechanicsApplication as Geo
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.GeoMechanicsApplication.liquefaction_ratio_process import LiquefactionRatioProcess
from KratosMultiphysics.GeoMechanicsApplication.newmark_sliding import CalculateSlidingDisplacement, EstimateYieldAcceleration, SlipSurface
from KratosMultiphysics.GeoMechanicsApplication.newmark_sliding_process import NewmarkSlidingProcess
from KratosMultiphysics.GeoMechanicsApplication.slope_limit_equilibrium import MeshSlope, SlopeLimitEquilibrium

import test_slope_limit_equilibrium
import test_solid_law_adapter
from test_solid_law_adapter import has_laws


class TestSlidingBlock(KratosUnittest.TestCase):
    def test_pulse(self):
        """Rectangular pulse of acceleration A with the duration T: D = (A - a_y) A T^2 / (2 a_y)"""
        small = 1.0e-9
        for times in ([0.0, 0.5, 0.5 + small, 3.0], [0.0, 0.13, 0.5, 0.5 + small, 0.9, 1.1, 1.7, 3.0]):
            acceleration = np.where(np.array(times) <= 0.5, 3.0, 0.0)
            result = CalculateSlidingDisplacement(times, acceleration, 1.0)
            self.assertAlmostEqual(result.displacement, 0.75, 7)
            self.assertAlmostEqual(result.maximum_velocity, 1.0, 7)
            self.assertEqual(result.velocities[-1], 0.0)
        # The record with the other sign does not slide
        self.assertEqual(CalculateSlidingDisplacement(times, -acceleration, 1.0).displacement, 0.0)
        result = CalculateSlidingDisplacement(times, -acceleration, 1.0, True)
        self.assertAlmostEqual(result.displacement, 0.75, 7)
        self.assertEqual(result.sign, -1)

    def test_exact_steps(self):
        """A record with few points is the same as with the lines between them divided in many parts"""
        generator = np.random.default_rng(3)
        for _ in range(20):
            times = np.cumsum(generator.uniform(0.05, 0.3, 30))
            acceleration = 3.0 * generator.standard_normal(30)
            limits = generator.uniform(0.3, 1.5, 30)
            fine = np.unique(np.concatenate((times, np.linspace(times[0], times[-1], 3000))))
            coarse = CalculateSlidingDisplacement(times, acceleration, limits)
            reference = CalculateSlidingDisplacement(fine, np.interp(fine, times, acceleration), np.interp(fine, times, limits))
            self.assertAlmostEqual(coarse.displacement / reference.displacement, 1.0, 9)
            np.testing.assert_allclose(coarse.velocities, np.interp(times, fine, reference.velocities), atol=1.0e-9)
            self.assertGreaterEqual(reference.maximum_velocity, reference.velocities.max() - 1.0e-12)
            self.assertAlmostEqual(coarse.maximum_velocity, reference.velocities.max(), 4)

    def test_time_step(self):
        results = []
        for step in (0.005, 0.0025, 0.0001):
            times = np.arange(0.0, 10.0, step)
            results.append(CalculateSlidingDisplacement(times, 3.0 * np.sin(2.0 * np.pi * 2.0 * times) * np.exp(-0.2 * times), 1.0).displacement)
        self.assertAlmostEqual(results[0] / results[2], 1.0, 2)
        self.assertAlmostEqual(results[1] / results[2], 1.0, 3)

    def test_errors(self):
        with self.assertRaisesRegex(ValueError, "not stable"): CalculateSlidingDisplacement([0.0, 1.0], [0.0, 1.0], 0.0)
        with self.assertRaisesRegex(ValueError, "increasing"): CalculateSlidingDisplacement([0.0, 0.0], [0.0, 1.0], 1.0)
        with self.assertRaisesRegex(ValueError, "does not change"): EstimateYieldAcceleration([1.0, 1.0], [1.0, 1.0], [0.0, 0.0])


@KratosUnittest.skipUnless(has_laws, "Missing ConstitutiveLawsApplication or LinearSolversApplication")
class TestSlipSurface(KratosUnittest.TestCase):
    gravity = 10.0

    def _create_slope(self, cohesion=15.0e3):
        """Elastic slope with its weight"""
        model, model_part, _ = test_slope_limit_equilibrium._create_mesh(4.5, 2.0, 2.0, 4.5, 0.75)
        properties = model_part.Properties[1]
        for name, value in {"DENSITY_SOLID" : 1600.0, "DENSITY_WATER" : 1000.0, "POROSITY" : 0.0, "BULK_MODULUS_SOLID" : 1.0e12, "BULK_MODULUS_FLUID" : 2.0e9, "DYNAMIC_VISCOSITY" : 1.0e-3, "BIOT_COEFFICIENT" : 1.0,
                            "PERMEABILITY_XX" : 1.0e-12, "PERMEABILITY_YY" : 1.0e-12, "PERMEABILITY_XY" : 0.0, "YOUNG_MODULUS" : 3.0e7, "POISSON_RATIO" : 0.35, "COHESION" : cohesion, "FRICTION_ANGLE" : 20.0, "SATURATED_SATURATION" : 1.0}.items():
            properties[KM.KratosGlobals.GetVariable(name)] = value
        properties[KM.KratosGlobals.GetVariable("RETENTION_LAW")] = "SaturatedLaw"
        properties[KM.KratosGlobals.GetVariable("GEO_DRAINAGE_TYPE")] = "CONSTANT_PW_FIELD"
        properties[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw("GeoSolidLawAdapterPlaneStrain2D").Create(KM.Parameters("""{"name" : "GeoSolidLawAdapterPlaneStrain2D", "base_law" : "LinearElastic3DLaw"}"""))
        strategy = test_solid_law_adapter._create_strategy(model_part)

        def solve(time, acceleration):
            """The acceleration of the ground is a force of inertia"""
            def update():
                for node in model_part.Nodes: node.SetSolutionStepValue(KM.VOLUME_ACCELERATION, [-acceleration, -self.gravity, 0.0])
            self.assertTrue(test_solid_law_adapter._solve(model_part, strategy, time, update))
            for node in model_part.Nodes: node.SetSolutionStepValue(KM.ACCELERATION, [acceleration, 0.0, 0.0])
        return model, model_part, solve

    def test_surface(self):
        """Safety factor of the circle, acceleration of the mass and force of the shear stresses"""
        model, model_part, solve = self._create_slope()
        settings = {"gravity" : self.gravity}
        limit = SlopeLimitEquilibrium(MeshSlope(model_part, settings), {"method" : "bishop"})
        circle = limit.SearchCircles()
        solve(1.0, 0.0)
        surface = SlipSurface(model_part, circle.points, settings)
        # Weight of the slices
        self.assertAlmostEqual(surface.mass * self.gravity / np.sum(circle.slices["weight"]), 1.0, 2)
        static = surface.CalculateForces()
        self.assertAlmostEqual(surface.CalculateSafetyFactor() / circle.value, 1.0, delta=0.05)
        # The horizontal force in the surface is zero, and the vertical one is the weight
        def get_resultant():
            normal, shear, _ = surface.CalculateStresses()
            return (normal * surface.lengths) @ surface.normals + (shear * surface.lengths) @ surface.tangents
        weight = surface.mass * self.gravity
        np.testing.assert_allclose(get_resultant(), [0.0, weight], atol=0.01 * weight)
        values = []
        for time, acceleration in ((2.0, 1.0), (3.0, -1.0), (4.0, -2.0)):
            solve(time, acceleration)
            self.assertAlmostEqual(surface.CalculateAcceleration(), acceleration, 10)
            np.testing.assert_allclose(get_resultant(), [surface.mass * acceleration, weight], atol=0.01 * weight)
            values.append((-acceleration, *surface.CalculateForces()))
        self.assertGreater(values[1][2], static[1])
        estimate = EstimateYieldAcceleration(*zip(*values)) / self.gravity
        critical = SlopeLimitEquilibrium(MeshSlope(model_part, settings), {"method" : "bishop", "objective" : "critical_acceleration"}).CalculateCircle(circle.centre, circle.radius).value
        self.assertAlmostEqual(estimate / critical, 1.0, delta=0.1)

    def test_process(self):
        """The slope moves with the base, so it is a rigid block"""
        model, model_part, solve = self._create_slope()
        solve(1.0, 0.0)
        points = SlopeLimitEquilibrium(MeshSlope(model_part, {"gravity" : self.gravity}), {"method" : "bishop"}).SearchCircles().points
        self.addCleanup(lambda: os.path.exists("newmark_sliding.txt") and os.remove("newmark_sliding.txt"))
        settings = KM.Parameters("""{"model_part_name" : "soil", "yield_acceleration" : 1.0, "both_signs" : false, "slope_settings" : {"gravity" : 10.0}}""")
        settings.AddValue("points", KM.Parameters('{"p" : %s}' % str([[float(x), float(y)] for x, y in points]))["p"])
        process = NewmarkSlidingProcess(model, settings)
        process.ExecuteBeforeSolutionLoop()
        times = np.linspace(2.0, 4.0, 21)
        # The slope goes down in the direction of x
        acceleration = -3.0 * np.sin(np.pi * (times - 2.0))
        for time, value in zip(times, acceleration):
            solve(time, value)
            process.ExecuteFinalizeSolutionStep()
        process.ExecuteFinalize()
        self.assertAlmostEqual(process.result.displacement, CalculateSlidingDisplacement(times, -acceleration, 1.0).displacement, 9)
        self.assertGreater(process.result.displacement, 0.1)
        data = np.loadtxt("newmark_sliding.txt")
        np.testing.assert_allclose(data[:, 1], acceleration, atol=1.0e-7)
        self.assertAlmostEqual(data[-1, 5], process.result.displacement, 7)
        self.assertLess(data[:, 4].min(), 0.8 * data[0, 4])


@KratosUnittest.skipUnless(has_laws, "Missing ConstitutiveLawsApplication or LinearSolversApplication")
class TestLiquefactionRatio(KratosUnittest.TestCase):
    def test_cyclic_column(self):
        """Undrained cyclic shear of a column with constant total vertical stress: the excess of pressure is the loss of effective stress"""
        soil = {"CRITICAL_STATE_LINE" : 1.2, "NORMAL_COMPRESSION_SLOPE" : 0.2, "SWELLING_SLOPE" : 0.04, "INITIAL_VOID_RATIO" : 1.0, "SHEAR_MODULUS" : 3.0e4, "OVER_CONSOLIDATION_RATIO" : 1.0, "REFERENCE_SHEAR_STRAIN" : 1.0e-3, "CRITICAL_STATE_SHEAR_RATIO" : 0.2}
        model = KM.Model()
        model_part, nodes = test_solid_law_adapter._create_model(model, [0.0, 1.0], [0.0, 1.0, 2.0, 3.0], soil, "SmallStrainImplicitCamClayIwan3DLaw", "{}", [-100.0, -100.0, -100.0, 0.0], 1.0e-20)
        for (i, j), node in nodes.items():
            node.Fix(KM.DISPLACEMENT_X)
            if j == 0: node.Fix(KM.DISPLACEMENT_Y)
            if j == 6:
                condition = model_part.CreateNewCondition("PointLoadCondition2D1N", node.Id, [node.Id], model_part.Properties[1])
                for step in range(2): node.SetSolutionStepValue(KM.KratosGlobals.GetVariable("POINT_LOAD_Y"), step, -100.0 * (4.0 if i == 1 else 1.0) / 6.0)
        strategy = test_solid_law_adapter._create_strategy(model_part)
        self.addCleanup(lambda: os.path.exists("ratios.txt") and os.remove("ratios.txt"))
        processes = [LiquefactionRatioProcess(model, KM.Parameters(settings)) for settings in ("""{"model_part_name" : "soil", "limit" : 0.2, "element_ids" : [2], "output_file_name" : "ratios.txt"}""",
            """{"model_part_name" : "soil", "limit" : 0.2, "method" : "mean_stress"}""", """{"model_part_name" : "soil", "minimum_stress" : 120.0}""", """{"model_part_name" : "soil", "reference_time" : 40.0}""")]
        for process in processes: process.ExecuteBeforeSolutionLoop()
        element = model_part.Elements[2]
        for step in range(1, 81):
            def update():
                for node in nodes.values(): node.SetSolutionStepValue(KM.DISPLACEMENT_X, 1.0e-2 * np.sin(2.0 * np.pi * step / 20.0) * node.Y0)
            self.assertTrue(test_solid_law_adapter._solve(model_part, strategy, float(step), update, True))
            for i, process in enumerate(processes):
                process.ExecuteFinalizeSolutionStep()
                stress = np.mean([list(value) for value in element.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, model_part.ProcessInfo)], axis=0)
                if i == 0: self.assertAlmostEqual(element.GetValue(Geo.PORE_PRESSURE_RATIO), 1.0 + stress[1] / 100.0, 4)
                elif i == 1: self.assertAlmostEqual(element.GetValue(Geo.PORE_PRESSURE_RATIO), 1.0 + stress[:3].sum() / 300.0, 9)
        history = np.array(processes[0].history)
        self.assertGreater(history[-1, 1], 0.3)
        # The ratio grows from a cycle to the next one
        self.assertTrue(np.all(np.diff(history[19::20, 1]) > 0.0))
        self.assertAlmostEqual(history[-1, 3], 1.0)
        self.assertEqual(history[0, 3], 0.0)
        self.assertTrue(np.all(history[:, 4] <= history[:, 1] + 1.0e-12))
        self.assertAlmostEqual(history[-1, 4], 0.4, 2)
        np.testing.assert_allclose(np.loadtxt("ratios.txt"), history, rtol=1.0e-7, atol=1.0e-9)
        # Near the ground there is no ratio, and the last process starts in the step 40
        self.assertEqual(np.abs(np.array(processes[2].history)[:, 1]).max(), 0.0)
        self.assertEqual(processes[3].history[0][0], 41.0)
        self.assertLess(processes[3].history[-1][1], history[-1, 1])

    def test_maximum(self):
        """The largest value in time stays when the pressure dissipates"""
        model = KM.Model()
        model_part, nodes = test_solid_law_adapter._create_model(model, [0.0, 1.0], [0.0, 1.0], {"YOUNG_MODULUS" : 1.0e4, "POISSON_RATIO" : 0.3}, "LinearElastic3DLaw", "{}", [-50.0, -100.0, -50.0, 0.0], 1.0)
        test_solid_law_adapter._create_strategy(model_part)
        utility = Geo.LiquefactionUtility(model_part)
        with self.assertRaisesRegex(Exception, "reference state"): utility.Update()
        utility.SetReference()
        element = next(iter(model_part.Elements))
        for pressure, maximum in ((0.5, 0.5), (0.9, 0.9), (0.2, 0.9)):
            for node in nodes.values(): node.SetSolutionStepValue(KM.WATER_PRESSURE, -100.0 * pressure)
            ratio, element_id, size = utility.Update(0.8)
            self.assertAlmostEqual(ratio, pressure)
            self.assertEqual(element_id, element.Id)
            self.assertEqual(size, 1.0 if pressure > 0.8 else 0.0)
            self.assertAlmostEqual(element.GetValue(Geo.MAXIMUM_PORE_PRESSURE_RATIO), maximum)
        with self.assertRaisesRegex(Exception, "\"vertical_stress\" or \"mean_stress\""): Geo.LiquefactionUtility(model_part, "other")


if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
