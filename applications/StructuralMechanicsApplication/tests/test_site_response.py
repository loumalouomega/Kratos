import json
import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.seismic.accelerogram import Accelerogram
from KratosMultiphysics.StructuralMechanicsApplication.seismic.accelerogram_generator import GenerateStochastic
from KratosMultiphysics.StructuralMechanicsApplication.seismic.free_field import ElasticSoil, ElasticSoilColumn
from KratosMultiphysics.StructuralMechanicsApplication.seismic.site_response import CalculateHalfCycles, CalculateWaterPressureRatio, EquivalentLinearColumn, SoilCurves, SoilLayer

from test_absorbing_boundaries import _create_mesh, _absorb, _incident, _run, _ricker

SOIL = ElasticSoil.FromVelocities(1900.0, 200.0, 400.0)
ROCK = ElasticSoil.FromVelocities(2300.0, 800.0, 1600.0)


def _record(peak, duration=12.0, time_step=0.01, seed=1):
    return GenerateStochastic(duration, time_step, 2.5, 1.0, rise_time=2.0, strong_time=5.0, seed=seed).ScaleToPeak(peak)


class TestSiteResponse(KratosUnittest.TestCase):

    def test_transfer_function(self):
        """A layer on a rigid base: 1 / |cos(k H)|. And on an elastic one, the closed solution without damping"""
        column = EquivalentLinearColumn([SoilLayer(30.0, SOIL, damping=0.05)], None, modulus_type="viscous")
        frequencies = np.linspace(0.0, 10.0, 4001)
        transfer = np.abs(column.CalculateTransferFunction(frequencies))
        k = 2.0 * math.pi * frequencies / (200.0 * np.sqrt(1.0 + 0.1j))
        np.testing.assert_allclose(transfer, 1.0 / np.abs(np.cos(30.0 * k)), rtol=1.0e-10)
        peak = np.argmax(np.where(frequencies < 3.0, transfer, 0.0))
        self.assertAlmostEqual(transfer[peak], 12.77, 1)
        self.assertAlmostEqual(frequencies[peak], 1.667, 1)

        column = EquivalentLinearColumn([SoilLayer(30.0, SOIL)], ROCK, maximum_thickness=4.0)
        self.assertEqual(len(column.layers), 8)
        k, ratio = 2.0 * math.pi * frequencies / 200.0, SOIL.density * 200.0 / (ROCK.density * 800.0)
        np.testing.assert_allclose(np.abs(column.CalculateTransferFunction(frequencies)), 1.0 / np.sqrt(np.cos(30.0 * k)**2 + (ratio * np.sin(30.0 * k))**2), rtol=1.0e-10)
        # Motion inside the layer
        np.testing.assert_allclose(np.abs(column.CalculateTransferFunction(frequencies, (11.0, "within"), (0.0, "within"))), np.abs(np.cos(11.0 * k)), atol=1.0e-10)

        # The complex modulus of Lysmer has the modulus G
        column = EquivalentLinearColumn([SoilLayer(30.0, SOIL, damping=0.3)], ROCK)
        self.assertAlmostEqual(abs(column._complex(5.0, 0.3)), 5.0, 12)

    def test_deconvolution(self):
        """From the bedrock to the surface, and back"""
        record = _record(1.0)
        # The surface continues to move after the record
        record = Accelerogram(record.time_step, np.append(record.acceleration, np.zeros(800)))
        layers = [SoilLayer(8.0, ElasticSoil.FromVelocities(1800.0, 150.0, 300.0), damping=0.03), SoilLayer(12.0, SOIL, damping=0.02)]
        column = EquivalentLinearColumn(layers, ROCK)
        column.Run(record)
        surface = column.CalculateMotion()
        self.assertGreater(surface.peak_acceleration, 1.3)
        inverse = EquivalentLinearColumn(layers, ROCK)
        inverse.Run(surface, (0.0, "within"), quiet_time=20.0)
        result = inverse.CalculateMotion(20.0, "outcrop")
        np.testing.assert_allclose(result.acceleration, record.acceleration, atol=2.0e-3)
        # The motion of the input place is the input
        np.testing.assert_allclose(column.CalculateMotion(20.0, "outcrop").acceleration, record.acceleration, atol=1.0e-12)

    def test_curves(self):
        """Masing damping, and values of the published equations"""
        curves = SoilCurves.Hyperbolic(1.0e-3, strains=[1.0e-4, 1.0e-3, 1.0e-2])
        np.testing.assert_allclose(curves.damping_ratios, [0.0202, 0.1448, 0.4281], atol=1.0e-4)
        np.testing.assert_allclose(curves.modulus_ratios, [1.0 / 1.1, 0.5, 1.0 / 11.0])
        self.assertAlmostEqual(curves(math.sqrt(1.0e-7))[0], 0.5 * (0.5 + 1.0 / 1.1), 10)

        for name, curves in (("Darendeli", lambda index, stress: SoilCurves.Darendeli(index, stress)), ("IshibashiZhang", lambda index, stress: SoilCurves.IshibashiZhang(index, stress))):
            base = curves(0.0, 1.0e5)
            self.assertTrue(np.all(np.diff(base.modulus_ratios) <= 1.0e-12) and np.all(np.diff(base.damping_ratios) >= -1.0e-12), name)
            self.assertGreater(base(1.0e-6)[0], 0.95)
            self.assertLess(base(1.0e-2)[0], 0.15)
            # Plasticity and confinement make the soil more linear
            for other in (curves(50.0, 1.0e5), curves(0.0, 4.0e5)): self.assertGreater(other(3.0e-4)[0], base(3.0e-4)[0] + 0.05)
        # Reference strain of 0.0352 % for a sand with one atmosphere
        self.assertAlmostEqual(SoilCurves.Darendeli(0.0, 101325.0, strains=[1.0e-5, 3.52e-4]).modulus_ratios[1], 0.5, 12)
        self.assertAlmostEqual(SoilCurves.Darendeli(0.0, 101325.0)(1.0e-6)[1], 0.008, 3)

    def test_iteration(self):
        """The final properties are the ones of the effective strain, and the strain is the one of a harmonic motion in closed form"""
        curves = SoilCurves.Darendeli(15.0, 1.0e5)
        column = EquivalentLinearColumn([SoilLayer(30.0, SOIL, curves)], ROCK, maximum_thickness=2.0)
        for peak in (0.01, 1.0, 3.0):
            self.assertTrue(column.Run(_record(peak), tolerance=1.0e-4))
            self.assertLess(column.number_of_iterations, 25)
            ratios, dampings = curves(0.65 * column.strains)
            np.testing.assert_allclose(column.moduli / column.initial_moduli, ratios, rtol=2.0e-4)
            np.testing.assert_allclose(column.dampings, dampings, rtol=2.0e-3)
            if peak == 0.01: self.assertGreater(ratios.min(), 0.95)
        self.assertLess(ratios.min(), 0.6)
        # Strong motions are less amplified
        amplifications = []
        for peak in (0.05, 4.0):
            column.Reset()
            column.Run(_record(peak))
            amplifications.append(column.CalculateMotion().peak_acceleration / peak)
        self.assertLess(amplifications[1], 0.7 * amplifications[0])
        # The stress in the middle of the first layer is the one of its mass, for its small thickness
        surface = column.CalculateMotion()
        self.assertAlmostEqual(column.stresses[0] / (1900.0 * 1.0 * surface.peak_acceleration), 1.0, delta=0.05)

    def test_water_pressure(self):
        self.assertEqual(CalculateHalfCycles([0.0, 1.0, 2.0, 0.0, -3.0, -1.0, 0.5]).tolist(), [2.0, 3.0, 0.5])
        for cycles, ratio in ((1, 0.109), (5, 0.304), (10, 0.407)): self.assertAlmostEqual(CalculateWaterPressureRatio([1.0e-3] * (2 * cycles), 10.0), ratio, 3)
        curves = SoilCurves.Hyperbolic(1.0e-3, minimum_damping=0.01, masing_factor=0.6)
        results = []
        for blow_count in (None, 30.0, 8.0):
            column = EquivalentLinearColumn([SoilLayer(10.0, SOIL, curves, blow_count=blow_count)], ROCK, maximum_thickness=2.0)
            self.assertTrue(column.Run(_record(3.0), maximum_iterations=60))
            results.append((column.water_pressure_ratios.max(), column.moduli.min()))
        self.assertEqual(results[0][0], 0.0)
        self.assertGreater(results[2][0], results[1][0] + 0.1)
        self.assertLess(results[2][1], results[1][1])

    def test_random_process(self):
        """Without accelerogram: the mean of the results of some records with the same density"""
        w = np.linspace(0.0, 2.0 * math.pi * 25.0, 2500)
        r = w / (2.0 * math.pi * 2.5)
        density = 0.01 * (1.0 + 1.44 * r**2) / ((1.0 - r**2)**2 + 1.44 * r**2) * (r**4 / ((0.04 - r**2)**2 + 0.1024 * r**2))
        duration, time_step = 20.0, 0.01
        curves = SoilCurves.Darendeli(15.0, 1.0e5)
        create = lambda: EquivalentLinearColumn([SoilLayer(30.0, SOIL, curves)], ROCK, maximum_thickness=5.0)
        column = create()
        self.assertTrue(column.RunDensity(w, density, duration))
        generator, strains, peaks, times = np.random.default_rng(4), [], [], np.arange(int(duration / time_step)) * time_step
        frequencies = np.arange(1, int(25.0 * duration) + 1) / duration
        amplitudes = np.sqrt(2.0 * np.interp(2.0 * math.pi * frequencies, w, density) * 2.0 * math.pi / duration)
        for _ in range(12):
            values = np.cos(2.0 * math.pi * np.outer(times, frequencies) + generator.uniform(0.0, 2.0 * math.pi, len(frequencies))) @ amplitudes
            other = create()
            other.Run(Accelerogram(time_step, values), quiet_time=0.0)
            strains.append(other.strains)
            peaks.append(other.CalculateMotion().peak_acceleration)
        np.testing.assert_allclose(column.strains, np.mean(strains, axis=0), rtol=0.15)
        self.assertAlmostEqual(column.CalculatePeakAcceleration() / np.mean(peaks), 1.0, delta=0.12)

    def test_elastic_constants(self):
        """The constant that does not change with the modulus"""
        curves = SoilCurves([1.0e-9, 1.0e-8], [0.4, 0.4], [0.05, 0.05])
        bulk = lambda soil: soil.young_modulus / (3.0 * (1.0 - 2.0 * soil.poisson_ratio))
        for name, function in (("poisson_ratio", lambda soil: soil.poisson_ratio), ("bulk_modulus", bulk), ("pressure_velocity", lambda soil: soil.pressure_velocity)):
            column = EquivalentLinearColumn([SoilLayer(10.0, SOIL, curves)], ROCK, kept_parameter=name)
            column.Run(_record(1.0))
            soil = column.GetSoils()[0]
            self.assertAlmostEqual(soil.mu / SOIL.mu, 0.4, 10)
            self.assertAlmostEqual(function(soil) / function(SOIL), 1.0, 10)

    def test_model_part(self):
        """The layers go to a mesh and to the motion of its boundaries. The surface of the model has the motion of the frequency domain"""
        settings = {"layers" : [{"thickness" : 10.0, "density" : 1800.0, "shear_velocity" : 180.0, "pressure_velocity" : 360.0, "curves" : {"type" : "darendeli", "plasticity_index" : 20.0, "mean_stress" : 0.6e5}},
            {"thickness" : 10.0, "density" : 1900.0, "shear_velocity" : 260.0, "pressure_velocity" : 520.0, "curves" : {"type" : "hyperbolic", "reference_strain" : 1.0e-3, "minimum_damping" : 0.01, "masing_factor" : 0.5}}],
            "bedrock" : {"density" : 2300.0, "shear_velocity" : 800.0, "pressure_velocity" : 1600.0}, "maximum_thickness" : 5.0}
        column = EquivalentLinearColumn.FromParameters(KM.Parameters(json.dumps(settings)))
        self.assertEqual(len(column.layers), 4)
        record = _record(1.0, 8.0)
        self.assertTrue(column.Run(record))
        frequencies = (2.2, 7.0)
        model, model_part = _create_mesh([np.linspace(0.0, 4.0, 3), np.linspace(0.0, 20.0, 21)])
        self.assertEqual(column.ApplyToModelPart(model_part, 20.0, frequencies), 4)
        moduli = [element.Properties[KM.YOUNG_MODULUS] for element in model_part.Elements]
        self.assertEqual(len(set(moduli)), 4)
        self.assertAlmostEqual(moduli[-1], column.GetSoils()[0].young_modulus)
        _absorb(model, ["X0", "X1"])
        _absorb(model, ["Y0"], soil={"density" : ROCK.density, "young_modulus" : ROCK.young_modulus, "poisson_ratio" : ROCK.poisson_ratio})
        # The incident motion is the half of the one of the outcrop
        function = lambda time: 0.5 * float(np.interp(time, record.times, record.acceleration, 0.0, 0.0))
        time_step = 0.005
        surfaces = []
        for elastic in (ElasticSoilColumn.FromBoundary(model["Soil.X0"], ROCK), column.CreateElasticColumn(20.0, frequencies, divisions=5)):
            motion = elastic.Calculate(time_step, [function, None, None], 8.0)
            surfaces.append([motion.Calculate(KM.Array3([0.0, 20.0, 0.0]), time)[1][0] for time in np.arange(0.0, 8.0, 0.02)])
            np.testing.assert_allclose(surfaces[-1], surfaces[0], atol=1.0e-9)
        node = next(node for node in model_part.Nodes if node.X0 == 2.0 and node.Y0 == 20.0)
        history = _run(model_part, time_step, 6.0, _incident(model, ["X0", "X1", "Y0"], motion), lambda time: node.GetSolutionStepValue(KM.VELOCITY_X))
        velocity = column.CalculateMotion().velocity
        expected = np.interp(time_step * np.arange(1, len(history) + 1), record.times, velocity)
        # The Rayleigh damping is the one of the layers only in two frequencies
        self.assertLess(np.abs(history - expected).max(), 0.08 * np.abs(expected).max())

    @KratosUnittest.skipIfApplicationsNotAvailable("ConstitutiveLawsApplication")
    def test_nonlinear_column(self):
        """The same column with the Iwan law in the time domain. With small strains both are linear, and with large ones the results are near"""
        import KratosMultiphysics.ConstitutiveLawsApplication
        height, reference_strain, time_step = 20.0, 1.0e-3, 5.0e-3
        curves = SoilCurves.Hyperbolic(reference_strain)
        for peak, tolerance, peak_tolerance in ((1.0e-3, 0.04, 0.02), (1.0, 0.25, 0.06)):
            record = Accelerogram(time_step, peak * np.append(_ricker(2.0, time_step), np.zeros(300)))
            column = EquivalentLinearColumn([SoilLayer(height, SOIL, curves)], ROCK, maximum_thickness=1.0)
            column.Run(record)
            model, model_part = _create_mesh([np.array([0.0, 1.0]), np.linspace(0.0, height, 21)])
            properties = model_part.GetProperties(1)
            for variable, value in ((KM.DENSITY, SOIL.density), (KM.SHEAR_MODULUS, SOIL.mu), (KM.POISSON_RATIO, SOIL.poisson_ratio)): properties[variable] = value
            properties[KM.KratosGlobals.GetVariable("REFERENCE_SHEAR_STRAIN")] = reference_strain
            properties[KM.KratosGlobals.GetVariable("BACKBONE_EXPONENT")] = 1.0
            properties[KM.KratosGlobals.GetVariable("NUMBER_OF_YIELD_SURFACES")] = 20
            properties[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw("SmallStrainImplicitIwanPlaneStrain2DLaw").Clone()
            KM.VariableUtils().ApplyFixity(KM.DISPLACEMENT_Y, True, model_part.Nodes)
            _absorb(model, ["Y0"], soil={"density" : ROCK.density, "young_modulus" : ROCK.young_modulus, "poisson_ratio" : ROCK.poisson_ratio})
            # The traction of the base is 2 rho V v_up, so only the velocity and the stress of a rock without soil are necessary
            slowness = 1.0 / ROCK.shear_velocity
            motion = SMA.PlaneWavesMotion(KM.Matrix(np.array([[1.0, 0.0, 0.0]])), KM.Matrix(np.array([[0.0, slowness, 0.0]])), KM.Array3([0.0, 0.0, 0.0]), time_step, KM.Vector(0.5 * record.acceleration), 0.0)
            node = next(node for node in model_part.Nodes if node.Y0 == height)
            history = _run(model_part, time_step, record.duration - time_step, _incident(model, ["Y0"], motion), lambda time: node.GetSolutionStepValue(KM.VELOCITY_X), kind="nonlinear")
            expected = np.interp(time_step * np.arange(1, len(history) + 1), record.times, column.CalculateMotion().velocity)
            self.assertLess(np.abs(history - expected).max(), tolerance * np.abs(expected).max())
            self.assertAlmostEqual(np.abs(history).max() / np.abs(expected).max(), 1.0, delta=peak_tolerance)
        self.assertLess(column.moduli.min(), 0.8 * SOIL.mu)

    def test_errors(self):
        for function, message in (
            (lambda: SoilCurves([1.0e-4, 1.0e-5], [1.0, 0.5], [0.0, 0.1]), "ascending order"),
            (lambda: SoilCurves([1.0e-5, 1.0e-4], [1.0, 0.5], [1.0, 10.0]), "not percentages"),
            (lambda: EquivalentLinearColumn([], ROCK), "does not have layers"),
            (lambda: EquivalentLinearColumn([SoilLayer(1.0, SOIL)], None).CalculateTransferFunction([1.0], (1.0, "outcrop")), "rigid bedrock"),
            (lambda: EquivalentLinearColumn([SoilLayer(1.0, SOIL)], ROCK).CalculateTransferFunction([1.0], (1.0, "surface")), "\"within\" or \"outcrop\""),
            (lambda: EquivalentLinearColumn.FromParameters(KM.Parameters('{"layers" : [{"thickness" : 1.0, "other" : 2.0}]}')), "cannot have")):
            with self.assertRaisesRegex(Exception, message): function()


if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
