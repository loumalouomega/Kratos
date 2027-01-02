import math
import os

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.StructuralMechanicsApplication.seismic.fragility import FitLikelihood, FitRegression, FragilityCurve, FragilityStudy, SampleParameters
from KratosMultiphysics.StructuralMechanicsApplication.seismic.accelerogram_generator import GenerateStochastic

MEDIAN, DEVIATION = 0.68, 0.25


def _draw(generator, number=200):
    """Runs with intensities around the median"""
    intensities = generator.uniform(0.2, 1.5, number)
    return intensities, MEDIAN * np.exp(DEVIATION * generator.standard_normal(number)) < intensities


def _run_oscillator(sample):
    """Largest ductility of an elastoplastic oscillator. It is here, and not in the test, for the other processes"""
    if sample["intensity"] > sample.get("largest", math.inf): raise RuntimeError("It does not converge")
    record = GenerateStochastic(6.0, 0.01, 12.0, 1.0, seed=sample["record"])
    acceleration = np.asarray(record.acceleration) * sample["intensity"] * 9.81 / np.abs(record.acceleration).max()
    frequency, yield_displacement, damping, step = 2.0 * math.pi * 2.0, sample["yield_displacement"], 0.05, 0.01
    x = v = plastic = largest = 0.0
    for value in acceleration:
        for _ in range(4): # Explicit, with a small step
            force = frequency**2 * (x - plastic)
            if abs(x - plastic) > yield_displacement:
                plastic = x - math.copysign(yield_displacement, x - plastic)
                force = frequency**2 * (x - plastic)
            v += 0.25 * step * (-value - 2.0 * damping * frequency * v - force)
            x += 0.25 * step * v
            largest = max(largest, abs(x))
    return largest / yield_displacement


class TestFragility(KratosUnittest.TestCase):
    def test_likelihood(self):
        generator = np.random.default_rng(1)
        intensities, failures = _draw(generator)
        curve = FitLikelihood(intensities, failures, bootstrap=400)
        for value, interval in zip((MEDIAN, DEVIATION), curve.GetIntervals((0.01, 0.99))):
            self.assertTrue(interval[0] < value < interval[1])
        # It is a maximum
        def calculate(median, deviation):
            probability = FragilityCurve(median, deviation).CalculateProbability(intensities)
            return np.sum(np.where(failures, np.log(probability), np.log(1.0 - probability)))
        self.assertAlmostEqual(calculate(curve.median, curve.deviation), curve.log_likelihood, 8)
        for a, b in ((1.01, 1.0), (0.99, 1.0), (1.0, 1.02), (1.0, 0.98)): self.assertLess(calculate(a * curve.median, b * curve.deviation), curve.log_likelihood)
        # The same runs in groups, with any order and units
        levels = np.linspace(0.3, 1.3, 11)
        numbers = generator.binomial(20, FragilityCurve(MEDIAN, DEVIATION).CalculateProbability(levels))
        grouped = FitLikelihood(levels, numbers, np.full(11, 20))
        single = FitLikelihood(9.81 * np.repeat(levels, 20), np.concatenate([np.arange(20) < number for number in numbers]))
        self.assertAlmostEqual(single.median / grouped.median, 9.81, 8)
        self.assertAlmostEqual(single.deviation, grouped.deviation, 8)
        self.assertAlmostEqual(curve.CalculateProbability(curve.CalculateIntensity(0.05)).item(), 0.05, 9)
        self.assertLess(curve.CalculateSafeIntensity(), curve.CalculateIntensity(0.05))

    def test_band(self):
        """The band of 90 % has the exact curve in about 90 % of the trials"""
        generator = np.random.default_rng(2)
        points = np.array([0.5, 0.68, 0.9])
        exact, inside, trials = FragilityCurve(MEDIAN, DEVIATION).CalculateProbability(points), np.zeros(3), 120
        for trial in range(trials):
            lower, upper = FitLikelihood(*_draw(generator), bootstrap=200, seed=trial).CalculateBand(points)
            inside += (lower <= exact) & (exact <= upper)
        for value in inside / trials: self.assertAlmostEqual(value, 0.9, delta=0.07)

    def test_regression(self):
        """Lognormal response. The same curve as with the failures, with less scatter"""
        generator = np.random.default_rng(3)
        limit, slope = 2.0, 1.4
        intensities = generator.uniform(0.2, 1.5, 4000)
        responses = limit * (intensities / MEDIAN)**slope * np.exp(slope * DEVIATION * generator.standard_normal(4000))
        regression = FitRegression(intensities, responses, limit, bootstrap=200)
        likelihood = FitLikelihood(intensities, responses > limit, bootstrap=200)
        for curve in (regression, likelihood):
            self.assertAlmostEqual(curve.median / MEDIAN, 1.0, delta=0.03)
            self.assertAlmostEqual(curve.deviation / DEVIATION, 1.0, delta=0.08)
        self.assertLess(np.ptp(regression.GetIntervals()[1]), np.ptp(likelihood.GetIntervals()[1]))
        self.assertAlmostEqual(regression.details["slope"], slope, 1)
        # A random limit adds its scatter
        self.assertAlmostEqual(FitRegression(intensities, responses, limit, 0.5).deviation, math.hypot(regression.details["error"], 0.5) / regression.details["slope"], 9)
        self.assertIn("extrapolation", FitRegression(intensities, responses, 100.0).details["warning"])

    def test_messages(self):
        """Without a curve there is not a number"""
        for failures, message in (([0, 0, 0, 0], "No run has failed"), ([1, 1, 1, 1], "All the runs have failed"), ([0, 0, 1, 1], "median is between 0.2 and 0.3"), ([1, 0, 1, 0], "decrease with the intensity")):
            with self.assertRaisesRegex(ValueError, message): FitLikelihood([0.1, 0.2, 0.3, 0.4], failures)
        with self.assertRaisesRegex(ValueError, "positive"): FitLikelihood([0.0, 1.0], [0, 1])
        with self.assertRaisesRegex(ValueError, "does not increase"): FitRegression([1.0, 2.0, 3.0], [3.0, 2.5, 1.0], 2.0)
        with self.assertRaisesRegex(ValueError, "bootstrap"): FragilityCurve(1.0, 1.0).CalculateBand([1.0])

    def test_samples(self):
        samples = SampleParameters({"young_modulus" : (30.0e9, 0.2), "damping" : (0.05, 0.35)}, 500)
        logarithms = np.log([[sample["young_modulus"] / 30.0e9, sample["damping"] / 0.05] for sample in samples])
        np.testing.assert_allclose(logarithms.mean(axis=0), 0.0, atol=2.0e-3)
        np.testing.assert_allclose(logarithms.std(axis=0), [0.2, 0.35], rtol=0.01)
        self.assertLess(abs(np.corrcoef(logarithms.T)[0, 1]), 0.15)

    def test_study(self):
        """Elastoplastic oscillator, with records, random strength, restart and runs without convergence"""
        name = "fragility_runs.txt"
        self.addCleanup(lambda: os.path.exists(name) and os.remove(name))
        generator, number = np.random.default_rng(4), 60
        samples = [{"intensity" : float(intensity), "record" : i, **parameters} for i, (intensity, parameters) in enumerate(zip(generator.uniform(0.1, 1.5, number), SampleParameters({"yield_displacement" : (0.02, 0.2)}, number)))]
        reference = FragilityStudy(_run_oscillator, samples, 1.5).Run()
        curve = reference.FitLikelihood(bootstrap=100)
        self.assertTrue(0.1 < curve.median < 1.5)
        self.assertAlmostEqual(reference.FitRegression().median / curve.median, 1.0, delta=0.2)

        # It stops after 20 runs, in the middle of a line
        calls = []

        def function(sample):
            if len(calls) == 20: raise KeyboardInterrupt()
            calls.append(sample["id"])
            return _run_oscillator(sample)
        with self.assertRaises(KeyboardInterrupt): FragilityStudy(function, samples, 1.5, name).Run()
        with open(name, "a") as output_file: output_file.write('{"id": 20, "inten')
        with open(name, "a") as output_file: output_file.write("\n")
        study = FragilityStudy(_run_oscillator, samples, 1.5, name, number_of_processes=2).Run()
        self.assertEqual(len(study.results), number)
        self.assertAlmostEqual(study.FitLikelihood().median, curve.median, 9)
        with open(name) as input_file: self.assertEqual(len(input_file.readlines()), number + 1)
        with self.assertRaisesRegex(ValueError, "other samples"): FragilityStudy(_run_oscillator, samples[::-1], 1.5, name).Run()

        # The largest intensities do not converge
        samples = [{**sample, "largest" : 1.2} for sample in samples]
        study = FragilityStudy(_run_oscillator, samples, 1.5).Run()
        failed = [i for i, sample in enumerate(samples) if sample["intensity"] > 1.2]
        self.assertEqual(study.GetNotConverged(), failed)
        self.assertIn("does not converge", study.results[failed[0]]["message"])
        with self.assertRaisesRegex(ValueError, "did not converge"): study.FitLikelihood()
        medians = []
        for choice in ("failure", "ignored"):
            study.not_converged = choice
            medians.append(study.FitLikelihood().median)
        self.assertNotEqual(*medians)


if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
