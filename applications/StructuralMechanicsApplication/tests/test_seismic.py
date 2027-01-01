import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as kratos_utilities
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.seismic import accelerogram_generator as generator
from KratosMultiphysics.StructuralMechanicsApplication.seismic import response_spectrum_tools as tools
from KratosMultiphysics.StructuralMechanicsApplication.seismic.accelerogram import Accelerogram
from KratosMultiphysics.StructuralMechanicsApplication.seismic_base_motion_process import SeismicBaseMotionProcess


def _sine(amplitude, frequency, duration, time_step):
    return Accelerogram(time_step, amplitude * np.sin(2.0 * math.pi * frequency * time_step * np.arange(int(round(duration / time_step)) + 1)))


class TestAccelerogram(KratosUnittest.TestCase):

    def test_files(self):
        record = Accelerogram(0.005, np.random.default_rng(1).standard_normal(1003), name="test")
        for suffix in ("AT2", "TwoColumns"):
            getattr(record, "Write" + suffix)("seismic_record.txt")
            copy = getattr(Accelerogram, "Read" + suffix)("seismic_record.txt")
            self.assertAlmostEqual(copy.time_step, record.time_step, 12)
            np.testing.assert_allclose(copy.acceleration, record.acceleration, atol=1.0e-9)
        with open("seismic_record.txt", "w") as file: file.write("# comment\n0.0, 0.0\n0.1, 1.0\n0.3, 3.0\n\n0.4, 2.0\n")
        with self.assertRaisesRegex(Exception, "not equidistant"): Accelerogram.ReadTwoColumns("seismic_record.txt")
        np.testing.assert_allclose(Accelerogram.ReadTwoColumns("seismic_record.txt", 2.0, time_step=0.1).acceleration, [0.0, 2.0, 4.0, 6.0, 4.0], atol=1.0e-12)

    def test_intensities(self):
        amplitude, frequency, duration = 2.0, 2.5, 8.0
        record = _sine(amplitude, frequency, duration, 1.0e-3)
        self.assertAlmostEqual(record.arias_intensity / (math.pi * amplitude**2 * duration / (4.0 * record.gravity)), 1.0, 4)
        self.assertAlmostEqual(record.cumulative_absolute_velocity / (2.0 * amplitude * duration / math.pi), 1.0, 4)
        self.assertAlmostEqual(record.CalculateSignificantDuration(), 0.9 * duration, 1)
        self.assertAlmostEqual(record.peak_velocity / (amplitude / (math.pi * frequency)), 1.0, 4)
        # Exact integrals of a linear function and of a triangle with a change of sign
        record = Accelerogram(0.5, [0.0, 1.0, 2.0, 3.0])
        self.assertAlmostEqual(record.velocity[-1], 1.5**2, 12)
        self.assertAlmostEqual(record.displacement[-1], 1.5**3 / 3.0, 12)
        self.assertAlmostEqual(Accelerogram(1.0, [-1.0, 3.0]).cumulative_absolute_velocity, 0.5 * (0.25 + 9.0 * 0.25), 12)

    def test_resample_and_filter(self):
        record = _sine(1.0, 1.0, 20.0, 0.01)
        np.testing.assert_allclose(record.Resample(0.0025).Resample(0.01).acceleration[200:-200], record.acceleration[200:-200], atol=1.0e-3)
        # Gain of the filter in the middle of a long harmonic motion
        middle = slice(900, 1100)
        for frequency, limits in ((1.0, dict(maximum_frequency=1.0)), (1.0, dict(minimum_frequency=1.0)), (4.0, dict(maximum_frequency=1.0)), (1.0, dict(minimum_frequency=0.1, maximum_frequency=20.0))):
            gain = 1.0
            if "maximum_frequency" in limits: gain /= 1.0 + (frequency / limits["maximum_frequency"])**8
            if "minimum_frequency" in limits: gain /= 1.0 + (limits["minimum_frequency"] / frequency)**8
            original = _sine(1.0, frequency, 20.0, 0.01)
            np.testing.assert_allclose(original.Filter(**limits).acceleration[middle], gain * original.acceleration[middle], atol=5.0e-3)
        # Frequencies over the new limit are removed and not folded
        self.assertLess(_sine(1.0, 30.0, 20.0, 0.01).Resample(0.025).acceleration[100:-100].max(), 0.01)

    def test_baseline(self):
        """Motion with zero final values, and errors of the instrument"""
        duration, h = 20.0, 0.005
        t = h * np.arange(int(duration / h) + 1)
        displacement = lambda t: 0.1 * (t / duration)**3 * (1.0 - t / duration)**3 * 64.0 * np.sin(2.0 * math.pi * t)
        exact = np.zeros(len(t))
        exact[1:-1] = (displacement(t[2:]) - 2.0 * displacement(t[1:-1]) + displacement(t[:-2])) / h**2
        exact = Accelerogram(h, exact)
        measured = Accelerogram(h, exact.acceleration + 0.005 + 0.002 * t / duration)
        self.assertGreater(abs(measured.displacement[-1]), 1.0)
        corrected = measured.CorrectBaseline()
        self.assertAlmostEqual(corrected.velocity[-1], 0.0, 12)
        self.assertAlmostEqual(corrected.displacement[-1], 0.0, 12)
        self.assertLess(np.abs(corrected.displacement - exact.displacement).max(), 0.02 * exact.peak_displacement)
        self.assertLess(np.abs(corrected.acceleration - exact.acceleration).max(), 0.01 * exact.peak_acceleration)
        filtered = measured.CorrectBaseline(degree=1, minimum_frequency=0.1, maximum_frequency=25.0)
        self.assertAlmostEqual(filtered.velocity[-1], 0.0, 12)
        self.assertLess(np.abs(filtered.displacement - exact.displacement).max(), 0.05 * exact.peak_displacement)

    def tearDown(self):
        kratos_utilities.DeleteFileIfExisting("seismic_record.txt")


class TestResponseSpectrum(KratosUnittest.TestCase):

    def test_exact_recurrence(self):
        """Constant and linear acceleration, with a step that is not small"""
        h, damping = 0.1, 0.1
        for frequency in (0.5, 3.0, 12.0):
            w = 2.0 * math.pi * frequency
            wd, t = w * math.sqrt(1.0 - damping**2), h * np.arange(30)
            e, f = np.exp(-damping * w * t), damping / math.sqrt(1.0 - damping**2)
            u, v = tools.CalculateOscillatorResponse(h, np.ones((30, 1)), [frequency], damping)
            np.testing.assert_allclose(u[:, 0], -(1.0 - e * (np.cos(wd * t) + f * np.sin(wd * t))) / w**2, atol=1.0e-13)
            np.testing.assert_allclose(v[:, 0], -e * np.sin(wd * t) / wd, atol=1.0e-13)
            # The response to the ramp is the integral of the one to the step, so its velocity is the displacement of the step
            _, v = tools.CalculateOscillatorResponse(h, t[:, None], [frequency], damping)
            np.testing.assert_allclose(v, u, atol=1.0e-12)

    def test_harmonic(self):
        """Steady motion with a large number of cycles"""
        frequencies, damping, loading = np.array([1.0, 1.9, 2.0, 2.3, 5.0, 40.0]), 0.05, 2.0
        record = _sine(1.5, loading, 60.0, 0.01)
        # Without the first part, where the transient motion can be larger
        u, v = tools.CalculateOscillatorResponse(0.001, _sine(1.5, loading, 60.0, 0.001).acceleration[:, None], frequencies, damping)
        r = loading / frequencies
        exact = 1.5 / np.sqrt((1.0 - r**2)**2 + (2.0 * damping * r)**2)
        w = 2.0 * math.pi * frequencies
        np.testing.assert_allclose(np.abs(w**2 * u[30000:]).max(axis=0), exact, rtol=2.0e-4)
        # The resonant oscillators have their maximum in the steady motion. The step of the record is ten times larger
        spectrum = tools.CalculateResponseSpectrum(record, [2.0], damping)
        self.assertAlmostEqual(spectrum[0] / exact[2], 1.0, delta=0.005)
        # Rigid and very flexible oscillators
        pulse = Accelerogram(0.01, [0.0, 1.0, 3.0, -2.0, 0.0, 0.0])
        self.assertAlmostEqual(tools.CalculateResponseSpectrum(pulse, [2000.0], 0.2, "acceleration")[0], 3.0, 2)
        self.assertAlmostEqual(tools.CalculateResponseSpectrum(record, [0.001], damping, "displacement")[0] / record.peak_displacement, 1.0, 1)

    def test_shift_of_frequency(self):
        """Position of the peak with a step of one tenth of the period"""
        loading, h = 5.0, 0.02
        fine = tools.GetFrequencies(4.0, 6.0, 2000)
        spectrum = tools.CalculateResponseSpectrum(_sine(1.0, loading, 40.0, h), fine, 0.02)
        self.assertAlmostEqual(fine[spectrum.argmax()] / loading, 1.0, delta=0.005)

    def test_interpolation(self):
        spectrum = tools.ResponseSpectrum([1.0, 100.0, 10.0], [1.0, 1.0, 10.0])
        np.testing.assert_allclose(spectrum([0.1, 1.0, math.sqrt(10.0), 10.0, 200.0]), [1.0, 1.0, math.sqrt(10.0), 10.0, 1.0])
        spectrum = tools.CreateEurocode8Spectrum(2.0, 1.2, 0.15, 0.5, 2.0)
        self.assertAlmostEqual(spectrum([4.0])[0], 6.0, 9)
        self.assertAlmostEqual(spectrum([1.0])[0], 3.0, 2)
        self.assertAlmostEqual(spectrum([0.25])[0], 6.0 * 0.5 * 2.0 / 16.0, 3)


class TestAccelerogramGenerator(KratosUnittest.TestCase):

    def test_spectrum(self):
        target = tools.CreateEurocode8Spectrum(2.0, 1.15, 0.2, 0.6, 2.0, frequencies=tools.GetFrequencies(0.5, 30.0))
        records = [generator.GenerateFromSpectrum(target, 20.0, 0.01, 2.0, 10.0, seed=seed) for seed in range(10)]
        _, _, smallest, largest = tools.CompareWithTarget(records, target)
        self.assertGreater(smallest, 0.9)
        self.assertLess(largest, 1.3)
        for record in records:
            self.assertAlmostEqual(record.duration, 20.0, 9)
            self.assertAlmostEqual(record.velocity[-1], 0.0, 9)
            self.assertLess(tools.CompareWithTarget([record], target)[3], 1.3)
        # The seed
        np.testing.assert_array_equal(generator.GenerateFromSpectrum(target, 20.0, 0.01, 2.0, 10.0, seed=3).acceleration, records[3].acceleration)
        self.assertLess(abs(records[0].CalculateCorrelation(records[1])), 0.2)

    def test_match(self):
        """Change of a record with the wavelets. The original has another spectrum."""
        target = tools.CreateEurocode8Spectrum(2.0, 1.15, 0.2, 0.6, 2.0, frequencies=tools.GetFrequencies(0.5, 20.0))
        record = generator.GenerateStochastic(20.0, 0.01, 3.0, 1.5, seed=2)
        record = record.Scale(float(np.exp(np.mean(np.log(target(target.frequencies) / tools.CalculateResponseSpectrum(record, target.frequencies, 0.05))))))
        frequencies = tools.GetFrequencies(0.5, 15.0, 20)
        before = np.abs(tools.CalculateResponseSpectrum(record, frequencies, 0.05) / target(frequencies) - 1.0).max()
        matched = generator.MatchSpectrum(record, target)
        after = np.abs(tools.CalculateResponseSpectrum(matched, frequencies, 0.05) / target(frequencies) - 1.0).max()
        self.assertGreater(before, 0.3)
        self.assertLess(after, 0.1)
        self.assertGreater(matched.CalculateCorrelation(record), 0.8)

    def test_stochastic(self):
        """The frequency of the ground decreases"""
        zero_crossings = lambda a: (a[1:] * a[:-1] < 0.0).sum()
        ratios = []
        for seed in range(5):
            record = generator.GenerateStochastic(30.0, 0.01, 6.0, 2.0, final_ground_frequency=1.5, ground_damping=0.3, seed=seed)
            self.assertAlmostEqual(record.arias_intensity, 2.0, 9)
            ratios.append(zero_crossings(record.acceleration[300:900]) / zero_crossings(record.acceleration[2300:2900]))
        self.assertGreater(np.mean(ratios), 1.7)
        # Filters: value one for the low frequencies over the cut, the peak in the frequency of the ground, and no permanent velocity
        w = 2.0 * math.pi * np.array([0.0, 1.0, 5.0, 200.0])
        density = generator.CalculateKanaiTajimiDensity(w, 5.0, 0.3, 0.01)
        np.testing.assert_allclose(density, [0.0, (1.0 + (0.6 / 5.0)**2) / ((1.0 - 0.04)**2 + (0.6 / 5.0)**2), (1.0 + 0.36) / 0.36, 0.0], atol=1.0e-3)

    def test_components(self):
        first, second = (generator.GenerateStochastic(20.0, 0.01, 3.0, 1.5, seed=seed) for seed in (1, 2))
        for correlation in (0.0, 0.3, -0.5):
            component = generator.CorrelateComponents(first, second, correlation)
            self.assertAlmostEqual(component.CalculateCorrelation(first), correlation, 2)
            self.assertAlmostEqual(component.arias_intensity / second.arias_intensity, 1.0, 2)

    def test_supports(self):
        record = generator.GenerateStochastic(20.0, 0.01, 3.0, 1.5, seed=1)
        # Only the delay of the wave
        motions = generator.GenerateSupportMotions(record, [[0.0], [50.0], [100.0]], apparent_velocity=500.0)
        n = len(record.acceleration)
        for i in range(3): np.testing.assert_allclose(motions[i].acceleration[10 * i:10 * i + n], record.acceleration, atol=3.0e-3)
        # Loss of coherency: the mean in many samples of the cross spectrum, in two bands
        samples = [generator.GenerateSupportMotions(record, [[0.0], [60.0]], alpha=0.3, shear_wave_velocity=300.0, seed=seed) for seed in range(40)]
        frequencies = np.fft.rfftfreq(n, record.time_step)
        for band in ((0.5, 1.5), (3.0, 4.0), (8.0, 10.0)):
            selected = (frequencies > band[0]) & (frequencies < band[1])
            cross, first, second = 0.0, 0.0, 0.0
            for a, b in samples:
                A, B = np.fft.rfft(a.acceleration, n)[selected], np.fft.rfft(b.acceleration, n)[selected]
                cross, first, second = cross + (A * B.conj()).sum().real, first + (abs(A)**2).sum(), second + (abs(B)**2).sum()
            w = 2.0 * math.pi * 0.5 * sum(band)
            self.assertAlmostEqual(cross / math.sqrt(first * second), math.exp(-(0.3 * w * 60.0 / 300.0)**2), delta=0.1)
            self.assertAlmostEqual(second / first, 1.0, delta=0.15)


class TestSeismicBaseMotionProcess(KratosUnittest.TestCase):

    def _solve(self, formulation, record, number_of_steps, time_step):
        """Column of beams with the motion of the ground in X. Returns the bending moment in the base and the displacement of the top with respect to it."""
        model = KM.Model()
        model_part = model.CreateModelPart("Main")
        for variable in (KM.DISPLACEMENT, KM.REACTION, KM.ROTATION, KM.REACTION_MOMENT, KM.VELOCITY, KM.ACCELERATION, KM.ANGULAR_VELOCITY, KM.ANGULAR_ACCELERATION, KM.VOLUME_ACCELERATION):
            model_part.AddNodalSolutionStepVariable(variable)
        model_part.SetBufferSize(2)
        model_part.ProcessInfo[KM.DOMAIN_SIZE] = 3
        properties = model_part.CreateNewProperties(1)
        for variable, value in ((KM.YOUNG_MODULUS, 2.1e11), (KM.POISSON_RATIO, 0.3), (KM.DENSITY, 7850.0), (SMA.CROSS_AREA, 0.01), (SMA.TORSIONAL_INERTIA, 1.0e-5), (SMA.I22, 1.0e-5), (SMA.I33, 1.0e-5)):
            properties[variable] = value
        properties[KM.CONSTITUTIVE_LAW] = SMA.BeamConstitutiveLaw()
        n = 8
        for i in range(n + 1): model_part.CreateNewNode(i + 1, 0.0, 0.0, 5.0 * i / n)
        for i in range(n): model_part.CreateNewElement("CrLinearBeamElement3D2N", i + 1, [i + 1, i + 2], properties)
        for component in ("X", "Y", "Z"):
            KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + component), KM.KratosGlobals.GetVariable("REACTION_" + component), model_part)
            KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable("ROTATION_" + component), KM.KratosGlobals.GetVariable("REACTION_MOMENT_" + component), model_part)
        base = model_part.GetNode(1)
        for name in ("DISPLACEMENT_X", "DISPLACEMENT_Y", "DISPLACEMENT_Z", "ROTATION_X", "ROTATION_Y", "ROTATION_Z"): base.Fix(KM.KratosGlobals.GetVariable(name))
        supports = model_part.CreateSubModelPart("Supports")
        supports.AddNode(base, 0)

        settings = KM.Parameters("""{"model_part_name" : "Main", "accelerograms" : {"X" : "seismic_record.txt"}}""")
        record.WriteTwoColumns("seismic_record.txt")
        settings.AddString("formulation", formulation)
        if formulation == "absolute": settings["model_part_name"].SetString("Main.Supports")
        process = SeismicBaseMotionProcess(model, settings)

        scheme = KM.ResidualBasedBossakDisplacementScheme(0.0)
        strategy = KM.ResidualBasedLinearStrategy(model_part, scheme, KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver()), True, True, False, False)
        strategy.SetEchoLevel(0)
        moments, displacements = [], []
        for step in range(number_of_steps + 1):
            model_part.CloneTimeStep(step * time_step)
            model_part.ProcessInfo[KM.STEP] = step + 1
            if step == 0:
                process.ExecuteBeforeSolutionLoop()
                model_part.ProcessInfo[KM.DELTA_TIME] = time_step
                continue
            process.ExecuteInitializeSolutionStep()
            strategy.Solve()
            moments.append(base.GetSolutionStepValue(KM.REACTION_MOMENT_Y))
            displacements.append(model_part.GetNode(n + 1).GetSolutionStepValue(KM.DISPLACEMENT_X) - base.GetSolutionStepValue(KM.DISPLACEMENT_X))
        return np.array(moments), np.array(displacements)

    def test_formulations(self):
        """The relative and the absolute formulations give the same stresses"""
        h = 0.0025
        t = h * np.arange(401)
        # Smooth motion that begins and ends at rest
        shape = lambda t: np.sin(math.pi * t)**4 * np.sin(2.0 * math.pi * 2.0 * t) * 0.01
        acceleration = np.zeros(401)
        acceleration[1:-1] = (shape(t[2:]) - 2.0 * shape(t[1:-1]) + shape(t[:-2])) / h**2
        record = Accelerogram(h, acceleration)
        relative = self._solve("relative", record, 400, h)
        absolute = self._solve("absolute", record, 400, h)
        for a, b in zip(relative, absolute):
            self.assertGreater(np.abs(a).max(), 0.0)
            self.assertLess(np.abs(a - b).max(), 0.01 * np.abs(a).max())

    def test_motion(self):
        """Interpolation between the samples, and the motion after the end"""
        model = KM.Model()
        model_part = model.CreateModelPart("Main")
        model_part.AddNodalSolutionStepVariable(KM.VOLUME_ACCELERATION)
        node = model_part.CreateNewNode(1, 0.0, 0.0, 0.0)
        process = SeismicBaseMotionProcess(model, KM.Parameters("""{"model_part_name" : "Main", "initial_time" : 1.0, "gravity_acceleration" : [0.0, 0.0, -10.0]}"""))
        process.SetAccelerogram("Y", Accelerogram(1.0, [0.0, 2.0, 0.0]))
        for time, expected in ((0.5, (0.0, 0.0, 0.0)), (1.5, (1.0, 0.25, 1.0 / 24.0)), (2.5, (1.0, 1.75, 1.0 / 3.0 + 0.5 + 0.25 - 1.0 / 24.0)), (4.0, (0.0, 2.0, 4.0))):
            np.testing.assert_allclose(process.GetMotion(time)[:, 1], expected, atol=1.0e-12)
            model_part.ProcessInfo[KM.TIME] = time
            process.ExecuteInitializeSolutionStep()
            self.assertVectorAlmostEqual(node.GetSolutionStepValue(KM.VOLUME_ACCELERATION), [0.0, -expected[0], -10.0])

    def tearDown(self):
        kratos_utilities.DeleteFileIfExisting("seismic_record.txt")


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
