import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication import random_vibration as rv
from KratosMultiphysics.StructuralMechanicsApplication.modal_basis import ModalBasis
from KratosMultiphysics.StructuralMechanicsApplication.random_vibration_process import RandomVibrationProcess

from test_modal_basis import _create_beam, _solve_eigenvalue_problem
from test_viscoelastic_damping import _create_chain


def _create_basis(moduli, masses):
    model, model_part = _create_chain(moduli, masses)
    _solve_eigenvalue_problem(model_part)
    basis = ModalBasis(model_part)
    return model, model_part, basis


class TestRandomVibration(KratosUnittest.TestCase):
    def test_white_noise(self):
        """One mass and a base acceleration with constant density S0 (two-sided, per rad/s): rms = sqrt(pi S0 / (2 z w0^3))"""
        w, ratio = 4.0 * math.pi, 0.05
        _, model_part, basis = _create_basis([w**2 * 3.0], [3.0])
        density = rv.SpectralDensity.CreateWhiteNoise(1.0, 400.0, sides="two", unit="rad/s")
        analysis = rv.RandomVibration(basis, ratio, rv.RandomLoad.FromBaseAcceleration(basis, "X", density))
        vectors, base_values = analysis.GetDofs(2, [KM.DISPLACEMENT_X])
        moments = analysis.CalculateMoments(vectors)
        self.assertAlmostEqual(math.sqrt(math.pi / (2.0 * ratio * w**3)), 0.12582, 5)
        self.assertAlmostEqual(moments.standard_deviation[0], 0.12582, 4)
        # Velocity: pi S0 / (2 z w0). Its density is the moment 2 of the displacement
        self.assertAlmostEqual(moments.m2[0] / (math.pi / (2.0 * ratio * w)), 1.0, 2)
        self.assertAlmostEqual(analysis.CalculateMoments(vectors, "velocity").m0[0] / moments.m2[0], 1.0, 10)
        self.assertAlmostEqual(moments.crossing_rate[0], 2.0, 2)
        # Absolute acceleration: pi S0 w0 (1 + 4 z^2) / (2 z)
        absolute = analysis.CalculateMoments(vectors, "absolute_acceleration", base_values)
        self.assertAlmostEqual(absolute.m0[0] / (math.pi * w * (1.0 + 4.0 * ratio**2) / (2.0 * ratio)), 1.0, 2)
        self.assertAlmostEqual(analysis.CalculateDisplacementDeviations()[basis.utility.GetDofIndex(2, KM.DISPLACEMENT_X)], moments.standard_deviation[0], 10)
        with self.assertRaisesRegex(Exception, "need damping"): rv.RandomVibration(basis, 0.0, rv.RandomLoad.FromBaseAcceleration(basis, "X", density))

    def test_conventions(self):
        """The variance does not depend on the convention of the density"""
        f = np.linspace(0.0, 10.0, 101)
        g = 2.0 + f
        for sides, unit, points, values in (("one", "Hz", f, g), ("two", "Hz", f, 0.5 * g), ("one", "rad/s", 2.0 * math.pi * f, g / (2.0 * math.pi)), ("two", "rad/s", 2.0 * math.pi * f, g / (4.0 * math.pi))):
            self.assertAlmostEqual(rv.SpectralDensity(points, values, sides, unit).CalculateMoments().m0, 70.0, 8)
        # Straight line in a log-log plot
        density = rv.SpectralDensity([1.0, 100.0], [4.0, 0.04], interpolation="logarithmic")
        np.testing.assert_allclose(density([0.5, 1.0, 10.0, 100.0, 101.0]), [0.0, 4.0, 0.4, 0.04, 0.0], atol=1.0e-12)

    def test_input_tables(self):
        """Variance of the wind and of the roads"""
        f = np.concatenate(([0.0], np.geomspace(1.0e-7, 1.0e4, 20001)))
        self.assertAlmostEqual(rv.CreateDavenportWindSpectrum(f, 25.0, 1.5).CalculateMoments().m0 / (6.0 * 1.5**2), 1.0, 2)
        self.assertAlmostEqual(rv.CreateKaimalWindSpectrum(f, 25.0, 1.5, 30.0).CalculateMoments().m0 / (105.0 / 33.0 * 1.5 * 1.5**2), 1.0, 2)
        self.assertAlmostEqual(rv.CreateVonKarmanWindSpectrum(f, 25.0, 4.0, 120.0).CalculateMoments().m0 / 16.0, 1.0, 2)
        # Integral in space between 0.01 and 10 cycles/m, for any speed
        for speed in (10.0, 30.0):
            f = speed * np.geomspace(0.01, 10.0, 20001)
            self.assertAlmostEqual(rv.CreateRoadSpectrum(f, speed, "C").CalculateMoments().m0 / (256.0e-6 * 0.01 * (100.0 - 0.1)), 1.0, 5)
        with self.assertRaisesRegex(Exception, "classes of the roads"): rv.CreateRoadSpectrum([1.0, 2.0], 10.0, "I")

    def test_correlated_loads(self):
        """Full correlation is the same as one load, and the force on a uniform mode of unit length is 2 l (1 - l (1 - exp(-1 / l))). The modal combination has all the cross terms, against a dense solution"""
        moduli, masses, ratio = [900.0, 500.0, 700.0], [2.0, 1.0, 3.0], 0.04
        _, model_part, basis = _create_basis(moduli, masses)
        density = rv.SpectralDensity([0.0, 3.0, 8.0], [1.0, 2.0, 0.5])
        positions = [basis.utility.GetDofIndex(i + 2, KM.DISPLACEMENT_X) for i in range(3)]
        vectors = np.zeros((3, basis.modes.shape[1]))
        for i in range(3): vectors[i, positions[i]] = i + 1.0
        full = rv.RandomVibration(basis, ratio, rv.RandomLoad(vectors, density, coherence=lambda f, d: np.ones(d.shape)))
        one = rv.RandomVibration(basis, ratio, rv.RandomLoad(vectors.sum(axis=0), density))
        np.testing.assert_allclose(full.CalculateDisplacementDeviations(), one.CalculateDisplacementDeviations(), rtol=1.0e-10)
        independent = rv.RandomVibration(basis, ratio, rv.RandomLoad(vectors, density))
        separate = [rv.RandomVibration(basis, ratio, rv.RandomLoad(vector, density)).CalculateDisplacementDeviations() for vector in vectors]
        np.testing.assert_allclose(independent.CalculateDisplacementDeviations()**2, np.sum(np.square(separate), axis=0), rtol=1.0e-10)

        # Dense solution with a complex coherence, a wave that goes through the loads
        points, speed = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.5, 0.0, 0.0]], 12.0
        x = np.array(points)[:, 0]
        wave = lambda f, d: np.exp(-0.2 * d - 2.0j * math.pi * f * (x[:, None] - x) / speed)
        analysis = rv.RandomVibration(basis, ratio, rv.RandomLoad(vectors, density, wave, points))
        m = np.diag(masses)
        k = np.array([[1400.0, -500.0, 0.0], [-500.0, 1200.0, -700.0], [0.0, -700.0, 700.0]])
        modes = basis.modes[:, positions].T / np.sqrt(basis.generalised_masses)
        used = [i for i in range(basis.number_of_modes) if np.abs(modes[:, i]).max() > 1.0e-10]
        c = m @ modes[:, used] @ np.diag(2.0 * ratio * basis.angular_frequencies[used]) @ modes[:, used].T @ m
        computed = analysis.CalculateDensity(analysis.GetDofs(3, [KM.DISPLACEMENT_X])[0])[:, 0]
        for i in range(0, len(analysis.frequencies), 97):
            f = analysis.frequencies[i]
            w = 2.0 * math.pi * f
            transfer = np.linalg.solve(k + 1.0j * w * c - w**2 * m, np.diag([1.0, 2.0, 3.0]))
            exact = (transfer @ (density(f) * wave(f, analysis.loads[0].distances)) @ transfer.conj().T)[1, 1].real
            self.assertAlmostEqual(computed[i] / exact if exact > 0.0 else 1.0, 1.0, 8)

        # Integral of exp(-|x1 - x2| / l) in two segments of unit length
        number = 400
        s = (np.arange(number) + 0.5) / number
        for length in (0.1, 0.5, 3.0):
            load = rv.RandomLoad(np.full((number, 1), 1.0 / number), lambda f: np.ones(len(f)), rv.CreateExponentialCoherence(length), np.column_stack((s, 0.0 * s, 0.0 * s)))
            total = load.CalculateDensityMatrices(np.array([1.0]))[0].real.sum() / number**2
            self.assertAlmostEqual(total / (2.0 * length * (1.0 - length * (1.0 - math.exp(-1.0 / length)))), 1.0, 3)

    def test_histories(self):
        """Deviation, peak factor and fatigue of long samples of a response: Davenport, and Dirlik against the rainflow cycles"""
        _, model_part, basis = _create_basis([900.0, 200.0], [2.0, 0.2])
        density = rv.SpectralDensity([0.0, 12.0], [1.0, 1.0])
        load = np.zeros(basis.modes.shape[1])
        load[basis.utility.GetDofIndex(3, KM.DISPLACEMENT_X)] = 1.0
        analysis = rv.RandomVibration(basis, 0.03, rv.RandomLoad(load, density))
        vectors = analysis.GetDofs(2, [KM.DISPLACEMENT_X])[0]
        # A force, with the stiffness, whose two modes are important
        response = rv.SpectralDensity(analysis.frequencies, analysis.CalculateDensity(900.0 * vectors)[:, 0])
        moments, duration = response.CalculateMoments(), 600.0
        self.assertLess(moments.irregularity, 0.97)
        curve = rv.CreateBasquinCurve(1.0e6, 4.0)
        deviations, maxima, damages = [], [], []
        for seed in range(12):
            times, history = response.GenerateHistory(duration, 0.01, seed)
            deviations.append(history.std())
            maxima.append(0.5 * (history.max() - history.min()) / moments.standard_deviation)
            damages.append(sum(count / curve(maximum - minimum) for minimum, maximum, count in SMA.CountRainflowCycles(history.tolist())))
        self.assertAlmostEqual(math.sqrt(np.mean(np.square(deviations))) / moments.standard_deviation, 1.0, 1)
        self.assertAlmostEqual(np.mean(maxima) / moments.CalculatePeakFactor(duration), 1.0, delta=0.05)
        dirlik, narrow = (rv.CalculateFatigueDamage(moments, duration, curve, method) for method in ("dirlik", "narrow_band"))
        self.assertAlmostEqual(np.mean(damages) / dirlik, 1.0, delta=0.12)
        self.assertGreater(narrow, dirlik)

    def test_fatigue(self):
        """Narrow band: v T / A (sqrt(2) rms)^m Gamma(1 + m / 2). Dirlik tends to it, and the curve of FatigueDamageModel gives the same one"""
        deviation, rate, duration = 50.0, 2.0, 3600.0
        w = 2.0 * math.pi * rate
        moments = rv.SpectralMoments(*(deviation**2 * w**n for n in (0, 1, 2, 4)))
        curve = rv.CreateBasquinCurve(1.0e15, 5.0)
        exact = rate * duration / 1.0e15 * (math.sqrt(2.0) * deviation)**5 * math.gamma(3.5)
        self.assertAlmostEqual(exact, 0.0423, 4)
        for method in ("narrow_band", "dirlik"): self.assertAlmostEqual(rv.CalculateFatigueDamage(moments, duration, curve, method) / exact, 1.0, 5)
        model = rv.CreateFatigueCurve(KM.Parameters("""{"curve_type" : "basquin", "coefficients" : [1.0e15], "exponents" : [5.0], "curve_variable" : "amplitude"}"""))
        self.assertAlmostEqual(rv.CalculateFatigueDamage(moments, duration, model, "narrow_band") / exact, 1.0, 5)
        # Band almost narrow
        f = np.linspace(1.9, 2.1, 101)
        narrow = rv.SpectralMoments.FromDensity(f, np.full(101, deviation**2 / 0.2))
        self.assertAlmostEqual(rv.CalculateFatigueDamage(narrow, duration, curve) / exact, 1.0, 1)
        self.assertEqual(rv.CalculateFatigueDamage(moments, duration, rv.CreateBasquinCurve(1.0e15, 5.0, 1000.0), "narrow_band"), 0.0)

    def test_stresses(self):
        """Solid bar: uniaxial stress E / L u, whose von Mises moments are the ones of the stress. And the process"""
        model = KM.Model()
        model_part = model.CreateModelPart("solid")
        for variable in (KM.DISPLACEMENT, KM.REACTION, KM.VOLUME_ACCELERATION): model_part.AddNodalSolutionStepVariable(variable)
        model_part.ProcessInfo[KM.DOMAIN_SIZE] = 3
        for i, (x, y, z) in enumerate([(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]): model_part.CreateNewNode(i + 1, 2.0 * x, y, z)
        for name in "XYZ": KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + name), KM.KratosGlobals.GetVariable("REACTION_" + name), model_part)
        properties = model_part.CreateNewProperties(1)
        for variable, value in ((KM.YOUNG_MODULUS, 1.0e6), (KM.POISSON_RATIO, 0.0), (KM.DENSITY, 10.0), (KM.CONSTITUTIVE_LAW, SMA.LinearElastic3DLaw())): properties.SetValue(variable, value)
        model_part.CreateNewElement("SmallDisplacementElement3D8N", 1, list(range(1, 9)), properties).Initialize(model_part.ProcessInfo)
        for node in model_part.Nodes:
            node.Fix(KM.DISPLACEMENT_Y)
            node.Fix(KM.DISPLACEMENT_Z)
            if node.X0 == 0.0: node.Fix(KM.DISPLACEMENT_X)
        _solve_eigenvalue_problem(model_part)
        basis = ModalBasis(model_part)
        density = """{"type" : "table", "frequencies" : [0.0, 200.0], "values" : [0.5, 0.5]}"""
        process = RandomVibrationProcess(model, KM.Parameters("""{"model_part_name" : "solid", "damping_ratios" : [0.02], "base_accelerations" : [{"direction" : "X", "density" : %s}], "stress_model_part_name" : "solid", "duration" : 1000.0,
            "fatigue_model" : {"curve_type" : "basquin", "coefficients" : [1.0e20], "exponents" : [5.0], "curve_variable" : "amplitude"}}""" % density))
        process.ExecuteFinalize()
        displacement = model_part.GetNode(7).GetValue(KM.DISPLACEMENT)[0]
        # Mode with the four nodes together: k = E / L, m = density L / 3
        w = math.sqrt(1.0e6 / 2.0 / (10.0 * 2.0 / 3.0))
        participation = 10.0 * 2.0 / 2.0 / (10.0 * 2.0 / 3.0)
        self.assertAlmostEqual(displacement / (participation * math.sqrt(0.5 / 4.0 / (2.0 * 0.02 * w**3))), 1.0, 2)
        element = model_part.GetElement(1)
        self.assertAlmostEqual(element.GetValue(SMA.VON_MISES_STRESS) / (1.0e6 / 2.0 * displacement), 1.0, 8)
        moments = process.results.CalculateMoments(5.0e5 * process.results.GetDofs(7, [KM.DISPLACEMENT_X])[0])
        damage = rv.CalculateFatigueDamage(rv.SpectralMoments(moments.m0[0], moments.m1[0], moments.m2[0], moments.m4[0]), 1000.0, rv.CreateBasquinCurve(1.0e20, 5.0))
        self.assertAlmostEqual(element.GetValue(SMA.FATIGUE_DAMAGE) / damage, 1.0, 6)
        self.assertAlmostEqual(element.GetValue(SMA.FATIGUE_LIFE) * damage / 1000.0, 1.0, 6)

        # Pure shear: sqrt(3) |t|, and the rms of a sum of two components with their covariance
        analysis, stresses = process.results, np.zeros((basis.number_of_modes, 2, 6))
        generator = np.random.default_rng(1)
        stresses[:, 0, 3], stresses[:, 1] = generator.standard_normal(basis.number_of_modes), generator.standard_normal((basis.number_of_modes, 6))
        moments = analysis.CalculateVonMisesMoments(stresses)
        self.assertAlmostEqual(moments.standard_deviation[0] / (math.sqrt(3.0) * analysis.CalculateMoments(stresses[:, 0, 3]).standard_deviation[0]), 1.0, 8)
        covariance = stresses[:, 1].T @ analysis.CalculateModalMoments()[0] @ stresses[:, 1]
        exact = covariance[0, 0] + covariance[1, 1] + covariance[2, 2] - covariance[0, 1] - covariance[1, 2] - covariance[0, 2] + 3.0 * np.trace(covariance[3:, 3:])
        self.assertAlmostEqual(moments.m0[1] / exact, 1.0, 10)

    def test_wind_process(self):
        """Forces in the nodes of a beam with the coherence of the wind"""
        model = KM.Model()
        model_part = _create_beam(model)
        _solve_eigenvalue_problem(model_part, 6)
        results = {}
        for coherence in ("""{"type" : "none"}""", """{"type" : "davenport", "decay" : 10.0, "mean_speed" : 20.0}""", """{"type" : "full"}"""):
            process = RandomVibrationProcess(model, KM.Parameters("""{"model_part_name" : "%s", "damping_ratios" : [0.02], "maximum_frequency" : 30.0, "forces" : [{"model_part_name" : "%s", "variable" : "DISPLACEMENT_Y", "values" : [100.0],
                "density" : {"type" : "kaimal", "mean_speed" : 20.0, "friction_velocity" : 1.5, "maximum_frequency" : 30.0}, "coherence" : %s}]}""" % (model_part.Name, model_part.Name, coherence)))
            process.ExecuteFinalize()
            results[coherence] = model_part.GetNode(21).GetValue(KM.DISPLACEMENT)[1]
        none, davenport, full = results.values()
        self.assertTrue(0.0 < none < davenport < full)
        self.assertEqual(model_part.GetNode(1).GetValue(KM.DISPLACEMENT)[1], 0.0)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
