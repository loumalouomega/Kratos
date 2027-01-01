import math
import random

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.fatigue_process import FatigueProcess


def _ranges(cycles):
    counts = {}
    for minimum, maximum, count in cycles: counts[maximum - minimum] = counts.get(maximum - minimum, 0.0) + count
    return counts


def _model(settings):
    return SMA.FatigueDamageModel(KM.Parameters(settings))


# Steel with values of the usual order. MPa
strain_life = """"curve_type" : "strain_life", "curve_variable" : "amplitude", "young_modulus" : 200000.0, "fatigue_strength_coefficient" : 900.0, "fatigue_strength_exponent" : -0.1,
    "fatigue_ductility_coefficient" : 0.5, "fatigue_ductility_exponent" : -0.6, "cyclic_strength_coefficient" : 1000.0, "cyclic_hardening_exponent" : 0.16"""


class TestRainflow(KratosUnittest.TestCase):

    def test_astm_example(self):
        """ASTM E1049, section 5.4.4"""
        history = [-2.0, 1.0, -3.0, 5.0, -1.0, 3.0, -4.0, 4.0, -2.0]
        expected = {3.0 : 0.5, 4.0 : 1.5, 6.0 : 0.5, 8.0 : 1.0, 9.0 : 0.5}
        self.assertEqual(_ranges(SMA.CountRainflowCycles(history)), expected)
        # With intermediate points, which are not turning points, and repeated values
        refined = [history[0]]
        for a, b in zip(history[:-1], history[1:]): refined += [a + (b - a) * i / 8.0 for i in range(1, 9)] + [b]
        self.assertEqual(_ranges(SMA.CountRainflowCycles(refined)), expected)

    def test_repeated_history(self):
        history = [0.0, 40.0, -10.0, 60.0, 20.0, 50.0, 30.0, 80.0, -70.0, 30.0, -50.0, 20.0, -30.0, 25.0, 0.0]
        cycles = SMA.CountRainflowCycles(history, "repeat")
        self.assertEqual(len(cycles), 7)
        self.assertEqual(max(_ranges(cycles)), 150.0)
        self.assertTrue(all(count == 1.0 for _, _, count in cycles))
        # The same as the cycles of one more repetition of the history
        once, twice = _ranges(SMA.CountRainflowCycles(history * 5, "repeat")), _ranges(cycles)
        self.assertEqual(once, {r : 5.0 * c for r, c in twice.items()})

    def test_random_histories(self):
        """Properties of the counting: number of turning points, noise and a naive implementation of the standard"""
        def astm(history):
            points = [history[0]]
            for i in range(1, len(history) - 1):
                if (history[i] - history[i - 1]) * (history[i + 1] - history[i]) < 0.0: points.append(history[i])
            points.append(history[-1])
            stack, counts = [], {}
            add = lambda r, c: counts.__setitem__(r, counts.get(r, 0.0) + c)
            for point in points:
                stack.append(point)
                while len(stack) > 2:
                    x, y = abs(stack[-1] - stack[-2]), abs(stack[-2] - stack[-3])
                    if x < y: break
                    if len(stack) == 3:
                        add(y, 0.5)
                        stack.pop(0)
                    else:
                        add(y, 1.0)
                        del stack[-3:-1]
            for a, b in zip(stack[:-1], stack[1:]): add(abs(a - b), 0.5)
            return counts

        generator = random.Random(3)
        for _ in range(50):
            # Integer values, to have repeated ranges
            history = [float(generator.randint(-20, 20))]
            while len(history) < 200:
                value = float(generator.randint(-20, 20))
                if value != history[-1]: history.append(value)
            self.assertEqual(_ranges(SMA.CountRainflowCycles(history)), astm(history))
        # The noise smaller than the limit does not change the number of cycles
        smooth = [100.0 * math.sin(2.0 * math.pi * i / 40.0) for i in range(401)]
        noisy = [value + generator.uniform(-1.0, 1.0) for value in smooth]
        total = lambda *arguments: sum(count for _, _, count in SMA.CountRainflowCycles(*arguments))
        self.assertGreater(total(noisy), total(smooth))
        self.assertEqual(total(noisy, "half_cycles", 2.5), total(smooth))


class TestFatigueDamageModel(KratosUnittest.TestCase):

    def test_stress_life(self):
        model = _model("""{"coefficients" : [1.0e12], "exponents" : [3.0], "fatigue_limit" : 20.0}""")
        self.assertAlmostEqual(model.CalculateCyclesToFailure(-50.0, 50.0), 1.0e6, 6)
        self.assertEqual(model.CalculateCyclesToFailure(0.0, 20.0), math.inf)
        history = [0.0, 100.0] * 1000 + [0.0]
        self.assertAlmostEqual(model.CalculateDamage(SMA.CountRainflowCycles(history)), 1.0e-3, 12)
        # Two slopes, with the change at 5 million cycles
        limit = (1.0e12 / 5.0e6)**(1.0 / 3.0)
        model = _model("""{"coefficients" : [1.0e12, %.16e], "exponents" : [3.0, 5.0], "notch_factor" : 2.0}""" % (5.0e6 * limit**5))
        self.assertAlmostEqual(model.CalculateCyclesToFailure(0.0, 50.0), 1.0e6, 6)
        self.assertAlmostEqual(model.CalculateCyclesToFailure(0.0, 0.25 * limit) / (5.0e6 * 2.0**5), 1.0, 9)
        # Table
        model = _model("""{"curve_type" : "table", "table" : [[200.0, 1.0e5], [100.0, 1.0e6], [50.0, 1.0e8]]}""")
        self.assertAlmostEqual(model.CalculateCyclesToFailure(0.0, 100.0), 1.0e6, 5)
        self.assertAlmostEqual(model.CalculateCyclesToFailure(0.0, 50.0 * math.sqrt(2.0)) / 1.0e7, 1.0, 9)
        self.assertAlmostEqual(model.CalculateCyclesToFailure(0.0, 400.0) / 1.0e4, 1.0, 9)
        self.assertEqual(model.CalculateCyclesToFailure(0.0, 49.0), math.inf)
        with self.assertRaisesRegex(Exception, "must decrease"): _model("""{"curve_type" : "table", "table" : [[200.0, 1.0e5], [100.0, 1.0e4]]}""")
        with self.assertRaisesRegex(Exception, "is not an option"): _model("""{"curve_type" : "other"}""")

    def test_mean_stress(self):
        """Amplitude of 100 with mean 100 and the equivalent amplitude without mean"""
        for correction, equivalent in (("none", 100.0), ("goodman", 100.0 / (1.0 - 0.2)), ("gerber", 100.0 / (1.0 - 0.04)), ("morrow", 100.0 / (1.0 - 0.1)), ("smith_watson_topper", 100.0 * math.sqrt(2.0))):
            model = _model("""{"curve_variable" : "amplitude", "coefficients" : [1.0e12], "exponents" : [4.0], "mean_correction" : "%s", "ultimate_stress" : 500.0, "fatigue_strength_coefficient" : 1000.0}""" % correction)
            with self.subTest(correction=correction):
                self.assertAlmostEqual(model.CalculateCyclesToFailure(0.0, 200.0) / (1.0e12 * equivalent**-4), 1.0, 12)
                self.assertAlmostEqual(model.CalculateCyclesToFailure(-100.0, 100.0) / 1.0e4, 1.0, 12)
                if correction == "smith_watson_topper": self.assertEqual(model.CalculateCyclesToFailure(-200.0, 0.0), math.inf)
                else: self.assertAlmostEqual(model.CalculateCyclesToFailure(-200.0, 0.0) / 1.0e4, 1.0, 12)
                if correction == "goodman": self.assertEqual(model.CalculateCyclesToFailure(400.0, 700.0), 0.0)

    def test_strain_life(self):
        E, sf, b, ef, c, K, n = 200000.0, 900.0, -0.1, 0.5, -0.6, 1000.0, 0.16
        for reversals in (1.0e2, 1.0e4, 1.0e7):
            amplitude = sf / E * reversals**b + ef * reversals**c
            self.assertAlmostEqual(_model('{"history_type" : "strain", %s}' % strain_life).CalculateCyclesToFailure(-amplitude, amplitude) / (0.5 * reversals), 1.0, 9)

        # Notch. The local stress and strain are in the cyclic curve, and their product is the one of the elastic values
        stress = 400.0
        strain = stress / E + (stress / K)**(1.0 / n)
        nominal = math.sqrt(stress * strain * E) / 2.5
        model = _model('{"notch_factor" : 2.5, %s}' % strain_life)
        life = model.CalculateCyclesToFailure(-nominal, nominal)
        self.assertAlmostEqual((sf / E * (2.0 * life)**b + ef * (2.0 * life)**c) / strain, 1.0, 9)

        # From zero to the maximum: the local mean stress is much smaller than the elastic one, because of the plasticity
        def solve(function, lower, upper):
            for _ in range(200):
                middle = 0.5 * (lower + upper)
                lower, upper = (middle, upper) if function(middle) < 0.0 else (lower, middle)
            return middle
        maximum = 700.0
        smax = solve(lambda s: s * (s / E + (s / K)**(1.0 / n)) - maximum**2 / E, 0.0, maximum)
        ds = solve(lambda s: s * (s / E + 2.0 * (0.5 * s / K)**(1.0 / n)) - maximum**2 / E, 0.0, maximum)
        ea, sm = 0.5 * (ds / E + 2.0 * (0.5 * ds / K)**(1.0 / n)), smax - 0.5 * ds
        self.assertTrue(0.0 < sm < 0.5 * maximum)
        life = _model('{"mean_correction" : "morrow", %s}' % strain_life).CalculateCyclesToFailure(0.0, maximum)
        self.assertAlmostEqual(((sf - sm) / E * (2.0 * life)**b + ef * (2.0 * life)**c) / ea, 1.0, 9)
        life = _model('{"mean_correction" : "smith_watson_topper", %s}' % strain_life).CalculateCyclesToFailure(0.0, maximum)
        self.assertAlmostEqual((sf**2 / E * (2.0 * life)**(2.0 * b) + sf * ef * (2.0 * life)**(b + c)) / (smax * ea), 1.0, 9)

    def test_nonlinear_accumulation(self):
        """Two levels: n2 / N2 = 1 - (n1 / N1)^((1 - alpha_2) / (1 - alpha_1))"""
        limit, ultimate = 100.0, 800.0
        model = _model("""{"curve_variable" : "amplitude", "coefficients" : [1.0e12], "exponents" : [4.0], "fatigue_limit" : 100.0, "ultimate_stress" : 800.0, "accumulation" : "chaboche"}""")
        linear = _model("""{"curve_variable" : "amplitude", "coefficients" : [1.0e12], "exponents" : [4.0], "fatigue_limit" : 100.0}""")
        exponent = lambda s: (s - limit) / (ultimate - s)
        fractions = []
        for first, second in ((400.0, 200.0), (200.0, 400.0)):
            N1, N2 = (linear.CalculateCyclesToFailure(-s, s) for s in (first, second))
            fraction = 1.0 - 0.3**(exponent(second) / exponent(first))
            cycles = lambda factor: [(-first, first, 0.3 * N1), (-second, second, factor * fraction * N2)]
            self.assertAlmostEqual(model.CalculateDamage(cycles(1.0 + 1.0e-12)), 1.0, 3)
            self.assertLess(model.CalculateDamage(cycles(0.99)), 0.999)
            fractions.append(0.3 + fraction)
        # High and low: less than the sum of Miner. Low and high: more
        self.assertLess(fractions[0], 1.0)
        self.assertGreater(fractions[1], 1.0)
        # Constant amplitude, one by one or all at the same time
        N = linear.CalculateCyclesToFailure(-500.0, 500.0)
        self.assertAlmostEqual(model.CalculateDamage([(-500.0, 500.0, 0.5)] * int(N)), model.CalculateDamage([(-500.0, 500.0, 0.5 * int(N))]), 9)


class TestFatigueAnalysis(KratosUnittest.TestCase):

    def _create_model_part(self):
        """Plane stress, with a stress that changes in the plane"""
        model = KM.Model()
        model_part = model.CreateModelPart("Main")
        for variable in (KM.DISPLACEMENT, KM.VOLUME_ACCELERATION, KM.PRESSURE): model_part.AddNodalSolutionStepVariable(variable)
        model_part.ProcessInfo[KM.DOMAIN_SIZE] = 2
        properties = model_part.CreateNewProperties(1)
        properties[KM.YOUNG_MODULUS], properties[KM.POISSON_RATIO], properties[KM.THICKNESS] = 200000.0, 0.3, 1.0
        properties[KM.CONSTITUTIVE_LAW] = SMA.LinearElasticPlaneStress2DLaw()
        for j in range(3):
            for i in range(3): model_part.CreateNewNode(3 * j + i + 1, 1.0 * i, 1.0 * j, 0.0)
        for j in range(2):
            for i in range(2): model_part.CreateNewElement("SmallDisplacementElement2D4N", 2 * j + i + 1, [3 * j + i + 1, 3 * j + i + 2, 3 * j + i + 5, 3 * j + i + 4], properties)
        for element in model_part.Elements: element.Initialize(model_part.ProcessInfo)
        return model, model_part

    @staticmethod
    def _set_displacement(model_part, factors):
        for node in model_part.Nodes:
            first = [0.001 * node.X, -0.0003 * node.Y, 0.0]
            second = [0.0004 * node.X * node.Y, 0.0002 * node.X**2, 0.0]
            node.SetSolutionStepValue(KM.DISPLACEMENT, [factors[0] * a + factors[1] * b for a, b in zip(first, second)])

    def test_process_and_superposition(self):
        generator = random.Random(5)
        factors = [[generator.uniform(-1.0, 1.0), generator.uniform(-1.0, 1.0)] for _ in range(100)]
        model, model_part = self._create_model_part()
        settings = """{"stress_measure" : "%s", "damage_settings" : {"coefficients" : [1.0e12], "exponents" : [3.0]}}"""
        for measure in ("signed_von_mises", "signed_tresca", "maximum_principal", "yy"):
            process_settings = KM.Parameters("""{"model_part_name" : "Main"}""")
            process_settings.AddValue("fatigue_settings", KM.Parameters(settings % measure))
            process = FatigueProcess(model, process_settings)
            self._set_displacement(model_part, [0.0, 0.0])
            process.ExecuteBeforeSolutionLoop()
            histories = [[] for _ in range(16)]
            for factor in factors:
                self._set_displacement(model_part, factor)
                process.ExecuteFinalizeSolutionStep()
                for e, element in enumerate(model_part.Elements):
                    for p, stress in enumerate(element.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, model_part.ProcessInfo)): histories[4 * e + p].append(stress[1])
            process.ExecuteBeforeOutputStep()
            process.ExecuteFinalize()
            damages = [element.GetValue(SMA.FATIGUE_DAMAGE) for element in model_part.Elements]
            self.assertAlmostEqual(max(damages) / process.maximum_damage, 1.0, 12)
            self.assertGreater(min(damages), 0.0)
            self.assertAlmostEqual(model_part.GetElement(2).GetValue(SMA.FATIGUE_LIFE) * damages[1], 1.0, 12)
            if measure == "yy":
                damage_model = _model("""{"coefficients" : [1.0e12], "exponents" : [3.0]}""")
                for e in range(4):
                    expected = max(damage_model.CalculateDamage(SMA.CountRainflowCycles([0.0] + histories[4 * e + p])) for p in range(4))
                    self.assertAlmostEqual(damages[e] / expected, 1.0, 10)

            # The same with unit cases
            utility = SMA.FatigueAnalysisUtility(model_part, KM.Parameters(settings % measure))
            for i in range(2):
                self._set_displacement(model_part, [1.0 - i, i])
                utility.StoreUnitCase()
            utility.AddCombinations(KM.Matrix([[0.0, 0.0]] + factors))
            self.assertAlmostEqual(utility.CalculateDamage() / process.maximum_damage, 1.0, 10)

    def test_nodes(self):
        _, model_part = self._create_model_part()
        utility = SMA.FatigueAnalysisUtility(model_part, KM.Parameters("""{"location" : "nodes", "variable" : "PRESSURE", "residue" : "repeat", "damage_settings" : {"coefficients" : [1.0e12], "exponents" : [3.0]}}"""))
        for step in range(11):
            for node in model_part.Nodes: node.SetSolutionStepValue(KM.PRESSURE, 10.0 * node.Id * (step % 2))
            utility.Update()
        self.assertAlmostEqual(utility.CalculateDamage(), 5.0 * 90.0**3 / 1.0e12, 15)
        for node in model_part.Nodes: self.assertAlmostEqual(node.GetValue(SMA.FATIGUE_DAMAGE) / (5.0 * (10.0 * node.Id)**3 / 1.0e12), 1.0, 10)

    def test_safe_vibration(self):
        _, model_part = self._create_model_part()
        # Uniaxial stress of 200 MPa for the unit factor
        for rule, expected in (("goodman", 35.32), ("gerber", 46.18)):
            utility = SMA.FatigueAnalysisUtility(model_part, KM.Parameters("""{"damage_settings" : {"coefficients" : [1.0], "exponents" : [3.0]}}"""))
            for stress in (307.71, 9.80, -9.80):
                self._set_displacement(model_part, [stress / 200.0, 0.0])
                utility.StoreUnitCase()
            self.assertAlmostEqual(utility.CalculateSafeVibrationAmplitude([1.0, 0.0], 500.0, 1000.0, rule), expected, 1)
            self.assertAlmostEqual(utility.CalculateSafeVibrationAmplitude([0.5, 1.5], 500.0, 1000.0, rule), 0.5 * expected, 1)
            self.assertAlmostEqual(model_part.GetElement(3).GetValue(SMA.VIBRATION_SAFE_AMPLITUDE), 0.5 * expected, 1)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
