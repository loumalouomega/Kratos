import json
import math
import os

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.fatigue_usage import CalculateElasticPlasticFactor, CalculateRange, CalculateRatchetLimit, FatigueUsageCalculator
from KratosMultiphysics.StructuralMechanicsApplication.stress_categorization_process import Factory
from KratosMultiphysics.StructuralMechanicsApplication.stress_linearization import CalculateTresca, StressLine, StressLinearization

CURVE = {"curve_type" : "table", "table" : [[100.0, 1.0e6], [200.0, 1.0e5], [1000.0, 1.0e3]]}


def _get_lame(radii, a=1.0, b=2.0, pressure=1.0):
    """Radial, longitudinal (plane strain with nu = 0) and hoop stresses of a cylinder with inner pressure"""
    c, r = pressure * a**2 / (b**2 - a**2), np.asarray(radii, dtype=float)
    return c * (1.0 - (b / r)**2), 0.0 * r, c * (1.0 + (b / r)**2)


def _create_cylinder(number=16, second_material=False):
    """Axisymmetric wall, 1 < x < 2, with the Gauss stresses of a linear elastic solution under inner pressure"""
    model = KM.Model()
    model_part = model.CreateModelPart("wall")
    for variable in (KM.DISPLACEMENT, KM.REACTION, KM.VOLUME_ACCELERATION): model_part.AddNodalSolutionStepVariable(variable)
    model_part.ProcessInfo[KM.DOMAIN_SIZE] = 2
    height, rows = 0.25, max(1, number // 4)
    for j in range(rows + 1):
        for i in range(number + 1): model_part.CreateNewNode(j * (number + 1) + i + 1, 1.0 + i / number, height * j / rows, 0.0)
    for index in (1, 2):
        properties = model_part.CreateNewProperties(index)
        for variable, value in ((KM.YOUNG_MODULUS, 1000.0), (KM.POISSON_RATIO, 0.0), (KM.THICKNESS, 1.0), (KM.DENSITY, 0.0), (KM.CONSTITUTIVE_LAW, SMA.LinearElasticAxisym2DLaw())): properties.SetValue(variable, value)
    for j in range(rows):
        for i in range(number):
            first = j * (number + 1) + i + 1
            model_part.CreateNewElement("AxisymSmallDisplacementElement2D4N", j * number + i + 1, [first, first + 1, first + number + 2, first + number + 1], model_part.GetProperties()[2 if second_material and i >= number // 2 else 1])
    for name in "XY": KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + name), KM.KratosGlobals.GetVariable("REACTION_" + name), model_part)
    for node in model_part.Nodes: node.Fix(KM.DISPLACEMENT_Y)
    for j in range(rows):
        first = j * (number + 1) + 1
        model_part.CreateNewCondition("AxisymLineLoadCondition2D2N", j + 1, [first + number + 1, first], model_part.GetProperties()[1])
    strategy = KM.ResidualBasedLinearStrategy(model_part, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver()), False, False, False, False)
    strategy.SetEchoLevel(0)
    strategy.Initialize()
    return model, model_part, strategy


def _solve(model_part, strategy, pressure, time):
    model_part.CloneTimeStep(time)
    for condition in model_part.Conditions: condition.SetValue(SMA.LINE_LOAD, KM.Vector([pressure, 0.0, 0.0]))
    strategy.Solve()


class TestStressCategorization(KratosUnittest.TestCase):
    def test_linearization(self):
        rng = np.random.default_rng(1)
        positions = np.array([0.0, 0.1, 0.35, 0.8, 1.0, 1.7])
        # A linear field does not change, also with several times
        first, last = rng.normal(size=(2, 3, 6))
        stresses = first[:, None, :] + (positions / 1.7)[None, :, None] * (last - first)[:, None, :]
        result = StressLinearization(positions + 5.0, stresses)
        np.testing.assert_allclose(result.linear[:, 0], first, atol=1.0e-13)
        np.testing.assert_allclose(result.linear[:, 1], last, atol=1.0e-13)
        np.testing.assert_allclose(result.peak, 0.0, atol=1.0e-13)
        # Any other one has the same force and moment as its linear part
        stresses = rng.normal(size=(6, 6))
        fine = np.linspace(0.0, 1.7, 17001)
        values = np.array([np.interp(fine, positions, column) for column in stresses.T])
        result = StressLinearization(positions, stresses)
        np.testing.assert_allclose(result.membrane, np.trapezoid(values, fine) / 1.7, atol=1.0e-6)
        np.testing.assert_allclose(result.bending, 6.0 / 1.7**2 * np.trapezoid(values * (fine - 0.85), fine), atol=1.0e-6)
        # Thick cylinder
        radii = np.linspace(1.0, 2.0, 2001)
        stresses = np.zeros((2001, 6))
        stresses[:, 0], stresses[:, 1], stresses[:, 2] = _get_lame(radii)
        result = StressLinearization(radii, stresses)
        self.assertAlmostEqual(stresses[0, 2], 5.0 / 3.0, delta=1.0e-12)
        self.assertAlmostEqual(result.membrane[2], 1.0, delta=1.0e-6)
        self.assertAlmostEqual(result.linear[0, 2], 1.0 + 4.0 * 1.5 - 8.0 * math.log(2.0), delta=1.0e-6)
        self.assertAlmostEqual(result.linear[0, 2], 1.4548, delta=5.0e-5)
        for arguments in (([0.0], np.zeros((1, 6))), ([0.0, 0.0], np.zeros((2, 6))), ([0.0, 1.0], np.zeros((3, 6)))):
            with self.assertRaises(ValueError): StressLinearization(*arguments)

    def test_tresca_and_ranges(self):
        self.assertAlmostEqual(CalculateTresca([3.0, -1.0, 0.0, 0.0, 0.0, 0.0]), 4.0, delta=1.0e-14)
        self.assertAlmostEqual(CalculateTresca([0.0, 0.0, 0.0, 0.0, 2.0, 0.0]), 4.0, delta=1.0e-14)
        # A uniaxial stress that turns: its norm does not change, and the range is the one of the components
        angle = np.linspace(0.0, math.pi, 181)
        c, s = np.cos(angle), np.sin(angle)
        history = 100.0 * np.array([c * c, s * s, 0.0 * c, c * s, 0.0 * c, 0.0 * c]).T
        np.testing.assert_allclose(CalculateTresca(history), 100.0, rtol=1.0e-12)
        self.assertAlmostEqual(CalculateRange(history), 200.0, delta=1.0e-9)
        self.assertAlmostEqual(CalculateRange(history[:46]), 100.0 * math.sqrt(2.0), delta=1.0e-9)
        # Elastic-plastic factor
        for ratio, factor in ((0.5, 1.0), (1.0, 1.0), (2.0, 3.0), (3.0, 5.0), (7.0, 5.0)): self.assertAlmostEqual(CalculateElasticPlasticFactor(3.0 * 150.0 * ratio, 150.0, 3.0, 0.2), factor, delta=1.0e-12)
        # Bree
        for pressure, limit in ((0.25, 4.0), (0.5, 2.0), (0.75, 1.0), (1.0, 0.0), (0.0, math.inf)): self.assertEqual(CalculateRatchetLimit(pressure), limit)

    def test_usage(self):
        def uniaxial(*values): return np.array([[value, 0.0, 0.0, 0.0, 0.0, 0.0] for value in values])
        # Event A, from 0 to 400, 1000 cycles. B, from 0 to -200, 4000 cycles. The pair has the range 600 in 1000 cycles, and the rest of B 200
        events = [("A", 1000, uniaxial(0.0, 400.0)), ("B", 4000, uniaxial(0.0, -200.0))]
        results = []
        for order in (1, -1):
            calculator = FatigueUsageCalculator(1000.0, 3.0, 0.2, 200.0e3, CURVE)
            for name, cycles, stress in events[::order]: calculator.AddEvent(name, cycles, stress, stress)
            usage, pairs = calculator.Calculate()
            slope = math.log(100.0) / math.log(5.0)
            self.assertAlmostEqual(usage, 1000.0 / (1.0e5 * 1.5**-slope) + 3000.0 / 1.0e6, delta=1.0e-12)
            self.assertEqual([pair["events"] for pair in pairs], [["A", "B"], ["B", "B"]])
            results.append(usage)
        self.assertEqual(*results)
        # The points of the curve, with the modulus of the curve and the plastic factor
        for amplitude, cycles in CURVE["table"]:
            calculator = FatigueUsageCalculator(1.0e4, 3.0, 0.2, 180.0e3, CURVE, 200.0e3)
            stress = uniaxial(0.0, 2.0 * amplitude * 180.0 / 200.0)
            calculator.AddEvent("only", 10, stress, stress)
            self.assertAlmostEqual(calculator.Calculate()[0] * cycles / 10.0, 1.0, delta=1.0e-9)
        calculator = FatigueUsageCalculator(100.0, 3.0, 0.2, 1.0, CURVE)
        calculator.AddEvent("plastic", 1, uniaxial(0.0, 600.0), uniaxial(0.0, 700.0))
        np.testing.assert_allclose(calculator.CalculateAmplitude(0, 0), (600.0, 700.0, 3.0, 1050.0), rtol=1.0e-12)
        # Under the curve there is not damage, and random events do not depend on the order
        calculator = FatigueUsageCalculator(1.0e4, 3.0, 0.2, 1.0, CURVE)
        calculator.AddEvent("small", 10**9, uniaxial(0.0, 100.0), uniaxial(0.0, 100.0))
        self.assertEqual(calculator.Calculate()[0], 0.0)
        rng = np.random.default_rng(3)
        histories = [(str(i), int(rng.integers(1, 1000)), 300.0 * rng.normal(size=(4, 6))) for i in range(6)]
        values = []
        for seed in range(4):
            calculator = FatigueUsageCalculator(1.0e4, 3.0, 0.2, 1.0, CURVE)
            for i in np.random.default_rng(seed).permutation(6): calculator.AddEvent(*histories[i], histories[i][2])
            values.append(calculator.Calculate()[0])
        np.testing.assert_allclose(values, values[0], rtol=1.0e-12)
        with self.assertRaisesRegex(ValueError, "repeated"): calculator.AddEvent(*histories[0], histories[0][2])

    def test_line(self):
        errors = []
        for number in (8, 16):
            model, model_part, strategy = _create_cylinder(number)
            _solve(model_part, strategy, 1.0, 1.0)
            line = StressLine(model_part, [1.0, 0.11, 0.0], [2.0, 0.11, 0.0], 41)
            radial, longitudinal, hoop = _get_lame(1.0 + line.positions)
            stresses = line.GetStresses()
            errors.append(max(np.abs(stresses[:, 2] - hoop).max(), np.abs(stresses[:, 0] - radial).max()))
            np.testing.assert_allclose(stresses[:, 3:], 0.0, atol=1.0e-2)
        self.assertLess(errors[1], 0.35 * errors[0])
        self.assertLess(errors[1], 0.02)
        # Only one material
        model, model_part, strategy = _create_cylinder(8, True)
        with self.assertRaisesRegex(RuntimeError, "several materials"): StressLine(model_part, [1.0, 0.11, 0.0], [2.0, 0.11, 0.0])
        line = StressLine(model_part, [1.0, 0.11, 0.0], [1.5, 0.11, 0.0])
        self.assertEqual({element.Properties.Id for element in line.elements}, {1})
        with self.assertRaisesRegex(RuntimeError, "not in any element"): StressLine(model_part, [1.0, 0.11, 0.0], [2.5, 0.11, 0.0])

    def test_process(self):
        model, model_part, strategy = _create_cylinder(16)
        name = "stress_categorization.json"
        settings = KM.Parameters(json.dumps({"Parameters" : {"model_part_name" : "wall", "lines" : [{"name" : "middle", "start_point" : [1.0, 0.125, 0.0], "end_point" : [2.0, 0.125, 0.0]}], "sampling_points" : 41, "design_stress" : 150.0, "yield_stress" : 300.0,
            "primary_load_cases" : [{"name" : "design", "interval" : [0.5, 1.5]}], "events" : [{"name" : "start", "interval" : [0.0, 1.1], "cycles" : 100}, {"name" : "test", "interval" : [1.9, 3.0], "cycles" : 10}],
            "thermal_ratchet" : {"events" : ["test"]}, "fatigue_curve" : CURVE, "output_file_name" : name}}))
        process = Factory(settings, model)
        _solve(model_part, strategy, 0.0, 0.0)
        process.ExecuteBeforeSolutionLoop()
        for time, pressure in ((0.01, 0.0), (1.0, 100.0), (2.0, 0.0), (3.0, 130.0)):
            _solve(model_part, strategy, pressure, time)
            process.ExecuteFinalizeSolutionStep()
        process.ExecuteFinalize()
        result = process.results["middle"]
        # By hand, for the pressure 1: membrane hoop 1, and radial mean of -1/3 (4 / r^2 - 1): -1/3. Linear parts at the bore
        radial_bending = 6.0 / 3.0 * (0.0 - 4.0 * (math.log(2.0) - 0.75)) # 6 integral (r - 1.5) s dr
        membrane = 1.0 + 1.0 / 3.0
        both = (1.0 + 6.0 - 8.0 * math.log(2.0)) - (-1.0 / 3.0 - radial_bending)
        primary = result["primary"]["design"]
        self.assertAlmostEqual(primary["membrane"]["value"] / (100.0 * membrane), 1.0, delta=5.0e-3)
        self.assertTrue(primary["membrane"]["is_satisfied"])
        self.assertAlmostEqual(primary["membrane_and_bending"]["value"] / (100.0 * both), 1.0, delta=5.0e-3)
        self.assertEqual(primary["membrane_and_bending"]["limit"], 225.0)
        self.assertEqual(primary["membrane_and_bending"]["is_satisfied"], 100.0 * both <= 225.0)
        self.assertAlmostEqual(result["range"]["value"] / (130.0 * both), 1.0, delta=5.0e-3)
        self.assertAlmostEqual(result["thermal_ratchet"]["limit"] / (300.0 / (100.0 * membrane / 300.0)), 1.0, delta=5.0e-3)
        # Total stress in the bore: Tresca 8/3 p. The largest range is of the test, with both events from zero
        pairs = result["fatigue"]["start"]["pairs"]
        self.assertAlmostEqual(pairs[0]["total_range"] / (130.0 * 8.0 / 3.0), 1.0, delta=1.0e-2)
        self.assertEqual([pair["cycles"] for pair in pairs], [10, 100])
        self.assertAlmostEqual(result["fatigue"]["start"]["value"], sum(pair["usage"] for pair in pairs), delta=1.0e-15)
        self.assertGreater(result["fatigue"]["start"]["value"], result["fatigue"]["end"]["value"])
        with open(name) as file: written = json.load(file)
        os.remove(name)
        self.assertEqual(written["middle"]["primary"], result["primary"])

    def test_line_output_of_conditions(self):
        """line_output_process refused the conditions"""
        from KratosMultiphysics.line_output_process import LineOutputProcess
        model, model_part, strategy = _create_cylinder(8)
        settings = KM.Parameters("""{"model_part_name" : "wall", "entity_type" : "condition", "start_point" : [1.0, 0.0, 0.0], "end_point" : [1.0, 0.25, 0.0], "output_variables" : ["DISPLACEMENT"], "output_file_settings" : {"file_name" : "line_of_conditions"}}""")
        LineOutputProcess(model, settings)
        settings = KM.Parameters("""{"model_part_name" : "wall", "entity_type" : "face", "start_point" : [1.0, 0.0, 0.0], "end_point" : [1.0, 0.25, 0.0], "output_variables" : ["DISPLACEMENT"]}""")
        with self.assertRaisesRegex(Exception, "entity_type"): LineOutputProcess(model, settings)


if __name__ == "__main__":
    KratosUnittest.main()
