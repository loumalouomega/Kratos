import json
import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication import concrete_beam_verification_process, reinforcement_verification_process
from KratosMultiphysics.StructuralMechanicsApplication.load_combination_envelope import LoadCombinationEnvelope

import test_reinforcement_design as design
from beam_test_utilities import CreateBeam, CreateBeamStrategy, SolveStep
from test_reinforcement_design import FCD, FYD, _section_settings, _utility

AREAS = ("x_top", "y_top", "x_bottom", "y_bottom")


def _verification(**others):
    settings = KM.Parameters("""{"limit_state" : "ultimate"}""")
    settings.AddValue("section", _section_settings(**others))
    return SMA.ReinforcementVerificationUtility(KM.Model().CreateModelPart("empty"), settings)


class TestInteractionCurve(KratosUnittest.TestCase):
    top, bottom, height, modulus = 2.0e-3, 1.2e-3, 0.5, 2.0e11

    def setUp(self):
        self.section = SMA.ConcreteSectionDesign(_section_settings(), self.height)
        self.curve = np.array(self.section.CalculateInteractionCurve(self.top, self.bottom))

    def _contains(self, force, moment, tolerance):
        points = self.curve[:, :2]
        nearest = np.min(np.hypot((points[:, 0] - force) / 1.0e7, (points[:, 1] - moment) / 1.0e6))
        self.assertLess(nearest, tolerance)

    def test_points_by_hand(self):
        # Tension
        self._contains(FYD * (self.top + self.bottom), 0.2 * FYD * (self.top - self.bottom), 1.0e-9)
        # Compression, with the strain 0.002
        self._contains(-FCD * self.height - 400.0e6 * (self.top + self.bottom), -0.2 * 400.0e6 * (self.top - self.bottom), 1.0e-9)
        # Balanced: the concrete is in its limit when the steel starts to yield. The compressed bars also yield
        d = 0.45
        depth = 0.0035 / (0.0035 + FYD / self.modulus) * d
        self.assertGreater(0.0035 * (depth - 0.05) / depth, FYD / self.modulus)
        concrete = 17.0 / 21.0 * depth * FCD
        force = FYD * (self.top - self.bottom) - concrete
        moment = 0.2 * FYD * (self.top + self.bottom) + concrete * (0.5 * self.height - 99.0 / 238.0 * depth)
        self._contains(force, moment, 1.0e-3)
        value, inside = self.section.CalculateUtilisation(self.top, self.bottom, [force, 0.0], [force, moment])
        self.assertTrue(inside)
        self.assertAlmostEqual(value, 1.0, 8)

    def test_convex(self):
        points = self.curve[:, :2] / np.array([1.0e7, 1.0e6])
        points = points[np.append(True, np.hypot(*(points[1:] - points[:-1]).T) > 1.0e-9)]
        edges = np.roll(points, -1, axis=0) - points
        edges = edges[np.hypot(*edges.T) > 1.0e-9]
        following = np.roll(edges, -1, axis=0)
        turns = (edges[:, 0] * following[:, 1] - edges[:, 1] * following[:, 0]) / (np.hypot(*edges.T) * np.hypot(*following.T))
        orientation = np.sign(np.sum(turns))
        # The limits of the strains, which are not part of plasticity, give an error of 1e-4 where the concrete starts to be the one that fails
        self.assertGreater(np.min(orientation * turns), -2.0e-4)

    def test_path(self):
        permanent = np.array([-1.5e6, 0.1e6])
        for target in self.curve[::97, :2]:
            for part in (0.0, 0.3, 1.0, 1.7):
                value, inside = self.section.CalculateUtilisation(self.top, self.bottom, permanent, permanent + part * (target - permanent))
                self.assertTrue(inside)
                self.assertAlmostEqual(value, part, 6)
            # Outside, with any load
            outside = permanent + 1.01 * (target - permanent)
            for load in (permanent, outside, 2.0 * outside):
                self.assertFalse(self.section.CalculateUtilisation(self.top, self.bottom, outside, load)[1])


class TestReinforcementVerification(KratosUnittest.TestCase):
    cases = ([0.2e6, -0.5e6, 0.3e6, 0.2e6, 0.05e6, 0.1e6], [-1.0e6, 0.4e6, 0.5e6, -0.1e6, 0.25e6, -0.15e6], [0.3e6, 0.1e6, 0.0, 0.05e6, 0.2e6, 0.2e6], [0.0, 0.0, 0.0, 0.5e6, -0.3e6, 0.0], [0.0, 0.0, 1.0e6, 0.0, 0.0, 0.0])

    def test_steel_of_the_design(self):
        # The margin is zero with the steel of the design, or positive if the optimum has a facet with more steel
        for forces in self.cases:
            for shear in ([0.0, 0.0], [0.6e6, -0.5e6]):
                load = forces + shear
                result = _utility().Calculate(load, 0.5)
                self.assertEqual(result["status"], 0)
                areas = [result[name] for name in AREAS]
                check = _verification().Verify([0.0] * 8, load, areas, 0.5, result["shear"])
                self.assertEqual(check["status"], 0)
                self.assertGreater(check["margin"], -1.0e-6)
                self.assertLess(check["margin"], 0.03)
                # More steel is safer, and less is not enough
                self.assertGreater(_verification().Verify([0.0] * 8, load, [1.2 * area for area in areas], 0.5, result["shear"])["margin"], check["margin"] + 0.05)
                self.assertLess(_verification().Verify([0.0] * 8, load, [0.8 * area for area in areas], 0.5, result["shear"])["margin"], -0.05)

    def test_worst_facet(self):
        # The same as all the facets one by one
        section = SMA.ConcreteSectionDesign(_section_settings(), 0.5)
        areas = [2.0e-3, 1.0e-3, 1.5e-3, 0.8e-3]
        permanent = [-0.4e6, -0.2e6, 0.05e6, 0.02e6, 0.01e6, 0.0, 0.0, 0.0]
        for forces in self.cases:
            values = []
            for i in range(36):
                c, s = math.cos(math.radians(5.0 * i)), math.sin(math.radians(5.0 * i))
                def project(f):
                    return [f[j] * c * c + f[j + 1] * s * s + 2.0 * f[j + 2] * s * c for j in (0, 3)]
                value, inside = section.CalculateUtilisation(areas[0] * c * c + areas[1] * s * s, areas[2] * c * c + areas[3] * s * s, project(permanent), project(forces))
                self.assertTrue(inside)
                values.append(value)
            result = _verification().Verify(permanent, forces + [0.0, 0.0], areas, 0.5)
            self.assertAlmostEqual(result["margin"], 1.0 - max(values), 9)
            self.assertAlmostEqual(result["angle"], 5.0 * values.index(max(values)), 9)
        self.assertEqual(_verification().Verify(permanent, permanent, areas, 0.5)["margin"], 1.0)

    def test_permanent_load_outside(self):
        areas = [1.0e-3] * 4
        load = [0.0] * 3 + [0.1e6, 0.0, 0.0, 0.0, 0.0]
        result = _verification().Verify([1.0e6] + [0.0] * 7, load, areas, 0.5)
        self.assertEqual(result["status"], 1)
        # No steel is outside with any tension
        self.assertEqual(_verification().Verify([0.1e6] + [0.0] * 7, load, [0.0] * 4, 0.5)["status"], 1)
        self.assertEqual(_verification().Verify([0.0] * 8, load, areas, 0.5)["status"], 0)

    def test_shear_and_struts(self):
        areas = [3.0e-3] * 4
        load = [0.0] * 6 + [0.9e6, 0.0]
        needed = _verification().Verify([0.0] * 8, load, areas, 0.5)
        self.assertEqual(needed["status"], 4)
        self.assertEqual(_verification().Verify([0.0] * 8, load, areas, 0.5, 1.001 * needed["shear"])["status"], 0)
        self.assertEqual(_verification().Verify([0.0] * 8, load, areas, 0.5, 0.999 * needed["shear"])["status"], 4)
        # The struts need a tension of the bars, 2.5 times the shear
        self.assertAlmostEqual(needed["margin"], 1.0 - 2.5 * 0.9e6 / (FYD * 6.0e-3), 6)
        self.assertEqual(_verification().Verify([0.0] * 8, [0.0] * 6 + [3.0e6, 0.0], areas, 0.5, 1.0)["status"] & 8, 8)
        # Compression of the concrete between the cracks of the membrane
        limit = 0.5 * 0.6 * FCD * 0.5
        self.assertEqual(_verification().Verify([0.0] * 8, [0.0, 0.0, 1.01 * limit] + [0.0] * 5, [1.0e-2] * 4, 0.5)["status"], 2)


class TestLoadCombinationEnvelope(KratosUnittest.TestCase):
    def test_same_as_each_combination(self):
        generator = np.random.default_rng(3)
        owners = [0, 0, 1, 3, 3, 3]
        envelope = LoadCombinationEnvelope(owners, 4)
        cases = generator.normal(size=(3, 6, 2))
        for case in cases:
            envelope.AddCase(case)
        factors = generator.normal(size=(50, 3))
        # The components belong to the same combination
        values, combinations, points = envelope.Calculate(factors, lambda x: x[:, 0] * x[:, 1])
        for i in range(4):
            own = [j for j in range(6) if owners[j] == i]
            if not own:
                self.assertEqual((values[i], combinations[i], points[i]), (-np.inf, -1, -1))
                continue
            table = np.array([[np.prod(sum(f[k] * cases[k][j] for k in range(3))) for j in own] for f in factors])
            self.assertAlmostEqual(values[i], np.max(table), 12)
            row, column = np.unravel_index(np.argmax(table), table.shape)
            self.assertEqual((combinations[i], points[i]), (row, own[column]))
        with self.assertRaises(Exception):
            envelope.AddCase(np.zeros((5, 2)))
        with self.assertRaises(Exception):
            envelope.Combine([1.0])


class TestReinforcementVerificationInShells(design.TestReinforcementDesignInShells):
    """Only the model of the other tests is used."""
    areas = {SMA.STEEL_AREA_X_TOP : 1.0e-3, SMA.STEEL_AREA_Y_TOP : 0.8e-3, SMA.STEEL_AREA_X_BOTTOM : 0.9e-3, SMA.STEEL_AREA_Y_BOTTOM : 0.7e-3}
    load_cases = ((1.0e-5, 1.0e-4, 0.0), (1.0e-5, -4.0e-4, 0.0), (-1.0e-5, 0.0, 1.0e-5))

    def _calculate(self, combinations=None, permanent=None, in_properties=True, first_step_is_permanent=False):
        model = KM.Model()
        model_part = self._create_model_part(model, "MITCThickShellElement3D4N")
        for variable, value in self.areas.items():
            if in_properties:
                model_part.GetProperties()[1][variable] = value
            else:
                model_part.GetElement(1).SetValue(variable, value)
        settings = KM.Parameters("""{"Parameters" : {"model_part_name" : "shell"}}""")
        parameters = settings["Parameters"]
        parameters.AddValue("verification_settings", self._settings())
        parameters.AddBool("first_step_is_permanent", first_step_is_permanent)
        if combinations:
            parameters.AddMatrix("combinations", KM.Matrix(combinations))
        if permanent:
            parameters.AddVector("permanent_factors", KM.Vector(permanent))
        process = reinforcement_verification_process.Factory(settings, model)
        process.ExecuteInitialize()
        process.ExecuteBeforeSolutionLoop()
        for case in self.load_cases:
            self._set_displacement(model_part, *case)
            process.ExecuteFinalizeSolutionStep()
        process.ExecuteFinalize()
        shell = model_part.GetElement(1)
        return [shell.GetValue(v) for v in (SMA.REINFORCEMENT_MARGIN, SMA.REINFORCEMENT_COMBINATION, SMA.REINFORCEMENT_ANGLE, SMA.REINFORCEMENT_STATUS)]

    def test_envelope(self):
        factors = [[1.35, 1.5, 0.0], [1.0, 0.0, 1.0], [1.0, -1.5, 0.5], [1.0, 1.0, -1.0]]
        permanent = [1.0, 0.0, 0.0]
        each = [self._calculate([row], permanent) for row in factors]
        envelope = self._calculate(factors, permanent)
        margins = [result[0] for result in each]
        self.assertEqual(len(set(margins)), len(margins))
        worst = margins.index(min(margins))
        self.assertAlmostEqual(envelope[0], margins[worst], 12)
        self.assertEqual(envelope[1], worst)
        self.assertAlmostEqual(envelope[2], each[worst][2], 12)
        self.assertEqual(envelope[3], 0)
        # Steel of the element
        self.assertEqual(self._calculate(factors, permanent, False), envelope)
        # Only the permanent load
        self.assertEqual(self._calculate([permanent], permanent)[0], 1.0)

    def test_steps(self):
        result = self._calculate(first_step_is_permanent=True)
        expected = self._calculate([[0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], [1.0, 0.0, 0.0])
        for a, b in zip(result, expected):
            self.assertAlmostEqual(a, b, 12)

    def test_permanent_load_outside(self):
        margin, combination, _, status = self._calculate([[1.0, 0.0, 0.0]], [0.0, 30.0, 0.0])
        self.assertEqual((margin, combination, status), (0.0, -1, 1))

    def test_errors(self):
        with self.assertRaisesRegex(Exception, "factors"):
            self._calculate([[1.0, 0.0, 0.0]], [1.0])
        with self.assertRaisesRegex(Exception, "combinations"):
            self._calculate(None, [1.0, 0.0, 0.0])
        areas, self.areas = self.areas, {}
        with self.assertRaisesRegex(Exception, "STEEL_AREA_X_TOP"):
            self._calculate([[1.0, 0.0, 0.0]])
        self.areas = areas


# The tests of the design are not run again
for name in list(vars(design.TestReinforcementDesignInShells)):
    if name.startswith("test_") and name not in vars(TestReinforcementVerificationInShells):
        setattr(TestReinforcementVerificationInShells, name, None)


def _materials():
    return json.loads(_section_settings().WriteJsonString())


def _rectangle(width, height, top, bottom, divisions=(4, 400), **others):
    """Bars with the cover 0.05 in the faces z = height / 2 and -height / 2. Like in the shells, the bars do not take the place of the concrete."""
    section = {"patches" : [{"type" : "rectangle", "y" : [-0.5 * width, 0.5 * width], "z" : [-0.5 * height, 0.5 * height], "divisions" : list(divisions), "properties_id" : 2}],
               "bars" : [{"start" : [-0.5 * width + 0.05, z], "end" : [0.5 * width - 0.05, z], "number" : 2, "area" : 0.5 * area, "properties_id" : 3} for z, area in ((0.5 * height - 0.05, top), (0.05 - 0.5 * height, bottom))]}
    return dict({"section" : section, "steel_properties_ids" : [3], "materials" : _materials()}, **others)


def _interaction(settings):
    return SMA.ConcreteSectionInteraction(KM.Parameters(json.dumps(settings)))


class TestConcreteSectionInteraction(KratosUnittest.TestCase):
    def test_bending_around_one_axis(self):
        # The same as the section of the shells
        width, height, top, bottom = 0.3, 0.5, 9.0e-4, 5.0e-4
        biaxial = _interaction(_rectangle(width, height, top, bottom))
        section = SMA.ConcreteSectionDesign(_section_settings(), height)
        for permanent in ((0.0, 0.0), (-0.8e6, 0.02e6)):
            for force, moment in ((0.0, 0.1e6), (0.0, -0.1e6), (-1.0e6, 0.15e6), (-1.5e6, -0.05e6), (0.3e6, 0.02e6), (-3.0e6, 0.0)):
                expected, _ = section.CalculateUtilisation(top / width, bottom / width, [x / width for x in permanent], [force / width, moment / width])
                value, inside, angle = biaxial.CalculateUtilisation([permanent[0], permanent[1], 0.0], [force, moment, 0.0])
                self.assertTrue(inside)
                self.assertLess(abs(value / expected - 1.0), 2.0e-3)
        # Positive My: tension in z > 0, so the compressed side is in the direction -z
        self.assertAlmostEqual(biaxial.CalculateUtilisation([0.0] * 3, [0.0, 0.1e6, 0.0])[2], 270.0, 4)
        # Positive Mz: tension in y < 0. The bars are not symmetric, so the axis turns a bit
        self.assertLess(abs(biaxial.CalculateUtilisation([0.0] * 3, [0.0, 0.0, 0.05e6])[2]), 3.0)

    def test_limit_forces_have_no_margin(self):
        biaxial = _interaction(_rectangle(0.3, 0.5, 9.0e-4, 5.0e-4, (20, 30)))
        permanent = np.array([-0.5e6, 0.01e6, -0.02e6])
        for angle in np.linspace(0.1, 6.2, 11):
            for coordinate in (0.0, 0.1, 0.33, 0.5, 0.7, 0.9, 1.0):
                limit = np.array(biaxial.CalculateForces(angle, coordinate))
                for part in (0.5, 1.0, 1.5):
                    value, inside, _ = biaxial.CalculateUtilisation(permanent, permanent + part * (limit - permanent))
                    self.assertTrue(inside)
                    self.assertLess(abs(value / part - 1.0), 2.0e-3)
                self.assertFalse(biaxial.CalculateUtilisation(permanent + 1.02 * (limit - permanent), permanent)[1])
        self.assertEqual(biaxial.CalculateUtilisation(permanent, permanent)[:2], (0.0, True))

    def test_directions(self):
        # A section with four equal quarters has the same resistance in directions at 90 degrees, and a circular one in all
        bars = [{"y" : 0.2 * math.cos(math.radians(a)), "z" : 0.2 * math.sin(math.radians(a)), "area" : 1.0e-4, "properties_id" : 3} for a in range(0, 360, 10)]
        circle = {"patches" : [{"type" : "circle", "radius" : 0.25, "divisions" : [12, 72], "properties_id" : 2}], "bars" : bars}
        section = _interaction({"section" : circle, "steel_properties_ids" : [3], "materials" : _materials()})
        values = [section.CalculateUtilisation([0.0] * 3, [-1.0e6, 0.2e6 * math.cos(math.radians(a)), 0.2e6 * math.sin(math.radians(a))])[0] for a in range(0, 360, 15)]
        self.assertLess(max(values) / min(values) - 1.0, 2.0e-3)
        corners = [{"y" : y, "z" : z, "area" : 3.0e-4, "properties_id" : 3} for y in (-0.15, 0.15) for z in (-0.15, 0.15)]
        square = {"patches" : [{"type" : "rectangle", "y" : [-0.2, 0.2], "z" : [-0.2, 0.2], "divisions" : [30, 30], "properties_id" : 2}], "bars" : corners}
        section = _interaction({"section" : square, "steel_properties_ids" : [3], "materials" : _materials()})
        def utilisation(degrees):
            return section.CalculateUtilisation([0.0] * 3, [-0.5e6, 0.12e6 * math.cos(math.radians(degrees)), 0.12e6 * math.sin(math.radians(degrees))])[0]
        for a in (0.0, 20.0, 45.0):
            for quarter in (90.0, 180.0, 270.0):
                self.assertAlmostEqual(utilisation(a) / utilisation(a + quarter), 1.0, 6)
        # The diagonal is the weakest direction
        self.assertGreater(utilisation(45.0), 1.1 * utilisation(0.0))

    def test_errors(self):
        for change in ({"steel_properties_ids" : []}, {"steel_properties_ids" : [7]}, {"number_of_angles" : 10}):
            with self.assertRaises(Exception):
                _interaction(dict(_rectangle(0.3, 0.5, 1.0e-3, 1.0e-3, (2, 2)), **change))


class TestConcreteBeamVerification(KratosUnittest.TestCase):
    variables = {"YOUNG_MODULUS" : 3.0e10, "POISSON_RATIO" : 0.2, "DENSITY" : 1.0, "CROSS_AREA" : 0.15, "I22" : 3.0e-3, "I33" : 1.0e-3, "TORSIONAL_INERTIA" : 1.0e-3, "IT" : 1.0e-3,
                 "AREA_EFFECTIVE_Y" : 0.12, "AREA_EFFECTIVE_Z" : 0.12}

    def _run(self, element, cases, combinations=None, permanent=None):
        law = ("TimoshenkoBeamElasticConstitutiveLaw" + ("" if "2D" in element else "3D")) if "Timoshenko" in element or "ForceBased" in element else "BeamConstitutiveLaw"
        model, mp, last = CreateBeam(element, 2.0, self.variables, {"name" : law}, number_of_elements=2)
        strategy = CreateBeamStrategy(mp, tolerance=1.0e-7)
        parameters = {"model_part_name" : "Beam", "verification_settings" : _rectangle(0.3, 0.5, 9.0e-4, 5.0e-4, (20, 30), limit_state="ultimate")}
        if combinations:
            parameters.update(combinations=combinations, permanent_factors=permanent)
        process = concrete_beam_verification_process.Factory(KM.Parameters(json.dumps({"Parameters" : parameters})), model)
        process.ExecuteInitialize()
        process.ExecuteBeforeSolutionLoop()
        for force, moment_y, moment_z in cases:
            last.SetSolutionStepValue(SMA.POINT_LOAD, [force, 0.0, 0.0])
            last.SetSolutionStepValue(SMA.POINT_MOMENT, [0.0, moment_y, moment_z])
            self.assertTrue(SolveStep(strategy, mp))
            process.ExecuteFinalizeSolutionStep()
        process.ExecuteFinalize()
        return [[e.GetValue(v) for v in (SMA.REINFORCEMENT_MARGIN, SMA.REINFORCEMENT_COMBINATION, SMA.REINFORCEMENT_ANGLE, SMA.REINFORCEMENT_STATUS)] for e in mp.Elements]

    def test_signs_of_the_elements(self):
        # Moments at the end, which are the ones of all the sections. The steel is not symmetric, so the signs matter
        section = _interaction(_rectangle(0.3, 0.5, 9.0e-4, 5.0e-4, (20, 30)))
        for element in ("LinearTimoshenkoBeamElement3D2N", "NonLinearTimoshenkoBeamElement3D2N", "ForceBasedBeamElement3D2N", "CrLinearBeamElement3D2N", "CrBeamElement3D2N",
                        "LinearTimoshenkoBeamElement2D2N", "ForceBasedBeamElement2D2N", "CrLinearBeamElement2D2N", "CrBeamElement2D2N"):
            for load in ((-2.0e5, 6.0e4, 2.0e4), (-2.0e5, -6.0e4, 2.0e4)):
                with self.subTest(element=element, load=load):
                    load = [load[0], 0.0, load[2]] if "2D2N" in element and "3D2N" not in element else list(load)
                    value, _, angle = section.CalculateUtilisation([0.0] * 3, load)
                    for margin, combination, result_angle, status in self._run(element, [load]):
                        self.assertEqual((combination, status), (0, 0))
                        # The large displacements change the moments
                        self.assertAlmostEqual(margin, 1.0 - value, 2 if "NonLinear" in element or element.startswith("CrBeam") else 5)
                        self.assertLess(abs((result_angle - angle + 180.0) % 360.0 - 180.0), 2.0)

    def test_combinations(self):
        cases = [(-3.0e5, 0.0, 1.0e4), (0.0, 4.0e4, 0.0), (1.0e5, 0.0, 3.0e4)]
        factors, permanent = [[1.0, 1.0, 1.0], [1.35, -1.5, 0.0], [1.0, 0.5, -1.0], [1.0, 0.0, 0.0]], [1.0, 0.0, 0.0]
        element = "ForceBasedBeamElement3D2N"
        section = _interaction(_rectangle(0.3, 0.5, 9.0e-4, 5.0e-4, (20, 30)))
        expected = [1.0 - section.CalculateUtilisation(np.array(cases[0]), np.array(f) @ np.array(cases))[0] for f in factors]
        for margin, combination, _, status in self._run(element, cases, factors, permanent):
            self.assertAlmostEqual(margin, min(expected), 5)
            self.assertEqual((combination, status), (expected.index(min(expected)), 0))
        for margin, combination, _, status in self._run(element, cases, factors, [0.0, 100.0, 0.0]):
            self.assertEqual((margin, combination, status), (0.0, -1, 1))


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
