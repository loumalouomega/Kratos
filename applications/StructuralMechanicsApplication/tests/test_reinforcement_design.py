import math

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.reinforcement_design_process import ReinforcementDesignProcess

FCD = 25.0e6 / 1.5
FYD = 500.0e6 / 1.15


def _section_settings(**others):
    settings = KM.Parameters("""{
        "top_cover" : 0.05, "bottom_cover" : 0.05, "concrete_strength" : 25.0e6, "steel_yield_stress" : 500.0e6, "maximum_steel_ratio" : 0.2
    }""")
    for name, value in others.items():
        settings.AddEmptyValue(name)
        settings[name].SetDouble(value)
    return settings


def _utility(method="facets", state="ultimate", model_part=None, **others):
    settings = KM.Parameters("{}")
    settings.AddString("method", method)
    settings.AddString("limit_state", state)
    settings.AddValue("section", _section_settings(**others))
    return SMA.ReinforcementDesignUtility(model_part if model_part else KM.Model().CreateModelPart("empty"), settings)


class TestConcreteSectionDesign(KratosUnittest.TestCase):
    def test_simple_bending(self):
        # Parabola and rectangle: the force is 17/21 b x fcd, at 99/238 x from the face
        section = SMA.ConcreteSectionDesign(_section_settings(), 0.5)
        moment, d = 0.2e6, 0.45
        area_factor, position = 17.0 / 21.0, 99.0 / 238.0
        depth = (d - math.sqrt(d**2 - 4.0 * position * moment / (area_factor * FCD))) / (2.0 * position)
        # Small moment, so the steel limits the strain, and the solution is a bit smaller than with the concrete at its limit
        top, bottom, possible = section.Calculate(0.0, moment)
        self.assertTrue(possible)
        self.assertAlmostEqual(bottom, 0.0, 10)
        self.assertLess(abs(top / (area_factor * depth * FCD / FYD) - 1.0), 1.0e-2)
        # Larger moment, with the concrete at its limit
        moment = 0.6e6
        depth = (d - math.sqrt(d**2 - 4.0 * position * moment / (area_factor * FCD))) / (2.0 * position)
        top, bottom, possible = section.Calculate(0.0, moment)
        self.assertAlmostEqual(bottom, 0.0, 8)
        self.assertLess(abs(top / (area_factor * depth * FCD / FYD) - 1.0), 1.0e-6)
        # Symmetry
        other_top, other_bottom, _ = section.Calculate(0.0, -moment)
        self.assertLess(abs(other_bottom / top - 1.0), 1.0e-8)
        self.assertAlmostEqual(other_top, 0.0, 8)

    def test_double_reinforcement(self):
        # With a limit of the neutral axis, the rest of the moment goes to steel in both faces
        limit = 0.45
        section = SMA.ConcreteSectionDesign(_section_settings(maximum_neutral_axis_ratio=limit), 0.5)
        moment, d = 1.2e6, 0.45
        force = 17.0 / 21.0 * limit * d * FCD
        concrete_moment = force * d * (1.0 - 99.0 / 238.0 * limit)
        self.assertGreater(moment, concrete_moment)
        strain = 0.0035 * (limit * d - 0.05) / (limit * d)
        self.assertGreater(strain, FYD / 2.0e11)
        compressed = (moment - concrete_moment) / (0.4 * FYD)
        top, bottom, possible = section.Calculate(0.0, moment)
        self.assertTrue(possible)
        self.assertLess(abs(bottom / compressed - 1.0), 1.0e-6)
        self.assertLess(abs(top / (compressed + force / FYD) - 1.0), 1.0e-6)

    def test_tension_and_compression(self):
        section = SMA.ConcreteSectionDesign(_section_settings(), 0.5)
        top, bottom, _ = section.Calculate(1.0e6, 0.0)
        self.assertLess(abs(top * FYD / 0.5e6 - 1.0), 1.0e-9)
        self.assertLess(abs(bottom * FYD / 0.5e6 - 1.0), 1.0e-9)
        # Tension with a small eccentricity: the law of the lever, e / z = 0.1
        top, bottom, _ = section.Calculate(1.0e6, 0.04e6)
        self.assertLess(abs(top * FYD / 0.6e6 - 1.0), 1.0e-9)
        self.assertLess(abs(bottom * FYD / 0.4e6 - 1.0), 1.0e-9)
        # The concrete is enough
        top, bottom, _ = section.Calculate(-0.9 * 0.5 * FCD, 0.0)
        self.assertEqual(top + bottom, 0.0)
        # More compression. The bars have the strain 0.002, with 400 MPa
        top, bottom, _ = section.Calculate(-0.5 * FCD - 1.0e6, 0.0)
        self.assertLess(abs((top + bottom) * 400.0e6 / 1.0e6 - 1.0), 1.0e-8)
        # Not possible
        small = SMA.ConcreteSectionDesign(_section_settings(maximum_steel_ratio=0.01), 0.5)
        top, bottom, possible = small.Calculate(0.0, 3.0e6)
        self.assertFalse(possible)
        self.assertLess(abs((top + bottom) / 0.005 - 1.0), 1.0e-9)

    def test_forces_are_on_the_interaction_curve(self):
        # The section with the calculated steel has the given forces in its limit curve
        for state in ("ultimate", "service"):
            section = SMA.ConcreteSectionDesign(_section_settings(), 0.5, state)
            for force in (-6.0e6, -3.0e6, -1.0e6, 0.0, 0.5e6, 2.0e6):
                for moment in (-1.0e6, -0.3e6, 0.5e6, 1.5e6):
                    top, bottom, possible = section.Calculate(force, moment)
                    self.assertTrue(possible)
                    if top + bottom == 0.0:
                        continue
                    curve = section.CalculateInteractionCurve(top, bottom)
                    n = curve.Size1()
                    distance = min(_distance((force / 1.0e7, moment / 1.0e6), (curve[i, 0] / 1.0e7, curve[i, 1] / 1.0e6), (curve[(i + 1) % n, 0] / 1.0e7, curve[(i + 1) % n, 1] / 1.0e6)) for i in range(n))
                    self.assertLess(distance, 2.0e-4)

    def test_minimum_of_steel(self):
        # No other pair of areas with a smaller sum resists the forces
        section = SMA.ConcreteSectionDesign(_section_settings(), 0.5)
        for force, moment in ((-4.0e6, 1.2e6), (0.5e6, 0.8e6), (-7.5e6, 0.6e6)):
            top, bottom, _ = section.Calculate(force, moment)
            total = top + bottom
            self.assertGreater(total, 0.0)
            for i in range(41):
                part = i / 40.0
                curve = section.CalculateInteractionCurve(0.997 * total * part, 0.997 * total * (1.0 - part))
                self.assertFalse(_is_inside((force, moment), [(curve[j, 0], curve[j, 1]) for j in range(curve.Size1())]))
            curve = section.CalculateInteractionCurve(1.001 * top, 1.001 * bottom)
            self.assertTrue(_is_inside((force, moment), [(curve[j, 0], curve[j, 1]) for j in range(curve.Size1())]))

    def test_service_state(self):
        # Cracked section with elastic materials: the stresses are the limits or below
        section = SMA.ConcreteSectionDesign(_section_settings(modular_ratio=15.0), 0.5, "service")
        for moment in (0.1e6, 0.2e6, 0.35e6):
            top, bottom, possible = section.Calculate(0.0, moment)
            self.assertTrue(possible)
            # Neutral axis of the cracked section
            n, d, other = 15.0, 0.45, 0.05
            def first_moment(x):
                return 0.5 * x**2 + n * bottom * (x - other) - n * top * (d - x)
            low, high = 0.0, d
            for _ in range(100):
                middle = 0.5 * (low + high)
                low, high = (middle, high) if first_moment(middle) < 0.0 else (low, middle)
            inertia = low**3 / 3.0 + n * bottom * (low - other)**2 + n * top * (d - low)**2
            concrete = moment * low / inertia
            steel = n * moment * (d - low) / inertia
            self.assertLess(concrete, 15.0e6 * (1.0 + 1.0e-6))
            self.assertLess(steel, 400.0e6 * (1.0 + 1.0e-6))
            self.assertGreater(max(concrete / 15.0e6, steel / 400.0e6), 1.0 - 1.0e-6)


def _distance(p, a, b):
    dx, dy = b[0] - a[0], b[1] - a[1]
    length = dx**2 + dy**2
    t = 0.0 if length == 0.0 else min(max(((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / length, 0.0), 1.0)
    return math.hypot(p[0] - a[0] - t * dx, p[1] - a[1] - t * dy)


def _is_inside(p, polygon):
    inside = False
    for i, a in enumerate(polygon):
        b = polygon[i - 1]
        if (a[1] > p[1]) != (b[1] > p[1]) and p[0] < (b[0] - a[0]) * (p[1] - a[1]) / (b[1] - a[1]) + a[0]:
            inside = not inside
    return inside


class TestReinforcementDesign(KratosUnittest.TestCase):
    def test_membrane_shear(self):
        # Ax fyd = Ay fyd = |v|, half in each face
        for method in ("facets", "sandwich"):
            for shear in (1.0e6, -1.0e6):
                result = _utility(method).Calculate([0.0, 0.0, shear, 0.0, 0.0, 0.0, 0.0, 0.0], 0.5)
                for name in ("x_top", "y_top", "x_bottom", "y_bottom"):
                    self.assertLess(abs(result[name] * FYD / 0.5e6 - 1.0), 1.0e-9)
                self.assertEqual(result["status"], 0)
            # The compression of the struts is two times the shear
            limit = 0.5 * 0.6 * FCD * 0.5
            self.assertEqual(_utility(method).Calculate([0.0, 0.0, 0.99 * limit, 0.0, 0.0, 0.0, 0.0, 0.0], 0.5)["status"], 0)
            self.assertEqual(_utility(method).Calculate([0.0, 0.0, 1.01 * limit, 0.0, 0.0, 0.0, 0.0, 0.0], 0.5)["status"], 2)

    def test_bending_without_twist(self):
        # Each direction is an independent section
        section = SMA.ConcreteSectionDesign(_section_settings(), 0.5)
        result = _utility().Calculate([0.0, 0.0, 0.0, 0.5e6, -0.3e6, 0.0, 0.0, 0.0], 0.5)
        self.assertLess(abs(result["x_top"] / section.Calculate(0.0, 0.5e6)[0] - 1.0), 1.0e-9)
        self.assertLess(abs(result["y_bottom"] / section.Calculate(0.0, -0.3e6)[1] - 1.0), 1.0e-9)
        self.assertLess(result["y_top"], 1.0e-3 * result["x_top"])
        self.assertLess(result["x_bottom"], 1.0e-3 * result["x_top"])

    def test_facets_are_covered_with_the_smallest_sum(self):
        section = SMA.ConcreteSectionDesign(_section_settings(), 0.4)
        for forces in ([0.2e6, -0.5e6, 0.3e6, 0.2e6, 0.05e6, 0.1e6], [-1.0e6, 0.4e6, 0.5e6, -0.1e6, 0.25e6, -0.15e6], [0.3e6, 0.1e6, 0.0, 0.05e6, 0.2e6, 0.2e6]):
            result = _utility().Calculate(forces + [0.0, 0.0], 0.4)
            facets = []
            for i in range(36):
                c, s = math.cos(math.radians(5.0 * i)), math.sin(math.radians(5.0 * i))
                values = [forces[j] * c * c + forces[j + 1] * s * s + 2.0 * forces[j + 2] * s * c for j in (0, 3)]
                facets.append((c * c, s * s) + section.Calculate(*values)[:2])
            for face, name in ((2, "top"), (3, "bottom")):
                x, y = result["x_" + name], result["y_" + name]
                self.assertGreater(min(x * f[0] + y * f[1] - f[face] for f in facets), -1.0e-9)
                # The best of a search
                best = min(ax + max([0.0] + [(f[face] - ax * f[0]) / f[1] for f in facets if f[1] > 1.0e-9]) for ax in (facets[0][face] + 1.0e-5 * k for k in range(1000)))
                self.assertLess(x + y, best * (1.0 + 1.0e-6) + 1.0e-9)

    def test_rotation_of_90_degrees(self):
        for method in ("facets", "sandwich"):
            a = _utility(method).Calculate([0.2e6, -0.5e6, 0.3e6, 0.2e6, 0.05e6, 0.1e6, 0.3e6, 0.5e6], 0.4)
            b = _utility(method).Calculate([-0.5e6, 0.2e6, -0.3e6, 0.05e6, 0.2e6, -0.1e6, 0.5e6, -0.3e6], 0.4)
            self.assertGreater(a["shear"], 0.0)
            for first, second in (("x_top", "y_top"), ("y_top", "x_top"), ("x_bottom", "y_bottom"), ("y_bottom", "x_bottom"), ("shear", "shear")):
                self.assertAlmostEqual(a[first], b[second], 9)

    def test_sandwich(self):
        # Bending with twist (Wood, 1968): the moments are mx + |mxy| and my + |mxy|, with the lever arm of the bars
        result = _utility("sandwich").Calculate([0.0, 0.0, 0.0, 0.2e6, 0.1e6, 0.05e6, 0.0, 0.0], 0.5)
        self.assertLess(abs(result["x_top"] * FYD * 0.4 / 0.25e6 - 1.0), 1.0e-9)
        self.assertLess(abs(result["y_top"] * FYD * 0.4 / 0.15e6 - 1.0), 1.0e-9)
        self.assertAlmostEqual(result["x_bottom"], 0.0, 12)
        # Compression in X: Ay fyd = ny + nxy^2 / |nx|
        result = _utility("sandwich").Calculate([-1.0e6, 0.1e6, 0.5e6, 0.0, 0.0, 0.0, 0.0, 0.0], 0.5)
        self.assertEqual(result["x_top"], 0.0)
        self.assertLess(abs((result["y_top"] + result["y_bottom"]) * FYD / 0.35e6 - 1.0), 1.0e-9)
        # The layers become thicker with a large moment, so the lever arm is smaller
        result = _utility("sandwich").Calculate([0.0, 0.0, 0.0, 0.9e6, 0.0, 0.0, 0.0, 0.0], 0.5)
        self.assertEqual(result["status"], 0)
        self.assertGreater(result["x_top"] * FYD * 0.4, 0.9e6)
        exact = SMA.ConcreteSectionDesign(_section_settings(), 0.5).Calculate(0.0, 0.9e6)[0]
        self.assertLess(abs(result["x_top"] / exact - 1.0), 0.05)
        self.assertNotEqual(_utility("sandwich").Calculate([0.0, 0.0, 0.0, 3.0e6, 0.0, 0.0, 0.0, 0.0], 0.5)["status"], 0)

    def test_transverse_shear(self):
        d = 0.45
        k = 1.0 + math.sqrt(200.0 / 450.0)
        smallest = 0.035 * k**1.5 * 5.0 * 1.0e6 * d
        for method in ("facets", "sandwich"):
            utility = _utility(method)
            self.assertEqual(utility.Calculate([0.0] * 6 + [0.999 * smallest, 0.0], 0.5)["shear"], 0.0)
            shear = 1.001 * smallest
            result = utility.Calculate([0.0] * 6 + [0.6 * shear, 0.8 * shear], 0.5)
            self.assertLess(abs(result["shear"] / (shear / (0.9 * d * FYD * 2.5)) - 1.0), 1.0e-9)
            # The tension of the struts in the direction of the shear: at least the area that it needs
            total = result["x_top"] + result["x_bottom"]
            total_y = result["y_top"] + result["y_bottom"]
            self.assertGreater(total * 0.36 + total_y * 0.64, 2.5 * shear / FYD * (1.0 - 1.0e-9))
            # Struts at 45 degrees give the largest resistance
            largest = 0.5 * 0.6 * FCD * 0.9 * d
            result = utility.Calculate([0.0] * 6 + [0.9999 * largest, 0.0], 0.5)
            self.assertEqual(result["status"], 0)
            self.assertLess(abs(result["shear"] / (largest / (0.9 * d * FYD)) - 1.0), 2.0e-2)
            self.assertEqual(utility.Calculate([0.0] * 6 + [1.001 * largest, 0.0], 0.5)["status"], 4)


class TestReinforcementDesignInShells(KratosUnittest.TestCase):
    def _create_model_part(self, model, element, rotated=True):
        model_part = model.CreateModelPart("shell")
        for variable in (KM.DISPLACEMENT, KM.ROTATION, KM.VOLUME_ACCELERATION):
            model_part.AddNodalSolutionStepVariable(variable)
        properties = model_part.CreateNewProperties(1)
        properties[KM.YOUNG_MODULUS] = 3.0e10
        properties[KM.POISSON_RATIO] = 0.0
        properties[KM.THICKNESS] = 0.5
        properties[KM.DENSITY] = 2500.0
        uses_shell_law = "MITC" in element or "CSDSG3" in element
        properties[KM.CONSTITUTIVE_LAW] = SMA.ReissnerMindlinShellElasticConstitutiveLaw() if uses_shell_law else SMA.LinearElasticPlaneStress2DLaw()
        # The element is not parallel to the global axes, and its first edge is not in the direction of the bars
        a, b = math.radians(40.0), math.radians(25.0)
        self.x = [math.cos(a), math.sin(a), 0.0]
        self.normal = [math.sin(a) * math.sin(b), -math.cos(a) * math.sin(b), math.cos(b)]
        self.y = [self.normal[1] * self.x[2] - self.normal[2] * self.x[1], self.normal[2] * self.x[0] - self.normal[0] * self.x[2], self.normal[0] * self.x[1] - self.normal[1] * self.x[0]]
        points = [(0.0, 0.0), (0.9, 0.3), (0.6, 1.2), (-0.3, 0.9)] if "4N" in element else [(0.0, 0.0), (0.9, 0.3), (-0.3, 0.9)]
        self.local = {}
        for i, (x, y) in enumerate(points):
            model_part.CreateNewNode(i + 1, *(x * self.x[j] + y * self.y[j] for j in range(3)))
            self.local[i + 1] = (x, y)
        shell = model_part.CreateNewElement(element, 1, list(range(1, len(points) + 1)), properties)
        shell.Initialize(model_part.ProcessInfo)
        return model_part

    def _set_displacement(self, model_part, strain=0.0, curvature=0.0, slope=0.0):
        """Strain and curvature in the direction of the first bars, and a displacement with the given slope in the second direction and without rotation."""
        for node in model_part.Nodes:
            x, y = self.local[node.Id]
            in_plane, normal = strain * x, -0.5 * curvature * x**2 + slope * y
            node.SetSolutionStepValue(KM.DISPLACEMENT, KM.Array3([in_plane * self.x[j] + normal * self.normal[j] for j in range(3)]))
            # The moment is positive with tension in the top face, and the rotation is around the second axis
            node.SetSolutionStepValue(KM.ROTATION, KM.Array3([curvature * x * self.y[j] for j in range(3)]))
        for element in model_part.Elements:
            element.CalculateLocalSystem(KM.Matrix(), KM.Vector(), model_part.ProcessInfo)

    def _settings(self):
        settings = KM.Parameters("""{"reference_axis" : [0.0, 0.0, 0.0], "angle_increment" : 15.0}""")
        settings["reference_axis"].SetVector(KM.Vector(self.x))
        settings.AddValue("section", _section_settings())
        return settings

    def test_forces_of_the_elements(self):
        for element in ("MITCThickShellElement3D4N", "LegacyThickShellElement3D4N", "CSDSG3ThickShellLinearElement3D3N", "ShellThinElement3D3N"):
            with self.subTest(element=element):
                model_part = self._create_model_part(KM.Model(), element)
                utility = SMA.ReinforcementDesignUtility(model_part, self._settings())
                tension, moment = 0.5e6, 0.02e6
                self._set_displacement(model_part, tension / (3.0e10 * 0.5), moment / (3.0e10 * 0.5**3 / 12.0))
                utility.AddCurrentForces()
                utility.WriteResults()
                shell = model_part.GetElement(1)
                # The bending of the elements with shear deformation is not exact in only one element
                self.assertLess(abs((shell.GetValue(SMA.STEEL_AREA_X_TOP) + shell.GetValue(SMA.STEEL_AREA_X_BOTTOM)) * FYD / tension - 1.0), 0.05)
                if element != "CSDSG3ThickShellLinearElement3D3N":
                    self.assertLess(abs(shell.GetValue(SMA.STEEL_AREA_X_TOP) * FYD / (0.5 * tension + moment / 0.4) - 1.0), 0.03)
                self.assertLess(shell.GetValue(SMA.STEEL_AREA_Y_TOP), 0.1 * shell.GetValue(SMA.STEEL_AREA_X_TOP))
                self.assertEqual(shell.GetValue(SMA.REINFORCEMENT_STATUS), 0)

    def test_forces_of_all_the_points(self):
        # Some shells give their local axes only in the first point
        for element in ("ShellThinElementCorotational3D4N", "LegacyThickShellElement3D4N", "MITCThickShellElement3D4N", "ShellThinElement3D3N"):
            with self.subTest(element=element):
                model_part = self._create_model_part(KM.Model(), element)
                utility = SMA.ReinforcementDesignUtility(model_part, self._settings())
                self._set_displacement(model_part, 1.0e-6)
                utility.StoreUnitCase()
                forces = utility.GetUnitCase(0)
                self.assertGreater(forces.Size1(), 1)
                for i in range(forces.Size1()):
                    self.assertAlmostEqual(forces[i, 0] / (1.0e-6 * 3.0e10 * 0.5), 1.0, 4)
                    self.assertAlmostEqual(forces[i, 1] / (1.0e-6 * 3.0e10 * 0.5), 0.0, 4)

    def test_global_forces_have_the_shear(self):
        # The same displacement gives the shear in the second direction in all the thick shells
        for element in ("MITCThickShellElement3D4N", "LegacyThickShellElement3D4N", "CSDSG3ThickShellLinearElement3D3N"):
            with self.subTest(element=element):
                model_part = self._create_model_part(KM.Model(), element)
                self._set_displacement(model_part, strain=1.0e-5, slope=1.0e-4)
                shell = model_part.GetElement(1)
                for force in shell.CalculateOnIntegrationPoints(SMA.SHELL_FORCE_GLOBAL, model_part.ProcessInfo):
                    def component(a, b):
                        return sum(a[i] * force[i, j] * b[j] for i in range(3) for j in range(3))
                    shear = component(self.y, self.normal)
                    self.assertGreater(shear, 1.0e4)
                    self.assertLess(abs(component(self.x, self.normal)), 1.0e-6 * shear)
                    self.assertLess(abs(component(self.x, self.x) / (1.0e-5 * 3.0e10 * 0.5) - 1.0), 1.0e-6)
                    self.assertLess(abs(component(self.normal, self.normal)), 1.0)

    def test_combinations(self):
        # The envelope is never smaller than any of the combinations
        factors = [[1.35, 1.5], [1.0, 0.0], [1.0, -1.5]]
        names = (SMA.STEEL_AREA_X_TOP, SMA.STEEL_AREA_Y_TOP, SMA.STEEL_AREA_X_BOTTOM, SMA.STEEL_AREA_Y_BOTTOM, SMA.SHEAR_STEEL_RATIO)
        cases = ((1.0e-5, 1.0e-4, 0.0), (1.0e-5, -4.0e-4, 1.0e-4))

        def calculate(rows):
            model = KM.Model()
            model_part = self._create_model_part(model, "MITCThickShellElement3D4N")
            settings = KM.Parameters("""{"model_part_name" : "shell"}""")
            settings.AddMatrix("combinations", KM.Matrix(rows))
            settings.AddValue("design_settings", self._settings())
            process = ReinforcementDesignProcess(model, settings)
            process.ExecuteInitialize()
            process.ExecuteBeforeSolutionLoop()
            for case in cases:
                self._set_displacement(model_part, *case)
                process.ExecuteFinalizeSolutionStep()
            process.ExecuteFinalize()
            shell = model_part.GetElement(1)
            return [shell.GetValue(name) for name in names], shell.GetValue(SMA.REINFORCEMENT_COMBINATION)

        envelope, combination = calculate(factors)
        each = [calculate([row])[0] for row in factors]
        for i, value in enumerate(envelope):
            self.assertAlmostEqual(value, max(result[i] for result in each), 12)
        sums = [sum(result[:4]) for result in each]
        self.assertEqual(combination, sums.index(max(sums)))
        with self.assertRaises(Exception):
            calculate([[1.0, 1.0, 1.0]])

    def test_each_step_is_a_combination(self):
        model = KM.Model()
        model_part = self._create_model_part(model, "MITCThickShellElement3D4N")
        settings = KM.Parameters("""{"Parameters" : {"model_part_name" : "shell"}}""")
        settings["Parameters"].AddValue("design_settings", self._settings())
        from KratosMultiphysics.StructuralMechanicsApplication import reinforcement_design_process
        process = reinforcement_design_process.Factory(settings, model)
        process.ExecuteBeforeSolutionLoop()
        areas = []
        for strain in (2.0e-5, 4.0e-5, 1.0e-5):
            self._set_displacement(model_part, strain)
            process.ExecuteFinalizeSolutionStep()
            areas.append(model_part.GetElement(1).GetValue(SMA.STEEL_AREA_X_TOP))
        process.ExecuteFinalize()
        self.assertLess(abs(areas[1] / areas[0] - 2.0), 1.0e-6)
        self.assertEqual(areas[2], areas[1])
        self.assertEqual(model_part.GetElement(1).GetValue(SMA.REINFORCEMENT_COMBINATION), 1)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
