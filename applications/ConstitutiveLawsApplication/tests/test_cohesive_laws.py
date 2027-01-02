import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA
import KratosMultiphysics.KratosUnittest as KratosUnittest

# N, mm
bilinear = {"COHESIVE_NORMAL_STIFFNESS" : 1.0e5, "COHESIVE_NORMAL_STRENGTH" : 30.0, "COHESIVE_SHEAR_STRENGTH" : 50.0, "FRACTURE_ENERGY_MODE_I" : 0.3, "FRACTURE_ENERGY_MODE_II" : 1.0, "BENZEGGAGH_KENANE_EXPONENT" : 2.3}
ppr = {"COHESIVE_NORMAL_STRENGTH" : 30.0, "COHESIVE_SHEAR_STRENGTH" : 50.0, "FRACTURE_ENERGY_MODE_I" : 0.3, "FRACTURE_ENERGY_MODE_II" : 1.0, "PPR_NORMAL_EXPONENT" : 3.0, "PPR_SHEAR_EXPONENT" : 4.0, "PPR_NORMAL_INITIAL_SLOPE" : 0.05, "PPR_SHEAR_INITIAL_SLOPE" : 0.1}


def SetProperties(properties, parameters):
    for name, value in parameters.items(): properties[KM.KratosGlobals.GetVariable(name)] = value


class Driver:
    """An interface law with a given opening, without elements"""
    def __init__(self, name, parameters, dimension=3):
        self.size = dimension
        self.model = KM.Model()
        model_part = self.model.CreateModelPart("law")
        self.properties = model_part.CreateNewProperties(1)
        SetProperties(self.properties, parameters)
        nodes = [model_part.CreateNewNode(i + 1, *point) for i, point in enumerate(((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)))]
        self.geometry = KM.Triangle3D3(*nodes)
        self.process_info = model_part.ProcessInfo
        self.law = KM.KratosGlobals.GetConstitutiveLaw(name + ("" if name.endswith(("Interface", "Joint")) else "Cohesive") + str(dimension) + "DLaw").Clone()
        self.functions = KM.Vector(3, 1.0 / 3.0)
        self.law.Check(self.properties, self.geometry, self.process_info)
        self.law.InitializeMaterial(self.properties, self.geometry, self.functions)

    def _Parameters(self, opening, tangent):
        self.strain, self.stress, self.matrix, self.F = KM.Vector([float(x) for x in opening]), KM.Vector(self.size), KM.Matrix(self.size, self.size), KM.Matrix(self.size, self.size)
        self.options = KM.Flags()
        self.options.Set(KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN, True)
        self.options.Set(KM.ConstitutiveLaw.COMPUTE_STRESS, True)
        self.options.Set(KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR, tangent)
        parameters = KM.ConstitutiveLawParameters()
        parameters.SetElementGeometry(self.geometry)
        parameters.SetMaterialProperties(self.properties)
        parameters.SetProcessInfo(self.process_info)
        parameters.SetOptions(self.options)
        parameters.SetStrainVector(self.strain)
        parameters.SetStressVector(self.stress)
        parameters.SetConstitutiveMatrix(self.matrix)
        parameters.SetShapeFunctionsValues(self.functions)
        return parameters

    def Calculate(self, opening, tangent=False):
        self.law.CalculateMaterialResponseCauchy(self._Parameters(opening, tangent))
        return (np.array(self.stress), np.array(self.matrix)) if tangent else np.array(self.stress)

    def Finalize(self, opening): self.law.FinalizeMaterialResponseCauchy(self._Parameters(opening, False))

    def Value(self, variable, opening): return self.law.CalculateValue(self._Parameters(opening, False), variable)

    def Work(self, path):
        """Work of the tractions in a path that starts in the origin"""
        work, previous_opening, previous_traction = 0.0, np.zeros(self.size), np.zeros(self.size)
        for opening in path:
            traction = self.Calculate(opening)
            self.Finalize(opening)
            work += 0.5 * np.dot(traction + previous_traction, opening - previous_opening)
            previous_opening, previous_traction = np.array(opening), traction
        return work


def Line(start, end, number): return [start + (end - start) * (i + 1) / number for i in range(number)]


class TestCohesiveLaws(KratosUnittest.TestCase):

    def test_bilinear_energies(self):
        """The work until failure is the energy of Benzeggagh and Kenane, for any direction, stiffness and criterion of the onset"""
        for changes in ({}, {"QUADRATIC_COHESIVE_ONSET" : True}, {"COHESIVE_SHEAR_STIFFNESS" : 2.0e5}):
            parameters = dict(bilinear, **changes)
            stiffness, strengths = parameters["COHESIVE_NORMAL_STIFFNESS"], (30.0, 50.0)
            shear_stiffness = parameters.get("COHESIVE_SHEAR_STIFFNESS", stiffness * (50.0 / 30.0)**2 * 0.3 / 1.0)
            for angle in (0.0, 30.0, 45.0, 70.0, 90.0):
                direction = np.array([0.6 * math.sin(math.radians(angle)), 0.8 * math.sin(math.radians(angle)), math.cos(math.radians(angle))])
                shear, normal = shear_stiffness * math.sin(math.radians(angle))**2, stiffness * math.cos(math.radians(angle))**2
                mode = shear / (shear + normal)
                energy = 0.3 + 0.7 * mode**2.3
                driver = Driver("MixedModeBilinear", parameters)
                work = driver.Work(Line(np.zeros(3), 0.1 * direction, 4000))
                with self.subTest(changes=changes, angle=angle):
                    self.assertAlmostEqual(work / energy, 1.0, 3)
                    self.assertEqual(driver.Value(KM.DAMAGE if hasattr(KM, "DAMAGE") else KM.KratosGlobals.GetVariable("DAMAGE"), 0.1 * direction), 1.0)
                # Onset
                driver = Driver("MixedModeBilinear", parameters)
                tractions = np.array([driver.Calculate(x) for x in Line(np.zeros(3), 2.0e-3 * direction, 4000)])
                i = np.argmax(np.linalg.norm(tractions * (1.0 / 50.0, 1.0 / 50.0, 1.0 / 30.0), axis=1))
                index = (np.linalg.norm(tractions[i, :2]) / strengths[1])**2 + (tractions[i, 2] / strengths[0])**2
                if changes.get("QUADRATIC_COHESIVE_ONSET") or angle in (0.0, 90.0): self.assertAlmostEqual(index, 1.0, 2)

    def test_bilinear_change_of_mode(self):
        """The damage never decreases when the opening turns from mode I to mode II, and it does not increase in the unloading and with compression"""
        damage = KM.KratosGlobals.GetVariable("DAMAGE")
        for name, size in (("quadratic", True), ("energy", False)):
            driver = Driver("MixedModeBilinear", dict(bilinear, QUADRATIC_COHESIVE_ONSET=size))
            values = []
            for i in range(91):
                angle = math.radians(i)
                opening = 4.0e-3 * np.array([math.sin(angle), 0.0, math.cos(angle)])
                driver.Finalize(opening)
                values.append(driver.Value(damage, opening))
            self.assertTrue(all(b >= a for a, b in zip(values, values[1:])))
            self.assertGreater(values[0], 0.5)
            for opening in ([1.0e-3, 0.0, 0.0], [0.0, 0.0, -1.0e-2], [0.0, 0.0, 1.0e-3]):
                driver.Finalize(opening)
                self.assertEqual(driver.Value(damage, opening), values[-1])
            self.assertAlmostEqual(driver.Calculate([0.0, 0.0, -1.0e-3])[2], -100.0)
            self.assertAlmostEqual(driver.Calculate([0.0, 0.0, 1.0e-3])[2], 100.0 * (1.0 - values[-1]), 5)

    def test_park_paulino_roesler(self):
        """Energies, strengths, symmetry of the tangent, and the energy does not depend on the path if all the openings grow"""
        for changes in ({}, {"FRACTURE_ENERGY_MODE_I" : 2.0}, {"FRACTURE_ENERGY_MODE_I" : 1.0}, {"PPR_NORMAL_EXPONENT" : 1.5, "PPR_SHEAR_EXPONENT" : 1.5}):
            parameters = dict(ppr, **changes)
            for direction, strength, energy in ((np.array([0.0, 0.0, 1.0]), 30.0, parameters["FRACTURE_ENERGY_MODE_I"]), (np.array([0.6, -0.8, 0.0]), 50.0, 1.0)):
                with self.subTest(changes=changes, strength=strength):
                    self.assertAlmostEqual(Driver("ParkPaulinoRoesler", parameters).Work(Line(np.zeros(3), 6.0 * energy / strength * direction, 6000)) / energy, 1.0, 3)
                    driver = Driver("ParkPaulinoRoesler", parameters)
                    self.assertAlmostEqual(max(np.linalg.norm(driver.Calculate(x)) for x in Line(np.zeros(3), 0.03 * direction, 2000)) / strength, 1.0, 3)
            final = np.array([2.0e-3, 1.0e-3, 5.0e-3])
            middle = np.array([1.0e-3, 2.0e-4, 4.0e-3])
            works = [Driver("ParkPaulinoRoesler", parameters).Work(path) for path in (Line(np.zeros(3), final, 3000), Line(np.zeros(3), middle, 3000) + Line(middle, final, 3000))]
            self.assertAlmostEqual(works[0] / works[1], 1.0, 4)
            _, matrix = Driver("ParkPaulinoRoesler", parameters).Calculate(final, True)
            np.testing.assert_allclose(matrix, matrix.T, atol=1.0e-9 * np.abs(matrix).max())

    def test_tangents(self):
        generator = np.random.default_rng(1)
        for name, parameters in (("Linear", {"COHESIVE_NORMAL_STIFFNESS" : 3.0, "COHESIVE_SHEAR_STIFFNESS" : 2.0}), ("MixedModeBilinear", bilinear), ("MixedModeBilinear", dict(bilinear, QUADRATIC_COHESIVE_ONSET=True)), ("ParkPaulinoRoesler", ppr)):
            for dimension in (2, 3):
                for _ in range(20):
                    driver = Driver(name, parameters, dimension)
                    driver.Finalize(4.0e-3 * generator.normal(size=dimension))
                    opening = 8.0e-3 * generator.normal(size=dimension)
                    traction, matrix = driver.Calculate(opening, True)
                    h = 1.0e-8
                    numerical = np.array([(driver.Calculate(opening + h * e) - driver.Calculate(opening - h * e)) / (2.0 * h) for e in np.eye(dimension)]).T
                    np.testing.assert_allclose(matrix, numerical, atol=1.0e-5 * (np.abs(numerical).max() + 1.0))
                    np.testing.assert_allclose(driver.Calculate(opening), traction)
                # Without opening
                _, matrix = Driver(name, parameters, dimension).Calculate(np.zeros(dimension), True)
                self.assertTrue(np.all(np.isfinite(matrix)))
                self.assertGreater(np.diag(matrix).min(), 0.0)

    def test_relaxation(self):
        """The work is the sum of the fracture energy and the viscous one, and both the additional energy and the delay go to zero with the time"""
        energies = []
        for time in (0.01, 0.001):
            driver = Driver("MixedModeBilinear", dict(bilinear, DAMAGE_RELAXATION_TIME=time))
            driver.process_info[KM.DELTA_TIME] = 2.5e-4
            work = driver.Work(Line(np.zeros(3), np.array([0.0, 0.0, 0.06]), 4000))
            viscous = driver.law.GetValue(KM.KratosGlobals.GetVariable("VISCOUS_STABILISATION_DISSIPATION"))
            self.assertAlmostEqual((work - viscous) / 0.3, 1.0, 2)
            energies.append(viscous)
        self.assertGreater(energies[1], 0.0)
        self.assertLess(energies[1], 0.15 * energies[0])

    def test_fatigue(self):
        """With a constant opening, the broken part of the area grows with the rate of Paris divided by the length of the process zone"""
        fatigue = dict(bilinear, PARIS_COEFFICIENT=1.0e-3, PARIS_EXPONENT=3.0, YOUNG_MODULUS=1.0e5, CYCLES_PER_UNIT_TIME=100.0, FATIGUE_START_TIME=1.0, FATIGUE_LOAD_RATIO=0.1)
        opening = np.array([0.0, 0.0, 2.0e-3])
        onset, final = 30.0 / 1.0e5, 2.0 * 0.3 / 30.0
        area = lambda d: d * onset / (final * (1.0 - d) + d * onset)
        energy = 0.5 * 30.0 * (final - (final - 2.0e-3)**2 / (final - onset))
        rate = 1.0e-3 * (0.99 * energy / 0.3)**3 / (9.0 * math.pi / 32.0 * 1.0e5 * energy / 30.0**2)
        damage = KM.KratosGlobals.GetVariable("DAMAGE")
        for steps in (1, 7):
            driver = Driver("MixedModeBilinear", fatigue)
            driver.process_info[KM.TIME], driver.process_info[KM.DELTA_TIME] = 1.0, 1.0
            driver.Work(Line(np.zeros(3), opening, 4000))
            initial = driver.Value(damage, 0.0 * opening)
            self.assertAlmostEqual(initial, final * (2.0e-3 - onset) / (2.0e-3 * (final - onset)))
            for i in range(steps):
                driver.process_info[KM.TIME], driver.process_info[KM.DELTA_TIME] = 1.0 + 9.0 * (i + 1) / steps, 9.0 / steps
                driver.Finalize(opening)
            driver.process_info[KM.DELTA_TIME] = 0.0
            self.assertAlmostEqual((area(driver.Value(damage, opening)) - area(initial)) / (900.0 * rate), 1.0, 4)
        # Below the threshold, and after the static failure, the cycles have no effect
        driver = Driver("MixedModeBilinear", dict(fatigue, FATIGUE_THRESHOLD_ENERGY=1.1 * energy))
        driver.process_info[KM.TIME], driver.process_info[KM.DELTA_TIME] = 1.0, 1.0
        driver.Work(Line(np.zeros(3), opening, 4000))
        driver.process_info[KM.TIME], driver.process_info[KM.DELTA_TIME] = 10.0, 9.0
        driver.Finalize(opening)
        self.assertAlmostEqual(driver.Value(damage, opening), initial)

    def test_serialization(self):
        for name, parameters in (("MixedModeBilinear", bilinear), ("ParkPaulinoRoesler", ppr)):
            driver = Driver(name, parameters)
            driver.Finalize([2.0e-3, 1.0e-3, 4.0e-3])
            serializer = KM.StreamSerializer()
            serializer.Save("law", driver.law)
            reference = driver.Calculate([1.0e-3, 0.0, 2.0e-3])
            law = KM.KratosGlobals.GetConstitutiveLaw(name + "Cohesive3DLaw").Clone()
            serializer.Load("law", law)
            driver.law = law
            np.testing.assert_allclose(driver.Calculate([1.0e-3, 0.0, 2.0e-3]), reference)

    def test_errors(self):
        for name, parameters, message in (("MixedModeBilinear", dict(bilinear, COHESIVE_NORMAL_STIFFNESS=1.0e3), "The stiffness must be larger"), ("MixedModeBilinear", dict(bilinear, FRACTURE_ENERGY_MODE_I=0.0), "FRACTURE_ENERGY_MODE_I"),
                                          ("ParkPaulinoRoesler", dict(ppr, PPR_NORMAL_EXPONENT=1.0), "larger than 1"), ("ParkPaulinoRoesler", dict(ppr, PPR_SHEAR_INITIAL_SLOPE=0.6), "smaller than")):
            with self.assertRaisesRegex(Exception, message): Driver(name, parameters)



class TestPileInterfaceLaws(KratosUnittest.TestCase):
    shaft = {"PILE_SHAFT_AXIAL_STIFFNESS" : 2.0e8, "PILE_SHAFT_LATERAL_STIFFNESS" : 5.0e7, "PILE_SHAFT_AXIAL_STRENGTH" : 1.0e5, "PILE_SHAFT_LATERAL_STRENGTH" : 3.0e5}

    def test_limits(self):
        for direction in ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, -1.0], [0.3, 0.5, -0.8], [0.01, -1.0, 0.2]):
            driver = Driver("PileShaftInterface", self.shaft)
            stiffness = np.array([2.0e8, 5.0e7, 5.0e7])
            small = 1.0e-5 * np.array(direction)
            np.testing.assert_allclose(driver.Calculate(small), stiffness * small)
            scale = np.array([1.0e5, 3.0e5, 3.0e5])
            for factor in np.linspace(0.0, 1.0, 101):
                opening = factor * np.array(direction)
                traction = driver.Calculate(opening)
                self.assertLess(np.linalg.norm(traction / scale), 1.0 + 1.0e-12)
                driver.Finalize(opening)
            self.assertAlmostEqual(np.linalg.norm(traction / scale), 1.0, 12)
            # The flow is normal to the ellipse: for a large opening with one direction, du_p ~ Y^-2 s
            normal = traction / scale**2
            np.testing.assert_allclose(normal / np.linalg.norm(normal), np.array(direction) / np.linalg.norm(direction), atol=1.0e-3)

    def test_cycles(self):
        # Energy of a cycle without hardening, 4 s_y (d - s_y / k), and slope with hardening k G / (k + G)
        limit, k, d = 1.0e5, 2.0e8, 4.0e-3
        driver = Driver("PileShaftInterface", self.shaft, 2)
        work = []
        for target in (d, -d, d, -d, d):
            driver.Calculate([target, 0.0])
            driver.Finalize([target, 0.0])
            work.append(driver.Value(KM.KratosGlobals.GetVariable("PLASTIC_DISSIPATION"), [target, 0.0]))
        self.assertAlmostEqual((work[4] - work[2]) / (4.0 * limit * (d - limit / k)), 1.0, 10)
        G = 5.0e7
        driver = Driver("PileShaftInterface", {**self.shaft, "PILE_SHAFT_HARDENING_MODULUS" : G}, 2)
        first, second = driver.Calculate([1.0e-3, 0.0])[0], driver.Calculate([2.0e-3, 0.0])[0]
        self.assertAlmostEqual((second - first) / 1.0e-3 / (k * G / (k + G)), 1.0, 8)
        driver.Finalize([2.0e-3, 0.0])
        # The elastic range is 2 s_y, translated
        reverse = 2.0e-3 - 2.0 * limit / k
        self.assertAlmostEqual(driver.Calculate([reverse, 0.0])[0] / (second - 2.0 * limit), 1.0, 8)

    def test_tangent(self):
        for name, parameters, openings in (
                ("PileShaftInterface", {**self.shaft, "PILE_SHAFT_HARDENING_MODULUS" : 1.0e7}, ([1.0e-4, 1.0e-4, 0.0], [1.0e-3, 4.0e-3, -2.0e-3], [-3.0e-3, 2.0e-2, 1.0e-3], [1.0, -2.0, 0.5])),
                ("PileTipInterface", {"PILE_TIP_STIFFNESS" : 1.0e8, "PILE_TIP_STRENGTH" : 1.0e6}, ([-1.0e-3, 0.0, 0.0], [-2.0e-2, 0.0, 0.0], [1.0e-3, 0.0, 0.0]))):
            driver = Driver(name, parameters)
            for opening in openings:
                _, tangent = driver.Calculate(opening, True)
                numerical = np.zeros((3, 3))
                h = 1.0e-6 * max(np.abs(opening))
                for j in range(3):
                    step = h * np.eye(3)[j]
                    numerical[:, j] = (driver.Calculate(opening + step) - driver.Calculate(opening - step)) / (2.0 * h)
                np.testing.assert_allclose(tangent, numerical, atol=1.0e-6 * max(np.abs(numerical).max(), 1.0e8))
                driver.Finalize(opening)

    def test_tip(self):
        driver = Driver("PileTipInterface", {"PILE_TIP_STIFFNESS" : 1.0e8, "PILE_TIP_STRENGTH" : 1.0e6}, 2)
        self.assertEqual(driver.Calculate([1.0e-3, 2.0e-3])[0], 0.0)
        self.assertAlmostEqual(driver.Calculate([-5.0e-3, 0.0])[0], -5.0e5, 6)
        self.assertAlmostEqual(driver.Calculate([-3.0e-2, 0.0])[0], -1.0e6, 6)
        driver.Finalize([-3.0e-2, 0.0])
        self.assertEqual(driver.Calculate([-1.9e-2, 0.0])[0], 0.0) # Gap
        self.assertAlmostEqual(driver.Calculate([-2.5e-2, 0.0])[0], -5.0e5, 6)
        self.assertAlmostEqual(driver.Value(KM.KratosGlobals.GetVariable("PLASTIC_DISSIPATION"), [-3.0e-2, 0.0]), 2.0e4, 6)

    def test_check(self):
        for name, parameters in (("PileShaftInterface", {**self.shaft, "PILE_SHAFT_AXIAL_STRENGTH" : 0.0}), ("PileShaftInterface", {"PILE_SHAFT_AXIAL_STIFFNESS" : 1.0}), ("PileTipInterface", {"PILE_TIP_STIFFNESS" : -1.0})):
            with self.assertRaisesRegex(Exception, "PILE_"): Driver(name, parameters)


if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
