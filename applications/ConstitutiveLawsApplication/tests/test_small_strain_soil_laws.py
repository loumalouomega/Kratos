import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis
from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite

from test_critical_state_laws import _settings, _isotropic, _p, _q, clay, M

# kPa
G0, G_REF = 60.0e3, 4.0e-4
iwan = {"SHEAR_MODULUS" : G0, "POISSON_RATIO" : 0.3, "REFERENCE_SHEAR_STRAIN" : G_REF}
combined = dict(clay, SHEAR_MODULUS=G0, REFERENCE_SHEAR_STRAIN=G_REF, CRITICAL_STATE_SHEAR_RATIO=0.1)
sand = {"SECANT_MODULUS_50" : 30.0e3, "UNLOADING_MODULUS" : 90.0e3, "OEDOMETER_MODULUS" : 30.0e3, "POISSON_RATIO" : 0.2, "PRESSURE_EXPONENT" : 0.5, "REFERENCE_PRESSURE" : 100.0,
    "FRICTION_ANGLE" : 35.0, "COHESION" : 0.0, "DILATANCY_ANGLE" : 5.0}
sand_small = dict(sand, SMALL_STRAIN_SHEAR_MODULUS=112.5e3, REFERENCE_SHEAR_STRAIN=2.0e-4)
IWAN, COMBINED, HARDENING = "SmallStrainImplicitIwan3DLaw", "SmallStrainImplicitCamClayIwan3DLaw", "SmallStrainImplicitHardeningSoilSmall3DLaw"


def _run(law, parameters, initial_stress, controls, steps, variables=()):
    vectors = {name : value for name, value in parameters.items() if isinstance(value, (list, tuple, int))}
    settings = _settings(law, {name : value for name, value in parameters.items() if name not in vectors}, initial_stress, controls, steps, variables=variables)
    for name, value in vectors.items():
        if isinstance(value, int): settings["material_parameters"].AddInt(name, value)
        else: settings["material_parameters"].AddVector(name, KM.Vector(list(value)))
    results = MaterialPointAnalysis(settings).Run()
    return np.array(results["STRAIN"]), np.array(results["CAUCHY_STRESS_VECTOR"]), results


def _shear(table):
    """Simple shear with constant volume"""
    controls = {name : ("strain", 0.0) for name in ("XX", "YY", "ZZ", "YZ", "XZ")}
    controls["XY"] = ("strain", table)
    return controls


def _cycle(amplitude, cycles=1):
    return [[0.0, 0.0]] + [[(1.0 + 2.0 * i) / (4.0 * cycles + 1.0), amplitude * (-1)**i] for i in range(2 * cycles + 1)]


def _damping(strain, stress, steps_per_branch):
    """Of the last closed cycle"""
    g, tau = strain[-2 * steps_per_branch - 1:], stress[-2 * steps_per_branch - 1:]
    return 0.5 * np.sum((tau[1:] + tau[:-1]) * np.diff(g)) / (4.0 * math.pi * 0.5 * g.max() * tau.max())


def _masing_damping(x):
    return 4.0 / math.pi * (1.0 + 1.0 / x) * (1.0 - math.log(1.0 + x) / x) - 2.0 / math.pi


class TestSmallStrainSoilLaws(KratosUnittest.TestCase):

    def test_backbone(self):
        """The curve passes through its points, and its error falls with the number of surfaces"""
        errors = []
        for number in (5, 10, 20):
            strain, stress, _ = _run(IWAN, dict(iwan, NUMBER_OF_YIELD_SURFACES=number), [0.0] * 6, _shear([[0.0, 0.0], [1.0, 1.0e-2]]), 1000)
            points = 1.0e-5 * 1000.0**(np.arange(number) / (number - 1.0))
            g, tau = np.concatenate(([0.0], strain[:, 3])), np.concatenate(([0.0], stress[:, 3]))
            exact = G0 * g / (1.0 + g / G_REF)
            errors.append(np.abs(tau - exact).max() / (G0 * G_REF))
            at_points = np.interp(points[-2:], g, tau)
            np.testing.assert_allclose(at_points, G0 * points[-2:] / (1.0 + points[-2:] / G_REF), rtol=2.0e-3)
        self.assertLess(errors[0], 0.11)
        self.assertLess(errors[1], 0.03)
        self.assertLess(errors[2], 0.007)

        # The same curve as a table, and after the last point the stress is constant
        points = 1.0e-5 * 1000.0**(np.arange(10) / 9.0)
        table = {"SHEAR_MODULUS" : G0, "POISSON_RATIO" : 0.3, "BACKBONE_SHEAR_STRAINS" : points.tolist(), "BACKBONE_MODULUS_RATIOS" : (1.0 / (1.0 + points / G_REF)).tolist()}
        loading = _shear([[0.0, 0.0], [1.0, 2.0e-2]])
        _, expected, _ = _run(IWAN, iwan, [0.0] * 6, loading, 50)
        _, stress, _ = _run(IWAN, table, [0.0] * 6, loading, 50)
        np.testing.assert_allclose(stress, expected, atol=1.0e-9)
        self.assertAlmostEqual(stress[-1, 3], stress[-20, 3], 8)
        self.assertAlmostEqual(stress[-1, 3] / (G0 * 1.0e-2 / (1.0 + 1.0e-2 / G_REF)), 1.0, 8)

        # In triaxial compression the equivalent strain is the axial strain minus the lateral one
        strain, stress, _ = _run(IWAN, iwan, _isotropic(100.0), {"ZZ" : ("strain", -5.0e-4)}, 1)
        g = 2.0 / math.sqrt(3.0) * (strain[-1, 0] - strain[-1, 2])
        self.assertAlmostEqual(_q(stress)[-1] / math.sqrt(3.0) / (G0 * g / (1.0 + g / G_REF)), 1.0, delta=0.03)

    def test_masing_damping(self):
        for x, reference in ((0.1, 0.0202), (1.0, 0.1448), (10.0, 0.4281)):
            self.assertAlmostEqual(_masing_damping(x), reference, 4)
            amplitude = x * G_REF
            parameters = dict(iwan, NUMBER_OF_YIELD_SURFACES=20, MINIMUM_SURFACE_STRAIN=0.02 * amplitude, MAXIMUM_SURFACE_STRAIN=amplitude)
            steps = 200
            strain, stress, _ = _run(IWAN, parameters, [0.0] * 6, _shear(_cycle(amplitude, 3)), 13 * steps // 2)
            self.assertAlmostEqual(_damping(strain[:, 3], stress[:, 3], steps) / reference, 1.0, delta=0.02)
            # The cycles are closed and they do not change
            np.testing.assert_allclose(stress[-1], stress[-1 - 2 * steps], atol=1.0e-9 * G0 * G_REF)
            np.testing.assert_allclose(stress[-1 - steps, 3], -stress[-1, 3], atol=1.0e-9 * G0 * G_REF)

    def test_no_ratcheting(self):
        """Symmetric shear does not accumulate strain. With a static shear load the strain tends to a limit, when the load is in the surfaces that do not yield"""
        strain, _, _ = _run(IWAN, iwan, _isotropic(50.0), {"XY" : ("strain", _cycle(1.0e-3, 10))}, 820)
        self.assertLess(np.abs(strain[:, :3]).max(), 1.0e-12)
        strain, _, _ = _run(IWAN, iwan, [-50.0, -50.0, -60.0, 0.0, 0.0, 0.0], {"XY" : ("strain", _cycle(1.0e-3, 40))}, 3220)
        rates = np.abs(np.diff(strain[19::80, 2]))
        self.assertTrue(np.all(np.diff(rates) < 0.0))
        self.assertLess(rates[-1], 0.05 * rates[0])

    def test_pressure_dependence(self):
        """The modulus and the reference strain are the ones of the initial pressure, and the initial state is in equilibrium"""
        parameters = dict(iwan, PRESSURE_EXPONENT=0.5, REFERENCE_STRAIN_EXPONENT=0.3, REFERENCE_PRESSURE=100.0)
        for p in (25.0, 100.0, 400.0):
            modulus, reference = G0 * (p / 100.0)**0.5, G_REF * (p / 100.0)**0.3
            _, stress, _ = _run(IWAN, parameters, _isotropic(p), _shear([[0.0, 0.0], [1.0, 1.0e-6]]), 1)
            slope = 1.0 / (1.0 + 1.0e-5 / G_REF)
            self.assertAlmostEqual(stress[-1, 3] / (1.0e-6 * modulus * slope), 1.0, 8)
            g = 1.0e-2 * (p / 100.0)**0.3
            _, stress, _ = _run(IWAN, parameters, _isotropic(p), _shear([[0.0, 0.0], [1.0, g]]), 3)
            self.assertAlmostEqual(stress[-1, 3] / (modulus * g / (1.0 + g / reference)), 1.0, 8)
        # Initial state of gravity with K0 = 0.8: the lateral and vertical stresses do not change, and the following curve is the one after that shear
        initial = [-80.0, -80.0, -100.0, 0.0, 0.0, 0.0]
        strain, stress, _ = _run(IWAN, parameters, initial, {}, 1)
        np.testing.assert_allclose(stress[-1], initial, atol=1.0e-8)
        np.testing.assert_allclose(strain[-1], 0.0, atol=1.0e-12)
        with self.assertRaisesRegex(RuntimeError, "initial compressive stress"):
            _run(IWAN, parameters, [0.0] * 6, {}, 1)
        with self.assertRaisesRegex(RuntimeError, "larger than the strength"):
            _run(IWAN, iwan, [0.0, 0.0, 0.0, 100.0, 0.0, 0.0], {}, 1)

    def test_cam_clay_limits(self):
        """Only Cam-Clay with the ratio 1, and the curve of Iwan with small strains and a large consolidation"""
        controls = {"ZZ" : ("strain", -0.1), "XY" : ("strain", 0.02)}
        _, expected, _ = _run("SmallStrainImplicitModifiedCamClay3DLaw", dict(clay, SHEAR_MODULUS=G0), _isotropic(100.0), controls, 50)
        _, stress, _ = _run(COMBINED, dict(combined, CRITICAL_STATE_SHEAR_RATIO=1.0), _isotropic(100.0), controls, 50)
        np.testing.assert_allclose(stress, expected, atol=1.0e-7)

        cycle = _shear(_cycle(2.0e-3))
        small = dict(iwan, MAXIMUM_SURFACE_STRAIN=3.0e-3)
        _, expected, _ = _run(IWAN, small, _isotropic(100.0), cycle, 100)
        _, stress, _ = _run(COMBINED, dict(combined, MAXIMUM_SURFACE_STRAIN=3.0e-3, CRITICAL_STATE_SHEAR_RATIO=0.01, OVER_CONSOLIDATION_RATIO=50.0), _isotropic(100.0), cycle, 100)
        np.testing.assert_allclose(stress[:, 3], expected[:, 3], atol=1.0e-9 * G0)

        # The initial state with shear does not change
        initial = [-80.0, -80.0, -110.0, 0.0, 0.0, 0.0]
        strain, stress, _ = _run(COMBINED, combined, initial, {}, 1)
        np.testing.assert_allclose(strain, 0.0, atol=1.0e-11)
        np.testing.assert_allclose(stress[-1], initial, atol=1.0e-7)

    def test_cam_clay_critical_state(self):
        """q = M p + the strength of the surfaces, with constant volume. With small strains the damping is not zero"""
        ratio = 0.02
        parameters = dict(combined, CRITICAL_STATE_SHEAR_RATIO=ratio)
        strain, stress, _ = _run(COMBINED, parameters, _isotropic(100.0), {"ZZ" : ("strain", -1.5)}, 1500)
        p, q = _p(stress)[-1], _q(stress)[-1]
        self.assertAlmostEqual(p - q / 3.0, 100.0, 6)
        points = 1.0e-5 * 1000.0**(np.arange(10) / 9.0)
        tau = G0 * points / (1.0 + points / G_REF)
        strength = math.sqrt(3.0) * sum(max(a - b, 0.0) * g for a, b, g in self._elements(points, tau, ratio * G0))
        self.assertAlmostEqual(q / (M * p + strength), 1.0, 3)
        volume = strain[:, :3].sum(axis=1)
        self.assertLess(abs(volume[-1] - volume[-100]), 1.0e-3 * abs(volume[-1]))

        overconsolidated = dict(parameters, OVER_CONSOLIDATION_RATIO=4.0)
        strain, stress, _ = _run(COMBINED, overconsolidated, _isotropic(100.0), _shear(_cycle(G_REF, 2)), 450)
        self.assertAlmostEqual(_damping(strain[:, 3], stress[:, 3], 100), _masing_damping(1.0), delta=0.02)

    @staticmethod
    def _elements(points, tau, cam_clay):
        slopes = np.diff(np.concatenate(([0.0], tau))) / np.diff(np.concatenate(([0.0], points))) - cam_clay
        slopes = np.append(np.maximum(slopes, 0.0), 0.0)
        return zip(slopes[:-1], slopes[1:], points)

    def test_hardening_soil_triaxial(self):
        """Hyperbola of the drained test, strength, unloading modulus and dilatancy"""
        parameters = dict(sand, DILATANCY_ANGLE=0.0, OVER_CONSOLIDATION_RATIO=20.0)
        sin = math.sin(math.radians(35.0))
        for lateral in (50.0, 200.0):
            strength = 2.0 * sin / (1.0 - sin) * lateral
            modulus, unloading = 30.0e3 * (lateral / 100.0)**0.5, 90.0e3 * (lateral / 100.0)**0.5
            strain, stress, _ = _run(HARDENING, parameters, _isotropic(lateral), {"ZZ" : ("strain", [[0.0, 0.0], [0.5, -0.006], [0.55, -0.0055], [1.0, -0.15]])}, 400)
            q, axial = _q(stress), -strain[:, 2]
            first = q[:200]
            np.testing.assert_allclose(axial[:200], strength / 0.9 / (2.0 * modulus) * first / (strength / 0.9 - first), rtol=1.0e-6)
            self.assertAlmostEqual((q[210] - q[200]) / (axial[210] - axial[200]) / unloading, 1.0, 5)
            self.assertAlmostEqual(q[-1] / strength, 1.0, 8)
        # At failure with dilatancy
        strain, stress, _ = _run(HARDENING, dict(parameters, DILATANCY_ANGLE=5.0), _isotropic(100.0), {"ZZ" : ("strain", -0.15)}, 200)
        rates = strain[-1] - strain[-20]
        sin_dilatancy = math.sin(math.radians(5.0))
        self.assertAlmostEqual(rates[:3].sum() / (2.0 * (-rates[2] + rates[:3].sum() / 3.0) / (1.0 - sin_dilatancy / 3.0)) / sin_dilatancy, 1.0, 6)
        # Extension
        _, stress, _ = _run(HARDENING, parameters, _isotropic(100.0), {"ZZ" : ("strain", 0.1)}, 100)
        self.assertAlmostEqual(stress[-1, 2] / (-100.0 * (1.0 - sin) / (1.0 + sin)), 1.0, 8)

    def test_hardening_soil_oedometer(self):
        """The cap gives the oedometer modulus and the coefficient of earth pressure"""
        sin = math.sin(math.radians(35.0))
        for coefficient, exponent in ((1.0 - sin, 0.5), (0.5, 1.0), (0.45, 0.7)):
            parameters = dict(sand, PRESSURE_EXPONENT=exponent, NORMAL_EARTH_PRESSURE_COEFFICIENT=coefficient)
            initial = [-20.0 * coefficient, -20.0 * coefficient, -20.0, 0.0, 0.0, 0.0]
            controls = {name : ("strain", 0.0) for name in ("XX", "YY", "XY", "YZ", "XZ")}
            controls["ZZ"] = ("stress", [[0.0, -20.0], [0.8, -180.0], [1.0, -140.0]])
            strain, stress, _ = _run(HARDENING, parameters, initial, controls, 1000)
            vertical = -stress[:, 2]
            i = int(np.argmin(np.abs(vertical[:800] - 100.0)))
            self.assertAlmostEqual((vertical[i + 5] - vertical[i - 5]) / -(strain[i + 5, 2] - strain[i - 5, 2]) / 30.0e3, 1.0, delta=0.005)
            np.testing.assert_allclose(stress[:800, 0] / stress[:800, 2], coefficient, rtol=5.0e-3)
            self.assertGreater(stress[-1, 0] / stress[-1, 2], coefficient * 1.05)
        with self.assertRaisesRegex(RuntimeError, "There is no cap"):
            _run(HARDENING, dict(sand, OEDOMETER_MODULUS=70.0e3), _isotropic(100.0), {}, 1)

    def test_hardening_soil_small_strains(self):
        """The modulus of small strains, its reduction, and its recovery after each reversal"""
        parameters = dict(sand_small, OVER_CONSOLIDATION_RATIO=20.0, PRESSURE_EXPONENT=0.0)
        unloading = 0.5 * 90.0e3 / 1.2
        limit = 2.0e-4 / 0.385 * (math.sqrt(112.5e3 / unloading) - 1.0)
        factor = 0.5 * math.sqrt(3.0) # Strain of the history in simple shear divided by the shear strain
        def stress_increment(g):
            first = min(factor * g, limit) / factor
            return 112.5e3 * first / (1.0 + 0.385 * factor * first / 2.0e-4) + unloading * (g - first)
        # With a plastic strain before, a small unloading and reloading are elastic
        table = [[0.0, 0.0], [0.5, 4.0e-3], [1.0, 3.2e-3]]
        strain, stress, _ = _run(HARDENING, parameters, _isotropic(100.0), _shear(table), 200)
        for i in (101, 110, 130, 160):
            self.assertAlmostEqual((stress[99, 3] - stress[i, 3]) / stress_increment(strain[99, 3] - strain[i, 3]), 1.0, 5)
        # The initial modulus. In the first loading there is also a plastic strain
        _, stress, _ = _run(HARDENING, parameters, _isotropic(100.0), _shear([[0.0, 0.0], [1.0, 1.0e-7]]), 1)
        self.assertLess(stress[-1, 3] / 1.0e-7 / 112.5e3, 1.0)
        self.assertGreater(stress[-1, 3] / 1.0e-7 / 112.5e3, 0.85)
        # Far from it, the result tends to the one without small strains
        axial = {"ZZ" : ("strain", -0.05)}
        _, small, _ = _run(HARDENING, parameters, _isotropic(100.0), axial, 200)
        _, large, _ = _run(HARDENING, dict(sand, OVER_CONSOLIDATION_RATIO=20.0, PRESSURE_EXPONENT=0.0), _isotropic(100.0), axial, 200)
        q_small, q_large = _q(small), _q(large)
        self.assertGreater(q_small[0], 1.3 * q_large[0])
        self.assertAlmostEqual(q_small[-1] / q_large[-1], 1.0, delta=0.01)
        # The energy of a cycle is dissipated
        strain, stress, _ = _run(HARDENING, parameters, _isotropic(100.0), _shear(_cycle(2.0e-4, 3)), 1300)
        self.assertGreater(_damping(strain[:, 3], stress[:, 3], 200), 0.02)

    def test_hardening_soil_random_paths(self):
        """Large and random increments, also in tension, are always integrated"""
        generator = np.random.default_rng(1)
        for i in range(64):
            parameters = dict(sand_small if i % 2 else sand, COHESION=50.0 * (i // 2 % 2), DILATANCY_ANGLE=5.0 * (i % 3), PRESSURE_EXPONENT=0.5 + 0.5 * (i // 4 % 2))
            points = generator.normal(size=(3, 6)) * 10.0**generator.uniform(-4.0, -1.5)
            controls = {name : ("strain", [[0.0, 0.0]] + [[(j + 1) / 3.0, points[j, k]] for j in range(3)]) for k, name in enumerate(("XX", "YY", "ZZ", "XY", "YZ", "XZ"))}
            _, stress, _ = _run(HARDENING, parameters, _isotropic(100.0), controls, 30 if i // 8 % 2 else 3)
            # Inside of Mohr-Coulomb in the corners of compression and extension, and close to it between them
            principal = np.sort(-np.linalg.eigvalsh(stress[-1][[[0, 3, 5], [3, 1, 4], [5, 4, 2]]]))
            sin, attraction = math.sin(math.radians(35.0)), parameters["COHESION"] / math.tan(math.radians(35.0))
            self.assertLess(principal[2] + attraction, 1.35 * (1.0 + sin) / (1.0 - sin) * (principal[0] + attraction) + 0.01)

    def test_robustness(self):
        tables = {"XX" : [[0.0, 0.0], [0.4, -0.003], [1.0, 0.002]], "YY" : [[0.0, 0.0], [0.4, -0.004], [1.0, -0.012]], "XY" : [[0.0, 0.0], [0.5, 0.006], [1.0, 0.002]], "ZZ" : [[0.0, 0.0], [1.0, -0.002]]}
        pressure = dict(iwan, PRESSURE_EXPONENT=0.5, REFERENCE_PRESSURE=100.0)
        for law, parameters, plane in (("Iwan", iwan, {"REFERENCE_SHEAR_STRAIN" : 5.0e-3}), ("Iwan", pressure, {"REFERENCE_SHEAR_STRAIN" : 5.0e-3}), ("CamClayIwan", combined, {"TENSILE_PRESSURE_OFFSET" : 5.0}), ("HardeningSoilSmall", sand, {"COHESION" : 50.0}),
                ("HardeningSoilSmall", sand_small, {"COHESION" : 50.0})):
            for hypothesis, size in (("3D", 6), ("Axisymmetric2D", 4), ("PlaneStrain2D", 3)):
                # In plane strain the initial stress does not have the component ZZ
                if size == 3: parameters = dict(parameters, **plane)
                initial = [-100.0, -100.0, -100.0, 0.0, 0.0, 0.0][:size] if size > 3 else [-100.0, -100.0, 0.0]
                settings = KM.Parameters("""{"analysis" : {}, "optional_parameters" : ["TENSILE_PRESSURE_OFFSET", "OVER_CONSOLIDATION_RATIO", "PRESSURE_EXPONENT", "REFERENCE_PRESSURE", "REFERENCE_SHEAR_STRAIN", "SMALL_STRAIN_SHEAR_MODULUS"],
                    "tolerances" : {"tangent" : 1e-4, "units" : 1e-6, "tangent_skipped_steps" : 1}}""")
                settings["analysis"] = _settings("SmallStrainImplicit" + law + hypothesis + "Law", parameters, initial, {key : ("strain", value) for key, value in tables.items() if size > 3 or key != "ZZ"}, 100)
                for result in RunLawRobustnessSuite(settings).values():
                    with self.subTest(law=law, hypothesis=hypothesis, check=result.name):
                        self.assertTrue(result.passed, msg=str(result))

    def test_errors(self):
        for law, parameters, message in ((IWAN, dict(iwan, BACKBONE_EXPONENT=1.5), "larger than 1"), (IWAN, dict(iwan, NUMBER_OF_YIELD_SURFACES=50), "between 2 and 20"),
            (IWAN, dict(iwan, BACKBONE_SHEAR_STRAINS=[1.0e-4, 1.0e-3], BACKBONE_MODULUS_RATIOS=[0.5, 0.9]), "decreasing slope"), (COMBINED, dict(combined, CRITICAL_STATE_SHEAR_RATIO=2.0), "larger than 1"),
            (HARDENING, dict(sand, UNLOADING_MODULUS=40.0e3), "two times"), (HARDENING, dict(sand_small, SMALL_STRAIN_SHEAR_MODULUS=1.0e3), "must not be smaller")):
            with self.assertRaisesRegex(RuntimeError, message):
                _run(law, parameters, _isotropic(100.0), {}, 1)


if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
