import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis
from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite

# kPa. The specific volume is 2
LAMBDA, KAPPA, M, V = 0.2, 0.04, 1.2, 2.0
clay = {"CRITICAL_STATE_LINE" : M, "NORMAL_COMPRESSION_SLOPE" : LAMBDA, "SWELLING_SLOPE" : KAPPA, "INITIAL_VOID_RATIO" : V - 1.0, "SHEAR_MODULUS" : 3000.0, "OVER_CONSOLIDATION_RATIO" : 1.0}
barcelona = dict(clay, COMPRESSION_SLOPE_RATIO=0.75, SUCTION_STIFFENING_RATE=0.0125, COLLAPSE_REFERENCE_PRESSURE=10.0, SUCTION_COHESION_SLOPE=0.6, SUCTION_REFERENCE_PRESSURE=101.325, SUCTION_SWELLING_SLOPE=0.008)
MCC, BBM = "SmallStrainImplicitModifiedCamClay3DLaw", "SmallStrainImplicitBarcelonaBasic3DLaw"


def _settings(law, parameters, initial_stress, controls, steps=100, suction=None, variables=()):
    """controls: {component : (type, final value or table)}. The table of the time goes from 0 to 1. A final value of stress starts from the initial one"""
    settings = KM.Parameters("""{"material_parameters" : {}, "controls" : {}, "time_steps" : {}, "nodal_variables" : {}, "linear_conditions" : {}}""")
    settings.AddString("constitutive_law", law)
    for name, value in parameters.items(): settings["material_parameters"].AddDouble(name, value)
    settings.AddVector("initial_stress", KM.Vector(initial_stress))
    for i, name in enumerate(("XX", "YY", "ZZ", "XY", "YZ", "XZ") if len(initial_stress) == 6 else ("XX", "YY", "ZZ", "XY") if len(initial_stress) == 4 else ("XX", "YY", "XY")):
        control_type, table = controls.get(name, ("stress", initial_stress[i]))
        if not isinstance(table, list): table = [[0.0, initial_stress[i] if control_type == "stress" else 0.0], [1.0, table]]
        settings["controls"].AddValue(name, KM.Parameters("""{"type" : "%s", "table" : %s}""" % (control_type, [[float(a), float(b)] for a, b in table])))
    if suction is not None:
        settings["nodal_variables"].AddValue("SUCTION", KM.Parameters("""{"table" : %s}""" % [[float(a), float(b)] for a, b in suction]))
    settings["time_steps"].AddInt("number_of_steps", steps)
    settings.AddStringArray("output_variables", list(variables))
    return settings


def _run(*args, **kwargs):
    results = MaterialPointAnalysis(_settings(*args, **kwargs)).Run()
    return np.array(results["STRAIN"]), np.array(results["CAUCHY_STRESS_VECTOR"]), results


def _isotropic(pressure):
    return [-pressure] * 3 + [0.0] * 3


def _p(stress):
    return -stress[:, :3].sum(axis=1) / 3.0


def _q(stress):
    deviator = stress.copy()
    deviator[:, :3] += _p(stress)[:, None]
    return np.sqrt(1.5 * ((deviator[:, :3]**2).sum(axis=1) + 2.0 * (deviator[:, 3:]**2).sum(axis=1)))


def _all(control_type, table):
    return {name : (control_type, table) for name in ("XX", "YY", "ZZ")}


class TestCriticalStateLaws(KratosUnittest.TestCase):

    def test_elastic_cycle(self):
        """The work of a closed cycle is zero, also if the shear modulus depends on the pressure"""
        proportional = {key : value for key, value in clay.items() if key != "SHEAR_MODULUS"}
        proportional["POISSON_RATIO"] = 0.25
        for parameters in (clay, proportional):
            parameters = dict(parameters, PRE_CONSOLIDATION_STRESS=5000.0)
            # Compression, shear, extension and return
            controls = {"XX" : ("strain", [[0.0, 0.0], [0.25, -0.005], [0.5, -0.011], [0.75, 0.001], [1.0, 0.0]]), "YY" : ("strain", [[0.0, 0.0], [0.25, -0.005], [0.5, 0.0], [0.75, 0.003], [1.0, 0.0]]),
                "ZZ" : ("strain", [[0.0, 0.0], [0.25, -0.005], [0.75, 0.002], [1.0, 0.0]]), "XY" : ("strain", [[0.0, 0.0], [0.5, 0.01], [1.0, 0.0]])}
            strain, stress, results = _run(MCC, parameters, _isotropic(100.0), controls, 800, variables=["STRAIN_ENERGY", "PLASTIC_VOLUMETRIC_COMPRESSION"])
            strain, stress = np.vstack((np.zeros(6), strain)), np.vstack((_isotropic(100.0), stress))
            work = np.concatenate(([0.0], np.cumsum(np.sum(0.5 * (stress[1:] + stress[:-1]) * np.diff(strain, axis=0), axis=1))))
            np.testing.assert_allclose(stress[-1], stress[0], atol=1.0e-9)
            self.assertEqual(results["PLASTIC_VOLUMETRIC_COMPRESSION"][-1], 0.0)
            self.assertLess(abs(work[-1]), 1.0e-5 * np.abs(work).max())
            np.testing.assert_allclose(np.array(results["STRAIN_ENERGY"]), work[1:], atol=1.0e-5 * np.abs(work).max())
            self.assertGreater(_q(stress).max(), 30.0)

    def test_isotropic_compression(self):
        # Loading, unloading and reloading. The specific volume is v (1 + eps_v)
        strain, stress, results = _run(MCC, clay, _isotropic(100.0), _all("stress", [[0.0, -100.0], [0.5, -400.0], [0.75, -50.0], [1.0, -600.0]]), 40, variables=["PRE_CONSOLIDATION_STRESS"])
        v = V * (1.0 + strain[:, :3].sum(axis=1))
        pressures = _p(stress)
        np.testing.assert_allclose(v[:20], V - LAMBDA * np.log(pressures[:20] / 100.0), rtol=1.0e-9)
        np.testing.assert_allclose(v[20:30], v[19] - KAPPA * np.log(pressures[20:30] / 400.0), rtol=1.0e-9)
        self.assertAlmostEqual(v[-1], V - LAMBDA * math.log(6.0), 8)
        self.assertAlmostEqual(results["PRE_CONSOLIDATION_STRESS"][29], 400.0, 6)

    def test_undrained_triaxial(self):
        # Closed solution for the critical state, with any over-consolidation ratio
        for ratio, steps in ((1.0, 200), (8.0, 400)):
            parameters = dict(clay, OVER_CONSOLIDATION_RATIO=ratio)
            strain, stress, _ = _run(MCC, parameters, _isotropic(100.0), {"XX" : ("strain", 0.15), "YY" : ("strain", 0.15), "ZZ" : ("strain", -0.3)}, steps)
            p, q = _p(stress), _q(stress)
            pressure = 100.0 * (0.5 * ratio)**((LAMBDA - KAPPA) / LAMBDA)
            self.assertAlmostEqual(p[-1] / pressure, 1.0, 5)
            self.assertAlmostEqual(q[-1] / (M * pressure), 1.0, 5)
            if ratio == 1.0:
                self.assertAlmostEqual(p[-1], 57.43, 2)
                self.assertAlmostEqual(q[-1], 68.92, 2)
                self.assertAlmostEqual(100.0 + q[-1] / 3.0 - p[-1], 65.54, 2) # Pore pressure

    def test_drained_triaxial(self):
        # With constant lateral stress dq = 3 dp
        critical = 100.0 / (1.0 - M / 3.0)
        # Normally consolidated: hardening. The steps control the axial strain
        strain, stress, _ = _run(MCC, clay, _isotropic(100.0), {"ZZ" : ("strain", -1.0)}, 200)
        q = _q(stress)
        self.assertAlmostEqual(q[-1] / (M * critical), 1.0, 2)
        self.assertTrue(np.all(np.diff(q) > 0.0))
        # Volume: v = Gamma - lambda ln p, from the same compression line
        p_c = 2.0 * _p(stress)[-1]
        expected = V - LAMBDA * math.log(p_c / 100.0) + KAPPA * math.log(2.0)
        self.assertAlmostEqual(V * (1.0 + strain[-1, :3].sum()), expected, 2)
        # Over-consolidated: a peak above the critical state, dilatancy and softening
        strain, stress, _ = _run(MCC, dict(clay, OVER_CONSOLIDATION_RATIO=10.0), _isotropic(100.0), {"ZZ" : ("strain", -1.0)}, 400)
        q = _q(stress)
        self.assertGreater(q.max(), 1.5 * M * critical)
        self.assertAlmostEqual(q[-1] / (M * critical), 1.0, 2)
        self.assertGreater(strain[-1, :3].sum(), 0.03)
        # The peak is the intersection of the path with the first surface: q^2 = M^2 p (p_c - p)
        a, b, c = 9.0 + M**2, -(1800.0 + M**2 * 1000.0), 90000.0
        peak = (-b + math.sqrt(b * b - 4.0 * a * c)) / (2.0 * a)
        self.assertAlmostEqual(q.max() / (3.0 * (peak - 100.0)), 1.0, 1)

    def test_barcelona_without_suction(self):
        path = {"ZZ" : ("strain", [[0.0, 0.0], [0.6, -0.08], [1.0, -0.06]]), "XX" : ("strain", 0.01), "YZ" : ("strain", 0.05)}
        initial = [-80.0, -90.0, -120.0, 5.0, 0.0, 10.0]
        _, reference, _ = _run(MCC, clay, initial, path, 50)
        _, stress, _ = _run(BBM, dict(barcelona, FLOW_NON_ASSOCIATIVITY=1.0), initial, path, 50)
        np.testing.assert_allclose(stress, reference, rtol=1.0e-10)
        # One dimensional compression. The default flow gives K_0 = 1 - sin(phi), without the elastic shear strain
        sine = 3.0 * M / (6.0 + M)
        for law, parameters, expected, tolerance in ((BBM, dict(barcelona, SHEAR_MODULUS=1.0e6), 1.0 - sine, 0.01), (MCC, dict(clay, SHEAR_MODULUS=1.0e6), None, None)):
            _, stress, _ = _run(law, parameters, _isotropic(100.0), {"XX" : ("strain", 0.0), "YY" : ("strain", 0.0), "ZZ" : ("strain", -0.4)}, 200)
            ratio = stress[-1, 0] / stress[-1, 2]
            if expected is not None: self.assertLess(abs(ratio - expected), tolerance)
            else: self.assertGreater(ratio, 1.0 - sine + 0.1)

    def test_collapse_and_drying(self):
        suction = 200.0
        parameters = dict(barcelona, INITIAL_SUCTION=suction, PRE_CONSOLIDATION_STRESS=100.0)
        del parameters["OVER_CONSOLIDATION_RATIO"]
        exponent = (LAMBDA - KAPPA) / (LAMBDA * (0.25 * math.exp(-0.0125 * suction) + 0.75) - KAPPA)
        # Loading with suction below p_0(s), and wetting. The first part is elastic
        load = 200.0
        self.assertLess(load, 10.0 * 10.0**exponent)
        strain, _, results = _run(BBM, parameters, _isotropic(50.0), _all("stress", [[0.0, -50.0], [0.5, -load], [1.0, -load]]), 40, [[0.0, suction], [0.5, suction], [1.0, 0.0]], ["PRE_CONSOLIDATION_STRESS", "PLASTIC_VOLUMETRIC_COMPRESSION"])
        volumetric = -strain[:, :3].sum(axis=1)
        self.assertAlmostEqual(volumetric[19], KAPPA / V * math.log(load / 50.0), 10)
        plastic = (LAMBDA - KAPPA) / V * math.log(load / 100.0)
        swelling = 0.008 / V * math.log((suction + 101.325) / 101.325)
        self.assertAlmostEqual(results["PLASTIC_VOLUMETRIC_COMPRESSION"][-1], plastic, 9)
        self.assertAlmostEqual(volumetric[-1] - volumetric[19], plastic - swelling, 9)
        self.assertAlmostEqual(results["PRE_CONSOLIDATION_STRESS"][-1], load, 6)
        # Slope of the compression with suction
        high = 2.0 * 10.0 * 10.0**exponent
        strain, _, _ = _run(BBM, parameters, _isotropic(50.0), _all("stress", [[0.0, -50.0], [0.5, -high], [1.0, -2.0 * high]]), 40, [[0.0, suction], [1.0, suction]])
        volumetric = -strain[:, :3].sum(axis=1)
        self.assertAlmostEqual((volumetric[-1] - volumetric[19]) * V / math.log(2.0), LAMBDA * (0.25 * math.exp(-0.0125 * suction) + 0.75), 8)
        # Drying below and above the largest suction
        parameters = dict(parameters, INITIAL_SUCTION=0.0, SUCTION_YIELD_LIMIT=150.0, SUCTION_COMPRESSION_SLOPE=0.08)
        strain, stress, results = _run(BBM, parameters, _isotropic(50.0), {}, 50, [[0.0, 0.0], [0.2, 140.0], [0.4, 0.0], [0.8, 400.0], [1.0, 0.0]], ["SUCTION_YIELD_LIMIT", "PRE_CONSOLIDATION_STRESS"])
        volumetric = -strain[:, :3].sum(axis=1)
        self.assertAlmostEqual(volumetric[9], 0.008 / V * math.log(241.325 / 101.325), 12)
        self.assertAlmostEqual(volumetric[19], 0.0, 12)
        plastic = (0.08 - 0.008) / V * math.log(501.325 / 251.325)
        self.assertAlmostEqual(volumetric[39], plastic + 0.008 / V * math.log(501.325 / 101.325), 10)
        self.assertAlmostEqual(volumetric[49], plastic, 10)
        self.assertAlmostEqual(results["SUCTION_YIELD_LIMIT"][-1], 400.0, 6)
        self.assertAlmostEqual(results["PRE_CONSOLIDATION_STRESS"][-1], 100.0 * math.exp(V / (LAMBDA - KAPPA) * plastic), 6)
        # Both surfaces: drying while it is loaded with shear
        strain, stress, results = _run(BBM, parameters, _isotropic(90.0), {"ZZ" : ("stress", -260.0)}, 100, [[0.0, 0.0], [1.0, 300.0]], ["SUCTION_YIELD_LIMIT", "PLASTIC_VOLUMETRIC_COMPRESSION"])
        self.assertGreaterEqual(results["SUCTION_YIELD_LIMIT"][-1], 300.0 - 1.0e-8)
        self.assertGreaterEqual(results["PLASTIC_VOLUMETRIC_COMPRESSION"][-1], 0.072 / V * math.log(401.325 / 251.325) - 1.0e-12)

    def test_swelling_clay(self):
        b, A, beta = 0.05, 1.0e5, 2.0
        parameters = {"YOUNG_MODULUS" : 9000.0, "POISSON_RATIO" : 0.3, "SWELLING_COEFFICIENT" : b, "SWELLING_REFERENCE_SUCTION" : A, "SWELLING_EXPONENT" : beta, "INITIAL_SUCTION" : 10.0 * A}
        pressure = b * A * (0.5 * math.sqrt(math.pi / beta) + 0.5 / beta)
        wetting = [[0.0, 10.0 * A], [1.0, 0.0]]
        _, stress, _ = _run("SmallStrainSwellingClay3DLaw", parameters, _isotropic(0.0), _all("strain", 0.0), 20, wetting)
        np.testing.assert_allclose(stress[-1], _isotropic(pressure), atol=1.0e-9 * pressure)
        # Free swelling
        strain, _, _ = _run("SmallStrainSwellingClay3DLaw", parameters, _isotropic(0.0), {}, 20, wetting)
        self.assertAlmostEqual(strain[-1, 0] * 9000.0 / (1.0 - 2.0 * 0.3) / pressure, 1.0, 9)

    def test_robustness(self):
        proportional = {key : value for key, value in barcelona.items() if key != "SHEAR_MODULUS"}
        proportional["POISSON_RATIO"] = 0.25
        tables = {"XX" : ("strain", [[0.0, 0.0], [0.4, -0.012], [1.0, 0.02]]), "YY" : ("strain", [[0.0, 0.0], [0.4, -0.02], [1.0, -0.06]]), "XY" : ("strain", [[0.0, 0.0], [0.5, 0.03], [1.0, 0.01]]), "ZZ" : ("strain", [[0.0, 0.0], [1.0, -0.01]])}
        suction = [[0.0, 50.0], [0.5, 10.0], [1.0, 180.0]]
        both = dict(barcelona, INITIAL_SUCTION=50.0, SUCTION_YIELD_LIMIT=120.0, SUCTION_COMPRESSION_SLOPE=0.08)
        swelling = {"YOUNG_MODULUS" : 9000.0, "POISSON_RATIO" : 0.3, "SWELLING_COEFFICIENT" : 0.05, "SWELLING_REFERENCE_SUCTION" : 100.0, "SWELLING_EXPONENT" : 2.0, "INITIAL_SUCTION" : 50.0}
        for law, parameters, field in (("SmallStrainImplicitModifiedCamClay", clay, None), ("SmallStrainImplicitModifiedCamClay", dict(clay, TENSILE_PRESSURE_OFFSET=5.0, OVER_CONSOLIDATION_RATIO=3.0), None),
                ("SmallStrainImplicitBarcelonaBasic", dict(proportional, INITIAL_SUCTION=50.0), suction), ("SmallStrainImplicitBarcelonaBasic", both, suction), ("SmallStrainSwellingClay", swelling, suction)):
            for hypothesis, size in (("3D", 6), ("Axisymmetric2D", 4), ("PlaneStrain2D", 3)):
                initial = [-100.0, -100.0, -100.0, 0.0, 0.0, 0.0][:size] if size > 3 else [-100.0, -100.0, 0.0]
                if size == 3: parameters = dict(parameters, TENSILE_PRESSURE_OFFSET=5.0) if "CRITICAL_STATE_LINE" in parameters else parameters
                settings = KM.Parameters("""{"analysis" : {}, "optional_parameters" : ["TENSILE_PRESSURE_OFFSET", "OVER_CONSOLIDATION_RATIO", "INITIAL_SUCTION", "SUCTION_YIELD_LIMIT"], "tolerances" : {"tangent" : 2e-5, "units" : 1e-7, "tangent_skipped_steps" : 1}}""")
                controls = {key : value for key, value in tables.items() if size > 3 or key != "ZZ"}
                settings["analysis"] = _settings(law + hypothesis + "Law", parameters, initial, controls, 100, field)
                for result in RunLawRobustnessSuite(settings).values():
                    with self.subTest(law=law, hypothesis=hypothesis, check=result.name):
                        self.assertTrue(result.passed, msg=str(result))

    def test_errors(self):
        for parameters, initial, message in ((dict(clay, SWELLING_SLOPE=0.3), 100.0, "larger than SWELLING_SLOPE"), (clay, 0.0, "initial compressive stress"),
                ({key : value for key, value in clay.items() if key != "SHEAR_MODULUS"}, 100.0, "POISSON_RATIO"), ({key : value for key, value in clay.items() if key != "OVER_CONSOLIDATION_RATIO"}, 100.0, "PRE_CONSOLIDATION_STRESS")):
            with self.assertRaisesRegex(Exception, message):
                _run(MCC, parameters, _isotropic(initial), {"ZZ" : ("strain", -0.01)}, 1)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
