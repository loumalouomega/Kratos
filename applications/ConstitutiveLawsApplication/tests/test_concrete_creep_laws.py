import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.ConstitutiveLawsApplication import concrete_creep_tools as tools
from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis
from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite

# MPa, mm and days
E, NU = 32000.0, 0.2
elastic = {"YOUNG_MODULUS" : E, "POISSON_RATIO" : NU}
chain = dict(elastic, KELVIN_COMPLIANCES=[1.0e-5, 2.0e-5, 1.5e-5], KELVIN_TIMES=[1.0, 30.0, 900.0])
burgers = dict(elastic, BURGERS_SPHERICAL_STIFFNESS=6.0e4, BURGERS_SPHERICAL_VISCOSITY=1.2e6, BURGERS_SPHERICAL_PERMANENT_VISCOSITY=4.0e6, BURGERS_DEVIATORIC_STIFFNESS=4.0e4, BURGERS_DEVIATORIC_VISCOSITY=8.0e5,
    BURGERS_DEVIATORIC_PERMANENT_VISCOSITY=2.0e6, BURGERS_CONSOLIDATION_STRAIN=3.0e-5)
mu_damage = {"MAZARS_THRESHOLD_TENSION" : 1.0e-4, "MAZARS_THRESHOLD_COMPRESSION" : 4.0e-4, "MAZARS_A_TENSION" : 0.9, "MAZARS_B_TENSION" : 10000.0, "MAZARS_A_COMPRESSION" : 1.25, "MAZARS_B_COMPRESSION" : 500.0}
START = 1.0e-9 # The loads are applied in this time


def _add(settings, parameters):
    for name, value in parameters.items():
        if isinstance(value, (list, tuple)): settings.AddVector(name, KM.Vector(value))
        else: settings.AddDouble(name, value)


def _settings(law, parameters, controls, times, fields=None, temperature=None):
    """controls: {component : (type, [[time, value], ...])}. fields: {name : [[time, value], ...]}"""
    settings = KM.Parameters("""{"material_parameters" : {}, "controls" : {}, "time_steps" : {}, "nodal_variables" : {}}""")
    settings.AddString("constitutive_law", law)
    _add(settings["material_parameters"], parameters)
    for name, (control_type, table) in controls.items():
        settings["controls"].AddValue(name, KM.Parameters("""{"type" : "%s", "table" : %s}""" % (control_type, [[float(a), float(b)] for a, b in table])))
    for name, table in (fields or {}).items():
        settings["nodal_variables"].AddValue(name, KM.Parameters("""{"table" : %s}""" % [[float(a), float(b)] for a, b in table]))
    if temperature is not None: settings.AddValue("temperature", KM.Parameters("""{"table" : %s}""" % temperature))
    settings["time_steps"].AddVector("times", KM.Vector([float(time) for time in times]))
    return settings


def _run(*args, **kwargs):
    results = MaterialPointAnalysis(_settings(*args, **kwargs)).Run()
    return np.array(results["STRAIN"]), np.array(results["CAUCHY_STRESS_VECTOR"])


def _constant(stress):
    return {"XX" : ("stress", [[0.0, 0.0], [START, stress]])}


def _compliance(time, poisson=False):
    return sum(J * (1.0 - np.exp(-time / tau)) for J, tau in zip(chain["KELVIN_COMPLIANCES"], chain["KELVIN_TIMES"]))


class TestConcreteCreep(KratosUnittest.TestCase):

    def test_constant_stress(self):
        # Exact with one step and with a hundred
        end = 400.0
        for law, parameters in (("SmallStrainKelvinChainCreep3DLaw", dict(chain, CREEP_POISSON_RATIO=0.1)), ("SmallStrainBurgersCreep3DLaw", burgers)):
            one, _ = _run(law, parameters, _constant(-10.0), [START, end])
            many, stresses = _run(law, parameters, _constant(-10.0), [START] + list(np.linspace(end / 100.0, end, 100)))
            np.testing.assert_allclose(one[-1], many[-1], rtol=1.0e-9, atol=1.0e-16)
            np.testing.assert_allclose(stresses[:, 0], -10.0)
            np.testing.assert_allclose(one[0, :3], [-10.0 / E, 10.0 * NU / E, 10.0 * NU / E], rtol=1.0e-7)
            if law == "SmallStrainKelvinChainCreep3DLaw":
                self.assertAlmostEqual(one[-1, 0] / (-10.0 * (1.0 / E + _compliance(end))), 1.0, 8)
                self.assertAlmostEqual(one[-1, 1] / (10.0 * (NU / E + 0.1 * _compliance(end))), 1.0, 8)
            else:
                mean, deviator = -10.0 / 3.0, np.array([-20.0 / 3.0, 10.0 / 3.0])
                def kelvin(stress, name): return stress / parameters[name + "_STIFFNESS"] * (1.0 - math.exp(-end * parameters[name + "_STIFFNESS"] / parameters[name + "_VISCOSITY"]))
                rate = mean / burgers["BURGERS_SPHERICAL_PERMANENT_VISCOSITY"] + deviator / burgers["BURGERS_DEVIATORIC_PERMANENT_VISCOSITY"]
                norm = math.sqrt(rate[0]**2 + 2.0 * rate[1]**2)
                kappa = burgers["BURGERS_CONSOLIDATION_STRAIN"]
                expected = one[0, :2] + kelvin(mean, "BURGERS_SPHERICAL") + kelvin(deviator, "BURGERS_DEVIATORIC") + kappa * math.log(1.0 + norm * end / kappa) * rate / norm
                np.testing.assert_allclose(one[-1, :2], expected, rtol=1.0e-7)

    def test_logarithmic_creep(self):
        # Long-term slope of the Burgers model in the logarithm of the time
        strains, _ = _run("SmallStrainBurgersCreep3DLaw", burgers, _constant(-10.0), [START, 1.0e5, 1.0e6, 1.0e7])
        rate = np.array([-10.0 / 3.0 / 4.0e6 - 20.0 / 3.0 / 2.0e6, -10.0 / 3.0 / 4.0e6 + 10.0 / 3.0 / 2.0e6])
        slope = 3.0e-5 * rate[0] / math.sqrt(rate[0]**2 + 2.0 * rate[1]**2)
        self.assertAlmostEqual((strains[3, 0] - strains[2, 0]) / math.log(10.0) / slope, 1.0, 5)

    def test_relaxation_and_recovery(self):
        # Relaxation of one unit: the time is tau J_0 / (J_0 + J)
        parameters = dict(elastic, KELVIN_COMPLIANCES=[2.0 / E], KELVIN_TIMES=[30.0])
        times = [START] + list(np.linspace(0.25, 60.0, 240))
        _, stresses = _run("SmallStrainKelvinChainCreep3DLaw", parameters, {"XX" : ("strain", [[0.0, 0.0], [START, 1.0e-4]])}, times)
        np.testing.assert_allclose(stresses[:, 0], 1.0e-4 * E * (1.0 + 2.0 * np.exp(-np.array(times) * 3.0 / 30.0)) / 3.0, rtol=2.0e-4)
        # Recovery: superposition of two loads
        strains, _ = _run("SmallStrainKelvinChainCreep3DLaw", chain, {"XX" : ("stress", [[0.0, 0.0], [START, 5.0], [50.0, 5.0], [50.0 + START, 0.0]])}, [START, 50.0, 50.0 + START, 75.0, 400.0])
        for i, time in ((3, 75.0), (4, 400.0)):
            self.assertAlmostEqual(strains[i, 0] / (5.0 * (_compliance(time) - _compliance(time - 50.0))), 1.0, 6)
        # The permanent strain of the Burgers model remains
        strains, _ = _run("SmallStrainBurgersCreep3DLaw", burgers, {"XX" : ("stress", [[0.0, 0.0], [START, 5.0], [50.0, 5.0], [50.0 + START, 0.0]])}, [START, 50.0, 50.0 + START, 1.0e4, 2.0e4])
        self.assertGreater(strains[3, 0], 1.0e-5)
        self.assertAlmostEqual(strains[4, 0] / strains[3, 0], 1.0, 8)

    def test_ageing(self):
        # Integral of superposition with the stress of a relaxation test, int J(t - t') k(t') dsig(t')
        ageing = dict(chain, CREEP_AGE_EXPONENT=0.3, CREEP_AGE_CONSTANT=0.2, CREEP_REFERENCE_AGE=28.0, CONCRETE_AGE=7.0)
        def factor(time): return (0.2 + 28.0**0.3) / (0.2 + (7.0 + time)**0.3)
        times = np.append(START, np.geomspace(1.0e-3, 300.0, 600))
        _, stresses = _run("SmallStrainKelvinChainCreep3DLaw", ageing, {"XX" : ("strain", [[0.0, 0.0], [START, 1.0e-4]])}, times)
        stresses = np.append(0.0, stresses[:, 0])
        times = np.append(0.0, times)
        middle = 0.5 * (times[1:] + times[:-1])
        strain = stresses[-1] / E + np.sum(_compliance(300.0 - middle) * factor(middle) * np.diff(stresses))
        self.assertAlmostEqual(strain / 1.0e-4, 1.0, 4)
        # Two loads at different ages
        strains, _ = _run("SmallStrainKelvinChainCreep3DLaw", ageing, {"XX" : ("stress", [[0.0, 0.0], [START, 5.0], [90.0, 5.0], [90.0 + START, 8.0]])}, [START, 90.0, 90.0 + START, 200.0])
        self.assertAlmostEqual(strains[-1, 0] / (8.0 / E + 5.0 * factor(0.0) * _compliance(200.0) + 3.0 * factor(90.0) * _compliance(110.0)), 1.0, 6)

    def test_creep_functions(self):
        """Chains for the functions of the codes, from 1 day to 100 years"""
        # Values of the formulas: f_cm = 38, 50 percent, 200 mm, loaded at 28 days
        phi = tools.EurocodeCreepCoefficient(1.0e9, 28.0, 38.0, 50.0, 200.0)
        alpha = 35.0 / 38.0
        expected = (1.0 + 0.5 / (0.1 * 200.0**(1.0 / 3.0)) * alpha**0.7) * alpha**0.2 * 16.8 / math.sqrt(38.0) / (0.1 + 28.0**0.2)
        self.assertAlmostEqual(float(phi) / expected, 1.0, 5)
        for function in (lambda t: tools.EurocodeCreepCoefficient(t, 28.0, 38.0, 50.0, 200.0), lambda t: tools.ModelCode2010CreepCoefficient(t, 14.0, 48.0, 65.0, 400.0),
                         lambda t: tools.SolidificationCompliance(t, 28.0, 1.0e-4, 2.0e-6, 6.0e-6)):
            parameters, error = tools.FitKelvinChain(function)
            self.assertLess(error, 0.02)
            self.assertGreaterEqual(min(parameters["KELVIN_COMPLIANCES"]), 0.0)
        # The first term with m = 0 has the closed form q2 ln(1 + t^n)
        self.assertAlmostEqual(tools.SolidificationCompliance(500.0, 28.0, 1.0, 0.0, 0.0, m=0.0)[0], math.log(1.0 + 500.0**0.1), 10)
        # In the law, with another unit of time and load ages that are not the reference
        day = 86400.0
        for age in (7.0, 90.0):
            parameters, _ = tools.EurocodeKelvinChain(age, 38.0, 50.0, 200.0, E, day)
            times = np.array([1.0, 30.0, 1000.0, 36500.0])
            strains, _ = _run("SmallStrainKelvinChainCreep3DLaw", dict(elastic, **parameters), _constant(-10.0), np.append(START, times * day))
            expected = -10.0 / E * (1.0 + tools.EurocodeCreepCoefficient(times, age, 38.0, 50.0, 200.0) / 1.05)
            np.testing.assert_allclose(strains[1:, 0], expected, rtol=0.02)

    def test_shrinkage(self):
        others = {"DRYING_SHRINKAGE_COEFFICIENT" : 1.0e-5, "INITIAL_WATER_CONTENT" : 120.0, "AUTOGENOUS_SHRINKAGE_COEFFICIENT" : 5.0e-5, "THERMAL_EXPANSION_COEFFICIENT" : 1.0e-5, "REFERENCE_TEMPERATURE" : 293.0}
        fields = {"WATER_CONTENT" : [[0.0, 120.0], [100.0, 90.0]], "HYDRATION_DEGREE" : [[0.0, 0.0], [100.0, 0.8]]}
        temperature = [[0.0, 293.0], [100.0, 303.0]]
        free = -3.0e-4 - 4.0e-5 + 1.0e-4
        for law, parameters in (("SmallStrainKelvinChainCreep3DLaw", chain), ("SmallStrainBurgersCreep3DLaw", burgers)):
            strains, stresses = _run(law, dict(parameters, **others), {}, [25.0, 50.0, 100.0], fields, temperature)
            np.testing.assert_allclose(strains[-1], [free] * 3 + [0.0] * 3, atol=1.0e-16)
            self.assertLess(np.abs(stresses).max(), 1.0e-10)
        # Restrained, without creep
        parameters = dict(elastic, KELVIN_COMPLIANCES=[0.0], KELVIN_TIMES=[1.0], **others)
        _, stresses = _run("SmallStrainKelvinChainCreep3DLaw", parameters, {"XX" : ("strain", [[0.0, 0.0]])}, [100.0], fields, temperature)
        self.assertAlmostEqual(stresses[-1, 0] / (-E * free), 1.0, 9)
        # The creep relaxes it
        _, relaxed = _run("SmallStrainKelvinChainCreep3DLaw", dict(chain, **others), {"XX" : ("strain", [[0.0, 0.0]])}, np.linspace(1.0, 100.0, 100), fields, temperature)
        self.assertLess(relaxed[-1, 0], 0.7 * stresses[-1, 0])

    def test_drying_creep(self):
        viscosity = 2.0e4
        for law, base in (("SmallStrainKelvinChainCreep3DLaw", chain), ("SmallStrainBurgersCreep3DLaw", burgers)):
            parameters = dict(base, DRYING_CREEP_VISCOSITY=viscosity)
            humidity = {"RELATIVE_HUMIDITY" : [[0.0, 1.0], [START, 1.0], [10.0, 0.7], [20.0, 1.0], [30.0, 0.7], [40.0, 0.5]]}
            times = np.append(START, np.linspace(0.5, 40.0, 80))
            strains, _ = _run(law, parameters, _constant(-10.0), times, humidity)
            basic, _ = _run(law, base, _constant(-10.0), times, humidity)
            drying = strains[:, 0] - basic[:, 0]
            self.assertAlmostEqual(drying[20] / (-10.0 * 0.3 / viscosity), 1.0, 9)
            # Wetting, and drying until the same humidity
            np.testing.assert_allclose(drying[20:61], drying[20], rtol=1.0e-9)
            self.assertAlmostEqual(drying[-1] / (-10.0 * 0.5 / viscosity), 1.0, 9)
            # No strain without load
            strains, _ = _run(law, parameters, {}, times, humidity)
            self.assertEqual(np.abs(strains).max(), 0.0)
            # The basic creep with a constant humidity is proportional to it
            dry, _ = _run(law, dict(chain, INITIAL_RELATIVE_HUMIDITY=0.5), _constant(-10.0), [START, 100.0]) if base is chain else (None, None)
            if dry is not None:
                self.assertAlmostEqual((dry[1, 0] - dry[0, 0]) / (-10.0 * 0.5 * _compliance(100.0)), 1.0, 6)

    def test_temperature(self):
        others = {"REFERENCE_TEMPERATURE" : 293.0, "ACTIVATION_TEMPERATURE" : 3000.0}
        factor = math.exp(3000.0 * (1.0 / 313.0 - 1.0 / 293.0))
        # The time of the chain goes faster
        hot, _ = _run("SmallStrainKelvinChainCreep3DLaw", dict(chain, **others), _constant(-10.0), [START, 20.0], temperature=[[0.0, 313.0]])
        self.assertAlmostEqual(hot[1, 0] / (-10.0 * (1.0 / E + _compliance(20.0 / factor))), 1.0, 6)
        # The stiffnesses, the viscosities and the consolidation of the Burgers model are multiplied
        scaled = dict(burgers, **{name : factor * value for name, value in burgers.items() if name.startswith("BURGERS")})
        expected, _ = _run("SmallStrainBurgersCreep3DLaw", scaled, _constant(-10.0), [START, 20.0])
        hot, _ = _run("SmallStrainBurgersCreep3DLaw", dict(burgers, **others), _constant(-10.0), [START, 20.0], temperature=[[0.0, 313.0]])
        np.testing.assert_allclose(hot, expected, rtol=1.0e-9, atol=1.0e-16)

    def test_damage_and_creep(self):
        """With a small stress the creep slows down. With a large one it ends in failure"""
        for name, base in (("KelvinChain", dict(elastic, KELVIN_COMPLIANCES=[2.0e-5, 2.0e-5, 2.0e-5, 2.0e-5], KELVIN_TIMES=[1.0, 10.0, 100.0, 1000.0])), ("Burgers", burgers)):
            law = "SmallStrain" + name + "CreepMuDamage3DLaw"
            parameters = dict(base, CREEP_DAMAGE_COUPLING=0.4, **mu_damage)
            # Strength with a fast load
            strength = -_run(law, parameters, {"XX" : ("strain", [[0.0, 0.0], [1.0e-6, -6.0e-3]])}, np.linspace(1.0e-8, 1.0e-6, 100))[1][:, 0].min()
            self.assertGreater(strength, 15.0)
            times = np.append(START, np.geomspace(0.01, 5000.0, 150))
            strains, _ = _run(law, parameters, _constant(-0.35 * strength), times)
            rates = np.diff(strains[:, 0]) / np.diff(times)
            self.assertTrue(np.all(np.diff(-rates[2:]) < 1.0e-12))
            # In the failure there is no solution with that stress: the driver does not converge, or it finds a meaningless one with the residual stiffness of the damaged material. Before it the rate increases
            analysis = MaterialPointAnalysis(_settings(law, parameters, _constant(-0.85 * strength), np.append(START, np.linspace(0.05, 2000.0, 40000))))
            analysis.Initialize()
            has_failed = False
            for step in range(1, 40002):
                try:
                    analysis.RunSteps(step, step)
                except RuntimeError as error:
                    self.assertIn("not converged", str(error))
                    has_failed = True
                    break
                if abs(analysis.results["STRAIN"][-1][0]) > 0.01:
                    has_failed = True
                    for values in analysis.results.values(): values.pop()
                    break
            with self.subTest(name=name):
                self.assertTrue(has_failed)
                strains, times = np.array(analysis.results["STRAIN"])[:, 0], np.array(analysis.results["TIME"])
                self.assertGreater(len(times), 20)
                rates = np.diff(strains) / np.diff(times)
                lowest = np.argmax(rates[1:]) + 1 # They are negative
                self.assertGreater(rates[-1] / rates[lowest], 2.0)
                self.assertGreater(lowest, 3)

    def test_robustness(self):
        tables = {"XX" : ("strain", [[0.0, 0.0], [10.0, 3.1e-4], [20.0, -4.3e-4]]), "YY" : ("strain", [[0.0, 0.0], [10.0, -1.1e-4], [20.0, 2.7e-4]]), "XY" : ("strain", [[0.0, 0.0], [10.0, 2.3e-4], [20.0, 6.0e-4]])}
        fields = {"RELATIVE_HUMIDITY" : [[0.0, 1.0], [20.0, 0.6]], "WATER_CONTENT" : [[0.0, 120.0], [20.0, 110.0]]}
        others = {"DRYING_CREEP_VISCOSITY" : 2.0e4, "DRYING_SHRINKAGE_COEFFICIENT" : 1.0e-5, "INITIAL_WATER_CONTENT" : 120.0, "REFERENCE_TEMPERATURE" : 293.0, "ACTIVATION_TEMPERATURE" : 3000.0}
        for name, parameters in (("KelvinChainCreep", dict(chain, CREEP_AGE_EXPONENT=0.3, CREEP_AGE_CONSTANT=0.2, CREEP_REFERENCE_AGE=28.0, CONCRETE_AGE=7.0)), ("BurgersCreep", burgers),
                                 ("KelvinChainCreepMuDamage", dict(chain, CREEP_DAMAGE_COUPLING=0.4, **mu_damage)), ("BurgersCreepMuDamage", dict(burgers, CREEP_DAMAGE_COUPLING=0.4, **mu_damage))):
            for hypothesis in ("3D", "Axisymmetric2D", "PlaneStrain2D"):
                settings = KM.Parameters("""{"analysis" : {}, "optional_parameters" : ["INITIAL_RELATIVE_HUMIDITY", "CREEP_AGE_EXPONENT", "CREEP_AGE_CONSTANT", "CONCRETE_AGE", "DRYING_CREEP_VISCOSITY",
                    "DRYING_SHRINKAGE_COEFFICIENT", "ACTIVATION_TEMPERATURE", "CREEP_DAMAGE_COUPLING", "CREEP_REFERENCE_AGE", "REFERENCE_TEMPERATURE", "INITIAL_WATER_CONTENT"]}""")
                controls = tables if hypothesis == "PlaneStrain2D" else dict(tables, ZZ=("strain", [[0.0, 0.0], [20.0, 1.2e-4]]))
                settings["analysis"] = _settings("SmallStrain" + name + hypothesis + "Law", dict(parameters, **others), controls, [1.0], fields, [[0.0, 293.0], [20.0, 310.0]])
                settings["analysis"]["time_steps"] = KM.Parameters("""{"end_time" : 20.0, "number_of_steps" : 40}""")
                for result in RunLawRobustnessSuite(settings).values():
                    with self.subTest(name=name, hypothesis=hypothesis, check=result.name):
                        self.assertTrue(result.passed, msg=str(result))

    def test_errors(self):
        for law, parameters, message in (("KelvinChain", dict(chain, KELVIN_TIMES=[1.0]), "same size"), ("KelvinChain", dict(chain, KELVIN_TIMES=[1.0, 2.0, 0.0]), "positive"),
                ("KelvinChain", dict(chain, DRYING_SHRINKAGE_COEFFICIENT=1.0e-5), "INITIAL_WATER_CONTENT"), ("Burgers", elastic, "BURGERS_SPHERICAL_STIFFNESS"), ("Burgers", dict(burgers, ACTIVATION_TEMPERATURE=1.0), "REFERENCE_TEMPERATURE")):
            with self.assertRaisesRegex(Exception, message):
                _run("SmallStrain" + law + "Creep3DLaw", parameters, _constant(1.0), [1.0])


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
