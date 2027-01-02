import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA

from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis
from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite
from test_concrete_creep_laws import _settings as _creep_settings, chain, mu_damage

# MPa, mm, days and kelvin
E, NU = 32000.0, 0.2
TC, TL, EXPANSION = 83.0, 172.0, 3.0e-3
elastic = {"YOUNG_MODULUS" : E, "POISSON_RATIO" : NU}
kinetics = {"AAR_CHARACTERISTIC_TIME" : TC, "AAR_LATENCY_TIME" : TL}
alkali = dict(elastic, AAR_EXPANSION=EXPANSION, **kinetics)
gel = dict(elastic, GEL_STIFFNESS=2.0e4, GEL_VOLUME=8.0e-3, GEL_BIOT_COEFFICIENT=0.3, **kinetics)
activation = {"AAR_CHARACTERISTIC_ACTIVATION" : 5400.0, "AAR_LATENCY_ACTIVATION" : 9400.0, "REFERENCE_TEMPERATURE" : 311.0}
ettringite = dict(elastic, DEF_EXPANSION=4.0e-3, DEF_CHARACTERISTIC_TIME=30.0, DEF_LATENCY_TIME=60.0, DEF_THRESHOLD_TEMPERATURE=343.0, DEF_DISSOLUTION_TIME=0.5)
RESULTS = ["AAR_REACTION_DEGREE", "DEF_REACTION_DEGREE", "DEF_POTENTIAL", "GEL_PRESSURE"]


def _degree(time, tc=TC, tl=TL):
    return (1.0 - np.exp(-time / tc)) / (1.0 + np.exp(-(time - tl) / tc))


def _settings(parameters, controls, times, fields=None, temperature=None, base="LinearElastic3DLaw", reduction=None):
    settings = _creep_settings("ConcreteSwelling3DLaw", parameters, controls, times, fields, temperature)
    law = '{"name" : "ConcreteSwelling3DLaw", "base_law" : "%s"}' % base
    if reduction is not None: law = '{"name" : "%s", "base_law" : %s}' % (reduction, law)
    settings.RemoveValue("constitutive_law")
    settings.AddValue("constitutive_law", KM.Parameters(law))
    settings.AddStringArray("output_variables", RESULTS)
    return settings


def _run(*args, **kwargs):
    results = MaterialPointAnalysis(_settings(*args, **kwargs)).Run()
    return np.array(results["STRAIN"]), np.array(results["CAUCHY_STRESS_VECTOR"]), {name : np.array(results[name]) for name in RESULTS}


def _stress(**components):
    """Constant stresses, from the start"""
    return {name : ("stress", [[0.0, value], [1.0, value]]) for name, value in components.items()}


class TestConcreteSwellingLaw(KratosUnittest.TestCase):

    def test_kinetics(self):
        """The formula of Larive with any step, the value at the latency time, and an analysis with two temperatures"""
        self.assertAlmostEqual(_degree(TL), 0.5 * (1.0 - math.exp(-TL / TC)), 12)
        self.assertAlmostEqual(_degree(TL), 0.4371, 4)
        for times in ([TL, 5000.0], np.append(np.linspace(1.0, 2.0 * TL, 50), 5000.0)):
            strain, stress, results = _run(alkali, {}, times)
            np.testing.assert_allclose(results["AAR_REACTION_DEGREE"], _degree(np.array(times)), rtol=1.0e-12)
            np.testing.assert_allclose(strain[:, :3], np.outer(_degree(np.array(times)), [EXPANSION / 3.0] * 3), rtol=1.0e-9)
            self.assertLess(np.abs(stress).max(), 1.0e-9)
        # Constant temperature
        def factor(name, temperature): return math.exp(activation[name] * (1.0 / temperature - 1.0 / 311.0))
        tc, tl = TC * factor("AAR_CHARACTERISTIC_ACTIVATION", 296.0), TL * factor("AAR_LATENCY_ACTIVATION", 296.0)
        self.assertGreater(tl / TL, 4.0)
        _, _, results = _run(dict(alkali, **activation), {}, [300.0, 1500.0], temperature=[[0.0, 296.0], [1.0, 296.0]])
        np.testing.assert_allclose(results["AAR_REACTION_DEGREE"], _degree(np.array([300.0, 1500.0]), tc, tl), rtol=1.0e-9)
        # Variable: the rate equation with a fine Runge-Kutta
        def rate(x, time):
            temperature = 296.0 + 15.0 * math.sin(time / 60.0)
            tc, tl = TC * factor("AAR_CHARACTERISTIC_ACTIVATION", temperature), TL * factor("AAR_LATENCY_ACTIVATION", temperature)
            a = math.exp(tl / tc)
            return (1.0 - x) * (1.0 + a * x) / (tc * (1.0 + a))
        x, step = 0.0, 0.5
        for i in range(1200):
            time = i * step
            a = rate(x, time); b = rate(x + 0.5 * step * a, time + 0.5 * step); c = rate(x + 0.5 * step * b, time + 0.5 * step); d = rate(x + step * c, time + step)
            x += step * (a + 2.0 * b + 2.0 * c + d) / 6.0
        times = np.linspace(0.5, 600.0, 1200)
        _, _, results = _run(dict(alkali, **activation), {}, times, temperature=[[float(t), 296.0 + 15.0 * math.sin(t / 60.0)] for t in np.append(0.0, times)])
        self.assertAlmostEqual(results["AAR_REACTION_DEGREE"][-1] / x, 1.0, 2)

    def test_humidity(self):
        strain, _, _ = _run(dict(alkali, AAR_HUMIDITY_EXPONENT=8.0), {}, [5000.0], {"RELATIVE_HUMIDITY" : [[0.0, 0.8], [1.0, 0.8]]})
        self.assertAlmostEqual(strain[-1, 0] / (EXPANSION / 3.0 * 0.8**8), 1.0, 9)

    def test_influence_of_the_stress(self):
        times = np.append(1.0e-6, np.linspace(5.0, 1000.0, 200))
        total = _degree(1000.0) * EXPANSION
        parameters = dict(alkali, SWELLING_BLOCKING_STRESS=10.0)
        def swelling(stresses, parameters=parameters):
            strain, _, _ = _run(parameters, _stress(**stresses), times)
            return strain[-1] - strain[0]
        # The blocked direction gives its expansion to the others, with the same volume
        np.testing.assert_allclose(swelling({"XX" : -10.0}), np.array([0.0, 0.5, 0.5, 0.0, 0.0, 0.0]) * total, atol=2.0e-6 * total)
        np.testing.assert_allclose(swelling({"XX" : -5.0}), np.array([0.2, 0.4, 0.4, 0.0, 0.0, 0.0]) * total, atol=2.0e-6 * total)
        np.testing.assert_allclose(swelling({"XX" : -12.0, "ZZ" : -15.0}), np.array([0.0, 1.0, 0.0, 0.0, 0.0, 0.0]) * total, atol=3.0e-6 * total)
        np.testing.assert_allclose(swelling({"XX" : -20.0, "YY" : -20.0, "ZZ" : -20.0})[:3], [total / 3.0] * 3, rtol=1.0e-6)
        # In the principal directions: pure shear has the stresses 10, 0 and -10
        np.testing.assert_allclose(swelling({"XY" : 10.0}), np.array([0.25, 0.25, 0.5, 0.5, 0.0, 0.0]) * total, atol=3.0e-6 * total)
        # Less volume with compression on the three directions, and with cracks
        confined = dict(parameters, SWELLING_COMPRESSIVE_STRENGTH=30.0, SWELLING_COMPRESSION_EXPONENT=-1.0)
        factor = 1.0 - math.exp(-1.0) / 3.0 / (1.0 + (math.exp(-1.0) - 1.0) / 3.0)
        self.assertAlmostEqual(swelling({"XX" : -10.0, "YY" : -10.0, "ZZ" : -10.0}, confined)[:3].sum() / (factor * total), 1.0, 6)
        cracked = dict(parameters, SWELLING_TENSION_LIMIT=2.0, SWELLING_TENSION_RESIDUAL=0.5)
        self.assertAlmostEqual(swelling({"XX" : 4.0}, cracked)[:3].sum() / (0.75 * total), 1.0, 6)
        # Compression delays the reaction
        delayed = dict(confined, SWELLING_LATENCY_COMPRESSION=4.0)
        _, _, results = _run(delayed, _stress(XX=-10.0, YY=-10.0, ZZ=-10.0), [1.0e-9, 400.0])
        self.assertAlmostEqual(results["AAR_REACTION_DEGREE"][-1] / _degree(400.0, TC, TL * (1.0 + 4.0 / 3.0)), 1.0, 9)

    def test_restrained_expansion(self):
        """The elastic stress is not realistic. Creep relaxes it, and a compressed direction stops"""
        times = np.linspace(2.0, 1000.0, 500)
        restrained = {"XX" : ("strain", [[0.0, 0.0], [1.0, 0.0]])}
        _, stress, _ = _run(alkali, restrained, times)
        elastic_stress = -E * EXPANSION / 3.0 * _degree(times)
        np.testing.assert_allclose(stress[:, 0], elastic_stress, rtol=1.0e-9)
        self.assertLess(elastic_stress[-1], -30.0)
        creep = dict(alkali, **{name : chain[name] for name in ("KELVIN_COMPLIANCES", "KELVIN_TIMES")})
        _, relaxed, _ = _run(creep, restrained, times, base="SmallStrainKelvinChainCreep3DLaw")
        self.assertLess(relaxed[-1, 0], 0.0)
        self.assertLess(relaxed[-1, 0] / elastic_stress[-1], 0.6)
        # With the transfer the stress is limited by the blocking one
        strain, blocked, _ = _run(dict(creep, SWELLING_BLOCKING_STRESS=8.0), restrained, times, base="SmallStrainKelvinChainCreep3DLaw")
        self.assertGreater(blocked[:, 0].min(), -8.0)
        self.assertLess(blocked[:, 0].min(), -3.0)
        self.assertGreater(strain[-1, 1], 1.2 * EXPANSION / 3.0)

    def test_deterioration(self):
        """The modulus, the strength and the energy of fracture after the reaction, in a law that does not know it"""
        plastic = dict(alkali, YIELD_STRESS=20.0, ISOTROPIC_HARDENING_MODULUS=1000.0, SWELLING_STIFFNESS_RATIO=0.6, SWELLING_STRENGTH_RATIO=0.8)
        end = 1.0e5 # The reaction is finished
        free = EXPANSION / 3.0
        table = {"XX" : ("strain", [[0.0, 0.0], [1.0e-9, 0.0], [end, free], [end + 1.0, free + 1.0e-4], [end + 2.0, free + 5.0e-3]])}
        strain, stress, _ = _run(plastic, table, [end, end + 1.0, end + 2.0], base="SmallStrainImplicitVonMises3DLaw")
        self.assertAlmostEqual(stress[1, 0] / (0.6 * E * 1.0e-4), 1.0, 6)
        # The virgin law with the strain multiplied by 0.6 / 0.8
        equivalent = 5.0e-3 * 0.75
        virgin = 20.0 + (equivalent - 20.0 / E) * E * 1000.0 / (E + 1000.0)
        self.assertAlmostEqual(stress[2, 0] / (0.8 * virgin), 1.0, 6)

    def test_delayed_ettringite(self):
        times = np.append([0.5, 1.0, 1.5, 2.0], np.linspace(5.0, 500.0, 100))
        def run(maximum): return _run(ettringite, {}, times, temperature=[[0.0, maximum], [2.0, maximum], [2.1, 293.0], [500.0, 293.0]])
        # The temperature was below the threshold
        strain, _, results = run(340.0)
        self.assertEqual(np.abs(strain).max(), 0.0)
        self.assertEqual(results["DEF_POTENTIAL"].max(), 0.0)
        # Above it
        strain, _, results = run(350.0)
        potential = 1.0 - math.exp(-2.0 / 0.5)
        self.assertAlmostEqual(results["DEF_POTENTIAL"][-1], potential, 10)
        self.assertEqual(np.abs(strain[:4]).max(), 0.0)
        self.assertAlmostEqual(strain[-1, 0] / (potential * 4.0e-3 / 3.0 * _degree(498.0, 30.0, 60.0)), 1.0, 9)

    def test_gel_pressure(self):
        """The free swelling is the one of an imposed strain with one constant, and the stress reduces it without any weight"""
        K, M, V, b = E / (3.0 * (1.0 - 2.0 * NU)), gel["GEL_STIFFNESS"], gel["GEL_VOLUME"], gel["GEL_BIOT_COEFFICIENT"]
        times = np.linspace(10.0, 1000.0, 50)
        strain, stress, results = _run(gel, {}, times)
        constant = b * M * V / (K + b * b * M)
        imposed, _, _ = _run(dict(alkali, AAR_EXPANSION=constant), {}, times)
        np.testing.assert_allclose(strain, imposed, atol=1.0e-9 * constant)
        np.testing.assert_allclose(results["GEL_PRESSURE"], K * strain[:, :3].sum(axis=1) / b, rtol=1.0e-9)
        # The empty space delays the swelling
        strain, _, results = _run(dict(gel, GEL_FILLING_DEGREE=0.3), {}, times)
        self.assertEqual(np.abs(strain[_degree(times) < 0.3]).max(), 0.0)
        np.testing.assert_allclose(strain[-1, 0], constant / 3.0 * (_degree(1000.0) - 0.3), rtol=1.0e-9)
        # Without strains the pressure is the highest one
        _, stress, results = _run(gel, {name : ("strain", [[0.0, 0.0], [1.0, 0.0]]) for name in ("XX", "YY", "ZZ")}, times)
        self.assertAlmostEqual(stress[-1, 0] / (-b * M * V * _degree(1000.0)), 1.0, 9)

    def test_robustness(self):
        tables = {"XX" : ("strain", [[0.0, 0.0], [200.0, 1.1e-3], [400.0, -0.3e-3]]), "YY" : ("strain", [[0.0, 0.0], [200.0, -1.1e-4], [400.0, 2.7e-4]]), "XY" : ("strain", [[0.0, 0.0], [200.0, 2.3e-4], [400.0, 6.0e-4]])}
        influence = {"SWELLING_BLOCKING_STRESS" : 10.0, "SWELLING_COMPRESSIVE_STRENGTH" : 30.0, "SWELLING_COMPRESSION_EXPONENT" : -1.0, "SWELLING_LATENCY_COMPRESSION" : 1.0, "SWELLING_TENSION_LIMIT" : 2.0, "SWELLING_TENSION_RESIDUAL" : 0.5,
            "SWELLING_STIFFNESS_RATIO" : 0.7, "SWELLING_STRENGTH_RATIO" : 0.8}
        creep = {name : chain[name] for name in ("KELVIN_COMPLIANCES", "KELVIN_TIMES")}
        for base, parameters in (("LinearElastic3DLaw", dict(alkali, **influence, **activation)), ("SmallStrainKelvinChainCreepMuDamage3DLaw", dict(alkali, CREEP_DAMAGE_COUPLING=0.2, **influence, **creep, **mu_damage, **activation)),
                                 ("SmallStrainKelvinChainCreep3DLaw", dict(gel, GEL_FILLING_DEGREE=0.05, **creep))):
            for reduction in (None, "AxisymmetricReduction2DLaw", "PlaneStrainReduction2DLaw"):
                settings = KM.Parameters("""{"analysis" : {}, "optional_parameters" : ["CREEP_DAMAGE_COUPLING"]}""")
                settings["optional_parameters"].SetStringArray(["CREEP_DAMAGE_COUPLING", "GEL_FILLING_DEGREE", "AAR_EXPANSION", "GEL_STIFFNESS", "AAR_LATENCY_TIME", "CREEP_REFERENCE_AGE"] + list(influence) + list(activation))
                controls = tables if reduction == "PlaneStrainReduction2DLaw" else dict(tables, ZZ=("strain", [[0.0, 0.0], [400.0, 1.2e-4]]))
                settings["analysis"] = _settings(parameters, controls, [1.0], None, [[0.0, 311.0], [400.0, 300.0]], base, reduction)
                settings["analysis"]["time_steps"] = KM.Parameters("""{"end_time" : 400.0, "number_of_steps" : 80}""")
                for result in RunLawRobustnessSuite(settings).values():
                    with self.subTest(base=base, reduction=reduction, check=result.name):
                        self.assertTrue(result.passed, msg=str(result))

    def test_dam(self):
        """Section of a dam on a smooth foundation during 30 years, in MN, m and months. The temperature of the faces changes with the seasons and the one of the core does not"""
        height, top, bottom, reaction = 20.0, 3.0, 15.0, {"AAR_CHARACTERISTIC_TIME" : 25.0, "AAR_LATENCY_TIME" : 50.0, "AAR_CHARACTERISTIC_ACTIVATION" : 5400.0, "AAR_LATENCY_ACTIVATION" : 9400.0, "REFERENCE_TEMPERATURE" : 285.0}
        columns, rows, crest, degrees = 8, 8, {}, {}
        for amplitude in (0.0, 12.0):
            model = KM.Model()
            model_part = model.CreateModelPart("dam")
            for variable in (KM.DISPLACEMENT, KM.REACTION, KM.TEMPERATURE, KM.VOLUME_ACCELERATION): model_part.AddNodalSolutionStepVariable(variable)
            model_part.ProcessInfo[KM.DOMAIN_SIZE] = 2
            properties = model_part.CreateNewProperties(1)
            for name, value in dict(elastic, AAR_EXPANSION=EXPANSION, **reaction).items(): properties[KM.KratosGlobals.GetVariable(name)] = value
            settings = KM.Parameters("""{"law" : {"name" : "PlaneStrainReduction2DLaw", "base_law" : {"name" : "ConcreteSwelling3DLaw", "base_law" : "LinearElastic3DLaw"}}}""")["law"]
            properties[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw(settings["name"].GetString()).Create(settings, properties)
            number = lambda i, j: 1 + i + j * (columns + 1)
            for j in range(rows + 1):
                for i in range(columns + 1):
                    y = height * j / rows
                    model_part.CreateNewNode(number(i, j), i / columns * (bottom + (top - bottom) * y / height), y, 0.0)
            for j in range(rows):
                for i in range(columns): model_part.CreateNewElement("SmallDisplacementElement2D4N", 1 + i + j * columns, [number(i, j), number(i + 1, j), number(i + 1, j + 1), number(i, j + 1)], properties)
            KM.VariableUtils().AddDof(KM.DISPLACEMENT_X, KM.REACTION_X, model_part)
            KM.VariableUtils().AddDof(KM.DISPLACEMENT_Y, KM.REACTION_Y, model_part)
            for i in range(columns + 1): model_part.GetNode(number(i, 0)).Fix(KM.DISPLACEMENT_Y)
            model_part.GetNode(number(0, 0)).Fix(KM.DISPLACEMENT_X)
            strategy = KM.ResidualBasedLinearStrategy(model_part, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver()), False, False, False, False)
            strategy.Initialize()
            crest[amplitude] = []
            for month in range(1, 361):
                model_part.CloneTimeStep(float(month))
                for node in model_part.Nodes:
                    width = bottom + (top - bottom) * node.Y / height
                    depth = min(node.X, width - node.X) / 1.5
                    node.SetSolutionStepValue(KM.TEMPERATURE, 285.0 + amplitude * math.exp(-depth) * math.sin(2.0 * math.pi * month / 12.0 - depth))
                strategy.Solve()
                crest[amplitude].append(model_part.GetNode(number(0, rows)).GetSolutionStepValue(KM.DISPLACEMENT_Y))
            degrees[amplitude] = {j : np.mean(model_part.GetElement(1 + j).CalculateOnIntegrationPoints(CLA.AAR_REACTION_DEGREE, model_part.ProcessInfo)) for j in (0, columns // 2)}
            crest[amplitude] = np.array(crest[amplitude])
        # Without seasons the section expands freely, and only the strain in the third direction is restrained
        np.testing.assert_allclose(crest[0.0], (1.0 + NU) * EXPANSION / 3.0 * height * _degree(np.arange(1.0, 361.0), 25.0, 50.0), rtol=1.0e-6)
        # The average rate of the reaction is higher where the temperature changes, because it is a convex function
        self.assertTrue(np.all(np.diff(crest[12.0]) > -1.0e-5))
        self.assertGreater(crest[12.0][47], 1.02 * crest[0.0][47])
        self.assertAlmostEqual(crest[12.0][-1] / crest[0.0][-1], 1.0, 2)
        self.assertGreaterEqual(degrees[12.0][0], degrees[12.0][columns // 2])

    def test_errors(self):
        for parameters, message in ((elastic, "AAR_EXPANSION"), (dict(alkali, **gel), "Define only one"), (dict(alkali, AAR_CHARACTERISTIC_TIME=0.0), "AAR_CHARACTERISTIC_TIME"), (dict(alkali, AAR_LATENCY_ACTIVATION=1.0), "REFERENCE_TEMPERATURE"),
                (dict(alkali, SWELLING_STIFFNESS_RATIO=0.0), "SWELLING_STIFFNESS_RATIO"), (dict(alkali, SWELLING_COMPRESSION_EXPONENT=1.0), "SWELLING_COMPRESSIVE_STRENGTH")):
            with self.assertRaisesRegex(Exception, message):
                _run(parameters, {}, [1.0])


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
