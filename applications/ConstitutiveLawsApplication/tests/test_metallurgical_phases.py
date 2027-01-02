import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.ConstitutiveLawsApplication as CLA

from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis
from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite
from KratosMultiphysics.ConstitutiveLawsApplication.metallurgical_phases_process import Factory

LAW = "SmallStrainImplicitMultiphaseSteel3DLaw"
E, NU, AF, AA, D, TREF = 200000.0, 0.3, 1.5e-5, 2.35e-5, 0.01, 20.0
phases = ("FERRITE", "PEARLITE", "BAINITE", "MARTENSITE")
steel = {"YOUNG_MODULUS" : E, "POISSON_RATIO" : NU, "THERMAL_EXPANSION_COEFFICIENT" : AF, "AUSTENITE_THERMAL_EXPANSION" : AA, "AUSTENITE_COMPACTNESS_STRAIN" : D, "REFERENCE_TEMPERATURE" : TREF,
    "FERRITE_YIELD_STRESS" : 300.0, "PEARLITE_YIELD_STRESS" : 400.0, "BAINITE_YIELD_STRESS" : 600.0, "MARTENSITE_YIELD_STRESS" : 1200.0, "AUSTENITE_YIELD_STRESS" : 100.0}
AC1, AC3, MS = 750.0, 850.0, 400.0
AUSTENITE = [0.0] * 7 + [900.0]
BAINITE = [0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 20.0]


def _kinetics(**settings):
    parameters = KM.Parameters("""{"austenite" : {"start_temperature" : %f, "finish_temperature" : %f, "time_constants" : [20.0, 2.0]}, "martensite" : {"start_temperature" : %f}}""" % (AC1, AC3, MS))
    for name, value in settings.items():
        if parameters.Has(name): parameters.RemoveValue(name)
        parameters.AddValue(name, KM.Parameters(value))
    return CLA.MetallurgicalKinetics(parameters)


def _settings(parameters, controls, fields, steps=100, end_time=1.0, name="3D"):
    settings = KM.Parameters("""{"material_parameters" : {}, "controls" : {}, "nodal_variables" : {}, "time_steps" : {}, "output_variables" : ["ACCUMULATED_PLASTIC_STRAIN"]}""")
    settings.AddString("constitutive_law", LAW.replace("3D", name))
    for key, value in parameters.items(): settings["material_parameters"].AddDouble(key, value)
    for target, rows in ((settings["controls"], controls), (settings["nodal_variables"], fields)):
        for key, value in rows.items():
            control_type, table = value if isinstance(value, tuple) else (None, value)
            table = [[float(t), float(v)] for t, v in table]
            if key == "TEMPERATURE": settings.AddValue("temperature", KM.Parameters("""{"table" : %s}""" % table))
            elif control_type: target.AddValue(key, KM.Parameters("""{"type" : "%s", "table" : %s}""" % (control_type, table)))
            else: target.AddValue(key, KM.Parameters("""{"table" : %s}""" % table))
    settings["time_steps"].AddInt("number_of_steps", steps)
    settings["time_steps"].AddDouble("end_time", end_time)
    return settings


def _run(*args, **kwargs):
    results = MaterialPointAnalysis(_settings(*args, **kwargs)).Run()
    return {name : np.array(values) for name, values in results.items()}


class TestMetallurgicalKinetics(KratosUnittest.TestCase):

    def test_martensite(self):
        kinetics = _kinetics()
        for final, share in ((MS - 100.0, 0.667), (MS - 200.0, 0.889)):
            one = kinetics.Advance(AUSTENITE, 900.0, final, 1.0)
            self.assertAlmostEqual(one[3], share, 3)
            state = AUSTENITE
            for old, new in zip(np.linspace(900.0, final, 38)[:-1], np.linspace(900.0, final, 38)[1:]): state = kinetics.Advance(state, old, new, 0.1)
            np.testing.assert_allclose(state, one, atol=1.0e-12)
        # It only continues under the lowest temperature
        state = kinetics.Advance(kinetics.Advance(AUSTENITE, 900.0, 300.0, 1.0), 300.0, 390.0, 1.0)
        self.assertEqual(kinetics.Advance(state, 390.0, 310.0, 1.0)[3], state[3])
        self.assertAlmostEqual(kinetics.Advance(state, 390.0, 200.0, 1.0)[3], 1.0 - math.exp(-2.2), 12)

    def test_isothermal_transformations(self):
        # Time-temperature diagram
        kinetics = _kinetics(bainite="""{"type" : "avrami", "table" : [[450.0, 20.0, 400.0], [500.0, 5.0, 100.0], [600.0, 50.0, 2000.0]]}""")
        for temperature, start, finish in ((450.0, 20.0, 400.0), (500.0, 5.0, 100.0), (475.0, 10.0, 200.0)):
            for time, share in ((start, 0.01), (finish, 0.99)):
                self.assertAlmostEqual(kinetics.Advance(AUSTENITE, temperature, temperature, time)[2], share, 10)
                state = AUSTENITE
                for _ in range(50): state = kinetics.Advance(state, temperature, temperature, time / 50.0)
                self.assertAlmostEqual(state[2], share, 10)
        self.assertEqual(kinetics.Advance(AUSTENITE, 620.0, 620.0, 1000.0)[2], 0.0)
        # Equilibrium and time constant. The pearlite uses the rest
        kinetics = _kinetics(ferrite="""{"table" : [[600.0, 0.8, 10.0], [700.0, 0.4, 40.0]]}""")
        self.assertAlmostEqual(kinetics.Advance(AUSTENITE, 650.0, 650.0, 15.0)[0], 0.6 * (1.0 - math.exp(-15.0 / 20.0)), 12)

    def test_continuous_cooling(self):
        """The martensite grows with the cooling rate, and the ferrite decreases. The result converges with the step"""
        settings = {"ferrite" : """{"table" : [[600.0, 0.0, 60.0], [650.0, 0.8, 30.0], [750.0, 0.0, 200.0]]}""", "bainite" : """{"type" : "avrami", "table" : [[400.0, 10.0, 200.0], [500.0, 4.0, 80.0], [590.0, 20.0, 600.0]]}"""}
        kinetics, results = _kinetics(**settings), []
        for rate in (0.5, 5.0, 50.0, 500.0):
            states = []
            for steps in (20, 880):
                state, temperatures = AUSTENITE, np.linspace(900.0, 20.0, steps + 1)
                for old, new in zip(temperatures[:-1], temperatures[1:]): state = kinetics.Advance(state, old, new, (old - new) / rate)
                states.append(state)
            np.testing.assert_allclose(states[0][:4], states[1][:4], atol=5.0e-3)
            results.append(states[1])
        results = np.array(results)
        self.assertTrue(np.all(np.diff(results[:, 0]) < 0.0))
        self.assertTrue(np.all(np.diff(results[:, 3]) > 0.0))
        self.assertGreater(results[-1, 3], 0.95)
        self.assertLess(results[0, 3], 0.05)
        self.assertTrue(np.all(results[:, :4].sum(axis=1) <= 1.0 + 1.0e-12))

    def test_heating(self):
        kinetics = _kinetics(austenite="""{"start_temperature" : 750.0, "finish_temperature" : 850.0, "time_constants" : [20.0, 2.0], "grain_exponent" : 4.0, "grain_coefficient" : 1.0e18, "activation_temperature" : 50000.0}""")
        state = kinetics.Advance(BAINITE, 900.0, 900.0, 3.0)
        self.assertAlmostEqual(state[2], math.exp(-1.5), 12)
        state = kinetics.Advance(state, 900.0, 900.0, 100.0)
        self.assertLess(sum(state[:4]), 1.0e-12)
        self.assertGreater(state[6], 0.0)
        # Between both temperatures, only until the equilibrium
        self.assertAlmostEqual(kinetics.Advance(BAINITE, 800.0, 800.0, 1000.0)[2], 0.5, 12)
        # Grain of an austenite that does not transform
        grain = kinetics.Advance(AUSTENITE, 1000.0, 1000.0, 60.0)[6]
        self.assertAlmostEqual(grain**4 / (60.0 * 1.0e18 * math.exp(-50000.0 / 1273.15)), 1.0, 10)

    def test_tempering(self):
        """With the hardness of a bainite, from 271 to 168, after one hour: 243, 221 and 201"""
        exponent, shares = 0.35, [(271.0 - hardness) / (271.0 - 168.0) for hardness in (243.0, 221.0, 201.0)]
        np.testing.assert_allclose(shares, (0.272, 0.485, 0.680), atol=6.0e-4)
        rows = [[temperature, -math.log(1.0 - share) / 3600.0**exponent, exponent] for temperature, share in zip((600.0, 650.0, 700.0), shares)]
        kinetics = _kinetics(tempering="""{"bainite" : %s}""" % rows)
        for temperature, share in zip((600.0, 650.0, 700.0), shares):
            for steps in (1, 100):
                state = BAINITE
                for _ in range(steps): state = kinetics.Advance(state, temperature, temperature, 3600.0 / steps)
                self.assertAlmostEqual(state[4], share, 10)

    def test_latent_heat(self):
        kinetics = _kinetics(latent_heat="""{"martensite" : 6.0e8}""")
        state = kinetics.Advance(AUSTENITE, 400.0, 300.0, 1.0)
        self.assertAlmostEqual(kinetics.CalculateLatentHeat(AUSTENITE, state) / (6.0e8 * state[3]), 1.0, 12)

    def test_process(self):
        model = KM.Model()
        model_part = model.CreateModelPart("weld")
        model_part.AddNodalSolutionStepVariable(KM.TEMPERATURE)
        model_part.AddNodalSolutionStepVariable(KM.HEAT_FLUX)
        CLA.MetallurgicalPhasesUtility.AddVariables(model_part)
        model_part.SetBufferSize(2)
        for i in range(3):
            model_part.CreateNewNode(i + 1, float(i), 0.0, 0.0).SetSolutionStepValue(KM.TEMPERATURE, 900.0)
        process = Factory(KM.Parameters("""{"Parameters" : {"model_part_name" : "weld", "phases" : {"heat_source_variable" : "HEAT_FLUX",
            "kinetics" : {"austenite" : {"start_temperature" : 750.0, "finish_temperature" : 850.0}, "martensite" : {"start_temperature" : 400.0}, "latent_heat" : {"martensite" : 6.0e8}}}}}"""), model)
        process.ExecuteBeforeSolutionLoop()
        for step, temperatures in enumerate(((900.0, 500.0, 350.0), (900.0, 300.0, 250.0)), 1):
            model_part.CloneTimeStep(2.0 * step)
            for node, temperature in zip(model_part.Nodes, temperatures): node.SetSolutionStepValue(KM.TEMPERATURE, temperature)
            process.ExecuteInitializeSolutionStep()
            process.ExecuteInitializeSolutionStep() # The step can be repeated
        martensite = [node.GetSolutionStepValue(CLA.MARTENSITE_FRACTION) for node in model_part.Nodes]
        np.testing.assert_allclose(martensite, (0.0, 1.0 - math.exp(-1.1), 1.0 - math.exp(-1.65)), atol=1.0e-12)
        self.assertAlmostEqual(model_part.GetNode(2).GetSolutionStepValue(KM.HEAT_FLUX) / (6.0e8 * martensite[1] / 2.0), 1.0, 10)

    def test_errors(self):
        for settings, message in (({"austenite" : """{"start_temperature" : 800.0}"""}, "finish_temperature"), ({"ferrite" : """{"table" : [[600.0, 0.1, 1.0], [500.0, 0.1, 1.0]]}"""}, "must increase"),
                ({"bainite" : """{"type" : "avrami", "table" : [[600.0, 10.0, 1.0]]}"""}, "Wrong values"), ({"martensite" : """{"start_temperature" : 900.0}"""}, "cannot start")):
            with self.assertRaisesRegex(Exception, message): _kinetics(**settings)


class TestMultiphaseSteel(KratosUnittest.TestCase):

    def test_dilatometry(self):
        """Free cooling, without stress"""
        kinetics, steps = _kinetics(), 88
        temperature, state, shares = np.linspace(900.0, 20.0, steps + 1), AUSTENITE, [0.0]
        for old, new in zip(temperature[:-1], temperature[1:]):
            state = kinetics.Advance(state, old, new, 1.0)
            shares.append(state[3])
        time = np.linspace(0.0, 1.0, steps + 1)
        results = _run(steel, {}, {"TEMPERATURE" : zip(time, temperature), "MARTENSITE_FRACTION" : zip(time, shares)}, steps)
        z = np.array(shares)[1:]
        exact = z * AF * (temperature[1:] - TREF) + (1.0 - z) * (AA * (temperature[1:] - TREF) - D)
        for i in range(3): np.testing.assert_allclose(results["STRAIN"][:, i], exact, atol=1.0e-12)
        np.testing.assert_allclose(results["CAUCHY_STRESS_VECTOR"], 0.0, atol=1.0e-8)
        self.assertLess(results["STRAIN"][:, 0].min(), 0.0) # The austenite shrinks under the size of the cold phases

    def test_transformation_plasticity(self):
        """A full transformation with a constant stress gives K sigma"""
        k, stress = 7.0e-5, 50.0
        parameters = dict(steel, BAINITE_TRANSFORMATION_PLASTICITY=k, AUSTENITE_COMPACTNESS_STRAIN=0.0)
        for steps in (2, 40):
            results = _run(parameters, {"XX" : ("stress", [[0.0, 0.0], [0.5, stress], [1.0, stress]])}, {"BAINITE_FRACTION" : [[0.0, 0.0], [0.5, 0.0], [1.0, 1.0]], "TEMPERATURE" : [[0.0, TREF], [1.0, TREF]]}, steps)
            strain = results["STRAIN"][-1]
            self.assertAlmostEqual((strain[0] - stress / E) / (k * stress), 1.0, 8)
            self.assertAlmostEqual((strain[1] + NU * stress / E) / (k * stress), -0.5, 8)
            self.assertEqual(results["ACCUMULATED_PLASTIC_STRAIN"][-1], 0.0)

    def test_mixture(self):
        """Yield stress of each phase and of two mixtures"""
        for fractions, expected in (({"FERRITE_FRACTION" : 1.0}, 300.0), ({"FERRITE_FRACTION" : 0.0}, 100.0), ({"BAINITE_FRACTION" : 0.5, "MARTENSITE_FRACTION" : 0.5}, 900.0), ({"BAINITE_FRACTION" : 0.5}, 0.391 * 600.0 + 0.609 * 100.0)):
            for exponent in (0.0, 1.0):
                if exponent == 1.0 and fractions == {"BAINITE_FRACTION" : 0.5}: expected = 350.0
                results = _run(dict(steel, PHASE_MIXTURE_EXPONENT=exponent), {"XX" : ("strain", [[0.0, 0.0], [1.0, 0.02]])}, dict({name : [[0.0, value], [1.0, value]] for name, value in fractions.items()}, TEMPERATURE=[[0.0, TREF], [1.0, TREF]]), 10)
                self.assertAlmostEqual(results["CAUCHY_STRESS_VECTOR"][-1, 0] / expected, 1.0, 8)
        # Tempering
        results = _run(dict(steel, TEMPERED_MARTENSITE_YIELD_STRESS=700.0), {"XX" : ("strain", [[0.0, 0.0], [1.0, 0.02]])}, {"MARTENSITE_FRACTION" : [[0.0, 1.0], [1.0, 1.0]], "TEMPERED_MARTENSITE_SHARE" : [[0.0, 0.6], [1.0, 0.6]], "TEMPERATURE" : [[0.0, TREF], [1.0, TREF]]}, 10)
        self.assertAlmostEqual(results["CAUCHY_STRESS_VECTOR"][-1, 0] / 900.0, 1.0, 8)

    def test_recovery_of_hardening(self):
        """The new phase does not have the hardening of its parent, but the transmitted part"""
        modulus, transmission = 2000.0, 0.4
        parameters = dict(steel, AUSTENITE_COMPACTNESS_STRAIN=0.0, AUSTENITE_HARDENING_MODULUS=modulus, BAINITE_HARDENING_MODULUS=modulus)
        controls = {"XX" : ("strain", [[0.0, 0.0], [1.0, 0.05], [2.0, 0.05], [3.0, 0.08]])}
        fields = {"BAINITE_FRACTION" : [[0.0, 0.0], [1.0, 0.0], [2.0, 1.0], [3.0, 1.0]], "TEMPERATURE" : [[0.0, TREF], [3.0, TREF]]}
        for theta in (0.0, transmission):
            results = _run(dict(parameters, HARDENING_TRANSMISSION=theta), controls, fields, 30, 3.0)
            p, stress = results["ACCUMULATED_PLASTIC_STRAIN"], results["CAUCHY_STRESS_VECTOR"][:, 0]
            self.assertAlmostEqual(stress[9] / (100.0 + modulus * p[9]), 1.0, 8)
            self.assertAlmostEqual(stress[-1] / (600.0 + modulus * (theta * p[9] + p[-1] - p[9])), 1.0, 6)

    def test_annealing(self):
        modulus, time, residual, final = 2000.0, 3.0, 0.2, []
        parameters = dict(steel, FERRITE_HARDENING_MODULUS=modulus, ANNEALING_TIME=time, ANNEALING_RESIDUAL_HARDENING=residual)
        for steps in (10, 1000):
            # Hardening, holding without stress, which is long, and yielding in a very small time
            settings = _settings(parameters, {"XX" : ("strain", [[0.0, 0.0], [1.0e-6, 0.05], [2.0e-6, 0.0485], [6.0, 0.0485], [6.0 + 1.0e-6, 0.055]])}, {"FERRITE_FRACTION" : [[0.0, 1.0], [10.0, 1.0]], "TEMPERATURE" : [[0.0, TREF], [10.0, TREF]]})
            settings["time_steps"].AddValue("times", KM.Parameters(str([1.0e-6, 2.0e-6] + np.linspace(0.0, 6.0, steps + 1)[1:].tolist() + [6.0 + 1.0e-6])))
            results = MaterialPointAnalysis(settings).Run()
            p = results["ACCUMULATED_PLASTIC_STRAIN"]
            hardening = p[0] * (residual + (1.0 - residual) * math.exp(-6.0 / time)) + p[-1] - p[0]
            final.append(results["CAUCHY_STRESS_VECTOR"][-1][0])
            self.assertAlmostEqual(final[-1] / (300.0 + modulus * hardening), 1.0, 5)
        self.assertAlmostEqual(final[0] / final[1], 1.0, 6)

    def test_clamped_bar(self):
        """Bar with fixed ends that cools from the austenite (test of Satoh). The expansion of the transformation reduces the tension, and its plasticity reduces the compression that follows"""
        kinetics, steps = _kinetics(), 440
        temperature, state, shares = np.linspace(900.0, 20.0, steps + 1), AUSTENITE, [0.0]
        for old, new in zip(temperature[:-1], temperature[1:]):
            state = kinetics.Advance(state, old, new, 1.0)
            shares.append(state[3])
        time = np.linspace(0.0, 1.0, steps + 1)
        initial = AA * 880.0 - D
        stresses = []
        for factor, k in ((0.0, 0.0), (1.0, 0.0), (1.0, 7.0e-5)):
            results = _run(dict(steel, MARTENSITE_TRANSFORMATION_PLASTICITY=k), {"XX" : ("strain", [[0.0, 0.0], [1.0 / steps, initial], [1.0, initial]])}, {"TEMPERATURE" : zip(time, temperature), "MARTENSITE_FRACTION" : zip(time, factor * np.array(shares))}, steps)
            stresses.append(results["CAUCHY_STRESS_VECTOR"][:, 0])
        start = int((900.0 - MS) / 2.0)
        for stress in stresses: self.assertAlmostEqual(stress[start - 2] / 100.0, 1.0, 6) # Yield stress of the austenite
        self.assertAlmostEqual(stresses[0][-1] / 100.0, 1.0, 6)
        self.assertLess(stresses[1][start:start + 100].min(), -100.0)
        self.assertGreater(stresses[2][start:start + 100].min(), stresses[1][start:start + 100].min() + 20.0)

    def test_robustness(self):
        parameters = dict(steel, AUSTENITE_COMPACTNESS_STRAIN=0.005, BAINITE_TRANSFORMATION_PLASTICITY=5.0e-5, HARDENING_TRANSMISSION=0.3, ANNEALING_TIME=2.0, ANNEALING_RESIDUAL_HARDENING=0.1, PHASE_MIXTURE_EXPONENT=1.5)
        parameters.update({name + "_HARDENING_MODULUS" : 3000.0 + 500.0 * i for i, name in enumerate(phases + ("AUSTENITE",))})
        fields = {"BAINITE_FRACTION" : [[0.0, 0.1], [0.3, 0.1], [0.8, 0.7], [1.0, 0.6]], "FERRITE_FRACTION" : [[0.0, 0.2], [1.0, 0.2]], "TEMPERATURE" : [[0.0, 20.0], [1.0, 120.0]]}
        controls = {"XX" : ("strain", [[0.0, 0.0], [0.5, 0.012], [1.0, -0.004]]), "XY" : ("strain", [[0.0, 0.0], [1.0, 0.01]])}
        optional = ["AUSTENITE_COMPACTNESS_STRAIN", "HARDENING_TRANSMISSION", "ANNEALING_TIME", "ANNEALING_RESIDUAL_HARDENING", "PHASE_MIXTURE_EXPONENT", "AUSTENITE_THERMAL_EXPANSION", "THERMAL_EXPANSION_COEFFICIENT", "BAINITE_TRANSFORMATION_PLASTICITY"] + [name + "_HARDENING_MODULUS" for name in phases + ("AUSTENITE",)]
        for name in ("3D", "Axisymmetric2D", "PlaneStrain2D"):
            settings = KM.Parameters("""{"tolerances" : {"step_size_order" : 0.7}}""")
            settings.AddStringArray("optional_parameters", optional)
            settings.AddValue("analysis", _settings(parameters, controls, fields, 40, name=name))
            for result in RunLawRobustnessSuite(settings).values():
                with self.subTest(law=name, check=result.name):
                    self.assertTrue(result.passed, msg=str(result))


if __name__ == "__main__":
    KratosUnittest.main()
