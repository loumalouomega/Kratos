import json
import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA

from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis
from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite
from KratosMultiphysics.ConstitutiveLawsApplication.element_deactivation_process import ElementDeactivationProcess

from test_automatic_steps import SteppingAnalysis, _settings as _analysis_settings, _properties, _create_cube

# MPa and seconds
KACHANOV = {"YOUNG_MODULUS" : 150000.0, "POISSON_RATIO" : 0.3, "CREEP_K" : 2000.0, "CREEP_N" : 4.0, "CREEP_DAMAGE_RESISTANCE" : 1000.0, "CREEP_DAMAGE_R" : 5.0, "CREEP_DAMAGE_K" : 5.0}
# Ferritic steel at high temperature, MPa and hours
HAYHURST = {"YOUNG_MODULUS" : 145000.0, "POISSON_RATIO" : 0.3, "HAYHURST_STRAIN_RATE" : 1.7e-6, "CREEP_K" : 20.0, "HAYHURST_HARDENING" : 1.0e5, "HAYHURST_HARDENING_LIMIT" : 0.33, "HAYHURST_COARSENING_RATE" : 1.0e-4,
    "HAYHURST_CAVITATION" : 2.0, "HAYHURST_TRIAXIALITY_EXPONENT" : 2.5}


def _run(law, parameters, controls, times, variables=("DAMAGE",)):
    settings = KM.Parameters(json.dumps({"constitutive_law" : "SmallStrainImplicit" + law + "Law", "time_steps" : {"times" : list(map(float, times))}, "controls" : controls, "material_parameters" : parameters, "output_variables" : list(variables)}))
    return {name : np.array(values) for name, values in MaterialPointAnalysis(settings).Run().items()}


def _stress(**values):
    return {name : {"type" : "stress", "value" : float(value)} for name, value in values.items()}


class TestCreepDamage(KratosUnittest.TestCase):
    def test_rupture(self):
        """Constant uniaxial stress: (1 - D)^(k + 1) = 1 - t / t_r, with t_r = 1 / ((k + 1) (s / A)^r) = 520.83 s"""
        rupture = 1.0 / (6.0 * 0.2**5)
        self.assertAlmostEqual(rupture, 520.83, 2)
        for theta, order in ((1.0, 1), (0.5, 2)):
            errors = []
            for number in (100, 200, 400):
                # The load is applied in a small time. Then the steps have the same increment of damage. The backward Euler rule breaks before the exact time, so the last one is not near it
                damage = 0.5 * np.arange(1, number + 1) / number
                times = np.append(1.0e-9, rupture * (1.0 - (1.0 - damage)**6))
                result = _run("KachanovCreepDamage3D", {**KACHANOV, "CREEP_THETA" : theta}, _stress(XX=200.0), times, ("DAMAGE", "ACCUMULATED_PLASTIC_STRAIN"))
                # Time of rupture from the damage at the end
                errors.append(abs(times[-1] / (1.0 - (1.0 - result["DAMAGE"][-1])**6) / rupture - 1.0))
            self.assertLess(errors[1], 3.0e-2 if order == 1 else 1.0e-3)
            for i in range(2): self.assertAlmostEqual(math.log2(errors[i] / errors[i + 1]), order, delta=0.25)
        # Tertiary creep: dp/dt = (s / ((1 - D) K))^n
        remaining = 1.0 - times[1:] / rupture
        creep = 0.1**4 * rupture * (1.0 - remaining**(1.0 / 3.0)) / (1.0 / 3.0)
        np.testing.assert_allclose(result["ACCUMULATED_PLASTIC_STRAIN"][1:], creep, rtol=1.0e-3)
        np.testing.assert_allclose(result["STRAIN"][1:, 0], creep + 200.0 / (150000.0 * (1.0 - damage)), rtol=2.0e-3)
        # k = r - 1 has another solution
        result = _run("KachanovCreepDamage3D", {**KACHANOV, "CREEP_DAMAGE_K" : 4.0, "CREEP_THETA" : 0.5}, _stress(XX=200.0), np.append(1.0e-9, np.linspace(0.0, 400.0, 401)[1:]))
        self.assertAlmostEqual(result["DAMAGE"][-1] / (1.0 - (1.0 - 400.0 * 5.0 * 0.2**5)**0.2), 1.0, 3)

    def test_criterion(self):
        """Rupture with each part of the equivalent stress, in several states of stress"""
        states = {"tension" : (_stress(XX=200.0), 200.0, 200.0, 200.0), "shear" : (_stress(XY=100.0), 100.0, 0.0, 100.0 * math.sqrt(3.0)), "compression" : (_stress(XX=-200.0), 0.0, -200.0, 200.0),
            "biaxial" : (_stress(XX=200.0, YY=200.0), 200.0, 400.0, 200.0), "triaxial" : (_stress(XX=300.0, YY=150.0, ZZ=150.0), 300.0, 600.0, 150.0)}
        for alpha, beta in ((0.0, 0.0), (1.0, 0.0), (0.5, 0.2)):
            for name, (controls, principal, trace, mises) in states.items():
                equivalent = max(alpha * principal + beta * trace + (1.0 - alpha - beta) * mises, 0.0)
                time = 0.5 / (6.0 * (equivalent / 1000.0 if equivalent > 0.0 else 0.2)**5)
                result = _run("KachanovCreepDamage3D", {**KACHANOV, "CREEP_DAMAGE_ALPHA" : alpha, "CREEP_DAMAGE_BETA" : beta, "CREEP_THETA" : 0.5}, controls, np.append(1.0e-9 * time, np.linspace(0.0, time, 101)[1:]))
                with self.subTest(state=name, alpha=alpha, beta=beta):
                    self.assertAlmostEqual(result["DAMAGE"][-1], 1.0 - 0.5**(1.0 / 6.0) if equivalent > 0.0 else 0.0, 4)

    def test_hayhurst(self):
        """Comparison with the integration of the four equations with a Runge-Kutta method, for constant stress"""
        names = ("ACCUMULATED_PLASTIC_STRAIN", "HAYHURST_HARDENING_STATE", "HAYHURST_COARSENING", "DAMAGE")
        for controls, principal, mises in ((_stress(XX=70.0), 70.0, 70.0), (_stress(XX=60.0, XY=20.0), 30.0 + math.sqrt(1300.0), math.sqrt(60.0**2 + 3.0 * 20.0**2)), (_stress(XX=100.0, YY=40.0, ZZ=30.0), 100.0, math.sqrt(4300.0)), (_stress(XX=-70.0), 0.0, 70.0)):
            def calculate_rate(y):
                p, hardening, coarsening, cavitation = y
                rate = HAYHURST["HAYHURST_STRAIN_RATE"] * math.sinh(mises * (1.0 - hardening) / (HAYHURST["CREEP_K"] * (1.0 - coarsening) * (1.0 - cavitation)))
                return np.array([rate, HAYHURST["HAYHURST_HARDENING"] / mises * rate * (1.0 - hardening / HAYHURST["HAYHURST_HARDENING_LIMIT"]), HAYHURST["HAYHURST_COARSENING_RATE"] / 3.0 * (1.0 - coarsening)**4,
                    HAYHURST["HAYHURST_CAVITATION"] * rate * (principal / mises)**HAYHURST["HAYHURST_TRIAXIALITY_EXPONENT"]])
            times = np.append(1.0e-8, np.geomspace(1.0e-3, 4000.0, 800)) # The hardening is fast in the beginning
            y, history = np.zeros(4), []
            for step in np.diff(times, prepend=0.0) / 20:
                for _ in range(20):
                    k1 = calculate_rate(y); k2 = calculate_rate(y + 0.5 * step * k1); k3 = calculate_rate(y + 0.5 * step * k2); k4 = calculate_rate(y + step * k3)
                    y = y + step / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
                history.append(y)
            for theta, tolerance in ((1.0, 3.0e-2), (0.5, 1.0e-3)):
                result = _run("HayhurstCreepDamage3D", {**HAYHURST, "CREEP_THETA" : theta}, controls, times, names)
                for i, name in enumerate(names):
                    with self.subTest(state=str(controls), theta=theta, name=name):
                        values, exact = result[name], np.array(history)[:, i]
                        np.testing.assert_allclose(values, exact, atol=tolerance * max(np.abs(exact).max(), 1.0e-12))

    def test_steps_from_damage(self):
        """Load constant in time and steps from the increment of damage. The time of rupture converges, and there are few steps"""
        rupture = 1.0 / (6.0 * 0.2**5)

        def build(model_part):
            properties = _properties(model_part, "SmallStrainImplicitKachanovCreepDamage3DLaw", KACHANOV)
            _create_cube(model_part, properties)
            for i, node_id in enumerate((2, 3, 6, 7)):
                model_part.GetNode(node_id).Free(KM.DISPLACEMENT_X)
                model_part.CreateNewCondition("PointLoadCondition3D1N", i + 1, [node_id], properties)

        def apply(model_part, time):
            for node_id in (2, 3, 6, 7): model_part.GetNode(node_id).SetSolutionStepValue(SMA.POINT_LOAD, [50.0, 0.0, 0.0])

        def solve(target):
            controller = """{"type" : "event_step_controller", "delta_t_init" : 1.0e-6, "number_of_easy_steps" : 1, "maximum_growth" : 10.0,
                "limits" : [{"variable" : "DAMAGE_INCREMENT", "location" : "integration_points", "target" : %r, "maximum" : %r}]}""" % (target, 2.0 * target)
            settings = _analysis_settings(1, 0.9 * rupture, 3, controller)
            analysis = SteppingAnalysis(KM.Model(), settings, build, apply, lambda model_part: model_part.GetElement(1).CalculateOnIntegrationPoints(KM.KratosGlobals.GetVariable("DAMAGE_INCREMENT"), model_part.ProcessInfo)[0])
            analysis.Run()
            law_damage = analysis.model["Structure"].GetElement(1).CalculateOnIntegrationPoints(KM.KratosGlobals.GetVariable("DAMAGE"), analysis.model["Structure"].ProcessInfo)[0]
            self.assertLess(max(analysis.values), 2.0 * target)
            return len(analysis.steps), abs(analysis.steps[-1] / (1.0 - (1.0 - law_damage)**6) / rupture - 1.0)
        (coarse, coarse_error), (fine, fine_error) = solve(0.02), solve(0.005)
        self.assertLess(fine_error, 0.02)
        self.assertLess(fine_error, 0.5 * coarse_error)
        self.assertLess(fine, 300)

    def test_removal(self):
        """Two bars in parallel. The one with less resistance breaks, and the process removes it"""
        model = KM.Model()

        def build(model_part):
            weak = _properties(model_part, "SmallStrainImplicitKachanovCreepDamage3DLaw", KACHANOV)
            strong = _properties(model_part, "SmallStrainImplicitKachanovCreepDamage3DLaw", {**KACHANOV, "CREEP_DAMAGE_RESISTANCE" : 3000.0}, 2)
            _create_cube(model_part, weak)
            for i, point in enumerate([(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]):
                node = model_part.CreateNewNode(i + 11, *map(float, point))
                node.Fix(KM.DISPLACEMENT_X)
                if node.Y == 0.0: node.Fix(KM.DISPLACEMENT_Y)
                if node.Z == 0.0: node.Fix(KM.DISPLACEMENT_Z)
            model_part.CreateNewElement("SmallDisplacementElement3D8N", 2, list(range(11, 19)), strong)

        def apply(model_part, time):
            for node in model_part.Nodes:
                if node.X0 > 0.5: node.SetSolutionStepValue(KM.DISPLACEMENT_X, 2.0e-4 * time)
        settings = _analysis_settings(200, 200.0, 3)
        settings.RemoveValue("step_controller_settings")
        analysis = SteppingAnalysis(model, settings, build, apply)
        analysis.Initialize()
        process, model_part = None, model["Structure"]
        process = ElementDeactivationProcess(model, KM.Parameters("""{"model_part_name" : "Structure", "variable_name" : "DAMAGE", "variable_maximum_threshold" : 0.98}"""))
        removed = None
        while analysis.KeepAdvancingSolutionLoop():
            analysis.time = analysis._AdvanceTime()
            analysis.InitializeSolutionStep()
            analysis._GetSolver().Predict()
            analysis._GetSolver().SolveSolutionStep()
            analysis.FinalizeSolutionStep()
            process.ExecuteFinalizeSolutionStep()
            if removed is None and not model_part.GetElement(1).IsActive(): removed = analysis.time
        self.assertIsNotNone(removed)
        self.assertTrue(model_part.GetElement(2).IsActive())
        forces = [sum(node.GetSolutionStepValue(KM.REACTION_X) for node in model_part.Nodes if node.X0 > 0.5 and (node.Id > 10) == strong) for strong in (False, True)]
        self.assertAlmostEqual(forces[0], 0.0, 9)
        self.assertGreater(forces[1], 100.0)

    def test_parameters(self):
        for law, parameters, name, value, message in (("KachanovCreepDamage3D", KACHANOV, "CREEP_DAMAGE_RESISTANCE", 0.0, "CREEP_DAMAGE_RESISTANCE"), ("KachanovCreepDamage3D", {**KACHANOV, "CREEP_DAMAGE_BETA" : 0.5}, "CREEP_DAMAGE_ALPHA", 0.7, "larger than 1"),
                ("HayhurstCreepDamage3D", HAYHURST, "HAYHURST_HARDENING_LIMIT", 1.2, "smaller than 1")):
            with self.assertRaisesRegex(Exception, message): _run(law, {**parameters, name : value}, _stress(XX=1.0), [1.0])

    def test_robustness(self):
        controls = {"XX" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, 0.004], [1.0, -0.002]]}, "XY" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, 0.003], [1.0, 0.006]]}}
        kachanov = {**KACHANOV, "CREEP_K" : 800.0, "CREEP_M_INVERSE" : 0.1, "CREEP_DAMAGE_RESISTANCE" : 150.0, "CREEP_DAMAGE_ALPHA" : 0.3, "CREEP_DAMAGE_BETA" : 0.2}
        hayhurst = {**HAYHURST, "HAYHURST_STRAIN_RATE" : 1.0e-4, "HAYHURST_COARSENING_RATE" : 0.5, "HAYHURST_CAVITATION" : 60.0, "CREEP_K" : 40.0}
        for law, parameters in (("KachanovCreepDamage", kachanov), ("HayhurstCreepDamage", hayhurst)):
            for name in ("3D", "Axisymmetric2D", "PlaneStrain2D"):
                for theta in (1.0, 0.5):
                    settings = {"analysis" : {"constitutive_law" : "SmallStrainImplicit" + law + name + "Law", "controls" : controls, "time_steps" : {"end_time" : 1.0, "number_of_steps" : 40}, "material_parameters" : {**parameters, "CREEP_THETA" : theta}},
                        "optional_parameters" : ["CREEP_M_INVERSE", "CREEP_THETA", "CREEP_DAMAGE_ALPHA", "CREEP_DAMAGE_BETA", "HAYHURST_COARSENING_RATE", "HAYHURST_CAVITATION", "HAYHURST_TRIAXIALITY_EXPONENT"]}
                    for result in RunLawRobustnessSuite(KM.Parameters(json.dumps(settings))).values():
                        with self.subTest(law=law + name, theta=theta, check=result.name):
                            self.assertTrue(result.passed, msg=str(result))
            final = _run(law + "3D", parameters, controls, np.linspace(0.0, 1.0, 41)[1:])["DAMAGE"]
            self.assertTrue(0.05 < final[-1] < 0.98)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
