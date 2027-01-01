import json
import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA

from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis
from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite

from constitutive_law_test_utilities import NewtonResiduals, CreateStrategy, CreateModelPart, IntegrationPoint
from test_hyperelastic_potentials import materials, hypotheses

branches = {"VISCO_HYPERELASTIC_RATIOS" : [0.6, 0.4], "VISCO_HYPERELASTIC_TIMES" : [0.2, 3.0]}
mullins = {"MULLINS_R" : 2.0, "MULLINS_M" : 0.05e6, "MULLINS_BETA" : 0.1}


def _law(name, hypothesis="3D"):
    return KM.Parameters('{"name" : "ViscoHyperelastic%sLaw", "base_law" : "HyperElastic%s%sLaw"}' % (hypothesis, name, hypothesis))


def _parameters(name, *others):
    result = json.loads(materials[name])
    for other in others: result.update(other)
    return json.dumps(result)


def _shear(gamma):
    return [[1.0, gamma, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]


class _Point(IntegrationPoint):
    """Integration point with steps of time"""

    def Step(self, F, time_increment, function="Cauchy"):
        self.process_info[KM.DELTA_TIME] = time_increment
        self.process_info[KM.TIME] = self.process_info[KM.TIME] + time_increment
        stress, tangent = self.Call(F, function="CalculateMaterialResponse" + function)
        getattr(self.law, "FinalizeMaterialResponse" + function)(self.CreateParameters(F))
        return stress


class TestViscoHyperelasticLaw(KratosUnittest.TestCase):

    def test_robustness(self):
        """Tangent, rotation, units, restart and repeated calls"""
        for name in materials:
            for hypothesis in hypotheses:
                for others in ((branches,), (branches, mullins), (mullins,)):
                    if hypothesis != "3D" and name not in ("MooneyRivlin", "Ogden"): continue
                    controls = {"XX" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.5], [2.0, 0.1]]}, "YY" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, -0.1], [2.0, 0.0]]},
                        "XY" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.2], [2.0, 0.3]]}}
                    settings = {"analysis" : {"strain_measure" : "deformation_gradient", "controls" : controls, "time_steps" : {"end_time" : 2.0, "number_of_steps" : 10}},
                        "optional_parameters" : ["MULLINS_BETA"], "tolerances" : {"tangent" : 1.0e-6}}
                    settings = KM.Parameters(json.dumps(settings))
                    settings["analysis"].AddValue("constitutive_law", _law(name, hypothesis))
                    settings["analysis"].AddValue("material_parameters", KM.Parameters(_parameters(name, *others)))
                    for check, result in RunLawRobustnessSuite(settings).items():
                        with self.subTest(name=name, hypothesis=hypothesis, parameters=[*others], check=check):
                            self.assertTrue(result.passed, str(result))

    def test_limits(self):
        """Very fast and very slow loads are the elastic laws with the instantaneous and the long-term isochoric moduli"""
        F = np.array([[1.3, 0.2, -0.1], [0.1, 0.8, 0.3], [0.05, -0.2, 1.1]])
        for name, factors in (("MooneyRivlin", ("HYPERELASTIC_C10", "HYPERELASTIC_C01")), ("Ogden", ("OGDEN_SHEAR_MODULI",))):
            instantaneous = json.loads(materials[name])
            for factor in factors: instantaneous[factor] = (2.0 * np.array(instantaneous[factor])).tolist()
            for time_increment, parameters in ((1.0e-9, json.dumps(instantaneous)), (1.0e9, materials[name])):
                for function in ("PK2", "Kirchhoff", "Cauchy"):
                    viscous, elastic = _Point(_law(name), _parameters(name, branches)), _Point("HyperElastic" + name + "3DLaw", parameters)
                    viscous.process_info[KM.DELTA_TIME] = time_increment
                    results = [point.Call(F, function="CalculateMaterialResponse" + function) for point in (viscous, elastic)]
                    for a, b in zip(*results): np.testing.assert_allclose(a, b, atol=1.0e-7 * np.abs(results[1][1]).max())

    def test_relaxation(self):
        """A jump to a shear of 100 %, and then the exact relaxation with any step"""
        formula = lambda time: (1.0 + 0.6 * math.exp(-time / 0.2) + 0.4 * math.exp(-time / 3.0)) / 2.0
        for hypothesis in ("3D", "PlaneStrain2D", "PlaneStress2D"):
            shear = {"3D" : 3}.get(hypothesis, 2)
            F = np.array(_shear(1.0)) if hypothesis == "3D" else np.array(_shear(1.0))[:2, :2]
            point = _Point(_law("MooneyRivlin", hypothesis), _parameters("MooneyRivlin", branches))
            initial = point.Step(F, 1.0e-12)[shear]
            if hypothesis != "PlaneStress2D": self.assertAlmostEqual(initial / (2.0 * 0.7e6), 1.0, 6)
            time = 0.0
            for time_increment in (0.01, 0.3, 5.0, 20.0):
                time += time_increment
                stress = point.Step(F, time_increment)[shear]
                # In plane stress the thickness changes, because the volumetric part does not relax
                self.assertAlmostEqual(stress / initial, formula(time), 9 if hypothesis != "PlaneStress2D" else 1)

    def test_constant_rate(self):
        """With a small strain the constant rate is exact for any step: the branches have b G rate t_i (1 - exp(-t / t_i))"""
        rate, shear_modulus = 1.0e-6, 0.7e6
        exact = lambda time: shear_modulus * rate * (time + sum(b * t * (1.0 - math.exp(-time / t)) for b, t in zip(*branches.values())))
        for steps in (1, 3, 20):
            point = _Point(_law("MooneyRivlin"), _parameters("MooneyRivlin", branches))
            for i in range(steps): stress = point.Step(_shear(rate * 2.0 * (i + 1) / steps), 2.0 / steps)
            self.assertAlmostEqual(stress[3] / exact(2.0), 1.0, 8)

    def test_dissipation(self):
        """The work of a cycle of small amplitude is pi E'' e^2"""
        amplitude, frequency, steps = 1.0e-4, 0.4, 400
        omega = 2.0 * math.pi * frequency
        loss_modulus = 0.7e6 * sum(b * omega * t / (1.0 + (omega * t)**2) for b, t in zip(*branches.values()))
        point = _Point(_law("MooneyRivlin"), _parameters("MooneyRivlin", branches))
        gammas, stresses = [0.0], [0.0]
        for i in range(1, 11 * steps + 1):
            gammas.append(amplitude * math.sin(2.0 * math.pi * i / steps))
            stresses.append(point.Step(_shear(gammas[-1]), 1.0 / (frequency * steps))[3])
        gamma, stress = np.array(gammas)[-steps - 1:], np.array(stresses)[-steps - 1:]
        work = np.sum(0.5 * (stress[1:] + stress[:-1]) * np.diff(gamma))
        self.assertAlmostEqual(work / (math.pi * loss_modulus * amplitude**2), 1.0, 3)

    def test_temperature(self):
        """A temperature is the same as other times. The change of the temperature in the step is in the mean of both speeds"""
        wlf = {"WLF_C1" : 17.44, "WLF_C2" : 51.6, "REFERENCE_TEMPERATURE" : 293.15}
        shift = lambda temperature: 10.0**(-17.44 * (temperature - 293.15) / (51.6 + temperature - 293.15))
        self.assertGreater(shift(288.15), 10.0)
        for temperature in (288.15, 293.15, 296.15):
            hot = _Point(_law("Yeoh"), _parameters("Yeoh", branches, wlf), temperature)
            reference = _Point(_law("Yeoh"), _parameters("Yeoh", branches, wlf))
            for i in range(1, 6):
                a = hot.Step(_shear(0.2 * i), 0.1 * shift(temperature))
                b = reference.Step(_shear(0.2 * i), 0.1)
                np.testing.assert_allclose(a, b, rtol=1.0e-10, atol=1.0e-3)
        point = _Point(_law("Yeoh"), _parameters("Yeoh", branches, wlf))
        initial = point.Step(_shear(0.5), 1.0e-12)[3]
        KM.VariableUtils().SetVariable(KM.TEMPERATURE, 296.15, point.nodes)
        time = 0.1 * 0.5 * (1.0 + 1.0 / shift(296.15))
        self.assertAlmostEqual(point.Step(_shear(0.5), 0.1)[3] / initial, 0.5 * (1.0 + 0.6 * math.exp(-time / 0.2) + 0.4 * math.exp(-time / 3.0)), 9)
        KM.VariableUtils().SetVariable(KM.TEMPERATURE, 240.0, point.nodes)
        with self.assertRaisesRegex(RuntimeError, "glass transition"): point.Step(_shear(0.5), 0.1)

    def test_mullins(self):
        """The first loading is the one of the elastic law. The next ones are softer until the largest stretch, and after it the curve continues"""
        point, elastic = _Point(_law("MooneyRivlin"), _parameters("MooneyRivlin", mullins)), _Point("HyperElasticMooneyRivlin3DLaw", materials["MooneyRivlin"])
        energy = lambda gamma: 0.35e6 * gamma**2
        for gamma, maximum in ((0.5, 0.5), (1.0, 1.0), (0.6, 1.0), (0.0, 1.0), (0.6, 1.0), (1.0, 1.0), (1.5, 1.5), (1.0, 1.5)):
            stress, reference = point.Step(_shear(gamma), 1.0)[3], elastic.Step(_shear(gamma), 1.0)[3]
            damage = math.erf((energy(maximum) - energy(gamma)) / (0.05e6 + 0.1 * energy(maximum))) / 2.0
            self.assertAlmostEqual(stress, (1.0 - damage) * reference, 4)
            self.assertAlmostEqual(point.law.GetValue(CLA.MULLINS_DAMAGE), damage, 12)
        self.assertGreater(damage, 0.4)

    def test_finite_elements(self):
        """Quadratic convergence in a block with a shear and a rotation, and the results do not change if they are calculated again after the step"""
        nodes = [(x, y, z) for z in (0.0, 0.5, 1.0) for y in (0.0, 1.0) for x in (0.0, 1.0)]
        connectivities = [[1, 2, 4, 3, 5, 6, 8, 7], [5, 6, 8, 7, 9, 10, 12, 11]]
        model, model_part = CreateModelPart(3, nodes, "TotalLagrangianElement3D8N", connectivities, _law("Yeoh"), _parameters("Yeoh", branches, mullins))
        for node in model_part.Nodes:
            if node.Z0 in (0.0, 1.0):
                for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z): node.Fix(variable)
        strategy = CreateStrategy(model_part)
        for step in range(1, 5):
            model_part.ProcessInfo[KM.DELTA_TIME] = 0.1
            model_part.CloneTimeStep(0.1 * step)
            for node in model_part.Nodes:
                if node.Z0 == 1.0: node.SetSolutionStepValue(KM.DISPLACEMENT, [0.2 * step, 0.05 * step * node.X0, 0.0])
            strategy.InitializeSolutionStep()
            strategy.Predict()
            residuals = NewtonResiduals(strategy, model_part, 8)
            self.assertLess(residuals[-1], 1.0e-8 * residuals[0], msg=str(residuals))
            self.assertLess(len(residuals), 7, msg=str(residuals))
            element = model_part.Elements[1]
            before = np.array(element.CalculateOnIntegrationPoints(KM.PK2_STRESS_VECTOR, model_part.ProcessInfo))
            strategy.FinalizeSolutionStep()
            after = np.array(element.CalculateOnIntegrationPoints(KM.PK2_STRESS_VECTOR, model_part.ProcessInfo))
            np.testing.assert_allclose(after, before, rtol=1.0e-9, atol=1.0e-9 * np.abs(before).max())

    def test_errors(self):
        for name, others, message in (
            ("Yeoh", {}, "Use the base law alone"),
            ("Yeoh", {"VISCO_HYPERELASTIC_RATIOS" : [1.0]}, "must be together"),
            ("Yeoh", {"VISCO_HYPERELASTIC_RATIOS" : [1.0], "VISCO_HYPERELASTIC_TIMES" : [1.0, 2.0]}, "has 1 values"),
            ("Yeoh", {"VISCO_HYPERELASTIC_RATIOS" : [1.0], "VISCO_HYPERELASTIC_TIMES" : [0.0]}, "must be positive"),
            ("Yeoh", {**branches, "WLF_C1" : 17.0}, "needs WLF_C2"),
            ("Yeoh", {"MULLINS_R" : 0.5, "MULLINS_M" : 1.0}, "1 or larger")):
            point = _Point(_law(name), _parameters(name, others))
            with self.assertRaisesRegex(RuntimeError, message): point.law.Check(point.properties, point.geometry, point.process_info)
        for base_law in ("LinearElastic3DLaw", "HyperElastic3DLaw"):
            with self.assertRaisesRegex(RuntimeError, "volumetric and isochoric parts"):
                KM.KratosGlobals.GetConstitutiveLaw("ViscoHyperelastic3DLaw").Create(KM.Parameters('{"name" : "ViscoHyperelastic3DLaw", "base_law" : "%s"}' % base_law))


class TestLinearViscousLaws(KratosUnittest.TestCase):

    def _run(self, law, steps, strain=1.0e-3, end_time=2.0, jump=True):
        table = [[0.0, 0.0], [1.0e-9, strain], [end_time, strain]] if jump else [[0.0, 0.0], [end_time, strain]]
        settings = {"constitutive_law" : law, "controls" : {"XX" : {"type" : "strain", "table" : table}}, "time_steps" : {"end_time" : end_time, "number_of_steps" : steps},
            "material_parameters" : {"YOUNG_MODULUS" : 1.0e3, "POISSON_RATIO" : 0.0, "DELAY_TIME" : 1.0, "VISCOUS_PARAMETER" : 0.5}}
        return np.array(MaterialPointAnalysis(KM.Parameters(json.dumps(settings))).Run()["CAUCHY_STRESS_VECTOR"])[:, 0]

    def test_kelvin(self):
        """Two equal springs in series, one of them with a damper. The stress goes from the one of a spring to the one of both"""
        # With a constant rate v: s = E v (t / 2 + (1 - exp(-2 t)) / 4)
        for steps in (1, 2, 50):
            self.assertAlmostEqual(self._run("ViscousGeneralizedKelvin3D", steps, jump=False)[-1], 0.5 * (1.0 + 0.25 * (1.0 - math.exp(-4.0))), 10)
        self.assertAlmostEqual(self._run("ViscousGeneralizedKelvin3D", 4, end_time=40.0)[-1], 0.5, 8)

    def test_tangent(self):
        """The laws are linear, so the first iteration is the solution"""
        nodes = [(x, y, z) for z in (0.0, 1.0) for y in (0.0, 1.0) for x in (0.0, 1.0)]
        for law in ("ViscousGeneralizedKelvin3D", "ViscousGeneralizedMaxwell3D"):
            model, model_part = CreateModelPart(3, nodes, "SmallDisplacementElement3D8N", [[1, 2, 4, 3, 5, 6, 8, 7]], law, '{"YOUNG_MODULUS" : 1.0e6, "POISSON_RATIO" : 0.3, "DELAY_TIME" : 0.5, "VISCOUS_PARAMETER" : 0.5}')
            for node in model_part.Nodes:
                if node.Z0 == 0.0:
                    for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z): node.Fix(variable)
            condition = model_part.CreateNewCondition("PointLoadCondition3D1N", 1, [8], model_part.GetProperties(1))
            condition.SetValue(SMA.POINT_LOAD, KM.Array3([1.0e3, 2.0e3, -1.0e3]))
            strategy = CreateStrategy(model_part)
            for step in range(1, 4):
                model_part.ProcessInfo[KM.DELTA_TIME] = 0.2
                model_part.CloneTimeStep(0.2 * step)
                strategy.InitializeSolutionStep()
                strategy.Predict()
                residuals = NewtonResiduals(strategy, model_part, 2)
                self.assertLess(residuals[1], 1.0e-10 * 1.0e3, msg=law + str(residuals))
                strategy.FinalizeSolutionStep()


if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
