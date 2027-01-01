import math
import os
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as kratos_utilities
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA

from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis
from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite
from KratosMultiphysics.ConstitutiveLawsApplication.viscous_stabilisation_report_process import ViscousStabilisationReportProcess

from constitutive_law_test_utilities import NewtonResiduals, CreateStrategy, CreateModelPart

# MPa, mm and s
elastic = {"YOUNG_MODULUS" : 1.0e-3, "POISSON_RATIO" : 0.0}
concrete = {"YOUNG_MODULUS" : 30000.0, "POISSON_RATIO" : 0.2, "MAZARS_THRESHOLD_TENSION" : 1.0e-4, "MAZARS_THRESHOLD_COMPRESSION" : 3.0e-4, "MAZARS_A_TENSION" : 1.0,
    "MAZARS_A_COMPRESSION" : 1.25, "MAZARS_B_COMPRESSION" : 700.0, "FRACTURE_ENERGY_TENSION" : 0.1}


def _parameters(values):
    parameters = KM.Parameters("{}")
    for name, value in values.items(): parameters.AddDouble(name, value)
    return parameters


def _settings(law, base_law, parameters, controls, end_time, number_of_steps):
    settings = KM.Parameters("""{"constitutive_law" : {"name" : ""}, "time_steps" : {}}""")
    settings["constitutive_law"]["name"].SetString(law)
    if base_law: settings["constitutive_law"].AddString("base_law", base_law)
    settings["time_steps"].AddDouble("end_time", end_time)
    settings["time_steps"].AddInt("number_of_steps", number_of_steps)
    settings.AddValue("controls", KM.Parameters(controls))
    settings.AddValue("material_parameters", _parameters(parameters))
    return settings


class TestViscousStabilisation(KratosUnittest.TestCase):

    def test_constant_strain_rate(self):
        """The result does not depend on the number of steps: sv = k tau r (1 - exp(-t / tau))"""
        parameters = dict(elastic, VISCOUS_STABILISATION_STIFFNESS=1000.0, VISCOUS_STABILISATION_TIME=2.0)
        expected = 1000.0 * 2.0 * 1.0e-3 * (1.0 - math.exp(-7.5))
        self.assertAlmostEqual(expected, 1.9989, 4)
        for law, base_law in (("ViscousStabilisation3DLaw", "LinearElastic3DLaw"), ("ViscousStabilisation2DLaw", "LinearElasticPlaneStrain2DLaw"),
            ("ViscousStabilisationAxisymmetric2DLaw", "LinearElasticAxisym2DLaw"), ("ViscousStabilisation1DLaw", "UniaxialMazarsDamageLaw")):
            for number_of_steps in (1, 3, 300):
                controls = """{"XX" : {"type" : "strain", "table" : [[0.0, 0.0], [15.0, 0.015]]}, "XY" : {"type" : "strain", "table" : [[0.0, 0.0], [15.0, 0.03]]}}"""
                # The uniaxial law is elastic, because of the threshold
                if "1D" in law: controls = """{"XX" : {"type" : "strain", "table" : [[0.0, 0.0], [15.0, 0.015]]}}"""
                all_parameters = dict(parameters, MAZARS_THRESHOLD_TENSION=1.0, MAZARS_A_TENSION=1.0, MAZARS_A_COMPRESSION=1.0, MAZARS_B_TENSION=1.0, MAZARS_B_COMPRESSION=1.0) if "1D" in law else parameters
                results = MaterialPointAnalysis(_settings(law, base_law, all_parameters, controls, 15.0, number_of_steps)).Run()
                with self.subTest(law=law, number_of_steps=number_of_steps):
                    self.assertAlmostEqual(results["CAUCHY_STRESS_VECTOR"][-1][0], expected + 0.015e-3, 10)
                    if "1D" not in law: self.assertAlmostEqual(results["CAUCHY_STRESS_VECTOR"][-1][3 if len(results["STRAIN"][-1]) != 3 else 2], expected + 0.015e-3, 10)

    def test_logarithmic_strain(self):
        """Inside the wrapper of the logarithmic strain, which gives its strain to the branch"""
        parameters = dict(elastic, VISCOUS_STABILISATION_STIFFNESS=1000.0, VISCOUS_STABILISATION_TIME=2.0)
        controls = """{"XX" : {"type" : "strain", "table" : [[0.0, 0.0], [15.0, 1.0e-5]]}}"""
        expected = 1000.0 * 2.0 * 1.0e-5 / 15.0 * (1.0 - math.exp(-7.5))
        settings = _settings("LogarithmicStrain3DLaw", None, parameters, controls, 15.0, 3)
        settings["constitutive_law"].AddValue("base_law", KM.Parameters("""{"name" : "ViscousStabilisation3DLaw", "base_law" : "LinearElastic3DLaw"}"""))
        results = MaterialPointAnalysis(settings).Run()
        self.assertAlmostEqual(results["CAUCHY_STRESS_VECTOR"][-1][0] / expected, 1.0, 4)

    def test_without_stiffness(self):
        controls = """{"XX" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.0005]]}, "XY" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.0003]]}}"""
        reference = MaterialPointAnalysis(_settings("SmallStrainMuDamage3DLaw", None, concrete, controls, 1.0, 50)).Run()
        parameters = dict(concrete, VISCOUS_STABILISATION_STIFFNESS=0.0, VISCOUS_STABILISATION_TIME=1.0)
        results = MaterialPointAnalysis(_settings("ViscousStabilisation3DLaw", "SmallStrainMuDamage3DLaw", parameters, controls, 1.0, 50)).Run()
        np.testing.assert_array_equal(results["CAUCHY_STRESS_VECTOR"], reference["CAUCHY_STRESS_VECTOR"])

    def test_energies(self):
        """Stored plus dissipated energy is the work of the viscous stress. With a base law almost without stiffness it is all the work."""
        parameters = dict(elastic, YOUNG_MODULUS=1.0e-9, VISCOUS_STABILISATION_STIFFNESS=1000.0, VISCOUS_STABILISATION_TIME=2.0)
        controls = """{"XX" : {"type" : "strain", "table" : [[0.0, 0.0], [5.0, 0.01], [6.0, 0.01], [10.0, -0.02]]}, "YY" : {"type" : "strain", "value" : 0.0}, "ZZ" : {"type" : "strain", "value" : 0.0},
            "XY" : {"type" : "strain", "table" : [[0.0, 0.0], [5.0, 0.004], [10.0, 0.01]]}, "YZ" : {"type" : "strain", "value" : 0.0}, "XZ" : {"type" : "strain", "value" : 0.0}}"""
        errors = []
        for number_of_steps in (100, 200):
            analysis = MaterialPointAnalysis(_settings("ViscousStabilisation3DLaw", "LinearElastic3DLaw", parameters, controls, 10.0, number_of_steps))
            analysis.Run()
            law = analysis.driver.GetConstitutiveLaw()
            stored, dissipated = law.GetValue(CLA.VISCOUS_STABILISATION_ENERGY), law.GetValue(CLA.VISCOUS_STABILISATION_DISSIPATION)
            self.assertGreater(stored, 0.0)
            self.assertGreater(dissipated, 0.0)
            # The work is computed with the trapezoidal rule, of second order
            errors.append(abs(law.GetValue(CLA.STRESS_WORK) / (stored + dissipated) - 1.0))
        self.assertLess(errors[1], 1.0e-4)
        self.assertAlmostEqual(errors[0] / errors[1], 4.0, delta=0.2)

    def test_robustness(self):
        parameters = dict(concrete, VISCOUS_STABILISATION_STIFFNESS=10000.0, VISCOUS_STABILISATION_TIME=0.05, MAZARS_B_TENSION=5000.0)
        del parameters["FRACTURE_ENERGY_TENSION"]
        controls = """{
            "XX" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, 0.00031], [1.0, -0.001]]},
            "YY" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.0001]]},
            "ZZ" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.00015]]},
            "XY" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.0006]]}
        }"""
        settings = KM.Parameters("""{"analysis" : {}, "optional_parameters" : [], "stress_exponents" : {"VISCOUS_STABILISATION_STIFFNESS" : 1, "VISCOUS_STABILISATION_TIME" : 0}}""")
        settings["analysis"] = _settings("ViscousStabilisation3DLaw", "SmallStrainMuDamage3DLaw", parameters, controls, 1.0, 40)
        for result in RunLawRobustnessSuite(settings).values():
            with self.subTest(check=result.name):
                self.assertTrue(result.passed, msg=str(result))

    def _solve_bar(self, relaxation_time, file_name=""):
        """Bar with a weak element in the middle and an imposed displacement. Returns the largest force, the iterations and the process."""
        n, size = 11, 20.0
        nodes = [(size * i, size * j) for j in range(2) for i in range(n + 1)]
        elements = [[i + 1, i + 2, i + n + 3, i + n + 2] for i in range(n)]
        parameters = dict(concrete, VISCOUS_STABILISATION_STIFFNESS=30000.0, VISCOUS_STABILISATION_TIME=max(relaxation_time, 1.0))
        if relaxation_time == 0.0: parameters["VISCOUS_STABILISATION_STIFFNESS"] = 0.0
        else: parameters["VISCOUS_STABILISATION_TIME"] = relaxation_time
        law = KM.Parameters("""{"law" : {"name" : "ViscousStabilisation2DLaw", "base_law" : "SmallStrainMuDamagePlaneStrain2DLaw"}}""")["law"]
        model, model_part = CreateModelPart(2, nodes, "SmallDisplacementElement2D4N", elements, law, _parameters(parameters).WriteJsonString())
        weak = model_part.CreateNewProperties(100)
        properties = list(model_part.Properties)[0]
        for name in parameters:
            variable = KM.KratosGlobals.GetVariable(name)
            weak[variable] = properties[variable]
        weak[CLA.MAZARS_THRESHOLD_TENSION] = 0.9e-4
        weak[KM.THICKNESS] = 1.0
        weak[KM.CONSTITUTIVE_LAW] = properties[KM.CONSTITUTIVE_LAW]
        model_part.GetElement(n // 2 + 1).Properties = weak
        for node in model_part.Nodes:
            if node.X0 == 0.0 or node.X0 == size * n: node.Fix(KM.DISPLACEMENT_X)
            if node.Y0 == 0.0: node.Fix(KM.DISPLACEMENT_Y)
        settings = KM.Parameters("""{"model_part_name" : "Main", "maximum_ratio" : 0.05}""")
        settings.AddString("output_file", file_name)
        process = ViscousStabilisationReportProcess(model, settings)
        process.ExecuteInitialize()
        strategy = CreateStrategy(model_part)
        largest_force, iterations = 0.0, 0
        for step in range(1, 61):
            model_part.CloneTimeStep(step / 60.0)
            displacement = 0.05 * step / 60.0
            for node in model_part.Nodes:
                if node.X0 == size * n: node.SetSolutionStepValue(KM.DISPLACEMENT_X, displacement)
                elif not node.IsFixed(KM.DISPLACEMENT_X): node.SetSolutionStepValue(KM.DISPLACEMENT_X, node.GetSolutionStepValue(KM.DISPLACEMENT_X, 1) + 0.05 / 60.0 * node.X0 / (size * n))
            strategy.InitializeSolutionStep()
            residuals = NewtonResiduals(strategy, model_part, 50, 1.0e-9)
            self.assertLess(residuals[-1], 1.0e-8)
            iterations += len(residuals)
            strategy.FinalizeSolutionStep()
            process.ExecuteFinalizeSolutionStep()
            largest_force = max(largest_force, sum(node.GetSolutionStepValue(KM.REACTION_X) for node in model_part.Nodes if node.X0 == size * n))
        process.ExecuteFinalize()
        return largest_force, iterations, process

    def test_softening_bar(self):
        file_name = "viscous_energy.dat"
        reference, _, process = self._solve_bar(0.0)
        self.assertEqual(process.ratio, 0.0)
        differences, ratios = [], []
        for relaxation_time in (0.02, 0.005, 0.00125):
            force, _, process = self._solve_bar(relaxation_time, file_name)
            differences.append(force / reference - 1.0)
            ratios.append(process.ratio)
            self.assertEqual(process.is_above_limit, process.ratio > 0.05)
        self.assertTrue(differences[0] > differences[1] > differences[2] >= 0.0)
        self.assertLess(differences[2], 0.01)
        self.assertTrue(ratios[0] > ratios[1] > ratios[2] > 0.0)
        table = np.loadtxt(file_name)
        self.assertEqual(table.shape, (60, 4))
        self.assertAlmostEqual(table[-1, 3], process.ratio, 7)

    def tearDown(self):
        kratos_utilities.DeleteFileIfExisting("viscous_energy.dat")


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
