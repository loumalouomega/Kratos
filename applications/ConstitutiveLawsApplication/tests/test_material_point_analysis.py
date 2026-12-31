import math

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis
from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite

import numpy as np

young_modulus = 200.0e9
poisson_ratio = 0.3
shear_modulus = young_modulus / 2.0 / (1.0 + poisson_ratio)
yield_stress = 200.0e6


def _elastic_settings(controls, number_of_steps=5):
    settings = KM.Parameters("""{
        "constitutive_law"    : "LinearElastic3DLaw",
        "material_parameters" : {"YOUNG_MODULUS" : 200.0e9, "POISSON_RATIO" : 0.3},
        "time_steps"          : {"end_time" : 1.0, "number_of_steps" : 5}
    }""")
    settings["time_steps"]["number_of_steps"].SetInt(number_of_steps)
    settings.AddValue("controls", KM.Parameters(controls))
    return settings


def _plastic_settings(controls, number_of_steps=20):
    settings = _elastic_settings(controls, number_of_steps)
    settings["constitutive_law"].SetString("SmallStrainIsotropicPlasticity3DVonMisesVonMises")
    settings["material_parameters"] = KM.Parameters("""{
        "YOUNG_MODULUS"    : 200.0e9,
        "POISSON_RATIO"    : 0.3,
        "YIELD_STRESS"     : 200.0e6,
        "FRACTURE_ENERGY"  : 1.0e10,
        "SOFTENING_TYPE"   : 1,
        "HARDENING_CURVE"  : 3
    }""")
    return settings


uniaxial_strain_control = """{"XX" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.004]]}}"""
shear_strain_control = """{"XY" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.008]]}}"""


class TestMaterialPointAnalysis(KratosUnittest.TestCase):

    def test_elastic_strain_path(self):
        """The stress of a random strain path is the one of the elastic matrix."""
        generator = np.random.default_rng(1)
        table = generator.uniform(-1.0e-3, 1.0e-3, (6, 6))
        controls = KM.Parameters("{}")
        for i, name in enumerate(MaterialPointAnalysis.components[6]):
            control = KM.Parameters("""{"type" : "strain", "table" : []}""")
            for time in range(6):
                control["table"].Append(KM.Vector([0.2 * time, table[time, i]]))
            controls.AddValue(name, control)
        results = MaterialPointAnalysis(_elastic_settings(controls.WriteJsonString())).Run()
        bulk = young_modulus / 3.0 / (1.0 - 2.0 * poisson_ratio)
        for step in range(5):
            strain = table[step + 1]
            volumetric = strain[:3].sum()
            reference = np.append(2.0 * shear_modulus * (strain[:3] - volumetric / 3.0) + bulk * volumetric, shear_modulus * strain[3:])
            self.assertVectorAlmostEqual(np.array(results["STRAIN"][step]) * 1.0e3, strain * 1.0e3, 12)
            self.assertLess(np.abs(np.array(results["CAUCHY_STRESS_VECTOR"][step]) - reference).max(), 1.0e-12 * np.abs(reference).max())

    def test_elastic_mixed_control(self):
        results = MaterialPointAnalysis(_elastic_settings(uniaxial_strain_control)).Run()
        strain, stress = results["STRAIN"][-1], results["CAUCHY_STRESS_VECTOR"][-1]
        self.assertAlmostEqual(stress[0] / strain[0] / young_modulus, 1.0, 12)
        self.assertAlmostEqual(strain[1] / strain[0], -poisson_ratio, 12)
        self.assertAlmostEqual(strain[2] / strain[0], -poisson_ratio, 12)
        self.assertLess(np.abs(stress[1:]).max() / stress[0], 1.0e-11)

        results = MaterialPointAnalysis(_elastic_settings(shear_strain_control)).Run()
        self.assertAlmostEqual(results["CAUCHY_STRESS_VECTOR"][-1][3] / results["STRAIN"][-1][3] / shear_modulus, 1.0, 12)

    def test_linear_conditions(self):
        """A plane strain test at constant volume: XX is given, YY = -XX and ZZ = 0."""
        settings = _elastic_settings("""{
            "XX" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.001]]},
            "ZZ" : {"type" : "strain", "value" : 0.0}}""")
        settings.AddValue("linear_conditions", KM.Parameters("""{"YY" : {"strain_factors" : [1.0, 1.0, 1.0, 0.0, 0.0, 0.0], "value" : 0.0}}"""))
        results = MaterialPointAnalysis(settings).Run()
        self.assertAlmostEqual(results["STRAIN"][-1][1], -0.001, 14)
        self.assertAlmostEqual(results["CAUCHY_STRESS_VECTOR"][-1][0] / (2.0 * shear_modulus * 0.001), 1.0, 10)

    def test_triaxial_compression(self):
        """The lateral stress is kept while the axial strain takes the material to the yield surface."""
        settings = _plastic_settings("""{
            "XX" : {"type" : "stress", "value" : -5.0e7},
            "YY" : {"type" : "stress", "value" : -5.0e7},
            "ZZ" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, -0.004]]}}""")
        results = MaterialPointAnalysis(settings).Run()
        for stress in results["CAUCHY_STRESS_VECTOR"]:
            self.assertAlmostEqual(stress[0] / -5.0e7, 1.0, 10)
            self.assertAlmostEqual(stress[1] / -5.0e7, 1.0, 10)
        self.assertAlmostEqual((stress[0] - stress[2]) / yield_stress, 1.0, 3)

    def test_plasticity_in_tension_and_shear(self):
        results = MaterialPointAnalysis(_plastic_settings(uniaxial_strain_control)).Run()
        for strain, stress in zip(results["STRAIN"], results["CAUCHY_STRESS_VECTOR"]):
            self.assertAlmostEqual(stress[0] / min(young_modulus * strain[0], yield_stress), 1.0, 3)

        results = MaterialPointAnalysis(_plastic_settings(shear_strain_control)).Run()
        for strain, stress in zip(results["STRAIN"], results["CAUCHY_STRESS_VECTOR"]):
            self.assertAlmostEqual(stress[3] / min(shear_modulus * strain[3], yield_stress / math.sqrt(3.0)), 1.0, 3)

    def test_linear_hardening(self):
        """Closed-form bilinear curve in tension."""
        settings = _plastic_settings(uniaxial_strain_control)
        settings["constitutive_law"].SetString("SmallStrainJ2Plasticity3DLaw")
        settings["material_parameters"] = KM.Parameters("""{
            "YOUNG_MODULUS"                       : 200.0e9,
            "POISSON_RATIO"                       : 0.3,
            "YIELD_STRESS"                        : 200.0e6,
            "ISOTROPIC_HARDENING_MODULUS"         : 2.0e9,
            "EXPONENTIAL_SATURATION_YIELD_STRESS" : 200.0e6,
            "HARDENING_EXPONENT"                  : 1.0
        }""")
        settings.AddEmptyArray("output_variables")
        settings["output_variables"].Append("ACCUMULATED_PLASTIC_STRAIN")
        results = MaterialPointAnalysis(settings).Run()
        hardening_modulus = 2.0e9
        tangent_modulus = young_modulus * hardening_modulus / (young_modulus + hardening_modulus)
        for strain, stress, plastic_strain in zip(results["STRAIN"], results["CAUCHY_STRESS_VECTOR"], results["ACCUMULATED_PLASTIC_STRAIN"]):
            reference = min(young_modulus * strain[0], yield_stress + tangent_modulus * (strain[0] - yield_stress / young_modulus))
            self.assertAlmostEqual(stress[0] / reference, 1.0, 9)
            self.assertAlmostEqual(plastic_strain, strain[0] - stress[0] / young_modulus, 11)

    def test_softening(self):
        """A damage law beyond its peak, with the axial strain controlled."""
        settings = _plastic_settings("""{"XX" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.002]]}}""", 40)
        settings["constitutive_law"].SetString("SmallStrainIsotropicDamage3DVonMises")
        settings["material_parameters"] = KM.Parameters("""{
            "YOUNG_MODULUS" : 30.0e9, "POISSON_RATIO" : 0.2, "YIELD_STRESS" : 3.0e6, "FRACTURE_ENERGY" : 3000.0, "SOFTENING_TYPE" : 1}""")
        settings.AddEmptyArray("output_variables")
        settings["output_variables"].Append("DAMAGE")
        results = MaterialPointAnalysis(settings).Run()
        stresses = [stress[0] for stress in results["CAUCHY_STRESS_VECTOR"]]
        self.assertLess(max(stresses), 3.0e6 * 1.001)
        self.assertLess(stresses[-1], 0.7 * max(stresses))
        for strain, stress, damage in zip(results["STRAIN"], results["CAUCHY_STRESS_VECTOR"], results["DAMAGE"]):
            self.assertAlmostEqual(stress[0] / ((1.0 - damage) * 30.0e9 * strain[0]), 1.0, 8)

    def test_deformation_gradient(self):
        """Incompressible-like stretch of a neo-Hookean law against its closed form."""
        settings = _elastic_settings("""{
            "XX" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.5]]},
            "YY" : {"type" : "strain", "value" : 0.0},
            "ZZ" : {"type" : "strain", "value" : 0.0}}""")
        settings["constitutive_law"].SetString("HyperElastic3DLaw")
        settings["material_parameters"] = KM.Parameters("""{"YOUNG_MODULUS" : 1.0e6, "POISSON_RATIO" : 0.3}""")
        settings.AddString("strain_measure", "deformation_gradient")
        results = MaterialPointAnalysis(settings).Run()
        lame_mu = 1.0e6 / 2.6
        lame_lambda = 1.0e6 * 0.3 / (1.3 * 0.4)
        for strain, stress in zip(results["STRAIN"], results["CAUCHY_STRESS_VECTOR"]):
            stretch = 1.0 + strain[0]
            reference = (lame_mu * (stretch**2 - 1.0) + lame_lambda * math.log(stretch)) / stretch
            self.assertAlmostEqual(stress[0] / reference, 1.0, 10)

    def test_errors(self):
        with self.assertRaisesRegex(Exception, 'Unknown component "AB"'):
            MaterialPointAnalysis(_elastic_settings("""{"AB" : {"type" : "strain", "value" : 0.0}}"""))
        with self.assertRaisesRegex(Exception, 'Unknown type "displacement"'):
            MaterialPointAnalysis(_elastic_settings("""{"XX" : {"type" : "displacement", "value" : 0.0}}"""))


class TestLawRobustnessSuite(KratosUnittest.TestCase):

    def _run(self, analysis, changes="{}"):
        settings = KM.Parameters("""{}""")
        settings.AddValue("analysis", analysis)
        changes = KM.Parameters(changes)
        for key in changes.keys():
            settings.AddValue(key, changes[key])
        return RunLawRobustnessSuite(settings)

    def _expect_all_passed(self, results):
        for result in results.values():
            self.assertTrue(result.passed, msg=str(result))

    combined_control = """{
        "XX" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, 0.004], [1.0, -0.002]]},
        "XY" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, 0.003], [1.0, 0.006]]}}"""

    def test_elasticity(self):
        self._expect_all_passed(self._run(_elastic_settings(self.combined_control)))

    def test_finite_strain_laws(self):
        for law in ("KirchhoffSaintVenant3DLaw", "HyperElastic3DLaw"):
            analysis = _plastic_settings("""{
                "XX" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, 0.3], [1.0, -0.1]]},
                "XY" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.4]]}}""", 20)
            analysis["constitutive_law"].SetString(law)
            analysis.AddString("strain_measure", "deformation_gradient")
            analysis["material_parameters"] = KM.Parameters("""{"YOUNG_MODULUS" : 1.0e6, "POISSON_RATIO" : 0.3}""")
            self._expect_all_passed(self._run(analysis))

    def test_von_mises_plasticity(self):
        self._expect_all_passed(self._run(_plastic_settings(self.combined_control, 100)))

    def test_j2_plasticity_with_exponential_hardening(self):
        analysis = _plastic_settings(self.combined_control, 40)
        analysis["constitutive_law"].SetString("SmallStrainJ2Plasticity3DLaw")
        analysis["material_parameters"] = KM.Parameters("""{
            "YOUNG_MODULUS"                       : 200.0e9,
            "POISSON_RATIO"                       : 0.3,
            "YIELD_STRESS"                        : 200.0e6,
            "ISOTROPIC_HARDENING_MODULUS"         : 2.0e9,
            "EXPONENTIAL_SATURATION_YIELD_STRESS" : 300.0e6,
            "HARDENING_EXPONENT"                  : 200.0
        }""")
        self._expect_all_passed(self._run(analysis))

        # The stress is on the yield surface
        analysis.AddEmptyArray("output_variables")
        analysis["output_variables"].Append("ACCUMULATED_PLASTIC_STRAIN")
        results = MaterialPointAnalysis(analysis).Run()
        stress, p = np.array(results["CAUCHY_STRESS_VECTOR"][-1]), results["ACCUMULATED_PLASTIC_STRAIN"][-1]
        von_mises = math.sqrt(stress[0]**2 + 3.0 * stress[3]**2)
        self.assertGreater(p, 1.0e-3)
        self.assertAlmostEqual(von_mises / (200.0e6 + 2.0e9 * p + 100.0e6 * (1.0 - math.exp(-200.0 * p))), 1.0, 9)

    def test_kinematic_hardening(self):
        """The small strain laws with a back stress. The tolerance of their local problem is 1e-4."""
        for hardening_type, parameters in ((0, [10.0e9]), (1, [20.0e9, 200.0])):
            analysis = _plastic_settings(self.combined_control, 200)
            analysis["constitutive_law"].SetString("SmallStrainKinematicPlasticity3DVonMisesVonMises")
            analysis["material_parameters"].AddInt("KINEMATIC_HARDENING_TYPE", hardening_type)
            analysis["material_parameters"].AddVector("KINEMATIC_PLASTICITY_PARAMETERS", KM.Vector(parameters))
            results = self._run(analysis, """{
                "checks"     : ["rotation", "units", "step_size", "restart", "clone", "repeat_call"],
                "tolerances" : {"rotation" : 1.0e-6}}""")
            self._expect_all_passed(results)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
