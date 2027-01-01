import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA

from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis
from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite


material_parameters = """{
    "YOUNG_MODULUS"                       : 200.0e9,
    "POISSON_RATIO"                       : 0.3,
    "YIELD_STRESS"                        : 200.0e6,
    "ISOTROPIC_HARDENING_MODULUS"         : 2.0e9,
    "EXPONENTIAL_SATURATION_YIELD_STRESS" : 300.0e6,
    "HARDENING_EXPONENT"                  : 200.0
}"""


def _settings(law, number_of_steps=40):
    settings = KM.Parameters("""{
        "constitutive_law"  : "",
        "time_steps"        : {"end_time" : 1.0, "number_of_steps" : 40},
        "controls"          : {
            "XX" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, 0.004], [1.0, -0.002]]},
            "XY" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, 0.003], [1.0, 0.006]]}
        }
    }""")
    settings["constitutive_law"].SetString(law)
    settings["time_steps"]["number_of_steps"].SetInt(number_of_steps)
    settings.AddValue("material_parameters", KM.Parameters(material_parameters))
    return settings


class TestImplicitLaws(KratosUnittest.TestCase):

    def test_robustness(self):
        for name in ("3D", "Axisymmetric2D", "PlaneStrain2D"):
            settings = KM.Parameters("""{"analysis" : {}, "optional_parameters" : ["ISOTROPIC_HARDENING_MODULUS"]}""")
            settings["analysis"] = _settings("SmallStrainImplicitVonMises" + name + "Law")
            for result in RunLawRobustnessSuite(settings).values():
                with self.subTest(law=name, check=result.name):
                    self.assertTrue(result.passed, msg=str(result))

    def test_same_results_as_j2_law(self):
        strain_control = """{
            "XX" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, 0.004], [1.0, -0.002]]},
            "YY" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, -0.001], [1.0, 0.002]]},
            "XY" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, 0.003], [1.0, 0.006]]}
        }"""
        for name in ("3D", "PlaneStrain2D"):
            results = []
            for law in ("SmallStrainImplicitVonMises", "SmallStrainJ2Plasticity"):
                settings = _settings(law + name + "Law")
                settings["controls"] = KM.Parameters(strain_control)
                if law + name == "SmallStrainJ2PlasticityPlaneStrain2D": # It has the out of plane component
                    settings["controls"].AddValue("ZZ", KM.Parameters("""{"type" : "strain", "value" : 0.0}"""))
                results.append(np.array(MaterialPointAnalysis(settings).Run()["CAUCHY_STRESS_VECTOR"]))
            # The J2 law in plane strain has the out of plane stress in the third component
            components = [0, 1, 3] if results[1].shape[1] == 4 and results[0].shape[1] == 3 else slice(None)
            np.testing.assert_allclose(results[0], results[1][:, components], atol=1.0)

    def test_initial_stress(self):
        """The initial stress takes part in the yield condition: with 150 MPa the material yields after 50 MPa."""
        settings = _settings("SmallStrainImplicitVonMises3DLaw", 100)
        settings["controls"] = KM.Parameters("""{"XX" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.001]]}}""")
        analysis = MaterialPointAnalysis(settings)
        initial_stress = KM.Vector([150.0e6, 0.0, 0.0, 0.0, 0.0, 0.0])
        analysis.driver.SetInitialState(KM.Vector(6, 0.0), initial_stress)
        results = analysis.Run()
        for strain, stress in zip(results["STRAIN"], results["CAUCHY_STRESS_VECTOR"]):
            elastic_stress = 150.0e6 + 200.0e9 * strain[0]
            if elastic_stress < 200.0e6 + 1.0:
                self.assertAlmostEqual(stress[0] / elastic_stress, 1.0, 9)
            else:
                self.assertGreater(stress[0], 199.9e6)
                self.assertLess(stress[0], elastic_stress)

    def _create_notched_specimen(self, model, law):
        """A quarter of a plate of 2 x 2 with a square notch, loaded with a displacement."""
        model_part = model.CreateModelPart(law)
        model_part.ProcessInfo[KM.DOMAIN_SIZE] = 2
        model_part.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
        model_part.AddNodalSolutionStepVariable(KM.REACTION)
        model_part.SetBufferSize(2)
        properties = model_part.CreateNewProperties(1)
        analysis = MaterialPointAnalysis(_settings(law)) # To read the material parameters
        for variable in (KM.YOUNG_MODULUS, KM.POISSON_RATIO, KM.YIELD_STRESS, KM.ISOTROPIC_HARDENING_MODULUS,
                KM.KratosGlobals.GetVariable("EXPONENTIAL_SATURATION_YIELD_STRESS"), KM.HARDENING_EXPONENT):
            properties[variable] = analysis.properties[variable]
        properties[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw(law).Clone()

        n = 8
        cells = [(i, j) for j in range(n) for i in range(n) if not (i < 2 and j < 2)]
        ids = {}
        for i, j in cells:
            for point in ((i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)):
                if point not in ids:
                    ids[point] = len(ids) + 1
                    model_part.CreateNewNode(ids[point], point[0] / n, point[1] / n, 0.0)
        for index, (i, j) in enumerate(cells):
            model_part.CreateNewElement("SmallDisplacementElement2D4N", index + 1,
                [ids[(i, j)], ids[(i + 1, j)], ids[(i + 1, j + 1)], ids[(i, j + 1)]], properties)
        KM.VariableUtils().AddDof(KM.DISPLACEMENT_X, KM.REACTION_X, model_part)
        KM.VariableUtils().AddDof(KM.DISPLACEMENT_Y, KM.REACTION_Y, model_part)
        for node in model_part.Nodes:
            if node.X0 < 1.0e-9: node.Fix(KM.DISPLACEMENT_X)
            if node.Y0 < 1.0e-9 or node.Y0 > 1.0 - 1.0e-9: node.Fix(KM.DISPLACEMENT_Y)
        return model_part

    def test_quadratic_convergence_with_notch(self):
        model = KM.Model()
        model_part = self._create_notched_specimen(model, "SmallStrainImplicitVonMisesPlaneStrain2DLaw")
        scheme = KM.ResidualBasedIncrementalUpdateStaticScheme()
        solver = KM.SkylineLUFactorizationSolver()
        builder_and_solver = KM.ResidualBasedBlockBuilderAndSolver(solver)
        # One iteration in each call
        strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, scheme, KM.ResidualCriteria(1.0e-30, 1.0e-30), builder_and_solver, 1, True, False, True)
        strategy.SetEchoLevel(0)
        strategy.Initialize()

        def free_residual_norm():
            residual = strategy.GetSystemVector()
            return math.sqrt(sum(residual[node.GetDof(variable).EquationId]**2 for node in model_part.Nodes
                for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y) if not node.IsFixed(variable)))

        for step in range(1, 5):
            model_part.CloneTimeStep(float(step))
            for node in model_part.Nodes:
                if node.Y0 > 1.0 - 1.0e-9: node.SetSolutionStepValue(KM.DISPLACEMENT_Y, 1.0e-3 * step)
            strategy.InitializeSolutionStep()
            strategy.Predict()
            residuals = []
            for _ in range(12):
                strategy.SolveSolutionStep()
                residuals.append(free_residual_norm())
                if residuals[-1] < 1.0e-11 * residuals[0]: break
            strategy.FinalizeSolutionStep()

            self.assertLess(residuals[-1], 1.0e-9 * residuals[0], msg=str(residuals))
            # The last iterations before the rounding errors are quadratic
            relative = [r / residuals[0] for r in residuals if r > 1.0e-10 * residuals[0]]
            order = math.log(relative[-1] / relative[-2]) / math.log(relative[-2] / relative[-3])
            self.assertGreater(order, 1.6, msg="step {}: {}".format(step, residuals))

        plastic_strain = max(max(element.CalculateOnIntegrationPoints(CLA.ACCUMULATED_PLASTIC_STRAIN, model_part.ProcessInfo)) for element in model_part.Elements)
        self.assertGreater(plastic_strain, 0.005)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
