import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA

from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis
from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite

from constitutive_law_test_utilities import NewtonResiduals, CreateStrategy, CreateModelPart


def _settings(controls, parameters, end_time=1.0, number_of_steps=100, law="SmallStrainImplicitLemaitreCreep3DLaw"):
    settings = KM.Parameters("""{"constitutive_law" : "", "time_steps" : {"end_time" : 1.0, "number_of_steps" : 1}}""")
    settings["constitutive_law"].SetString(law)
    settings["time_steps"]["end_time"].SetDouble(end_time)
    settings["time_steps"]["number_of_steps"].SetInt(number_of_steps)
    settings.AddValue("controls", KM.Parameters(controls))
    settings.AddValue("material_parameters", KM.Parameters(parameters))
    return settings


class TestLemaitreCreep(KratosUnittest.TestCase):

    # MPa and seconds
    norton_parameters = """{"YOUNG_MODULUS" : 150000.0, "POISSON_RATIO" : 0.3, "CREEP_K" : 500.0, "CREEP_N" : 5.0}"""
    hardening_parameters = """{"YOUNG_MODULUS" : 150000.0, "POISSON_RATIO" : 0.3, "CREEP_K" : 1000.0, "CREEP_N" : 5.0, "CREEP_M_INVERSE" : 0.2}"""

    def test_creep(self):
        """Constant stress. Norton has a constant rate, and with hardening p^(1 + n/m) = (1 + n/m) (s/K)^n t."""
        controls = """{"XX" : {"type" : "stress", "value" : 100.0}}"""
        results = MaterialPointAnalysis(_settings(controls, self.norton_parameters, end_time=10.0, number_of_steps=10)).Run()
        rate = (results["STRAIN"][-1][0] - results["STRAIN"][-2][0]) / (results["TIME"][-1] - results["TIME"][-2])
        self.assertAlmostEqual(rate / 3.2e-4, 1.0, 9)
        self.assertAlmostEqual(results["STRAIN"][-1][0] / (100.0 / 150000.0 + 3.2e-4 * 10.0), 1.0, 9)
        # The creep does not change the volume
        self.assertAlmostEqual(sum(results["STRAIN"][-1][i] for i in range(3)) / (0.4 * 100.0 / 150000.0), 1.0, 9)

        results = MaterialPointAnalysis(_settings(controls, self.hardening_parameters, end_time=100.0, number_of_steps=2000)).Run()
        creep_strain = results["STRAIN"][-1][0] - 100.0 / 150000.0
        self.assertAlmostEqual(creep_strain / math.sqrt(2.0 * 0.1**5 * 100.0), 1.0, 2)

    relaxation_stress = (200.0**-4 + 4.0 * 150000.0 * 100.0 / 500.0**5)**-0.25

    def test_temperature(self):
        """The rate with the parameters of the current temperature, given by tables."""
        settings = _settings("""{"XX" : {"type" : "stress", "value" : 100.0}}""", self.norton_parameters, end_time=2.0, number_of_steps=20)
        settings.AddValue("temperature", KM.Parameters("""{"table" : [[1.0, 500.0], [1.0001, 600.0]]}"""))
        settings.AddValue("tables", KM.Parameters("""{
            "K" : {"input_variable" : "TEMPERATURE", "output_variable" : "CREEP_K", "data" : [[500.0, 500.0], [700.0, 300.0]]},
            "N" : {"input_variable" : "TEMPERATURE", "output_variable" : "CREEP_N", "data" : [[500.0, 5.0], [700.0, 3.0]]}
        }"""))
        accessor = """{"accessor_type" : "table_accessor", "properties" : {"table_input_variable" : "TEMPERATURE", "table_output_variable" : "%s", "table_input_variable_type" : "node_historical"}}"""
        settings.AddValue("accessors", KM.Parameters("""{"CREEP_K" : %s, "CREEP_N" : %s}""" % (accessor % "CREEP_K", accessor % "CREEP_N")))
        strains = np.array(MaterialPointAnalysis(settings).Run()["STRAIN"])[:, 0]
        self.assertAlmostEqual((strains[5] - strains[4]) / 0.1 / 0.2**5, 1.0, 8)
        self.assertAlmostEqual((strains[-1] - strains[-2]) / 0.1 / 0.25**4, 1.0, 8)

    def _relaxation_error(self, number_of_steps, theta):
        parameters = KM.Parameters(self.norton_parameters)
        parameters.AddDouble("CREEP_THETA", theta)
        settings = _settings("""{"XX" : {"type" : "strain", "value" : %.16f}}""" % (200.0 / 150000.0), parameters.WriteJsonString())
        # After the load, steps with the same increment of the logarithm of the time
        times = [1.0e-7] + [1.0e-7 + 0.02 * ((100.0 / 0.02 + 1.0)**(i / number_of_steps) - 1.0) for i in range(1, number_of_steps + 1)]
        settings["time_steps"] = KM.Parameters("""{"times" : []}""")
        settings["time_steps"]["times"].SetVector(KM.Vector(times))
        results = MaterialPointAnalysis(settings).Run()
        return results["CAUCHY_STRESS_VECTOR"][-1][0] / self.relaxation_stress - 1.0

    def test_relaxation(self):
        """sigma^(1-n) = sigma_0^(1-n) + (n-1) E t / K^n. The backward Euler rule is of first order, and the midpoint rule of second order."""
        self.assertAlmostEqual(self.relaxation_stress, 26.862, 3)
        for theta, order in ((1.0, 1), (0.5, 2)):
            errors = [abs(self._relaxation_error(n, theta)) for n in (100, 200, 400)]
            self.assertLess(errors[0], 2.0e-2 if order == 1 else 1.0e-3)
            for i in range(2): self.assertAlmostEqual(math.log2(errors[i] / errors[i + 1]), order, delta=0.1)
        # One step to a very long time
        self.assertGreater(self._relaxation_error(1, 1.0), 0.0)

    def test_thick_cylinder(self):
        """Steady creep of a thick cylinder with plane strain and internal pressure. With the radial velocity C / r, the equilibrium gives
        p = (2 / sqrt(3)) K (2 C / sqrt(3))^(1/n) (n / 2) (a^(-2/n) - b^(-2/n))."""
        n_radius, n_angle, a, b, pressure, n = 24, 16, 1.0, 2.0, 60.0, 5.0
        nodes = []
        for j in range(n_angle + 1):
            for i in range(n_radius + 1):
                r, angle = a * (b / a)**(i / n_radius), 0.5 * math.pi * j / n_angle
                nodes.append((r * math.cos(angle), r * math.sin(angle)))
        index = lambda i, j: j * (n_radius + 1) + i + 1
        elements = [[index(i, j), index(i + 1, j), index(i + 1, j + 1), index(i, j + 1)] for j in range(n_angle) for i in range(n_radius)]
        model, model_part = CreateModelPart(2, nodes, "SmallDisplacementBbarElement2D4N", elements, "SmallStrainImplicitLemaitreCreepAxisymmetric2DLaw", self.norton_parameters)
        for node in model_part.Nodes:
            if abs(node.X0) < 1.0e-9: node.Fix(KM.DISPLACEMENT_X)
            if abs(node.Y0) < 1.0e-9: node.Fix(KM.DISPLACEMENT_Y)
        side = 2.0 * a * math.sin(0.25 * math.pi / n_angle) # The resultant on a polygon with this side
        for j in range(n_angle + 1):
            node = model_part.GetNode(index(0, j))
            model_part.CreateNewCondition("PointLoadCondition2D1N", j + 1, [node.Id], list(model_part.Properties)[0])
            angle = 0.5 * math.pi * j / n_angle
            force = pressure * side * math.cos(0.25 * math.pi / n_angle) * (0.5 if j in (0, n_angle) else 1.0)
            node.SetSolutionStepValue(SMA.POINT_LOAD, [force * math.cos(angle), force * math.sin(angle), 0.0])
        strategy = CreateStrategy(model_part)
        times = [1.0e-6 * 2.0**i for i in range(36)]
        displacements = [0.0]
        for time in times:
            model_part.CloneTimeStep(time)
            strategy.InitializeSolutionStep()
            residuals = NewtonResiduals(strategy, model_part, 25)
            self.assertLess(residuals[-1], 1.0e-8 * pressure)
            strategy.FinalizeSolutionStep()
            displacements.append(model_part.GetNode(1).GetSolutionStepValue(KM.DISPLACEMENT_X))
        constant = 0.5 * math.sqrt(3.0) * (0.5 * math.sqrt(3.0) * pressure / (500.0 * 0.5 * n * (a**(-2.0 / n) - b**(-2.0 / n))))**n
        velocity = (displacements[-1] - displacements[-2]) / (times[-1] - times[-2])
        self.assertAlmostEqual(velocity / (constant / a), 1.0, 2)

    def test_robustness(self):
        controls = """{
            "XX" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, 0.004], [1.0, -0.002]]},
            "XY" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, 0.003], [1.0, 0.006]]}
        }"""
        for name in ("3D", "Axisymmetric2D", "PlaneStrain2D"):
            for theta in (1.0, 0.5):
                settings = KM.Parameters("""{"analysis" : {}, "optional_parameters" : ["CREEP_M_INVERSE", "CREEP_THETA"]}""")
                settings["analysis"] = _settings(controls, self.hardening_parameters, law="SmallStrainImplicitLemaitreCreep" + name + "Law", number_of_steps=40)
                settings["analysis"]["material_parameters"].AddDouble("CREEP_THETA", theta)
                for result in RunLawRobustnessSuite(settings).values():
                    with self.subTest(law=name, theta=theta, check=result.name):
                        self.assertTrue(result.passed, msg=str(result))


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
