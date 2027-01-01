import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA

from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis
from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite

from constitutive_law_test_utilities import NewtonResiduals, QuadraticConstant, CreateStrategy, CreateModelPart


# MPa and mm
E, NU = 30000.0, 0.2
mazars_parameters = {"YOUNG_MODULUS" : E, "POISSON_RATIO" : NU, "MAZARS_THRESHOLD_TENSION" : 1.0e-4, "MAZARS_A_TENSION" : 0.9, "MAZARS_B_TENSION" : 10000.0,
    "MAZARS_A_COMPRESSION" : 1.2, "MAZARS_B_COMPRESSION" : 1800.0}
mu_parameters = {"YOUNG_MODULUS" : E, "POISSON_RATIO" : NU, "MAZARS_THRESHOLD_TENSION" : 1.0e-4, "MAZARS_THRESHOLD_COMPRESSION" : 3.0e-4, "MAZARS_A_TENSION" : 0.9,
    "MAZARS_B_TENSION" : 10000.0, "MAZARS_A_COMPRESSION" : 1.25, "MAZARS_B_COMPRESSION" : 700.0}


def _settings(law, parameters, controls, number_of_steps, element_size=None):
    """controls: {component : [strains]}. The times are 0, 1, 2..."""
    settings = KM.Parameters("""{"material_parameters" : {}, "controls" : {}, "time_steps" : {}}""")
    if isinstance(law, str): settings.AddString("constitutive_law", law)
    else: settings.AddValue("constitutive_law", KM.Parameters("""{"name" : "%s", "base_law" : "%s"}""" % law))
    for name, value in parameters.items(): settings["material_parameters"].AddDouble(name, value)
    for name, strains in controls.items():
        table = str([[float(i), float(strain)] for i, strain in enumerate([0.0] + list(strains))])
        settings["controls"].AddValue(name, KM.Parameters("""{"type" : "strain", "table" : %s}""" % table))
    number_of_points = max(len(strains) for strains in controls.values())
    settings["time_steps"].AddDouble("end_time", number_of_points)
    settings["time_steps"].AddInt("number_of_steps", number_of_points * number_of_steps)
    if element_size is not None: settings.AddEmptyValue("driver_settings").AddDouble("element_size", element_size)
    return settings


def _run(*args, **kwargs):
    results = MaterialPointAnalysis(_settings(*args, **kwargs)).Run()
    return np.array(results["STRAIN"]), np.array(results["CAUCHY_STRESS_VECTOR"])


def _softening(strains, threshold, A, B):
    """Stress of both models in uniaxial stress, divided by E"""
    return np.where(strains < threshold, strains, threshold * (1.0 - A) + A * strains * np.exp(-B * (strains - threshold)))


class TestConcreteDamage(KratosUnittest.TestCase):

    def test_mazars_uniaxial(self):
        strains, stresses = _run("SmallStrainMazarsDamage3DLaw", mazars_parameters, {"XX" : [1.0e-3]}, 100)
        np.testing.assert_allclose(stresses[:, 0], E * _softening(strains[:, 0], 1.0e-4, 0.9, 1.0e4), atol=1.0e-8)
        # Compression. The equivalent strain is the one of the two transversal directions
        strains, stresses = _run("SmallStrainMazarsDamage3DLaw", mazars_parameters, {"XX" : [-4.0e-3]}, 100)
        factor = math.sqrt(2.0) * NU
        expected = E / factor * _softening(-factor * strains[:, 0], 1.0e-4, 1.2, 1800.0)
        np.testing.assert_allclose(stresses[:, 0], -expected, atol=1.0e-7)
        self.assertGreater(np.abs(stresses).max(), 25.0)

    def test_mu_uniaxial_cycle(self):
        n = 100
        strains, stresses = _run("SmallStrainMuDamage3DLaw", mu_parameters, {"XX" : [3.0e-4, -2.0e-4, 6.0e-4]}, n)
        strains, stresses = strains[:, 0], stresses[:, 0]
        np.testing.assert_allclose(stresses[:n], E * _softening(strains[:n], 1.0e-4, 0.9, 1.0e4), atol=1.0e-7)
        damaged_modulus = stresses[n - 1] / strains[n - 1]
        self.assertLess(damaged_modulus, 0.3 * E)
        unloading = strains[n:2 * n] > 1.0e-7
        np.testing.assert_allclose(stresses[n:2 * n][unloading], damaged_modulus * strains[n:2 * n][unloading], atol=1.0e-8)
        # Y_c is 7 / 5 of the strain in tension, so there is also some damage in compression
        y = 1.4 * 3.0e-4
        modulus = E * ((1.0 - 1.25) * 3.0e-4 / y + 1.25 * math.exp(-700.0 * (y - 3.0e-4)))
        closed = strains[n:2 * n] < -1.0e-7
        np.testing.assert_allclose(stresses[n:2 * n][closed], modulus * strains[n:2 * n][closed], atol=1.0e-8)
        self.assertGreater(modulus, 0.9 * E)
        # Tension again: the damaged branch and then the same envelope
        tension = strains[2 * n:] > 1.0e-7
        new = strains[2 * n:] > 3.0e-4
        np.testing.assert_allclose(stresses[2 * n:][tension & ~new], damaged_modulus * strains[2 * n:][tension & ~new], atol=1.0e-8)
        np.testing.assert_allclose(stresses[2 * n:][new], E * _softening(strains[2 * n:][new], 1.0e-4, 0.9, 1.0e4), atol=1.0e-7)

    def test_mu_compression_and_shear(self):
        strains, stresses = _run("SmallStrainMuDamage3DLaw", mu_parameters, {"XX" : [-4.0e-3]}, 100)
        np.testing.assert_allclose(stresses[:, 0], -E * _softening(-strains[:, 0], 3.0e-4, 1.25, 700.0), atol=1.0e-7)
        # With a large shear strain the strength that remains is the one of A = k A_t, and a mean threshold
        strains, stresses = _run("SmallStrainMuDamage3DLaw", mu_parameters, {"XY" : [0.02]}, 100)
        y_t, y_c = 0.5 * math.sqrt(3.0) * 0.01 / 1.2, 1.2 * math.sqrt(3.0) * 0.01 / 1.2
        shear_modulus = E / 2.4
        self.assertAlmostEqual(stresses[-1][3] / (shear_modulus * 0.02 * (1.0 - 0.7 * 0.9) * 2.0e-4 / (0.5 * (y_t + y_c))), 1.0, 6)

    def test_mu_biaxial_strength(self):
        """The strength in biaxial compression is larger than the uniaxial one, and with tension in the other direction it is smaller."""
        def strength(ratio):
            settings = _settings("SmallStrainMuDamage3DLaw", mu_parameters, {"XX" : [-4.0e-3]}, 400)
            conditions = KM.Parameters("""{"YY" : {"stress_factors" : [0.0, 1.0, 0.0, 0.0, 0.0, 0.0], "strain_factors" : [0.0, 0.0, 0.0, 0.0, 0.0, 0.0], "value" : 0.0}}""")
            factors = KM.Vector(6, 0.0)
            factors[0], factors[1] = -ratio, 1.0
            conditions["YY"]["stress_factors"].SetVector(factors)
            settings.AddValue("linear_conditions", conditions)
            return -np.array(MaterialPointAnalysis(settings).Run()["CAUCHY_STRESS_VECTOR"])[:, 0].min()
        uniaxial = strength(0.0)
        self.assertGreater(strength(1.0) / uniaxial, 1.05)
        self.assertLess(strength(1.0) / uniaxial, 1.35)
        self.assertLess(strength(-0.05) / uniaxial, 0.95)

    def test_fracture_energy(self):
        """The dissipation of one element is the energy multiplied by the area, for any size"""
        for model, parameters in (("Mazars", mazars_parameters), ("Mu", mu_parameters)):
            parameters = dict(parameters, MAZARS_A_TENSION=1.0, MAZARS_A_COMPRESSION=1.0, FRACTURE_ENERGY_TENSION=0.1, FRACTURE_ENERGY_COMPRESSION=25.0)
            del parameters["MAZARS_B_TENSION"], parameters["MAZARS_B_COMPRESSION"]
            for law in ("SmallStrain" + model + "Damage3DLaw", "Uniaxial" + model + "DamageLaw"):
                for size in (10.0, 50.0, 200.0):
                    for energy, end in ((0.1, 1.0), (25.0, -40.0)):
                        final_strain = end / size
                        element_size = size * 6.0**(1.0 / 3.0) # The driver has a tetrahedron, which has a sixth of the volume of the cube
                        strains, stresses = _run(law, parameters, {"XX" : [0.002 * final_strain, 0.05 * final_strain, final_strain]}, 2000, element_size=element_size)
                        strains, stresses = np.append(0.0, strains[:, 0]), np.append(0.0, stresses[:, 0])
                        computed = size * np.sum(0.5 * np.diff(strains) * (stresses[1:] + stresses[:-1]))
                        with self.subTest(law=law, size=size, energy=energy):
                            self.assertAlmostEqual(computed / energy, 1.0, delta=0.005)
            with self.assertRaisesRegex(RuntimeError, "too large for the fracture energy"):
                _run(law, parameters, {"XX" : [1.0e-4]}, 1, element_size=2000.0)

    def test_uniaxial_versions(self):
        path = {"XX" : [3.0e-4, -2.0e-3, 8.0e-4, -3.0e-3]}
        for model, parameters in (("Mazars", mazars_parameters), ("Mu", mu_parameters)):
            _, reference = _run("SmallStrain" + model + "Damage3DLaw", parameters, path, 50)
            _, stresses = _run("Uniaxial" + model + "DamageLaw", parameters, path, 50)
            np.testing.assert_allclose(stresses[:, 0], reference[:, 0], atol=1.0e-7)

    def test_plane_stress(self):
        path = {"XX" : [3.0e-4, -1.0e-3], "YY" : [1.0e-4, 1.0e-4], "XY" : [2.0e-4, -5.0e-4]}
        for model, parameters in (("Mazars", mazars_parameters), ("Mu", mu_parameters)):
            _, reference = _run("SmallStrain" + model + "Damage3DLaw", parameters, path, 50)
            _, stresses = _run(("PlaneStressReduction2DLaw", "SmallStrain" + model + "Damage3DLaw"), parameters, path, 50)
            np.testing.assert_allclose(stresses, reference[:, [0, 1, 3]], atol=1.0e-6)

    def test_secant_matrix(self):
        for secant in (False, True):
            parameters = dict(mu_parameters)
            settings = _settings("SmallStrainMuDamage3DLaw", parameters, {"XX" : [3.0e-4]}, 10)
            if secant: settings["material_parameters"].AddInt("TANGENT_OPERATOR_ESTIMATION", 3)
            analysis = MaterialPointAnalysis(settings)
            strain = KM.Vector([3.0e-4, -6.0e-5, -6.0e-5, 1.0e-5, 0.0, 0.0])
            tangent = np.array(analysis.driver.CalculateTangent(strain))
            self.assertEqual(tangent[0, 0] > 0.0, secant)
            if secant: np.testing.assert_allclose(tangent, tangent.T)

    def test_newton_convergence(self):
        """Cantilever with plane strain, before the peak"""
        for model, parameters in (("Mazars", mazars_parameters), ("Mu", mu_parameters)):
            nodes = [(10.0 * i, 10.0 * j) for j in range(5) for i in range(13)]
            index = lambda i, j: 13 * j + i + 1
            elements = [[index(i, j), index(i + 1, j), index(i + 1, j + 1), index(i, j + 1)] for j in range(4) for i in range(12)]
            text = KM.Parameters("{}")
            for name, value in dict(parameters, MAZARS_B_TENSION=3000.0).items(): text.AddDouble(name, value) # Hardening until a strain of 1 / B
            model_, model_part = CreateModelPart(2, nodes, "SmallDisplacementElement2D4N", elements, "SmallStrain" + model + "DamagePlaneStrain2DLaw", text.WriteJsonString())
            tip = []
            for node in model_part.Nodes:
                if node.X0 == 0.0:
                    node.Fix(KM.DISPLACEMENT_X)
                    node.Fix(KM.DISPLACEMENT_Y)
                if node.X0 == 120.0:
                    tip.append(node)
                    model_part.CreateNewCondition("PointLoadCondition2D1N", len(tip), [node.Id], list(model_part.Properties)[0])
            strategy = CreateStrategy(model_part)
            largest_damage = 0.0
            for step in range(1, 7):
                model_part.CloneTimeStep(float(step))
                for node in tip: node.SetSolutionStepValue(SMA.POINT_LOAD, [0.0, -0.35 * step, 0.0])
                strategy.InitializeSolutionStep()
                residuals = NewtonResiduals(strategy, model_part, 20, 1.0e-10)
                with self.subTest(model=model, step=step):
                    self.assertLess(residuals[-1], 1.0e-10 * step, msg=str(residuals))
                    self.assertLess(len(residuals), 12, msg=str(residuals))
                strategy.FinalizeSolutionStep()
            for element in model_part.Elements:
                largest_damage = max(largest_damage, max(element.CalculateOnIntegrationPoints(CLA.DAMAGE, model_part.ProcessInfo)))
            self.assertGreater(largest_damage, 0.1)

    def test_robustness(self):
        # Without zero principal stresses, where the share of the tension is not differentiable
        path = {"XX" : [3.1e-4, -1.3e-3], "YY" : [-1.1e-4, 2.7e-4], "XY" : [2.3e-4, 1.1e-3]}
        for model, parameters, optional in (("Mazars", mazars_parameters, ""), ("Mu", mu_parameters, "")):
            for name in ("3D", "Axisymmetric2D", "PlaneStrain2D"):
                settings = KM.Parameters("""{"analysis" : {}, "optional_parameters" : []}""")
                settings["analysis"] = _settings("SmallStrain" + model + "Damage" + name + "Law", parameters, path if name == "PlaneStrain2D" else dict(path, ZZ=[0.9e-4, 1.2e-4]), 20)
                for result in RunLawRobustnessSuite(settings).values():
                    with self.subTest(model=model, name=name, check=result.name):
                        self.assertTrue(result.passed, msg=str(result))


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
