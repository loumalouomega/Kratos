import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA

from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis
from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite

from constitutive_law_test_utilities import NewtonResiduals, CreateStrategy, CreateModelPart


def _run(law, parameters, strains, divisions=50, **additional_parameters):
    """Stress of a path with straight lines between the given strains. Returns the strains, the stresses and the analysis."""
    settings = KM.Parameters("""{"controls" : {"XX" : {"type" : "strain", "table" : [[0.0, 0.0]]}}}""")
    settings.AddString("constitutive_law", law)
    settings.AddValue("material_parameters", KM.Parameters(parameters))
    for name, value in additional_parameters.items():
        settings["material_parameters"].AddDouble(name, value)
    table = KM.Parameters("{\"table\" : %s}" % str([[float(i), float(strain)] for i, strain in enumerate([0.0] + list(strains))]))
    settings["controls"]["XX"]["table"] = table["table"]
    settings.AddEmptyValue("time_steps")
    settings["time_steps"].AddDouble("end_time", len(strains))
    settings["time_steps"].AddInt("number_of_steps", len(strains) * divisions)
    analysis = MaterialPointAnalysis(settings)
    results = analysis.Run()
    return np.array(results["STRAIN"])[:, 0], np.array(results["CAUCHY_STRESS_VECTOR"])[:, 0], analysis


def _robustness_settings(law, parameters, table, optional=""):
    settings = KM.Parameters("""{"analysis" : {"controls" : {"XX" : {"type" : "strain"}}, "time_steps" : {"end_time" : 1.0, "number_of_steps" : 40}}, "optional_parameters" : [%s]}""" % optional)
    settings["analysis"].AddString("constitutive_law", law)
    settings["analysis"].AddValue("material_parameters", KM.Parameters(parameters))
    settings["analysis"]["controls"]["XX"].AddValue("table", KM.Parameters("{\"t\" : %s}" % table)["t"])
    return settings


class TestMenegottoPinto(KratosUnittest.TestCase):

    law = "UniaxialMenegottoPintoLaw"
    # MPa
    parameters = """{"YOUNG_MODULUS" : 200000.0, "YIELD_STRESS" : 400.0, "STRAIN_HARDENING_RATIO" : 0.01}"""
    yield_strain = 0.002

    def test_monotonic(self):
        strains, stresses, _ = _run(self.law, self.parameters, [0.01])
        e = strains / self.yield_strain
        np.testing.assert_allclose(stresses / 400.0, 0.01 * e + 0.99 * e / (1.0 + e**20)**(1.0 / 20.0), atol=1.0e-12)
        self.assertAlmostEqual(stresses[np.argmin(np.abs(e - 2.0))] / 400.0, 1.0100, 4)

    def test_symmetric_cycles(self):
        """After a few symmetric cycles the loop is stable, and it has point symmetry."""
        n = 200
        _, stresses, _ = _run(self.law, self.parameters, [0.01, -0.01] * 20, n)
        np.testing.assert_allclose(stresses[-2 * n:], stresses[-4 * n:-2 * n], atol=1.0e-3)
        np.testing.assert_allclose(stresses[-n:], -stresses[-2 * n:-n], atol=1.0e-3)
        # Curvature of the branch, with the intersection of the asymptotes
        reversal_stress = stresses[-n - 1]
        origin = (-400.0 * 0.99 - reversal_stress + 2000.0) / (200000.0 * 0.99)
        xi = abs(-0.01 - origin) / self.yield_strain
        R = 20.0 - 18.5 * xi / (0.15 + xi)
        e = (0.0 - 0.01) / (origin - 0.01)
        expected = reversal_stress + 200000.0 * (origin - 0.01) * (0.01 * e + 0.99 * e / (1.0 + e**R)**(1.0 / R))
        self.assertAlmostEqual(stresses[-n // 2 - 1], expected, 6)
        # Bauschinger effect: the stress is below the one of the first load
        self.assertLess(abs(expected), 400.0)

    def test_partial_unloading(self):
        """Only the last reversal is remembered, so the curve is above the original one after a small unloading. It is a known limit of the law."""
        _, stresses, _ = _run(self.law, self.parameters, [0.02, -0.005, -0.0045, -0.03], 100)
        original = _run(self.law, self.parameters, [0.02, -0.005, -0.03], 100)[1]
        difference = original[-98:] - stresses[-98:]
        self.assertGreater(difference.max(), 10.0)
        self.assertLess(difference.max(), 0.25 * 400.0)
        self.assertLess(abs(difference[-1]), 0.5 * difference.max()) # At the end both tend to the same asymptote

    def test_isotropic_hardening(self):
        history = [0.01, -0.01, 0.02]
        _, reference, _ = _run(self.law, self.parameters, history)
        _, same, _ = _run(self.law, self.parameters, history, MENEGOTTO_PINTO_A3=0.0, MENEGOTTO_PINTO_A4=5.5, BAR_SLENDERNESS=0.0)
        np.testing.assert_array_equal(reference, same)
        _, stresses, _ = _run(self.law, self.parameters, history, MENEGOTTO_PINTO_A3=0.1, MENEGOTTO_PINTO_A4=1.0)
        np.testing.assert_array_equal(reference[:50], stresses[:50]) # Not in the first load
        self.assertAlmostEqual(stresses[-1] - reference[-1], 0.1 * (5.0 - 1.0) * 400.0 * 0.99, delta=0.05 * 400.0) # The curves have not reached the asymptotes

    def test_buckling(self):
        # With fy = 400 MPa, sqrt(fy / 100) L/D = 20. Intermediate point: (55 - 2.3 * 20) ey = 9 ey, and 1.1 - 0.016 * 20 = 0.78 of the envelope
        strains, stresses, _ = _run(self.law, self.parameters, [-0.09], 900, BAR_SLENDERNESS=10.0)
        intermediate_stress = -0.78 * 400.0 * (1.0 + 0.01 * 8.0)
        self.assertAlmostEqual(np.interp(0.018, -strains, stresses), intermediate_stress, 3)
        self.assertAlmostEqual(np.interp(0.022, -strains, stresses), intermediate_stress + 0.02 * 200000.0 * 0.004, 3)
        self.assertAlmostEqual(stresses[-1], -80.0, 3)
        # A short bar does not buckle before a large strain, and tension is not changed
        reference = _run(self.law, self.parameters, [0.02, -0.005, 0.02])[1]
        stresses = _run(self.law, self.parameters, [0.02, -0.005, 0.02], BAR_SLENDERNESS=10.0)[1]
        np.testing.assert_allclose(stresses[:50], reference[:50])
        self.assertGreater(stresses[99], 0.9 * reference[99])
        self.assertLess(stresses[149] - reference[149], 20.0)
        # Unloading and loading during the buckling. The stress is continuous, and it does not recover the strength
        strains, stresses, _ = _run(self.law, self.parameters, [-0.02, -0.0198, -0.03], 400, BAR_SLENDERNESS=10.0)
        self.assertLess(np.abs(np.diff(stresses) / np.diff(strains)).max(), 1.01 * 200000.0)
        self.assertAlmostEqual(stresses[-1] / _run(self.law, self.parameters, [-0.03], 400, BAR_SLENDERNESS=10.0)[1][-1], 1.0, 1)

    def test_rupture(self):
        strains, stresses, _ = _run(self.law, self.parameters, [0.03, 0.0], ULTIMATE_STRAIN=0.02)
        self.assertGreater(stresses[strains[:50].searchsorted(0.02) - 1], 400.0)
        np.testing.assert_array_equal(stresses[35:], 0.0)

    def test_robustness(self):
        parameters = KM.Parameters(self.parameters)
        for name, value in (("MENEGOTTO_PINTO_A3", 0.05), ("MENEGOTTO_PINTO_A4", 1.0), ("BAR_SLENDERNESS", 10.0), ("MENEGOTTO_PINTO_R0", 20.0)): parameters.AddDouble(name, value)
        settings = _robustness_settings(self.law, parameters.WriteJsonString(), "[[0.0, 0.0], [0.5, 0.01], [1.0, -0.012]]",
            '"STRAIN_HARDENING_RATIO", "MENEGOTTO_PINTO_R0", "MENEGOTTO_PINTO_A3", "MENEGOTTO_PINTO_A4", "BAR_SLENDERNESS"')
        for result in RunLawRobustnessSuite(settings).values():
            with self.subTest(check=result.name):
                self.assertTrue(result.passed is not False, msg=str(result))


class TestKentParkConcrete(KratosUnittest.TestCase):

    law = "UniaxialKentParkConcreteLaw"
    # MPa, and N/mm
    parameters = """{"YIELD_STRESS_COMPRESSION" : 30.0, "YIELD_STRAIN_COMPRESSION" : 0.002, "RESIDUAL_STRESS_COMPRESSION" : 6.0, "CRUSHING_STRAIN" : 0.007,
        "YIELD_STRESS_TENSION" : 3.0, "FRACTURE_ENERGY_TENSION" : 0.1, "REGULARIZATION_LENGTH" : 100.0}"""
    young_modulus = 30000.0

    def test_compressive_envelope(self):
        strains, stresses, _ = _run(self.law, self.parameters, [-0.01], 200)
        r = -strains / 0.002
        expected = np.where(r < 1.0, 30.0 * r * (2.0 - r), np.maximum(6.0, 30.0 * (1.0 - (r - 1.0) / 2.5)))
        np.testing.assert_allclose(stresses, -expected, atol=1.0e-10)

    def test_cycles(self):
        # Plastic strain after 1.5 times the strain of the peak: 0.002 * (0.145 * 1.5^2 + 0.13 * 1.5)
        strains, stresses, _ = _run(self.law, self.parameters, [-0.003, -0.0015, -0.004], 100)
        plastic_strain = 0.002 * (0.145 * 1.5**2 + 0.13 * 1.5)
        modulus = 24.0 / (0.003 - plastic_strain)
        np.testing.assert_allclose(stresses[100:200], -modulus * (-strains[100:200] - plastic_strain), atol=1.0e-10)
        reloading = strains[200:] > -0.003
        np.testing.assert_allclose(stresses[200:][reloading], -modulus * (-strains[200:][reloading] - plastic_strain), atol=1.0e-10)
        self.assertAlmostEqual(stresses[-1], -18.0, 10)
        # The unloading is never stiffer than the first loading
        for strain in (1.0e-5, 2.0e-4, 1.0e-3):
            strains, stresses, _ = _run(self.law, self.parameters, [-strain, 0.0], 100)
            self.assertLess((np.diff(stresses) / np.diff(strains)).max(), self.young_modulus * (1.0 + 1.0e-9))

    def test_crack_closure(self):
        strains, stresses, _ = _run(self.law, self.parameters, [0.0005, -0.001, 0.0008], 100)
        softening_strain = 0.1 / (100.0 * 3.0) - 0.5e-4
        expected = 3.0 * math.exp(-(0.0005 - 1.0e-4) / softening_strain)
        self.assertAlmostEqual(stresses[99], expected, 10)
        # Without previous compression the crack closes with zero strain, and then the concrete has all its stiffness
        opened = strains[100:200] >= 0.0
        np.testing.assert_allclose(stresses[100:200][opened], expected / 0.0005 * strains[100:200][opened], atol=1.0e-10)
        r = -strains[100:200][~opened] / 0.002
        np.testing.assert_allclose(stresses[100:200][~opened], -30.0 * r * (2.0 - r), atol=1.0e-10)
        # Tension again, from the plastic strain of the compression
        plastic_strain = 0.002 * (0.145 * 0.25 + 0.13 * 0.5)
        opening = strains[200:] + plastic_strain
        elastic = (opening > 0.0) & (opening < 0.0005)
        np.testing.assert_allclose(stresses[200:][elastic], expected / 0.0005 * opening[elastic], atol=1.0e-10)

    def _bar_energy(self, number_of_elements, compression):
        """Bar with a slightly weaker element in the middle and an imposed displacement. Returns the work until the stress is almost zero, per unit area."""
        length = 100.0
        parameters = KM.Parameters(self.parameters)
        for name in ("REGULARIZATION_LENGTH", "CRUSHING_STRAIN", "RESIDUAL_STRESS_COMPRESSION"): parameters.RemoveValue(name)
        parameters.AddDouble("FRACTURE_ENERGY_COMPRESSION", 20.0)
        nodes = [(length * i / number_of_elements, 0.0, 0.0) for i in range(number_of_elements + 1)]
        model, model_part = CreateModelPart(3, nodes, "TrussLinearElement3D2N", [[i + 1, i + 2] for i in range(number_of_elements)], self.law, parameters.WriteJsonString())
        properties = list(model_part.Properties)[0]
        properties[SMA.CROSS_AREA] = 1.0
        properties[KM.DENSITY] = 1.0
        if number_of_elements > 1:
            weak = model_part.CreateNewProperties(100)
            for variable in (CLA.YIELD_STRAIN_COMPRESSION, CLA.FRACTURE_ENERGY_TENSION, CLA.FRACTURE_ENERGY_COMPRESSION, SMA.CROSS_AREA, KM.DENSITY):
                weak[variable] = properties[variable]
            weak[CLA.YIELD_STRESS_TENSION] = 0.9 * properties[CLA.YIELD_STRESS_TENSION]
            weak[CLA.YIELD_STRESS_COMPRESSION] = 0.9 * properties[CLA.YIELD_STRESS_COMPRESSION]
            weak[KM.CONSTITUTIVE_LAW] = properties[KM.CONSTITUTIVE_LAW]
            model_part.GetElement(number_of_elements // 2 + 1).Properties = weak
        for node in model_part.Nodes:
            node.Fix(KM.DISPLACEMENT_Y)
            node.Fix(KM.DISPLACEMENT_Z)
        first, last = model_part.GetNode(1), model_part.GetNode(number_of_elements + 1)
        first.Fix(KM.DISPLACEMENT_X)
        last.Fix(KM.DISPLACEMENT_X)
        strategy = CreateStrategy(model_part)
        peak, end = (-0.22, -2.0) if compression else (0.012, 0.5)
        times = [0.0] + [peak * i / 200 for i in range(1, 201)] + [peak * (end / peak)**(i / 300) for i in range(1, 301)]
        forces = [0.0]
        for step in range(1, len(times)):
            model_part.CloneTimeStep(float(step))
            # The extrapolation of the last step keeps the element that is damaged
            factor = 1.0 if step == 1 else (times[step] - times[step - 1]) / (times[step - 1] - times[step - 2])
            for node in model_part.Nodes:
                previous = node.GetSolutionStepValue(KM.DISPLACEMENT_X, 1)
                increment = previous - node.GetSolutionStepValue(KM.DISPLACEMENT_X, 2) if step > 1 else times[1] * node.X0 / length
                node.SetSolutionStepValue(KM.DISPLACEMENT_X, previous + factor * increment)
            strategy.InitializeSolutionStep()
            residuals = NewtonResiduals(strategy, model_part, 30, 1.0e-10)
            self.assertLess(residuals[-1], 1.0e-9)
            strategy.FinalizeSolutionStep()
            forces.append(last.GetSolutionStepValue(KM.REACTION_X))
        self.assertLess(abs(forces[-1]), 0.01)
        return sum(0.5 * (f0 + f1) * (u1 - u0) for f0, f1, u0, u1 in zip(forces, forces[1:], times, times[1:]))

    def test_tension_energy(self):
        for number_of_elements in (1, 5, 20):
            self.assertAlmostEqual(self._bar_energy(number_of_elements, False) / 0.1, 1.0, delta=0.01)

    def test_compression_energy(self):
        """The dissipation after the peak is the fracture energy. Before it, the plastic strain of all the bar dissipates more."""
        def dissipation_before_peak(strength, r):
            work = strength * 0.002 * (r**2 - r**3 / 3.0)
            elastic_strain = 0.002 * (r - max(0.0, min(0.145 * r**2 + 0.13 * r, 0.5 * r**2)))
            return work - 0.5 * strength * r * (2.0 - r) * elastic_strain
        self.assertAlmostEqual((self._bar_energy(1, True) - 100.0 * dissipation_before_peak(30.0, 1.0)) / 20.0, 1.0, delta=0.01)
        for number_of_elements in (5, 20):
            weak_length = 100.0 / number_of_elements
            before = weak_length * dissipation_before_peak(27.0, 1.0) + (100.0 - weak_length) * dissipation_before_peak(30.0, 1.0 - math.sqrt(0.1))
            self.assertAlmostEqual((self._bar_energy(number_of_elements, True) - before) / 20.0, 1.0, delta=0.01)

    def test_length_too_large(self):
        with self.assertRaisesRegex(RuntimeError, "too large for FRACTURE_ENERGY_TENSION"):
            _run(self.law, self.parameters, [0.001], REGULARIZATION_LENGTH=1000.0)

    def test_robustness(self):
        settings = _robustness_settings(self.law, self.parameters, "[[0.0, 0.0], [0.3, 0.00031], [0.7, -0.0031], [1.0, 0.0002]]", '"RESIDUAL_STRESS_COMPRESSION", "REGULARIZATION_LENGTH", "YIELD_STRESS_TENSION"')
        for result in RunLawRobustnessSuite(settings).values():
            with self.subTest(check=result.name):
                self.assertTrue(result.passed is not False, msg=str(result))


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
