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


class TestHistoryOfElements(KratosUnittest.TestCase):
    """The elements must update the internal variables of the laws at the end of the steps"""

    strains = [0.001, 0.003, 0.006, 0.004, 0.0035]

    def _forces(self, domain_size, nodes, element, law, parameters):
        _, model_part = CreateModelPart(domain_size, nodes, element, [range(1, len(nodes) + 1)], law, parameters)
        strategy = CreateStrategy(model_part)
        for node in model_part.Nodes:
            for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z)[:domain_size]: node.Fix(variable)
        forces = []
        for i, strain in enumerate(self.strains):
            model_part.CloneTimeStep(i + 1.0)
            for node in model_part.Nodes: node.SetSolutionStepValue(KM.DISPLACEMENT_X, strain * node.X0)
            strategy.Solve()
            forces.append(sum(node.GetSolutionStepValue(KM.REACTION_X) for node in model_part.Nodes if node.X0 > 0.99))
        return np.array(forces)

    def test_trusses(self):
        parameters = """{"YOUNG_MODULUS" : 200000.0, "YIELD_STRESS" : 400.0, "STRAIN_HARDENING_RATIO" : 0.01, "CROSS_AREA" : 2.0, "DENSITY" : 0.0}"""
        _, stresses, _ = _run("UniaxialMenegottoPintoLaw", parameters, self.strains, 1)
        for dimension in (2, 3):
            for element in ("LinearTrussElement", "TotalLagrangianTrussElement"):
                with self.subTest(element=element, dimension=dimension):
                    forces = self._forces(dimension, [[0.0, 0.0], [1.0, 0.0]], "{}{}D2N".format(element, dimension), "UniaxialMenegottoPintoLaw", parameters)
                    # The second element has the Green-Lagrange strain, so the forces have a difference of the size of the strain (0.5 % of the yield force, 800)
                    np.testing.assert_allclose(forces, 2.0 * stresses, atol=1.0e-6 if element[0] == "L" else 4.0)
        self.assertLess(stresses[-1], 0.0)

    def test_membrane(self):
        law = KM.Parameters("""{"law" : {"name" : "PlaneStressReduction2DLaw", "base_law" : "SmallStrainImplicitVonMises3DLaw"}}""")["law"]
        parameters = """{"YOUNG_MODULUS" : 200000.0, "POISSON_RATIO" : 0.3, "YIELD_STRESS" : 400.0, "THICKNESS" : 1.0, "DENSITY" : 0.0}"""
        nodes = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]
        reference = self._forces(2, nodes, "SmallDisplacementElement2D4N", law, parameters)
        forces = self._forces(3, nodes, "MembraneElement3D4N", law, parameters)
        self.assertLess(reference[-1], -50.0)
        np.testing.assert_allclose(forces, reference, atol=0.03 * 400.0)


class TestPrestressingSteel(KratosUnittest.TestCase):

    law = "UniaxialPrestressingSteelLaw"
    # MPa and hours. mu = 0.7
    parameters = """{"YOUNG_MODULUS" : 195000.0, "PRESTRESSING_STEEL_STRENGTH" : 1860.0, "RELAXATION_LOSS_1000H" : 2.5, "RELAXATION_REFERENCE_TIME" : 1000.0}"""
    stress = 0.7 * 1860.0

    def _relaxation(self, times, strains, relaxation_class=None):
        settings = KM.Parameters("""{"controls" : {"XX" : {"type" : "strain"}}, "time_steps" : {}}""")
        settings.AddString("constitutive_law", self.law)
        settings.AddValue("material_parameters", KM.Parameters(self.parameters))
        if relaxation_class: settings["material_parameters"].AddInt("RELAXATION_CLASS", relaxation_class)
        settings["controls"]["XX"].AddValue("table", KM.Parameters("{\"t\" : %s}" % [[float(t), float(e)] for t, e in zip([0.0] + list(times), [0.0] + list(strains))])["t"])
        settings["time_steps"].AddVector("times", KM.Vector([float(time) for time in times]))
        return np.array(MaterialPointAnalysis(settings).Run()["CAUCHY_STRESS_VECTOR"])[:, 0]

    def test_constant_strain(self):
        # The formula of the standard, with any steps, for the three classes
        from KratosMultiphysics.StructuralMechanicsApplication.prestressing_tendon import CalculateRelaxationLoss
        strain, start = self.stress / 195000.0, 1.0e-12
        for relaxation_class in (1, 2, 3):
            for times in ([1000.0, 500000.0], list(np.geomspace(0.1, 500000.0, 30))):
                stresses = self._relaxation([start] + times, [strain] * (len(times) + 1), relaxation_class)
                loss = CalculateRelaxationLoss(self.stress, 1860.0, 2.5, np.array(times), relaxation_class)
                np.testing.assert_allclose(self.stress - stresses[1:], loss, rtol=1.0e-4)

    def test_decreasing_strain(self):
        # After a decrease of the stress the relaxation is slower, and it is the one with the equivalent time
        strain, start = self.stress / 195000.0, 1.0e-12
        stresses = self._relaxation([start, 1000.0, 1000.0 + 1.0e-9, 50000.0], [strain, strain, 0.9 * strain, 0.9 * strain])
        self.assertAlmostEqual((stresses[1] - stresses[2]) / (0.1 * self.stress), 1.0, 6)
        def size(stress): return 0.66 * 2.5 * math.exp(9.1 * stress / 1860.0) * 1.0e-5 * stress
        loss = size(self.stress)
        exponent = 0.75 * (1.0 - 0.63)
        time = (loss / size(0.9 * self.stress))**(1.0 / exponent)
        self.assertAlmostEqual((0.9 * self.stress - stresses[3]) / (size(0.9 * self.stress) * (time + 49.0)**exponent), 1.0, 5)
        constant = self._relaxation([start, 1000.0, 50000.0], [strain] * 3)
        self.assertLess(0.9 * self.stress - stresses[3], self.stress - constant[2])

    def test_robustness(self):
        settings = _robustness_settings(self.law, self.parameters, "[[0.0, 0.0], [0.3, 0.0065], [1.0, 0.0060]]", '"RELAXATION_REFERENCE_TIME"')
        # The loss is a power of the time with an exponent lower than one, so the convergence with the size of the steps is slow
        settings.AddValue("tolerances", KM.Parameters("""{"step_size_order" : 0.5}"""))
        for result in RunLawRobustnessSuite(settings).values():
            with self.subTest(check=result.name):
                self.assertTrue(result.passed is not False, msg=str(result))

    def test_long_term_loss(self):
        # Centred tendon in a prism with creep, autogenous shrinkage and relaxation, against the formula 5.46 of EN 1992-1-1 and against the integration of the equations of the section
        from KratosMultiphysics.StructuralMechanicsApplication.prestressing_tendon_process import PrestressingTendonProcess
        from KratosMultiphysics.StructuralMechanicsApplication.prestressing_tendon import CalculateRelaxationLoss
        E, creep, creep_time, EP, area, concrete_area, length = 30000.0, 2.0, 4000.0, 195000.0, 1000.0, 1.0e5, 2000.0
        nodes = [[x, y, z] for x in (0.0, 0.5 * length, length) for z in (0.0, 250.0) for y in (0.0, 400.0)]
        hexahedra = [[i + 1, i + 5, i + 6, i + 2, i + 3, i + 7, i + 8, i + 4] for i in (0, 4)]
        model, model_part = CreateModelPart(3, nodes, "SmallDisplacementElement3D8N", hexahedra, "SmallStrainKelvinChainCreep3DLaw",
            """{"YOUNG_MODULUS" : %g, "POISSON_RATIO" : 0.0, "CREEP_POISSON_RATIO" : 0.0, "KELVIN_COMPLIANCES" : [%g], "KELVIN_TIMES" : [%g], "DENSITY" : 2.5e-9}""" % (E, creep / E, creep_time))
        for node in model_part.Nodes:
            if node.X0 == 0.0: node.Fix(KM.DISPLACEMENT_X)
            node.Fix(KM.DISPLACEMENT_Y)
            node.Fix(KM.DISPLACEMENT_Z)
        host = model_part.CreateSubModelPart("Concrete")
        host.AddNodes([node.Id for node in model_part.Nodes])
        host.AddElements([1, 2])
        settings = KM.Parameters("""{
            "host_model_part_name" : "Main.Concrete", "tendon_model_part_name" : "Main.Tendon", "points" : [[0.0, 200.0, 125.0], [2000.0, 200.0, 125.0]], "number_of_elements" : 5, "friction_coefficient" : 0.0,
            "jacking_interval" : [0.0, 0.001], "material" : {"constitutive_law" : {"name" : "UniaxialPrestressingSteelLaw"}, "Variables" : {"DENSITY" : 7.85e-9}}}""")
        settings["material"]["Variables"] = KM.Parameters(self.parameters)
        settings.AddDouble("cross_area", area)
        settings.AddDouble("jacking_force", self.stress * area)
        process = PrestressingTendonProcess(model, settings)
        process.ExecuteInitialize()
        strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.ResidualCriteria(1.0e-9, 1.0e-6), KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver()),
            20, True, False, False)
        strategy.SetEchoLevel(0)
        times = [0.001] + list(np.geomspace(0.01, 1.0e5, 80))
        for time in times:
            model_part.CloneTimeStep(time)
            process.ExecuteInitializeSolutionStep()
            strategy.Solve()
        forces = process.GetForces()
        np.testing.assert_allclose(forces, forces[0], rtol=1.0e-6)
        loss = self.stress - forces[0] / area

        # The equations of the section: the strain of the steel changes as the one of the concrete
        concrete_stress, visco, relaxation = self.stress * area / concrete_area, 0.0, 0.0
        initial, stress = concrete_stress, self.stress
        previous = times[0]
        def size(s): return 0.66 * 2.5 * math.exp(9.1 * s / 1860.0) * 1.0e-5 * s
        for time in np.geomspace(0.01, 1.0e5, 4000):
            dt, previous = time - previous, time
            decay = math.exp(-dt / creep_time)
            for _ in range(20):
                strain = (concrete_stress - initial) / E + visco * decay + creep / E * concrete_stress * (1.0 - decay) # Shortening
                elastic = self.stress - EP * strain
                exponent = 0.75 * (1.0 - elastic / 1860.0)
                new = max(relaxation, size(elastic) * ((relaxation / size(elastic))**(1.0 / exponent) + dt / 1000.0)**exponent)
                stress = elastic - new
                concrete_stress = stress * area / concrete_area
            visco = visco * decay + creep / E * concrete_stress * (1.0 - decay)
            relaxation = new
        self.assertLess(abs(loss / (self.stress - stress) - 1.0), 1.0e-3)

        # The formula of the standard, where 0.8 is an approximation of the ageing coefficient
        ratio = EP / E * area / concrete_area
        formula = (0.8 * CalculateRelaxationLoss(self.stress, 1860.0, 2.5, 1.0e5) + EP / E * creep * initial) / (1.0 + ratio * (1.0 + 0.8 * creep))
        self.assertLess(abs(loss / formula - 1.0), 0.1)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
