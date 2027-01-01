import math
import os

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as kratos_utilities
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.modal_basis import ModalBasis
from KratosMultiphysics.StructuralMechanicsApplication.response_spectrum_process import ResponseSpectrumProcess
from KratosMultiphysics.StructuralMechanicsApplication.seismic import accelerogram_generator, modal_combination, response_spectrum_tools
from KratosMultiphysics.StructuralMechanicsApplication.seismic.response_spectrum_analysis import CalculateGuptaFrequencies, CreateSpectrum, ResponseSpectrumAnalysis
from test_modal_basis import _create_beam, _solve_eigenvalue_problem, beam_mass, length

eurocode = '{"type" : "EN1998-1", "ag" : 2.5, "S" : 1.15, "TB" : 0.2, "TC" : 0.6, "TD" : 2.0}'


def _constant(value):
    return '{{"type" : "table", "values" : [[0.1, {0}], [100.0, {0}]]}}'.format(value)


def _settings(directions=('"X"',), spectrum=eurocode, rule="CQC", direction_rule="quadratic", factor=0.3, **others):
    """The directions are names or texts with all the settings of the direction."""
    settings = KM.Parameters("""{"modal_combination" : {}, "directional_combination" : {}, "directions" : []}""")
    settings["modal_combination"].AddString("type", rule)
    for key, value in others.items():
        settings["modal_combination"].AddValue(key, KM.Parameters(value))
    settings["directional_combination"].AddString("type", direction_rule)
    settings["directional_combination"].AddDouble("factor", factor)
    for direction in directions:
        settings["directions"].Append(KM.Parameters(direction if direction.startswith("{") else '{{"direction" : {}, "spectrum" : {}}}'.format(direction, spectrum)))
    return settings


def _get(result, values, *label):
    return values[result.layout.index(label)]


class TestResponseSpectra(KratosUnittest.TestCase):
    def test_eurocode(self):
        spectrum = CreateSpectrum(KM.Parameters(eurocode))
        for period, value in ((0.2, 2.5), (0.4, 2.5), (0.6, 2.5), (1.2, 1.25), (2.0, 0.75), (4.0, 0.1875)):
            self.assertAlmostEqual(float(spectrum(1.0 / period, 0.05)), 2.5 * 1.15 * value, delta=1.0e-3)
        # Correction of the damping
        self.assertAlmostEqual(float(spectrum(2.0, 0.10)) / float(spectrum(2.0, 0.05)), math.sqrt(10.0 / 15.0), delta=1.0e-3)
        design = response_spectrum_tools.CreateEurocode8DesignSpectrum(2.5, 1.15, 0.2, 0.6, 2.0, 3.0)
        self.assertAlmostEqual(float(design(2.0)), 2.5 * 1.15 * 2.5 / 3.0, 10)
        self.assertAlmostEqual(float(design(0.1)), 0.2 * 2.5, 10)
        self.assertAlmostEqual(float(response_spectrum_tools.CreateEurocode8DesignSpectrum(2.5, 1.15, 0.2, 0.6, 2.0, 1.5, frequencies=[1000.0])(1000.0)), 2.5 * 1.15 * 2.0 / 3.0, delta=0.03)

        soil = CreateSpectrum(KM.Parameters('{"type" : "EN1998-1", "ag" : 2.5, "soil" : "C"}'))
        np.testing.assert_allclose(soil([0.3, 1.0, 20.0], 0.05), spectrum([0.3, 1.0, 20.0], 0.05))

    def test_gupta_frequencies(self):
        """The first one is the corner between the constant acceleration and the constant velocity."""
        first, second = CalculateGuptaFrequencies(CreateSpectrum(KM.Parameters('{"type" : "table", "values" : [[0.1, 0.5], [2.0, 10.0], [8.0, 10.0], [32.0, 4.0], [100.0, 4.0]]}')), 0.05)
        self.assertAlmostEqual(first, 2.0, delta=0.05)
        self.assertAlmostEqual(second, (2.0 + 2.0 * 32.0) / 3.0, delta=1.0)

    def test_asce7(self):
        spectrum = CreateSpectrum(KM.Parameters('{"type" : "ASCE7", "SDS" : 1.0, "SD1" : 0.6, "TL" : 8.0}'))
        for period, value in ((0.12, 1.0), (0.6, 1.0), (1.2, 0.5), (8.0, 0.075), (10.0, 0.048)):
            self.assertAlmostEqual(float(spectrum(1.0 / period, 0.05)), value, delta=1.0e-3)
        self.assertAlmostEqual(float(spectrum(1.0 / 0.06, 0.05)), 0.7, delta=2.0e-3)

    def test_tables(self):
        """The same spectrum with periods and displacements, and the interpolation between two values of damping."""
        f = np.array([0.5, 2.0, 10.0])
        a = np.array([1.0, 4.0, 2.0])
        table = response_spectrum_tools.CreateSpectrumFromTable(1.0 / f, a / (2.0 * math.pi * f)**2, abscissa="period", kind="displacement")
        np.testing.assert_allclose(table(f), a)
        self.assertAlmostEqual(float(table(1.0)), 2.0, 12)
        damped = response_spectrum_tools.DampedSpectrum([response_spectrum_tools.ResponseSpectrum(f, factor * a, damping) for factor, damping in ((1.0, 0.04), (4.0, 0.01))])
        np.testing.assert_allclose(damped(np.full(5, 2.0), [0.001, 0.01, 0.02, 0.04, 0.2]), [16.0, 16.0, 8.0, 4.0, 4.0])


class TestModalCombination(KratosUnittest.TestCase):
    def test_cqc_coefficients(self):
        for ratio, value in ((0.95, 0.7914), (0.9, 0.4730), (0.8, 0.1656), (0.5, 0.0185)):
            correlation = modal_combination.CalculateCQCCorrelation([1.0, ratio], 0.05)
            self.assertAlmostEqual(correlation[0, 1], value, delta=6.0e-5)
            self.assertAlmostEqual(correlation[0, 1], correlation[1, 0], 12)
        z, r = 0.05, 0.9
        self.assertAlmostEqual(modal_combination.CalculateCQCCorrelation([1.0, r], z)[0, 1], 8.0 * z**2 * (1.0 + r) * r**1.5 / ((1.0 - r**2)**2 + 4.0 * z**2 * r * (1.0 + r)**2), 12)
        # Different values of damping
        correlation = modal_combination.CalculateCQCCorrelation([1.0, 0.9, 3.0], [0.02, 0.05, 0.07])
        np.testing.assert_allclose(correlation, correlation.T)
        np.testing.assert_allclose(np.diag(correlation), 1.0)

    def test_rules(self):
        """With separated modes all the rules agree, except the sum of absolute values and the one of Gupta."""
        responses, w = np.array([[3.0, -1.0], [-4.0, 2.0], [12.0, 2.0]]), np.array([1.0, 10.0, 100.0])
        reference = np.sqrt(np.sum(responses**2, axis=0))
        for rule in ("SRSS", "CQC", "DSUM", "TEN_PERCENT", "GROUPING"):
            dynamic, rigid = modal_combination.CombineModes(responses, w, 0.01, rule, duration=50.0)
            np.testing.assert_allclose(dynamic, reference, rtol=0.03)
            np.testing.assert_allclose(rigid, 0.0)
        np.testing.assert_allclose(modal_combination.CombineModes(responses, w, 0.05, "ABS")[0], [19.0, 5.0])
        dynamic, rigid = modal_combination.CombineModes(responses, w, 1.0e-9, "GUPTA", rigid_factors=[0.0, 0.6, 1.0])
        np.testing.assert_allclose(dynamic, [math.hypot(3.0, 3.2), math.hypot(1.0, 1.6)])
        np.testing.assert_allclose(rigid, [-2.4 + 12.0, 1.2 + 2.0])
        # Two near modes: the groups start in the lowest frequency, so the third one is out of it
        responses, w = np.array([[1.0], [-2.0], [3.0]]), np.array([1.0, 1.08, 1.17])
        self.assertAlmostEqual(modal_combination.CombineModes(responses, w, 0.05, "GROUPING")[0][0]**2, 14.0 + 2.0 * 2.0, 12)
        self.assertAlmostEqual(modal_combination.CombineModes(responses, w, 0.05, "TEN_PERCENT")[0][0]**2, 14.0 + 2.0 * (2.0 + 6.0), 12)

    def test_rigid_factors(self):
        np.testing.assert_allclose(modal_combination.CalculateRigidFactors([1.0, 2.0, 4.0, 8.0, 20.0], 2.0, 8.0), [0.0, 0.0, 0.5, 1.0, 1.0])

    def test_directions(self):
        responses = np.array([[1.0], [2.0], [-4.0]])
        self.assertAlmostEqual(modal_combination.CombineDirections(responses)[0][0], math.sqrt(21.0), 12)
        combinations = modal_combination.CombineDirections(responses, "newmark", 0.3)
        self.assertEqual(combinations.shape, (24, 1))
        self.assertAlmostEqual(combinations.max(), 4.0 + 0.3 * 3.0, 12)
        self.assertAlmostEqual(combinations.min(), -4.9, 12)
        self.assertEqual(len(modal_combination.GetNewmarkFactors(1)), 2)


class TestResponseSpectrumAnalysis(KratosUnittest.TestCase):
    """Cantilever along X, fixed in the node 1. Y and Z are the bending directions."""

    @classmethod
    def setUpClass(cls):
        cls.model = KM.Model()
        cls.mp = _create_beam(cls.model, 10, inertia_ratio=1.7)
        _solve_eigenvalue_problem(cls.mp, 12)
        cls.basis = ModalBasis(cls.mp)

    def _create(self, *args, **kwargs):
        return ResponseSpectrumAnalysis(self.basis, _settings(*args, **kwargs))

    def test_displacement_and_reactions(self):
        """The sum of the modes of one direction by hand."""
        w = self.basis.angular_frequencies
        spectrum = CreateSpectrum(KM.Parameters(eurocode))
        accelerations = spectrum(w / (2.0 * math.pi), 0.05)
        gamma = self.basis.GetParticipationFactors("Y")
        index = self.basis.utility.GetDofIndex(11, KM.DISPLACEMENT_Y)
        modal = gamma * self.basis.modes[:, index] * accelerations / w**2
        analysis = self._create(['"Y"'], rule="SRSS", missing_mass_correction="false")
        result = analysis.Calculate("DISPLACEMENT")
        self.assertAlmostEqual(_get(result, result.values, 11, "DISPLACEMENT_Y") / math.sqrt(np.sum(modal**2)), 1.0, 10)
        self.assertLess(_get(result, result.values, 11, "DISPLACEMENT_Z"), 1.0e-9 * np.sum(abs(modal)))
        # The base shear of each mode is the effective mass multiplied by the acceleration
        reactions = analysis.Calculate("REACTION")
        shear = math.sqrt(np.sum((self.basis.GetEffectiveMasses("Y") * accelerations)**2))
        self.assertAlmostEqual(_get(reactions, reactions.values, 1, "REACTION_Y") / shear, 1.0, 6)
        # CQC by hand
        correlation = modal_combination.CalculateCQCCorrelation(w, 0.05)
        result = self._create(['"Y"'], missing_mass_correction="false").Calculate("DISPLACEMENT")
        self.assertAlmostEqual(_get(result, result.values, 11, "DISPLACEMENT_Y") / math.sqrt(modal @ correlation @ modal), 1.0, 10)

    def test_element_results(self):
        """The moment in the support is the one of the reactions, and the one of the combined displacements is wrong."""
        analysis = self._create(['"Y"'], rule="SRSS")
        moments = analysis.Calculate("MOMENT")
        reactions = analysis.Calculate("REACTION_MOMENT")
        values, layout = analysis.CalculateResponses("MOMENT")
        element_length = length / 10
        positions = np.array(sorted({point for element, point, _ in layout}))
        self.assertEqual(len(positions), 3)
        # The moments of the first element are linear, at 1/4, 1/2 and 3/4
        modal = np.array([values[:, layout.index((1, int(p), 2))] for p in positions])
        support = abs(modal[0] - (modal[2] - modal[0]) / 2.0)
        reaction_values, reaction_layout = analysis.CalculateResponses("REACTION_MOMENT")
        np.testing.assert_allclose(support[:5], abs(reaction_values[:5, reaction_layout.index((1, "REACTION_MOMENT_Z"))]), rtol=0.03, atol=1.0e-3 * support.max())
        self.assertGreater(_get(reactions, reactions.values, 1, "REACTION_MOMENT_Z"), _get(moments, moments.values, 1, 0, 2))
        # Wrong way
        displacements, rotations = analysis.Calculate("DISPLACEMENT"), analysis.Calculate("ROTATION")
        combined = np.zeros(self.basis.utility.GetNumberOfDofs())
        for result in (displacements, rotations):
            for (node, name), value in zip(result.layout, result.values):
                combined[self.basis.utility.GetDofIndex(node, KM.KratosGlobals.GetVariable(name))] = value
        self.basis.utility.SetSolution(KM.Vector(combined))
        wrong = np.array(SMA.ElementResultsUtilities.GetResults(self.mp, KM.MOMENT))
        self.basis.utility.SetSolution(KM.Vector(len(combined), 0.0))
        ratios = [abs(wrong[i]) / moments.values[i] for i, label in enumerate(moments.layout) if label[2] == 2]
        self.assertGreater(max(ratios), 1.5)

    def test_missing_mass(self):
        """Without the modes of high frequency, the inertia is the one of a rigid body. In a very stiff structure, the base shear is the total mass multiplied by the acceleration of the ground."""
        for number_of_modes, tolerance in ((1, 1.0e-6), (12, 1.0e-6)):
            analysis = self._create(['"Y"'], _constant(3.0), rule="GUPTA", gupta_frequencies="[1.0e-5, 1.0e-4]", cut_off_frequency=str(self.basis.frequencies[number_of_modes - 1] * 1.001))
            result = analysis.Calculate("REACTION")
            self.assertAlmostEqual(_get(result, result.values, 1, "REACTION_Y"), 3.0 * beam_mass, delta=tolerance * 3.0 * beam_mass)
            static = 3.0 * self.basis.GetStaticMode("Y")[self.basis.utility.GetDofIndex(11, KM.DISPLACEMENT_Y)]
            displacement = analysis.Calculate("DISPLACEMENT")
            self.assertAlmostEqual(_get(displacement, displacement.values, 11, "DISPLACEMENT_Y") / static, 1.0, 6)
            acceleration = analysis.Calculate("ACCELERATION")
            for node in range(1, 12):
                self.assertAlmostEqual(_get(acceleration, acceleration.values, node, "ACCELERATION_Y"), 3.0, 6)
        without = self._create(['"Y"'], _constant(3.0), rule="SRSS", missing_mass_correction="false", cut_off_frequency=str(self.basis.frequencies[0] * 1.001)).Calculate("REACTION")
        self.assertLess(without.values.max(), 0.65 * 3.0 * beam_mass)

    def test_directions(self):
        """Y and Z have different stiffness, so each direction only moves in its plane."""
        alone = {name : self._create(['"{}"'.format(name)]).Calculate("REACTION") for name in "YZ"}
        both = self._create(['"Y"', '"Z"'], direction_rule="newmark", factor=0.4).Calculate("REACTION")
        quadratic = self._create(["[0.0, 1.0, 0.0]", "[0.0, 0.0, 1.0]"]).Calculate("REACTION")
        for name in "YZ":
            label = (1, "REACTION_" + name)
            self.assertAlmostEqual(_get(both, both.values, *label) / _get(alone[name], alone[name].values, *label), 1.0, 8)
            self.assertAlmostEqual(_get(quadratic, quadratic.values, *label) / _get(alone[name], alone[name].values, *label), 1.0, 8)
        # A direction at 45 degrees twice
        oblique = '{{"direction" : [0.0, 1.0, 1.0], "spectrum" : {}}}'.format(eurocode)
        twice = self._create([oblique, oblique], direction_rule="newmark", factor=0.3).Calculate("REACTION")
        self.assertAlmostEqual(_get(twice, twice.values, 1, "REACTION_Y") / _get(alone["Y"], alone["Y"].values, 1, "REACTION_Y"), 1.3, 8)

    def test_signed_results(self):
        """The reactions of a direction keep the signs of a mode, so the moment and the shear of each combination are compatible."""
        direction = '{{"direction" : "{}", "spectrum" : {}, "sign_mode" : -1}}'
        analysis = self._create([direction.format("Y", eurocode), direction.format("Z", eurocode)], direction_rule="newmark")
        forces, moments = analysis.Calculate("REACTION"), analysis.Calculate("REACTION_MOMENT")
        y, z = forces.layout.index((1, "REACTION_Y")), forces.layout.index((1, "REACTION_Z"))
        my, mz = moments.layout.index((1, "REACTION_MOMENT_Y")), moments.layout.index((1, "REACTION_MOMENT_Z"))
        # The support of a cantilever along X with forces in its end: M = x x F, so M_z has the sign of F_y and M_y the opposite one to F_z
        np.testing.assert_array_equal(np.sign(moments.combinations[:, mz]), np.sign(forces.combinations[:, y]))
        np.testing.assert_array_equal(np.sign(moments.combinations[:, my]), -np.sign(forces.combinations[:, z]))
        with self.assertRaisesRegex(Exception, "no sign"):
            self._create([direction.format("Y", eurocode)])

    def test_results_that_are_not_linear(self):
        with self.assertRaisesRegex(Exception, "has no dof|does not|do not give"):
            self._create(['"Y"']).Calculate("VON_MISES_STRESS")

    def test_section_forces(self):
        """The forces in a section next to the support are the reactions."""
        side = self.mp.CreateSubModelPart("Side")
        side.AddElements(list(range(2, 11)))
        nodes = self.mp.CreateSubModelPart("Section")
        nodes.AddNodes([2])
        section = SMA.SectionForcesUtility(side, nodes, KM.Parameters('{"normal" : [1.0, 0.0, 0.0], "second_axis" : [0.0, 1.0, 0.0]}'))
        analysis = self._create(['"Y"'])
        result = analysis.CalculateSectionForces(section)
        forces = analysis.Calculate("REACTION")
        self.assertGreater(_get(forces, forces.values, 1, "REACTION_Y"), result.values[1])
        self.assertAlmostEqual(result.values[1] / _get(forces, forces.values, 1, "REACTION_Y"), 1.0, delta=0.05)
        for name in ("Side", "Section"): self.mp.RemoveSubModelPart(name)

    def test_transient_analysis(self):
        """The mean of the largest responses with accelerograms of the same spectrum."""
        target = response_spectrum_tools.CreateEurocode8Spectrum(2.5, 1.15, 0.2, 0.6, 2.0, frequencies=response_spectrum_tools.GetFrequencies(0.4, 35.0))
        gamma, f = self.basis.GetParticipationFactors("Y"), self.basis.frequencies
        fixed = np.array(self.basis.utility.GetFixedDofs()) > 0.5
        names = self.basis.utility.GetDofVariableNames()
        displacement = self.basis.modes[:, self.basis.utility.GetDofIndex(11, KM.DISPLACEMENT_Y)]
        peaks = []
        for seed in range(10):
            record = accelerogram_generator.GenerateFromSpectrum(target, 20.0, 0.005, seed=seed)
            u, _ = response_spectrum_tools.CalculateOscillatorResponse(record.time_step, record.acceleration[:, None], f, 0.05)
            peaks.append([np.abs(u @ (gamma * displacement)).max(), np.abs((u * (2.0 * math.pi * f)**2) @ self.basis.GetEffectiveMasses("Y")).max()])
        analysis = self._create(['"Y"'], missing_mass_correction="false")
        result, reactions = analysis.Calculate("DISPLACEMENT"), analysis.Calculate("REACTION")
        mean = np.mean(peaks, axis=0)
        self.assertAlmostEqual(_get(result, result.values, 11, "DISPLACEMENT_Y") / mean[0], 1.0, delta=0.1)
        self.assertAlmostEqual(_get(reactions, reactions.values, 1, "REACTION_Y") / mean[1], 1.0, delta=0.15)

    def test_process(self):
        parameters = KM.Parameters('{"results" : ["DISPLACEMENT", "FORCE"], "output_folder" : "response_spectrum_test", "analysis_settings" : {}}')
        parameters.AddString("model_part_name", self.mp.Name)
        parameters["analysis_settings"] = _settings(['"Y"'])
        process = ResponseSpectrumProcess(self.model, parameters)
        process.ExecuteFinalizeSolutionStep()
        result = process.results["DISPLACEMENT"]
        value = _get(result, result.values, 11, "DISPLACEMENT_Y")
        self.assertAlmostEqual(self.mp.GetNode(11).GetValue(KM.DISPLACEMENT_Y), value, 12)
        with open(os.path.join("response_spectrum_test", "DISPLACEMENT.dat")) as file:
            table = [line.split() for line in file if line.startswith("11 DISPLACEMENT_Y")]
        self.assertAlmostEqual(float(table[0][2]) / value, 1.0, 8)
        self.assertTrue(os.path.isfile(os.path.join("response_spectrum_test", "FORCE.dat")))
        kratos_utilities.DeleteDirectoryIfExisting("response_spectrum_test")


class TestSeveralSupports(KratosUnittest.TestCase):
    def setUp(self):
        self.model = KM.Model()
        self.mp = _create_beam(self.model, 10, fixed_nodes=(1, 11))
        _solve_eigenvalue_problem(self.mp, 15)
        self.basis = ModalBasis(self.mp)
        for name, node in (("Left", 1), ("Right", 11)):
            self.mp.CreateSubModelPart(name).AddNodes([node])

    def _direction(self, left, right, correlated, anchors=(0.0, 0.0)):
        supports = ", ".join('{{"model_part_name" : "{}.{}", "spectrum" : {}, "anchor_displacement" : {}}}'.format(self.mp.Name, name, spectrum, anchor) for name, spectrum, anchor in (("Left", left, anchors[0]), ("Right", right, anchors[1])))
        return '{{"direction" : "Y", "supports" : [{}], "correlated_supports" : {}}}'.format(supports, str(correlated).lower())

    def _calculate(self, direction, name="DISPLACEMENT", **others):
        return ResponseSpectrumAnalysis(self.basis, _settings([direction], **others), self.model).Calculate(name)

    def test_equal_motion(self):
        """The same motion in all the supports is the one of a single support."""
        for name in ("DISPLACEMENT", "REACTION", "MOMENT"):
            single = self._calculate('"Y"', name, missing_mass_correction="false")
            several = self._calculate(self._direction(eurocode, eurocode, True), name, missing_mass_correction="false")
            np.testing.assert_allclose(several.values, single.values, rtol=1.0e-6, atol=1.0e-7 * single.values.max())
            # With the missing mass its combination with the modes is not the same, but the difference is small
            single, several = self._calculate('"Y"', name), self._calculate(self._direction(eurocode, eurocode, True), name)
            np.testing.assert_allclose(several.values, single.values, rtol=0.1, atol=0.01 * single.values.max())

    def test_independent_motions(self):
        """Each support moves half of the symmetric modes."""
        independent = self._calculate(self._direction(eurocode, eurocode, False), missing_mass_correction="false", rule="SRSS")
        correlated = self._calculate(self._direction(eurocode, eurocode, True), missing_mass_correction="false", rule="SRSS")
        label = (6, "DISPLACEMENT_Y")
        ratio = _get(independent, independent.values, *label) / _get(correlated, correlated.values, *label)
        self.assertAlmostEqual(ratio, math.sqrt(0.5), delta=0.01)

    def test_anchor_motion(self):
        """Motion of one support: in a beam with fixed ends, M = 6 E I d / L^2 and the middle moves d / 2."""
        direction = self._direction(eurocode, eurocode, False, (0.0, 0.01))
        result = self._calculate(direction)
        self.assertAlmostEqual(_get(result, result.anchor, 6, "DISPLACEMENT_Y"), 0.005, 8)
        moments = self._calculate(direction, "REACTION_MOMENT")
        self.assertAlmostEqual(_get(moments, moments.anchor, 1, "REACTION_MOMENT_Z") / (6.0 * 210.0e9 * 2.0e-5 * 0.01 / length**2), 1.0, 6)
        np.testing.assert_allclose(moments.values, np.hypot(moments.inertial, moments.anchor))


class TestShellDesign(KratosUnittest.TestCase):
    """Cantilever wall of reinforced concrete."""

    def setUp(self):
        self.model = KM.Model()
        mp = self.mp = self.model.CreateModelPart("Wall")
        for variable in (KM.DISPLACEMENT, KM.REACTION, KM.ROTATION, KM.REACTION_MOMENT, KM.VOLUME_ACCELERATION):
            mp.AddNodalSolutionStepVariable(variable)
        mp.ProcessInfo[KM.DOMAIN_SIZE] = 3
        nx, nz = 2, 4
        for k in range(nz + 1):
            for i in range(nx + 1):
                mp.CreateNewNode(k * (nx + 1) + i + 1, 3.0 * i / nx, 0.0, 6.0 * k / nz)
        for axis in "XYZ":
            for variable, reaction in (("DISPLACEMENT_", "REACTION_"), ("ROTATION_", "REACTION_MOMENT_")):
                KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable(variable + axis), KM.KratosGlobals.GetVariable(reaction + axis), mp)
        properties = mp.CreateNewProperties(1)
        for variable, value in ((KM.YOUNG_MODULUS, 3.0e10), (KM.POISSON_RATIO, 0.2), (KM.DENSITY, 2500.0), (KM.THICKNESS, 0.25), (KM.CONSTITUTIVE_LAW, SMA.LinearElasticPlaneStress2DLaw())):
            properties.SetValue(variable, value)
        for k in range(nz):
            for i in range(nx):
                a = k * (nx + 1) + i + 1
                mp.CreateNewElement("ShellThinElementCorotational3D4N", k * nx + i + 1, [a, a + 1, a + nx + 2, a + nx + 1], properties).Initialize(mp.ProcessInfo)
        for node in mp.Nodes:
            if node.Z == 0.0:
                for name in ("DISPLACEMENT_", "ROTATION_"):
                    for axis in "XYZ": node.Fix(KM.KratosGlobals.GetVariable(name + axis))
        _solve_eigenvalue_problem(mp, 20)
        self.basis = ModalBasis(mp)

    def test_design(self):
        """The simultaneous values are inside of the largest ones, and the steel is smaller than with all the largest ones together."""
        analysis = ResponseSpectrumAnalysis(self.basis, _settings(['"X"', '"Y"'], eurocode))
        with self.assertRaisesRegex(Exception, "not a linear result"):
            analysis.Calculate("VON_MISES_STRESS")
        design = lambda: SMA.ReinforcementDesignUtility(self.mp, KM.Parameters("""{"reference_axis" : [0.0, 0.0, 1.0], "second_reference_axis" : [1.0, 0.0, 0.0], "method" : "facets",
            "section" : {"concrete_strength" : 30.0e6, "steel_yield_stress" : 500.0e6, "top_cover" : 0.04, "bottom_cover" : 0.04}, "shear" : {"steel_strength" : 435.0e6}}"""))
        utility = design()
        forces = analysis.AddToReinforcementDesign(utility)
        utility.WriteResults()
        areas = np.array([[element.GetValue(variable) for variable in (SMA.STEEL_AREA_X_TOP, SMA.STEEL_AREA_Y_TOP, SMA.STEEL_AREA_X_BOTTOM, SMA.STEEL_AREA_Y_BOTTOM)] for element in self.mp.Elements])
        self.assertTrue(all(element.GetValue(SMA.REINFORCEMENT_STATUS) == 0 for element in self.mp.Elements))
        # Both faces are the same, and the base has the most steel
        np.testing.assert_allclose(areas[:, :2], areas[:, 2:], rtol=1.0e-6, atol=1.0e-9)
        self.assertEqual(int(np.argmax(areas[:, 0])) // 2, 0)

        largest = analysis.Combine(forces.reshape(len(forces), -1)).values.reshape(forces.shape[1:])
        sets = analysis.CalculateSimultaneousValues(forces)
        self.assertTrue((np.abs(sets) <= largest * (1.0 + 1.0e-9) + 1.0e-6).all())
        np.testing.assert_allclose(np.abs(sets).max(axis=0), largest, rtol=1.0e-6, atol=1.0e-6 * largest.max())
        utility = design()
        for signs in np.ndindex(*(2,) * 6):
            factors = np.array([1.0 - 2.0 * sign for sign in signs] + [1.0, 1.0])
            utility.AddForces(KM.Matrix(largest * factors))
        utility.WriteResults()
        bounds = np.array([[element.GetValue(variable) for variable in (SMA.STEEL_AREA_X_TOP, SMA.STEEL_AREA_Y_TOP)] for element in self.mp.Elements])
        self.assertTrue((areas.sum(axis=1) <= 2.0 * bounds.sum(axis=1) * 1.0001).all())
        self.assertLess(areas.sum(), 1.9 * bounds.sum())

    def test_process_with_permanent_loads(self):
        """A compression of the weight reduces the vertical steel, and a tension of the same size increases it."""
        areas = []
        for gravity in (-9.81, 0.0, 9.81):
            parameters = KM.Parameters("""{"model_part_name" : "Wall", "results" : ["REACTION"], "reinforcement_design_settings" : {
                "reference_axis" : [0.0, 0.0, 1.0], "second_reference_axis" : [1.0, 0.0, 0.0],
                "section" : {"concrete_strength" : 30.0e6, "steel_yield_stress" : 500.0e6, "top_cover" : 0.04, "bottom_cover" : 0.04}, "shear" : {"steel_strength" : 435.0e6}}}""")
            parameters.AddVector("permanent_acceleration", KM.Vector([0.0, 0.0, gravity]))
            parameters.AddValue("analysis_settings", _settings(['"X"', '"Y"']))
            ResponseSpectrumProcess(self.model, parameters).ExecuteFinalizeSolutionStep()
            areas.append(self.mp.GetElement(1).GetValue(SMA.STEEL_AREA_X_TOP))
        self.assertLess(areas[0], areas[1])
        self.assertLess(areas[1], areas[2])
        # The mean compression in the first row, half of the weight of its elements less than the one of the base
        force = 2500.0 * 9.81 * 0.25 * (6.0 - 0.75)
        self.assertAlmostEqual((areas[2] - areas[0]) / (2.0 * 0.5 * force / 435.0e6), 1.0, delta=0.35)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
