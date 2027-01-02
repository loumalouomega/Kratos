import json
import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.modal_basis import ModalBasis
from KratosMultiphysics.StructuralMechanicsApplication.viscoelastic_damping import AssignModulus, FractionalZener, MasterCurve, PronySeries, ViscoelasticStructure, _solve_nonnegative_least_squares

from test_modal_basis import _create_beam, _solve_eigenvalue_problem


def _create_chain(moduli, masses, split_node=None):
    """Trusses of unit area and length along X, with masses in their ends and a load in the last one. Each truss has its own properties. If split_node is given, the next truss begins in other node, joined with a constraint"""
    model = KM.Model()
    model_part = model.CreateModelPart("chain")
    for variable in (KM.DISPLACEMENT, KM.REACTION, KM.VOLUME_ACCELERATION, SMA.POINT_LOAD, SMA.DISPLACEMENT_IMAGINARY, SMA.ROTATION_IMAGINARY): model_part.AddNodalSolutionStepVariable(variable)
    model_part.ProcessInfo[KM.DOMAIN_SIZE] = 3
    number = len(moduli)
    for i in range(number + 1): model_part.CreateNewNode(i + 1, float(i), 0.0, 0.0)
    if split_node is not None: model_part.CreateNewNode(number + 2, float(split_node - 1), 0.0, 0.0)
    for name in "XYZ": KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + name), KM.KratosGlobals.GetVariable("REACTION_" + name), model_part)
    for node in model_part.Nodes:
        node.Fix(KM.DISPLACEMENT_Y)
        node.Fix(KM.DISPLACEMENT_Z)
    model_part.GetNode(1).Fix(KM.DISPLACEMENT_X)
    for i, modulus in enumerate(moduli):
        properties = model_part.CreateNewProperties(i + 1)
        for variable, value in ((KM.YOUNG_MODULUS, modulus), (SMA.CROSS_AREA, 1.0), (KM.DENSITY, 0.0), (SMA.TRUSS_PRESTRESS_PK2, 0.0), (KM.CONSTITUTIVE_LAW, SMA.TrussConstitutiveLaw())): properties.SetValue(variable, value)
        model_part.CreateNewElement("LinearTrussElement3D2N", i + 1, [i + 1 if i + 1 != split_node else number + 2, i + 2], properties)
    others = model_part.CreateNewProperties(number + 1)
    for i, mass in enumerate(masses): model_part.CreateNewElement("NodalConcentratedElement3D1N", number + i + 1, [i + 2], others).SetValue(KM.NODAL_MASS, mass)
    if split_node is not None: model_part.CreateNewMasterSlaveConstraint("LinearMasterSlaveConstraint", 1, model_part.GetNode(split_node), KM.DISPLACEMENT_X, model_part.GetNode(number + 2), KM.DISPLACEMENT_X, 1.0, 0.0)
    loads = model_part.CreateSubModelPart("loads")
    loads.AddNode(model_part.GetNode(number + 1), 0)
    loads.AddCondition(model_part.CreateNewCondition("PointLoadCondition3D1N", 1, [number + 1], others), 0)
    model_part.GetNode(number + 1).SetSolutionStepValue(SMA.POINT_LOAD, 0, [1.0, 0.0, 0.0])
    for element in model_part.Elements: element.Initialize(model_part.ProcessInfo)
    return model, model_part


def _solve_with_strategy(model_part, frequencies, reassemble, damping=False):
    """Complex displacements of the nodes with the direct harmonic strategy"""
    settings = KM.Parameters("""{"real_load_sub_model_part_list" : ["loads"]}""")
    settings.AddBool("reassemble_matrices", reassemble)
    settings.AddBool("assemble_damping_matrix", damping)
    strategy = SMA.DirectHarmonicAnalysisStrategy(model_part, SMA.EigensolverDynamicScheme(), KM.ResidualBasedBlockBuilderAndSolver(KM.LinearSolver()),
        KM.ComplexLinearSolverFactory().Create(KM.Parameters("""{"solver_type" : "skyline_lu_complex"}""")), settings)
    result = []
    for frequency in frequencies:
        model_part.CloneTimeStep(2.0 * math.pi * frequency)
        strategy.Solve()
        result.append([node.GetSolutionStepValue(KM.DISPLACEMENT_X) + 1.0j * node.GetSolutionStepValue(SMA.DISPLACEMENT_IMAGINARY)[0] for node in model_part.Nodes])
    return np.array(result)


def _create_force(structure, node_id, variable=KM.DISPLACEMENT_X, value=1.0):
    force = np.zeros(structure.utility.GetNumberOfDofs())
    force[structure.utility.GetDofIndex(node_id, variable)] = value
    return force


@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestViscoelasticDamping(KratosUnittest.TestCase):
    def test_hysteretic_damping(self):
        """One mass in its resonance: amplitude F / (eta k), with a phase of -90 degrees"""
        stiffness, mass, loss_factor = 800.0, 2.0, 0.07
        _, model_part = _create_chain([stiffness], [mass])
        model_part.GetProperties(1)[SMA.LOSS_FACTOR] = loss_factor
        frequency = 20.0 / (2.0 * math.pi)
        frequencies = [0.0, 0.5 * frequency, frequency, 1.4 * frequency]
        structure = ViscoelasticStructure(model_part)
        self.assertEqual(structure.number_of_parts, 1)
        exact = np.array([1.0 / (stiffness * (1.0 + 1.0j * loss_factor) - (2.0 * math.pi * f)**2 * mass) for f in frequencies])
        response = structure.CalculateHarmonicResponse(frequencies, _create_force(structure, 2))[:, structure.utility.GetDofIndex(2, KM.DISPLACEMENT_X)]
        np.testing.assert_allclose(response, exact, rtol=1.0e-12)
        self.assertAlmostEqual(abs(response[2]) * loss_factor * stiffness, 1.0, 10)
        self.assertAlmostEqual(math.degrees(np.angle(response[2])), -90.0, 8)
        for reassemble in (True, False): np.testing.assert_allclose(_solve_with_strategy(model_part, frequencies, reassemble)[:, 1], exact, rtol=1.0e-12)

        modes = structure.CalculateModes(1)
        self.assertAlmostEqual(modes.frequencies[0], frequency, 10)
        self.assertAlmostEqual(modes.loss_factors[0], loss_factor, 10)
        self.assertAlmostEqual(modes.damping_ratios[0], 0.5 * loss_factor, 10)

    def test_frequency_dependent_modulus(self):
        """Mass with a Zener material against its closed form, with the tables and the strategy"""
        long_term, branch, time, mass = 500.0, 700.0, 0.04, 1.5
        model = PronySeries(long_term, [branch], [time])
        frequencies = np.linspace(0.0, 10.0, 401)
        _, model_part = _create_chain([long_term], [mass])
        AssignModulus(model_part.GetProperties(1), model, frequencies)
        selected = [0.0, 1.0, 3.0, 5.0, 8.0]
        exact = []
        for f in selected:
            w = 2.0 * math.pi * f
            storage, loss = long_term + branch * (w * time)**2 / (1.0 + (w * time)**2), branch * w * time / (1.0 + (w * time)**2)
            exact.append(1.0 / (storage + 1.0j * loss - w**2 * mass))
        structure = ViscoelasticStructure(model_part)
        np.testing.assert_allclose(structure.CalculateHarmonicResponse(selected, _create_force(structure, 2))[:, structure.utility.GetDofIndex(2, KM.DISPLACEMENT_X)], exact, rtol=1.0e-10)
        np.testing.assert_allclose(_solve_with_strategy(model_part, selected, False)[:, 1], exact, rtol=1.0e-10)
        # The value of the end of the table, out of it
        factor = structure.GetFactors(20.0)[0]
        self.assertAlmostEqual(factor, model.CalculateModulus(10.0) / long_term, 10)
        # Other reference modulus
        model_part.GetProperties(1)[KM.YOUNG_MODULUS] = 1234.0
        for element in model_part.Elements: element.Initialize(model_part.ProcessInfo)
        np.testing.assert_allclose(_solve_with_strategy(model_part, selected, True)[:, 1], exact, rtol=1.0e-10)

        # w^2 m = E'(w), the definition of the frequency of these modes
        modes = ViscoelasticStructure(model_part).CalculateModes(1)
        w = 2.0 * math.pi * modes.frequencies[0]
        self.assertAlmostEqual(w**2 * mass / (long_term + branch * (w * time)**2 / (1.0 + (w * time)**2)), 1.0, 4)
        self.assertAlmostEqual(modes.eigenvalues[0] * mass / model.CalculateModulus(modes.frequencies[0]), 1.0, 4)

    def test_constraints(self):
        """A node with two halves joined by a constraint gives the same results, in the slaves too"""
        moduli, masses, frequencies = [3.0, 2.0, 4.0], [1.0, 0.5, 0.7], np.array([0.0, 0.5, 1.0, 2.0]) / (2.0 * math.pi)
        results = []
        for split_node in (None, 2):
            _, model_part = _create_chain(moduli, masses, split_node)
            model_part.GetProperties(1)[SMA.LOSS_FACTOR] = 0.3
            model_part.GetProperties(3)[SMA.LOSS_FACTOR] = 0.1
            structure = ViscoelasticStructure(model_part)
            force = _create_force(structure, 4)
            complete = structure.CalculateHarmonicResponse(frequencies, force)[:, [structure.utility.GetDofIndex(node.Id, KM.DISPLACEMENT_X) for node in model_part.Nodes]]
            for reassemble in (True, False): np.testing.assert_allclose(_solve_with_strategy(model_part, frequencies, reassemble), complete, atol=1.0e-12)
            results.append(complete)
        np.testing.assert_allclose(results[1][:, :4], results[0], atol=1.0e-12)
        np.testing.assert_allclose(results[1][:, 4], results[0][:, 1], atol=1.0e-12)
        # Dense solution
        k = lambda w: np.array([[3.0 * (1.0 + 0.3j) + 2.0, -2.0, 0.0], [-2.0, 2.0 + 4.0 * (1.0 + 0.1j), -4.0 * (1.0 + 0.1j)], [0.0, -4.0 * (1.0 + 0.1j), 4.0 * (1.0 + 0.1j)]]) - w**2 * np.diag(masses)
        for f, row in zip(frequencies, results[0]): np.testing.assert_allclose(k(2.0 * math.pi * f) @ row[1:], [0.0, 0.0, 1.0], atol=1.0e-12)

    def test_modal_damping(self):
        """Modal strain energy: exact when all the structure has the same loss factor, and some percent of error with small different factors"""
        model_part = _create_beam(KM.Model(), inertia_ratio=1.7)
        other = model_part.CreateNewProperties(2)
        for variable in (KM.YOUNG_MODULUS, KM.POISSON_RATIO, KM.DENSITY, SMA.CROSS_AREA, SMA.TORSIONAL_INERTIA, SMA.I22, SMA.I33): other[variable] = model_part.GetProperties(1)[variable]
        other.SetValue(KM.CONSTITUTIVE_LAW, SMA.LinearElastic3DLaw())
        for element in model_part.Elements:
            if element.Id > 12: element.Properties = other
        _solve_eigenvalue_problem(model_part, 6)
        basis = ModalBasis(model_part)
        model_part.GetProperties(1)[SMA.LOSS_FACTOR], other[SMA.LOSS_FACTOR] = 0.04, 0.04
        structure = ViscoelasticStructure(model_part, use_viscous_damping=False)
        np.testing.assert_allclose(structure.CalculateModalDamping(basis), 0.02, rtol=1.0e-9)
        other[SMA.LOSS_FACTOR] = 0.2
        estimated, modes = structure.CalculateModalDamping(basis), structure.CalculateModes(6)
        np.testing.assert_allclose(modes.frequencies, basis.frequencies, rtol=5.0e-3)
        np.testing.assert_allclose(estimated, modes.damping_ratios, rtol=0.03)
        self.assertGreater(estimated.max(), 1.2 * estimated.min())
        np.testing.assert_allclose(structure.CalculateModalDamping(basis, maximum=0.03), np.minimum(estimated, 0.03))

        # A spring of the soil as other part
        size = structure.utility.GetNumberOfDofs()
        spring = KM.CompressedMatrix(size, size)
        position = structure.utility.GetDofIndex(21, KM.DISPLACEMENT_Y)
        spring[position, position] = 1.0e3
        spring.Compress()
        expected = estimated + 0.5 * 0.5 * 1.0e3 * basis.modes[:, position]**2 / (basis.eigenvalues * basis.generalised_masses)
        np.testing.assert_allclose(structure.CalculateModalDamping(basis, other_loss_factors=[(spring, 0.5)]), expected, rtol=1.0e-8)

    def test_sandwich_beam(self):
        """Cantilever with a viscoelastic core. Reference: E.M. Daya, M. Potier-Ferry, A numerical method for nonlinear eigenvalue problems application to vibrations of viscoelastic structures, Computers & Structures 79, 2001, for a loss factor 0.1 in the core"""
        length, face, core, number = 177.8e-3, 1.524e-3, 0.127e-3, 30
        levels = [0.0, 0.5 * face, face, face + 0.5 * core, face + core, 1.5 * face + core, 2.0 * face + core]
        model = KM.Model()
        model_part = model.CreateModelPart("sandwich")
        for variable in (KM.DISPLACEMENT, KM.REACTION, KM.VOLUME_ACCELERATION): model_part.AddNodalSolutionStepVariable(variable)
        model_part.ProcessInfo[KM.DOMAIN_SIZE] = 2
        columns = 2 * number + 1
        get_id = lambda i, j: j * columns + i + 1
        for j, y in enumerate(levels):
            for i in range(columns): model_part.CreateNewNode(get_id(i, j), 0.5 * length * i / number, y, 0.0)
        for name in "XYZ": KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + name), KM.KratosGlobals.GetVariable("REACTION_" + name), model_part)
        KM.VariableUtils().ApplyFixity(KM.DISPLACEMENT_Z, True, model_part.Nodes)
        for i, (modulus, density) in enumerate(((6.9e10, 2766.0), (1.794e6, 968.1))):
            properties = model_part.CreateNewProperties(i + 1)
            for variable, value in ((KM.YOUNG_MODULUS, modulus), (KM.POISSON_RATIO, 0.3), (KM.DENSITY, density), (KM.THICKNESS, 12.7e-3), (KM.CONSTITUTIVE_LAW, SMA.LinearElasticPlaneStress2DLaw())): properties.SetValue(variable, value)
        for layer in range(3):
            for e in range(number):
                i, j = 2 * e, 2 * layer
                ids = [get_id(i, j), get_id(i + 2, j), get_id(i + 2, j + 2), get_id(i, j + 2), get_id(i + 1, j), get_id(i + 2, j + 1), get_id(i + 1, j + 2), get_id(i, j + 1), get_id(i + 1, j + 1)]
                model_part.CreateNewElement("SmallDisplacementElement2D9N", layer * number + e + 1, ids, model_part.GetProperties(2 if layer == 1 else 1)).Initialize(model_part.ProcessInfo)
        for j in range(len(levels)):
            for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y): model_part.GetNode(get_id(0, j)).Fix(variable)
        core_loss = 0.1
        model_part.GetProperties(2)[SMA.LOSS_FACTOR] = core_loss
        structure = ViscoelasticStructure(model_part)
        modes = structure.CalculateModes(4)
        np.testing.assert_allclose(modes.frequencies, [64.1, 296.4, 743.7, 1393.9], rtol=5.0e-3)
        np.testing.assert_allclose(modes.loss_factors / core_loss, [0.281, 0.242, 0.154, 0.089], rtol=0.02)
        self.assertLess(modes.residuals.max(), 1.0e-6)

        # A few modes and the static response against the complete solution
        model_part.GetProperties(2)[SMA.LOSS_FACTOR] = 1.0
        modes = structure.CalculateModes(4)
        force = _create_force(structure, get_id(columns - 1, 0), KM.DISPLACEMENT_Y)
        frequencies = np.linspace(5.0, 800.0, 21)
        exact = structure.CalculateHarmonicResponse(frequencies, force)
        errors = []
        for basis in (structure.CreateBasis(modes), structure.CreateBasis(modes, force)):
            self.assertLess(len(basis), 11)
            errors.append(np.max(np.linalg.norm(structure.CalculateHarmonicResponse(frequencies, force, basis) - exact, axis=1) / np.linalg.norm(exact, axis=1)))
        self.assertLess(errors[1], 0.02)
        self.assertLess(errors[1], 0.5 * errors[0])

    def test_iterated_modes(self):
        """Modulus that changes with the frequency: each mode against a dense solution with its own frequency"""
        model = FractionalZener(300.0, 3000.0, 0.02, 0.6)
        _, model_part = _create_chain([900.0, 300.0, 700.0, 300.0], [2.0, 1.0, 3.0, 1.5])
        for i in (2, 4): AssignModulus(model_part.GetProperties(i), model, np.linspace(0.0, 20.0, 2001))
        structure = ViscoelasticStructure(model_part)
        for use_complex in (True, False):
            modes = structure.CalculateModes(4, use_complex_modes=use_complex, energy_factor=None if use_complex else 0.0)
            self.assertTrue((np.diff(modes.frequencies) > 0.0).all())
            for i in range(4):
                e = model.CalculateModulus(modes.frequencies[i])
                k = [900.0, e, 700.0, e]
                matrix = np.diag([k[0] + k[1], k[1] + k[2], k[2] + k[3], k[3]]).astype(complex)
                for j in range(3): matrix[j, j + 1] = matrix[j + 1, j] = -k[j + 1]
                if not use_complex: matrix = matrix.real
                exact = sorted(np.linalg.eigvals(np.diag([0.5, 1.0, 1.0 / 3.0, 1.0 / 1.5]) @ matrix), key=lambda value : value.real)[i]
                with self.subTest(use_complex=use_complex, mode=i):
                    if use_complex:
                        self.assertAlmostEqual(modes.eigenvalues[i] / exact, 1.0, 5)
                        self.assertLess(modes.residuals[i], 1.0e-9)
                    else:
                        self.assertAlmostEqual(modes.eigenvalues[i].real / exact.real, 1.0, 5)
        self.assertEqual(len(modes.GetTable().splitlines()), 5)

    def test_models(self):
        """Fits of the models, and the shift with the temperature"""
        frequencies = np.logspace(-2, 4, 61)
        prony = PronySeries(2.0, [1.0, 3.0, 0.5], [1.0e-3, 1.0e-1, 10.0])
        fitted = PronySeries.Fit(frequencies, prony.CalculateModulus(frequencies), prony.times)
        np.testing.assert_allclose(np.append(fitted.moduli, fitted.long_term_modulus), [1.0, 3.0, 0.5, 2.0], rtol=1.0e-8)
        np.testing.assert_allclose(prony.CalculateRelaxation([0.0, 1.0e6]), [6.5, 2.0])
        np.testing.assert_allclose(fitted.GetRatios(), [0.5, 1.5, 0.25], rtol=1.0e-8)
        np.testing.assert_allclose(prony.CalculateModulus([0.0, 1.0e12]), [2.0, 6.5], rtol=1.0e-8)
        fractional = FractionalZener(1.0e6, 2.0e9, 1.0e-4, 0.55)
        fitted = FractionalZener.Fit(frequencies, fractional.CalculateModulus(frequencies))
        np.testing.assert_allclose([fitted.static_modulus, fitted.glassy_modulus, fitted.time, fitted.exponent], [1.0e6, 2.0e9, 1.0e-4, 0.55], rtol=1.0e-4)
        # Conversion of the fractional model to a Prony series
        series = PronySeries.Fit(frequencies, fractional.CalculateModulus(frequencies), terms_per_decade=1.5)
        self.assertLess(np.abs(series.CalculateModulus(frequencies) / fractional.CalculateModulus(frequencies) - 1.0).max(), 0.06)
        self.assertTrue((series.moduli >= 0.0).all())

        # Nonnegative least squares: conditions of the optimum
        generator = np.random.default_rng(3)
        matrix, vector = generator.standard_normal((30, 8)), generator.standard_normal(30)
        solution = _solve_nonnegative_least_squares(matrix, vector)
        gradient = matrix.T @ (vector - matrix @ solution)
        self.assertTrue((solution >= 0.0).all() and (solution == 0.0).any())
        self.assertLess(gradient.max(), 1.0e-10)
        self.assertLess(np.abs(gradient[solution > 0.0]).max(), 1.0e-10)

        curve = MasterCurve(fractional, {"type" : "wlf", "C1" : 8.0, "C2" : 100.0, "reference_temperature" : 20.0})
        self.assertEqual(curve.CalculateShiftFactor(20.0), 1.0)
        self.assertAlmostEqual(math.log10(curve.CalculateShiftFactor(40.0)), -8.0 * 20.0 / 120.0, 12)
        np.testing.assert_allclose(curve.AtTemperature(40.0).CalculateModulus(frequencies), fractional.CalculateModulus(frequencies * 10.0**(-4.0 / 3.0)))
        measured = np.logspace(0, 3, 31)
        shift = MasterCurve.FitShift({t : (measured, curve.CalculateModulus(measured, t)) for t in (0.0, 10.0, 20.0, 30.0, 40.0)}, 20.0)
        np.testing.assert_allclose(shift["logarithms"], [math.log10(curve.CalculateShiftFactor(t)) for t in shift["temperatures"]], atol=0.02)
        arrhenius = MasterCurve(prony, {"type" : "arrhenius", "activation_energy" : 1.0e5, "reference_temperature" : 293.0})
        self.assertGreater(arrhenius.CalculateShiftFactor(283.0), 1.0)
        with self.assertRaisesRegex(Exception, "Unknown shift"): MasterCurve(prony, {"type" : "other", "reference_temperature" : 0.0}).CalculateShiftFactor(1.0)

    @KratosUnittest.skipIfApplicationsNotAvailable("ConstitutiveLawsApplication")
    def test_time_domain(self):
        """The same series in the law of viscoelastic rubber: harmonic shear in time has the amplitude and the phase of the complex modulus"""
        from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis
        shear_modulus, frequency, steps, cycles, amplitude = 1.0e6, 2.0, 400, 10, 1.0e-4
        series = PronySeries(shear_modulus, [0.6e6, 0.9e6], [0.02, 0.2])
        times = np.arange(cycles * steps + 1) / (steps * frequency)
        table = [[float(t), float(amplitude * math.sin(2.0 * math.pi * frequency * t))] for t in times]
        settings = {
            "constitutive_law" : {"name" : "ViscoHyperelastic3DLaw", "base_law" : "HyperElasticMooneyRivlin3DLaw"}, "strain_measure" : "deformation_gradient",
            "controls" : {name : {"type" : "strain", "table" : table if name == "XY" else [[0.0, 0.0], [float(times[-1]), 0.0]]} for name in ("XX", "YY", "ZZ", "XY", "YZ", "XZ")}, "time_steps" : {"end_time" : float(times[-1]), "number_of_steps" : len(times) - 1},
            "material_parameters" : {"HYPERELASTIC_C10" : 0.5 * shear_modulus, "HYPERELASTIC_C01" : 0.0, "BULK_MODULUS" : 1.0e9, "VISCO_HYPERELASTIC_RATIOS" : list(series.GetRatios()), "VISCO_HYPERELASTIC_TIMES" : list(series.times)}}
        analysis = MaterialPointAnalysis(KM.Parameters(json.dumps(settings)))
        analysis.Run()
        stress = np.array(analysis.results["CAUCHY_STRESS_VECTOR"])[-steps:, 3]
        last = np.array(analysis.results["TIME"])[-steps:]
        modulus = 2.0 * np.mean(stress * np.exp(-2.0j * math.pi * frequency * last)) * 1.0j / amplitude
        self.assertAlmostEqual(modulus / series.CalculateModulus(frequency), 1.0, 3)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
