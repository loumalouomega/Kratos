import math
import os

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as kratos_utils
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.complex_modes import ComplexModes
from KratosMultiphysics.StructuralMechanicsApplication.complex_modes_process import ComplexModesProcess
from KratosMultiphysics.StructuralMechanicsApplication.modal_basis import ModalBasis

from test_modal_basis import _create_beam, _solve_eigenvalue_problem


def _add_damper(model_part, node_id, damping, direction=1, stiffness=0.0, mass=0.0):
    """Concentrated damper between a node and the ground"""
    element = model_part.CreateNewElement("NodalConcentratedDampedElement3D1N", model_part.NumberOfElements() + 1, [node_id], model_part.CreateNewProperties(model_part.NumberOfProperties() + 1))
    for variable, value in ((SMA.NODAL_DAMPING_RATIO, damping), (SMA.NODAL_DISPLACEMENT_STIFFNESS, stiffness)):
        vector = KM.Array3([0.0, 0.0, 0.0])
        vector[direction] = value
        element.SetValue(variable, vector)
    element.SetValue(KM.NODAL_MASS, mass)
    element.Initialize(model_part.ProcessInfo)


def _create_chain(masses, stiffnesses, dampings, couplings=()):
    """Masses in the direction X, joined to the previous one, and the first one to the ground. Returns the model, the model part and the dense matrices"""
    model = KM.Model()
    model_part = model.CreateModelPart("chain")
    for variable in (KM.DISPLACEMENT, KM.REACTION, KM.ROTATION, KM.REACTION_MOMENT, KM.VOLUME_ACCELERATION): model_part.AddNodalSolutionStepVariable(variable)
    model_part.ProcessInfo[KM.DOMAIN_SIZE] = 3
    number = len(masses)
    m, k, c = np.diag(np.array(masses, dtype=float)), np.zeros((number, number)), np.zeros((number, number))
    for i in range(number + 1):
        node = model_part.CreateNewNode(i + 1, float(i), 0.0, 0.0)
        for name in "XYZ":
            node.AddDof(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + name), KM.KratosGlobals.GetVariable("REACTION_" + name))
            node.AddDof(KM.KratosGlobals.GetVariable("ROTATION_" + name), KM.KratosGlobals.GetVariable("REACTION_MOMENT_" + name))
            node.Fix(KM.KratosGlobals.GetVariable("ROTATION_" + name))
        for name in "XYZ" if i == 0 else "YZ": node.Fix(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + name))
    for i in range(number):
        element = model_part.CreateNewElement("NodalConcentratedElement3D1N", i + 1, [i + 2], model_part.CreateNewProperties(i + 1))
        element.SetValue(KM.NODAL_MASS, float(masses[i]))
        spring = model_part.CreateNewElement("SpringDamperElement3D", number + i + 1, [i + 1, i + 2], model_part.CreateNewProperties(number + i + 1))
        spring.SetValue(SMA.NODAL_DISPLACEMENT_STIFFNESS, KM.Array3([stiffnesses[i], 0.0, 0.0]))
        spring.SetValue(SMA.NODAL_DAMPING_RATIO, KM.Array3([dampings[i], 0.0, 0.0]))
        for matrix, value in ((k, stiffnesses[i]), (c, dampings[i])):
            matrix[i, i] += value
            if i > 0:
                matrix[i - 1, i - 1] += value
                matrix[i, i - 1] -= value
                matrix[i - 1, i] -= value
    for element in model_part.Elements: element.Initialize(model_part.ProcessInfo)
    return model, model_part, k, c, m


def _sparse(dense):
    matrix = KM.CompressedMatrix(*dense.shape)
    for i, j in zip(*np.nonzero(dense)): matrix[int(i), int(j)] = float(dense[i, j])
    return matrix


def _solve_dense(k, c, m):
    number = len(k)
    inverse = np.linalg.inv(m)
    return np.linalg.eigvals(np.block([[np.zeros((number, number)), np.eye(number)], [-inverse @ k, -inverse @ c]]))


@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestComplexModes(KratosUnittest.TestCase):
    def test_solver(self):
        """All the eigenvalues near a shift against a dense solver: random, repeated, not symmetric, and with a singular mass"""
        import KratosMultiphysics.LinearSolversApplication as LinearSolvers
        generator = np.random.default_rng(1)
        number = 60
        k = np.diag(np.linspace(1.0, 50.0, number)**2) + 2.0 * np.diag(np.ones(number - 1), 1) + 2.0 * np.diag(np.ones(number - 1), -1)
        m = np.diag(generator.uniform(0.5, 2.0, number))
        c = np.diag(np.where(generator.uniform(size=number) < 0.3, 3.0, 0.1))
        gyroscopic = np.zeros((number, number))
        for i in range(0, number - 1, 2): gyroscopic[i, i + 1], gyroscopic[i + 1, i] = 1.5, -1.5
        repeated = [np.kron(matrix[:20, :20], np.eye(3)) for matrix in (k, c, m)]
        singular = m.copy()
        singular[::4, ::4] = 0.0
        for name, matrices in (("symmetric", (k, c, m)), ("gyroscopic", (k, c + gyroscopic, m)), ("repeated", repeated), ("singular mass", (k, c, singular))):
            if name == "singular mass":
                free = np.diag(singular) > 0.0 # The dofs without mass are overdamped
                inverse = np.linalg.inv(np.block([[k, c], [np.zeros((number, number)), np.eye(number)]]))
                values = np.linalg.eigvals(-inverse @ np.block([[np.zeros((number, number)), singular], [-np.eye(number), np.zeros((number, number))]]))
                exact = 1.0 / values[np.abs(values) > 1.0e-9]
            else:
                exact = _solve_dense(*matrices)
            for shift in (0.0, 12.0j):
                settings = KM.Parameters("""{"number_of_eigenvalues" : 20}""")
                settings.AddVector("shift", KM.Vector([shift.real if shift else 0.0, shift.imag if shift else 0.0]))
                sparse = [_sparse(matrix) for matrix in matrices]
                values, vectors, residuals = LinearSolvers.QuadraticEigenvalueSolver(settings).Solve(*sparse)
                expected = exact[np.argsort(np.abs(exact - shift), kind="stable")][:20]
                with self.subTest(problem=name, shift=shift):
                    np.testing.assert_allclose(np.sort(np.abs(values - shift)), np.sort(np.abs(expected - shift)), rtol=1.0e-8)
                    self.assertLess(residuals.max(), 1.0e-10)
                    for value, vector in zip(values, vectors.T):
                        residual = (value**2 * matrices[2] + value * matrices[1] + matrices[0]) @ vector
                        self.assertLess(np.linalg.norm(residual), 1.0e-8 * np.linalg.norm(matrices[0] @ vector) + 1.0e-10)
                    self.assertEqual(np.linalg.matrix_rank(np.vstack((vectors, values * vectors)), tol=1.0e-6), 20)
        # Singular matrix in the shift
        with self.assertRaisesRegex(Exception, "singular"): LinearSolvers.QuadraticEigenvalueSolver(KM.Parameters("{}")).Solve(_sparse(np.diag([0.0, 1.0])), _sparse(np.zeros((2, 2))), _sparse(np.eye(2)))

    def test_matrix_combination(self):
        import KratosMultiphysics.LinearSolversApplication as LinearSolvers
        generator = np.random.default_rng(2)
        matrices = [np.where(generator.uniform(size=(30, 30)) < 0.2, generator.standard_normal((30, 30)), 0.0) + 5.0 * np.eye(30) for _ in range(3)]
        vector = generator.standard_normal(30) + 1.0j * generator.standard_normal(30)
        for transpose in (False, True):
            combination = LinearSolvers.ComplexMatrixCombination([_sparse(matrix) for matrix in matrices], transpose)
            for coefficients in ([1.0, 0.3j, 2.0], [1.0 + 1.0j, 0.0, 0.5]):
                self.assertTrue(combination.Factorize(coefficients))
                matrix = sum(c * (m.T if transpose else m) for c, m in zip(coefficients, matrices))
                np.testing.assert_allclose(matrix @ combination.Solve(vector), vector, atol=1.0e-12)
            np.testing.assert_allclose(combination.Multiply(1, vector), (matrices[1].T if transpose else matrices[1]) @ vector, atol=1.0e-13)

    def test_one_mass(self):
        """l = -z w +- i w sqrt(1 - z^2)"""
        for ratio in (0.0, 0.05, 0.7, 1.5):
            _, model_part, *_ = _create_chain([2.0], [800.0], [2.0 * ratio * 20.0 * 2.0])
            modes = ComplexModes.Compute(model_part, 1)
            if ratio < 1.0:
                self.assertEqual(modes.number_of_modes, 1)
                self.assertAlmostEqual(modes.frequencies[0], 20.0 / (2.0 * math.pi), 9)
                self.assertAlmostEqual(modes.damping_ratios[0], ratio, 9)
                self.assertAlmostEqual(modes.damped_frequencies[0], 20.0 * math.sqrt(1.0 - ratio**2) / (2.0 * math.pi), 9)
            else:
                np.testing.assert_allclose(modes.eigenvalues, -20.0 * (ratio + np.array([-1.0, 1.0]) * math.sqrt(ratio**2 - 1.0)), rtol=1.0e-9)
        _, model_part, *_ = _create_chain([2.0], [800.0], [80.0])
        with self.assertRaisesRegex(Exception, "critical damping"): ComplexModes.Compute(model_part, 1)

    def test_proportional_damping(self):
        """Rayleigh damping: the modes are real, and the ratios are a / (2 w) + b w / 2. Both methods, also with constraints and repeated frequencies"""
        for inertia_ratio, split_node in ((1.7, None), (1.0, None), (1.7, 11)):
            model_part = _create_beam(KM.Model(), inertia_ratio=inertia_ratio, split_node=split_node)
            properties = model_part.GetProperties(1)
            properties[SMA.RAYLEIGH_ALPHA], properties[SMA.RAYLEIGH_BETA] = 2.0, 1.0e-4
            _solve_eigenvalue_problem(model_part, 12)
            basis = ModalBasis(model_part)
            frequencies = basis.angular_frequencies[:8]
            for modes in (ComplexModes.Project(basis), ComplexModes.Compute(model_part, 8)):
                with self.subTest(inertia_ratio=inertia_ratio, split_node=split_node, number=modes.number_of_modes):
                    np.testing.assert_allclose(2.0 * math.pi * modes.frequencies[:8], frequencies, rtol=1.0e-6)
                    np.testing.assert_allclose(modes.damping_ratios[:8], 1.0 / frequencies + 0.5e-4 * frequencies, rtol=1.0e-5)
                    self.assertLess(modes.residuals[:8].max(), 1.0e-6)
                    if inertia_ratio != 1.0:
                        phases = np.abs(modes.GetPhases(2))
                        self.assertLess(np.nanmax(np.minimum(phases, 180.0 - phases)), 1.0e-2)

    def test_damper(self):
        """Axial vibrations of a rod with a damper at its end: tanh(l L / v) = -EA / (v c), so l = v / L (-atanh(v c / EA) + i pi (n + 1/2)) if c < EA / v, and v / L (-atanh(EA / (v c)) + i pi n) if not"""
        model_part = _create_beam(KM.Model(), number_of_elements=200)
        young, density, area, length = 210.0e9, 7850.0, 0.01, 10.0
        for name in ("DISPLACEMENT_Y", "DISPLACEMENT_Z", "ROTATION_X", "ROTATION_Y", "ROTATION_Z"): KM.VariableUtils().ApplyFixity(KM.KratosGlobals.GetVariable(name), True, model_part.Nodes)
        speed = math.sqrt(young / density)
        for ratio in (0.3, 3.0):
            if ratio == 0.3: _add_damper(model_part, 201, ratio * young * area / speed, direction=0)
            else: model_part.GetElement(201).SetValue(SMA.NODAL_DAMPING_RATIO, KM.Array3([ratio * young * area / speed, 0.0, 0.0]))
            modes = ComplexModes.Compute(model_part, 4)
            oscillates = modes.eigenvalues.imag > 0.0
            values = modes.eigenvalues[oscillates][:4]
            # A damper under the impedance of the rod: odd multiples of pi / 2. Over it the end is almost fixed
            exact = speed / length * (-np.arctanh(min(ratio, 1.0 / ratio)) + 1.0j * math.pi * (np.arange(4) + (0.5 if ratio < 1.0 else 1.0)))
            np.testing.assert_allclose(values, exact, rtol=2.0e-3)
            self.assertEqual(np.sum(~oscillates), 0 if ratio < 1.0 else 1)
            if ratio > 1.0: self.assertAlmostEqual(modes.eigenvalues[~oscillates][0].real / (-speed / length * np.arctanh(1.0 / ratio)), 1.0, 3)

    def test_responses(self):
        """Free and harmonic response of a chain with one damper, rebuilt with all its modes, and the phases"""
        masses, stiffnesses, dampings = [2.0, 1.0, 3.0, 1.5], [900.0, 500.0, 700.0, 400.0], [0.0, 12.0, 0.0, 3.0]
        _, model_part, k, c, m = _create_chain(masses, stiffnesses, dampings)
        modes = ComplexModes.Compute(model_part, 4)
        self.assertEqual(modes.number_of_modes, 4)
        utility = modes.utility
        positions = [utility.GetDofIndex(i + 2, KM.DISPLACEMENT_X) for i in range(4)]
        displacement, velocity = np.zeros(utility.GetNumberOfDofs()), np.zeros(utility.GetNumberOfDofs())
        displacement[positions], velocity[positions] = [0.01, -0.02, 0.03, 0.0], [0.1, 0.2, -0.3, 0.5]
        inverse = np.linalg.inv(m)
        problem = np.block([[np.zeros((4, 4)), np.eye(4)], [-inverse @ k, -inverse @ c]])
        values, vectors = np.linalg.eig(problem)
        initial = np.linalg.solve(vectors, np.concatenate((displacement[positions], velocity[positions])))
        times = np.linspace(0.0, 2.0, 41)
        exact = (np.exp(np.multiply.outer(times, values)) * initial @ vectors[:4].T).real
        np.testing.assert_allclose(modes.CalculateFreeResponse(times, displacement, velocity)[:, positions], exact, atol=1.0e-12)
        force = np.zeros(utility.GetNumberOfDofs())
        force[positions[2]] = 5.0
        frequencies = np.linspace(0.0, 8.0, 17)
        response = modes.CalculateHarmonicResponse(frequencies, force)[:, positions]
        for frequency, row in zip(2.0 * math.pi * frequencies, response): np.testing.assert_allclose((-frequency**2 * m + 1.0j * frequency * c + k) @ row, force[positions], atol=1.0e-9)

        # Orthogonality of different modes
        for i in range(4):
            for j in range(4):
                product = modes.left_modes[i] @ ((modes.eigenvalues[i] + modes.eigenvalues[j]) * modes.MultiplyMass(modes.modes[j]) + modes.MultiplyDamping(modes.modes[j]))
                self.assertAlmostEqual(abs(product - (i == j)), 0.0, 9)

        # Two masses with a damper in the first one only have different phases
        model, model_part, *_ = _create_chain([1.0, 1.0], [100.0, 100.0], [4.0, 0.0])
        modes = ComplexModes.Compute(model_part, 2)
        phases = modes.GetPhases(0)[[modes.utility.GetDofIndex(i + 2, KM.DISPLACEMENT_X) for i in range(2)]]
        self.assertGreater(np.abs(phases).max(), 5.0)
        self.assertLess(np.abs(phases).max(), 90.0)
        frames = np.array([modes.GetFrame(0, phase, 0.1) for phase in range(0, 360, 1)])
        self.assertAlmostEqual(np.abs(frames).max(), 0.1, 9)
        times_of_maximum = np.argmax(frames[:, [modes.utility.GetDofIndex(i + 2, KM.DISPLACEMENT_X) for i in range(2)]], axis=0)
        self.assertAlmostEqual((times_of_maximum[1] - times_of_maximum[0] + 180) % 360 - 180, phases[0] - phases[1], delta=1.01)

        # Process, with the animation
        folder = "test_complex_modes_output"
        self.addCleanup(kratos_utils.DeleteDirectoryIfExisting, folder)
        self.addCleanup(kratos_utils.DeleteFileIfExisting, "test_complex_modes.txt")
        process = ComplexModesProcess(model, KM.Parameters("""{"model_part_name" : "chain", "method" : "direct", "number_of_modes" : 2, "output_file_name" : "test_complex_modes.txt", "animated_modes" : [1, 2], "animation_path" : "test_complex_modes_output", "animation_frames" : 5}"""))
        process.ExecuteFinalize()
        np.testing.assert_allclose(process.modes.eigenvalues, modes.eigenvalues, rtol=1.0e-10)
        self.assertEqual(len(os.listdir(folder)), 10)
        self.assertEqual(model_part.GetNode(3).GetSolutionStepValue(KM.DISPLACEMENT_X), 0.0)

    def test_not_symmetric(self):
        """A gyroscopic matrix: left and right modes are different, and the responses are also exact"""
        _, model_part, k, c, m = _create_chain([2.0, 1.0, 3.0], [900.0, 500.0, 700.0], [1.0, 2.0, 0.5])
        utility = SMA.ModalBasisUtility(model_part)
        positions = [utility.GetDofIndex(i + 2, KM.DISPLACEMENT_X) for i in range(3)]
        gyroscopic = np.array([[0.0, 15.0, 0.0], [-15.0, 0.0, 8.0], [0.0, -8.0, 0.0]])
        damping = np.zeros((utility.GetNumberOfDofs(),) * 2)
        damping[np.ix_(positions, positions)] = c + gyroscopic
        modes = ComplexModes.Compute(model_part, 3, damping=_sparse(damping))
        exact = _solve_dense(k, c + gyroscopic, m)
        np.testing.assert_allclose(modes.eigenvalues, sorted(exact[exact.imag > 0.0], key=abs), rtol=1.0e-9)
        self.assertGreater(np.abs(modes.left_modes - modes.modes).max(), 1.0e-3 * np.abs(modes.modes).max())
        force = np.zeros(utility.GetNumberOfDofs())
        force[positions[0]] = 1.0
        for frequency, row in zip((0.0, 2.0, 5.0), modes.CalculateHarmonicResponse([0.0, 2.0, 5.0], force)[:, positions]):
            w = 2.0 * math.pi * frequency
            np.testing.assert_allclose((-w**2 * m + 1.0j * w * (c + gyroscopic) + k) @ row, force[positions], atol=1.0e-10)

    def test_projection(self):
        """Beam with a strong damper in its end. The projection converges with the number of real modes, and quickly with the static mode of the damper"""
        model_part = _create_beam(KM.Model(), inertia_ratio=1.7)
        _add_damper(model_part, 21, 3.0e3)
        exact = ComplexModes.Compute(model_part, 4)
        self.assertGreater(exact.damping_ratios.max(), 0.05)
        errors = []
        for number, use_static in ((8, False), (16, False), (8, True)):
            _solve_eigenvalue_problem(model_part, number)
            basis = ModalBasis(model_part)
            if use_static: basis = basis.AddStaticModes([basis.GetAttachmentMode(21, KM.DISPLACEMENT_Y)])
            modes = ComplexModes.Project(basis)
            errors.append(np.abs(modes.eigenvalues[:4] / exact.eigenvalues - 1.0).max())
        self.assertLess(errors[0], 0.05)
        self.assertLess(errors[1], errors[0])
        self.assertLess(errors[2], 0.2 * errors[0])
        # Rigid motion: it needs a shift
        free = _create_beam(KM.Model(), fixed_nodes=())
        _add_damper(free, 21, 3.0e3)
        modes = ComplexModes.Compute(free, 3, shift_frequency=5.0)
        self.assertLess(modes.residuals.max(), 1.0e-9)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
