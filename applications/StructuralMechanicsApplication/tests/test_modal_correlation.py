import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.modal_basis import ModalBasis
from KratosMultiphysics.StructuralMechanicsApplication.modal_correlation import CalculateMAC, IdentifyForces, ModalExpansion, ModalTransferMatrix, PairModes, RegularisedSolver

from test_modal_basis import _create_beam, _solve_eigenvalue_problem


def _basis(number_of_modes=12, inertia_ratio=2.0, **kwargs):
    model = KM.Model()
    model_part = _create_beam(model, inertia_ratio=inertia_ratio, **kwargs)
    _solve_eigenvalue_problem(model_part, number_of_modes)
    return model, ModalBasis(model_part)


class TestModalCorrelation(KratosUnittest.TestCase):

    def test_mac(self):
        """Identity with itself, also with complex factors, and modes in other order"""
        _, basis = _basis(6)
        np.testing.assert_allclose(CalculateMAC(basis.modes, basis.modes, basis.MultiplyMass), np.eye(6), atol=1.0e-10)
        mac = CalculateMAC(basis.modes, basis.modes)
        np.testing.assert_allclose(np.diag(mac), 1.0)
        order = np.array([2, 0, 1, 5, 3, 4])
        factors = np.array([1.0, -3.0, 2.0j, 1.0 + 1.0j, 5.0, -1.0j])[:, None]
        pairs = PairModes(CalculateMAC(basis.modes, factors * basis.modes[order], basis.MultiplyMass))
        self.assertEqual([(i, order[j]) for i, j in pairs], [(i, i) for i in range(6)])
        # A weight as a matrix, and by hand
        self.assertAlmostEqual(CalculateMAC([[1.0, 1.0]], [[1.0, 0.0]], np.diag([3.0, 1.0]))[0, 0], 9.0 / (4.0 * 3.0))
        self.assertEqual(PairModes([[0.9, 0.8], [0.95, 0.3]], 0.6), [(0, 1), (1, 0)])
        self.assertEqual(PairModes([[0.1, 0.2]], 0.6), [])
        with self.assertRaisesRegex(ValueError, "zero in all the components"): CalculateMAC([[0.0, 0.0]], [[1.0, 0.0]])

    def test_expansion(self):
        """A motion of the first modes from a few sensors with noise, and its deviation in 400 samples"""
        _, basis = _basis(6)
        dofs = [basis.utility.GetDofIndex(i, variable) for i in (6, 11, 16, 21) for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z)]
        modes = basis.modes / np.abs(basis.modes).max(axis=1)[:, None]
        expansion = ModalExpansion(modes, modes[:, dofs])
        exact = np.array([1.0, -0.5, 0.3, 0.2, -0.1, 0.05]) @ modes
        np.testing.assert_allclose(expansion.Expand(exact[dofs]), exact, atol=1.0e-9)
        generator, noise = np.random.default_rng(2), 0.02
        samples, errors = [], []
        for _ in range(400):
            values = exact[dofs] + noise * generator.standard_normal(len(dofs))
            samples.append(expansion.Expand(values) - exact)
            errors.append(expansion.solver.EstimateNoise(values)**2)
        deviations = expansion.EstimateError(exact[dofs], noise)
        sample_deviations = np.std(samples, axis=0)
        np.testing.assert_allclose(sample_deviations, deviations, atol=0.15 * deviations.max())
        self.assertAlmostEqual(math.sqrt(np.mean(errors)) / noise, 1.0, delta=0.06)
        with self.assertRaisesRegex(ValueError, "Use less modes or a regularisation"): ModalExpansion(modes, modes[:, dofs[:3]])
        # With more modes than sensors, the smallest coordinates that give the measured values
        few = ModalExpansion(modes, modes[:, dofs[:3]], 1.0e-12)
        np.testing.assert_allclose(few.Expand(exact[dofs[:3]])[dofs[:3]], exact[dofs[:3]], atol=1.0e-5)

    def test_force_identification(self):
        """Two known forces from accelerations with 5 % of noise. Between no regularisation and a large one there is a minimum of the error"""
        _, basis = _basis(12)
        index = basis.utility.GetDofIndex
        force_dofs = [index(i, KM.DISPLACEMENT_Y) for i in (10, 13)]
        sensor_dofs = [index(i, KM.DISPLACEMENT_Y) for i in (4, 7, 12, 16, 19, 21)]
        transfer = ModalTransferMatrix(basis.angular_frequencies, 0.02, basis.generalised_masses, basis.modes[:, sensor_dofs], basis.modes[:, force_dofs])

        # In a low frequency the response with the residual is the static one
        unit = np.zeros(basis.modes.shape[1])
        unit[force_dofs[0]] = 1.0
        static = basis.SolveStatic(unit)[sensor_dofs]
        residual = static[:, None] - transfer(0.0).real[:, :1]
        corrected = ModalTransferMatrix(basis.angular_frequencies, 0.02, basis.generalised_masses, basis.modes[:, sensor_dofs], basis.modes[:, force_dofs[:1]], residual)
        np.testing.assert_allclose(corrected(1.0e-3)[:, 0].real, static, rtol=1.0e-5)
        np.testing.assert_allclose(corrected(3.0, "acceleration"), -9.0 * corrected(3.0))

        frequencies = np.linspace(0.3, 2.2, 40) * basis.angular_frequencies[0]
        exact = np.array([100.0 * (1.0 + 0.2j), -60.0]) * np.exp(-((frequencies / basis.angular_frequencies[0] - 1.0) / 1.5)**2)[:, None]
        clean = np.array([transfer(w, "acceleration") @ f for w, f in zip(frequencies, exact)])
        forces, _ = IdentifyForces(transfer, frequencies, clean, 0.0, "acceleration")
        np.testing.assert_allclose(forces, exact, rtol=1.0e-6)
        generator = np.random.default_rng(5)
        noise = 0.05 / math.sqrt(2.0) * np.sqrt(np.mean(np.abs(clean)**2, axis=1))[:, None] * (generator.standard_normal(clean.shape) + 1.0j * generator.standard_normal(clean.shape))
        error = lambda values: np.linalg.norm(values - exact) / np.linalg.norm(exact)
        regularisations = np.logspace(-10.0, 1.0, 23)
        errors = [error(IdentifyForces(transfer, frequencies, clean + noise, value, "acceleration")[0]) for value in regularisations]
        best = int(np.argmin(errors))
        self.assertLess(error(IdentifyForces(transfer, frequencies, clean + noise, kind="acceleration")[0]), 0.9 * errors[0])
        self.assertTrue(0 < best < len(errors) - 1)
        self.assertLess(errors[best], 0.9 * errors[0])

        # The difference of two near forces is sensitive to the noise. One force is well known
        single = ModalTransferMatrix(basis.angular_frequencies, 0.02, basis.generalised_masses, basis.modes[:, sensor_dofs], basis.modes[:, force_dofs[:1]])
        clean = np.array([single(w, "acceleration") @ f[:1] for w, f in zip(frequencies, exact)])
        noise = 0.05 / math.sqrt(2.0) * np.sqrt(np.mean(np.abs(clean)**2, axis=1))[:, None] * (generator.standard_normal(clean.shape) + 1.0j * generator.standard_normal(clean.shape))
        forces, _ = IdentifyForces(single, frequencies, clean + noise, 0.0, "acceleration")
        self.assertLess(np.linalg.norm(forces - exact[:, :1]) / np.linalg.norm(exact[:, :1]), 0.05)

    def test_regularised_solver(self):
        matrix, values = np.array([[1.0, 0.0], [0.0, 0.1], [0.0, 0.0]]), np.array([2.0, 0.3, 0.1])
        np.testing.assert_allclose(RegularisedSolver(matrix).Solve(values), [2.0, 3.0])
        np.testing.assert_allclose(RegularisedSolver(matrix).Solve(values, 0.01), [2.0 / 1.01, 0.03 / 0.02])
        np.testing.assert_allclose(RegularisedSolver(matrix, "truncated_svd").Solve(values, 0.02), [2.0, 0.0], atol=1.0e-15)
        with self.assertRaisesRegex(ValueError, "do not see the unknowns"): RegularisedSolver([[0.0]])

    def test_property_sensitivities(self):
        """Sum of the derivatives of the elements against differences of the eigenvalues, and the properties that are factors of a matrix"""
        _, basis = _basis(6)
        elements = basis.model_part.Elements
        # By element and with products of different modes: the sum for the density is -lambda phi_i M phi_j / density
        modes = basis.modes[:3]
        eigenvalues = basis.eigenvalues[:3]
        calculate = lambda left, right, values, variable: np.array(basis.utility.CalculatePropertySensitivities(elements, variable, KM.Matrix(left), KM.Matrix(right), KM.Vector(values)))
        properties = basis.model_part.GetProperties(1)
        result = calculate(modes, modes, eigenvalues, KM.YOUNG_MODULUS)
        self.assertEqual(result.shape, (3, 20))
        np.testing.assert_allclose(result.sum(axis=1) * properties[KM.YOUNG_MODULUS], eigenvalues * basis.generalised_masses[:3], rtol=1.0e-7)
        np.testing.assert_allclose(calculate(modes, modes, eigenvalues, KM.DENSITY).sum(axis=1) * properties[KM.DENSITY], -eigenvalues * basis.generalised_masses[:3], rtol=1.0e-7)
        scale = eigenvalues[1] * basis.generalised_masses[1]
        np.testing.assert_allclose(calculate(modes[:1], modes[1:2], eigenvalues[1:2], KM.YOUNG_MODULUS).sum() * properties[KM.YOUNG_MODULUS] / scale, 0.0, atol=1.0e-7)
        # The elements have not changed
        self.assertEqual(properties[KM.YOUNG_MODULUS], 210.0e9)
        # An inertia acts in the bending of one plane only
        parts = calculate(basis.modes, basis.modes, basis.eigenvalues, SMA.I22).sum(axis=1) * properties[SMA.I22] / (basis.eigenvalues * basis.generalised_masses)
        for part, mode in zip(parts, basis.modes):
            in_plane = np.abs(mode[[basis.utility.GetDofIndex(21, KM.DISPLACEMENT_Z), basis.utility.GetDofIndex(21, KM.DISPLACEMENT_Y)]])
            self.assertAlmostEqual(part, 1.0 if in_plane[0] > in_plane[1] else 0.0, delta=0.02)
        with self.assertRaisesRegex(RuntimeError, "do not have THICKNESS"): calculate(modes, modes, eigenvalues, KM.THICKNESS)


if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
