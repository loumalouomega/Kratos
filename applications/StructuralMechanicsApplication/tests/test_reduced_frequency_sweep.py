import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.reduced_frequency_sweep import AffineModel, GreedyReducedBasis
from KratosMultiphysics.StructuralMechanicsApplication.viscoelastic_damping import ViscoelasticStructure
from test_mixed_u_p_theta import _create_mesh, _get_law


@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestReducedFrequencySweep(KratosUnittest.TestCase):
    """Cantilever of two layers, with a loss factor in the second one, and a vertical force in its end"""

    def _create_structure(self, factors=(1.0, 1.0), divisions=(30, 2)):
        model = KM.Model()
        model_part, ids, _ = _create_mesh(model, "2D8N", divisions, lambda x, y: (1.0 * x, 0.1 * y), element="SmallDisplacementElement{1}", law=_get_law("LinearElasticPlaneStress2DLaw"), YOUNG_MODULUS=1.0e9 * factors[0], POISSON_RATIO=0.3, DENSITY=1000.0)
        bottom = model_part.GetProperties(1)
        bottom.SetValue(SMA.LOSS_FACTOR, 0.01)
        top = model_part.CreateNewProperties(2)
        for variable, value in ((KM.YOUNG_MODULUS, 2.0e8 * factors[1]), (KM.POISSON_RATIO, 0.3), (KM.DENSITY, 500.0), (SMA.LOSS_FACTOR, 0.1), (KM.CONSTITUTIVE_LAW, _get_law("LinearElasticPlaneStress2DLaw"))): top.SetValue(variable, value)
        for element in model_part.Elements:
            if element.GetGeometry().Center().Y > 0.05: element.Properties = top
            element.Initialize(model_part.ProcessInfo)
        for node in model_part.Nodes:
            node.Fix(KM.DISPLACEMENT_Z)
            if node.X == 0.0:
                node.Fix(KM.DISPLACEMENT_X)
                node.Fix(KM.DISPLACEMENT_Y)
        structure = ViscoelasticStructure(model_part, use_viscous_damping=False)
        end = [node.Id for node in model_part.Nodes if abs(node.X - 1.0) < 1.0e-12 and abs(node.Y) < 1.0e-12][0]
        force = np.zeros(structure.utility.GetNumberOfDofs())
        index = [i for i, (node, name) in enumerate(zip(structure.utility.GetDofNodeIds(), structure.utility.GetDofVariableNames())) if node == end and name == "DISPLACEMENT_Y"][0]
        force[index] = 1.0
        return model, structure, force, index

    def test_affine_matrices(self):
        """The combination of the matrices is the structure with other moduli"""
        _, structure, force, _ = self._create_structure(divisions=(6, 2))
        model = AffineModel.FromStructure(structure, force, lambda p: [p[1] * (1.0 + 0.01j), p[2] * (1.0 + 0.1j)])
        _, other, _, _ = self._create_structure((1.3, 0.6), divisions=(6, 2))
        solution, reference = structure._expand(model.Solve((40.0, 1.3, 0.6))), other.CalculateHarmonicResponse([40.0], force)[0]
        np.testing.assert_allclose(solution, reference, rtol=1.0e-9, atol=1.0e-12 * np.abs(reference).max())

    def test_sweep(self):
        """500 frequencies with an error less than 1% in all of them, with some tens of complete solutions"""
        _, structure, force, index = self._create_structure()
        model = AffineModel.FromStructure(structure, force)
        frequencies = np.linspace(1.0, 1000.0, 500)
        basis = GreedyReducedBasis(model)
        residual = basis.Build([(f,) for f in frequencies], 1.0e-3)
        solutions = model.number_of_solutions
        response = np.array([structure._expand(row)[index] for row in basis.Sweep([(f,) for f in frequencies])])
        reference = structure.CalculateHarmonicResponse(frequencies, force)[:, index]
        errors = np.abs(response - reference) / np.abs(reference)
        self.assertLess(errors.max(), 1.0e-4)
        self.assertLess(solutions, 20)
        self.assertLessEqual(residual, 1.0e-3)
        self.assertEqual(len(basis.selected), solutions)
        # In frequencies that are not candidates, the error is smaller than its estimation
        true, estimated = basis.Verify(np.random.default_rng(3).uniform(1.0, 1000.0, 30))
        self.assertLess(true.max(), 1.0e-3)
        self.assertLess((true / estimated).max(), 1.0)
        # The fast residual is the one of its definition
        frequency = 517.3
        solution = basis.Solve((frequency,)) / model.scale
        residual = model.scale * model.forces[0] - sum(c * model.Multiply(k, solution) for k, c in enumerate(model.get_coefficients((frequency,))))
        self.assertAlmostEqual(basis.CalculateResidual((frequency,)) / (np.linalg.norm(residual) / np.linalg.norm(model.scale * model.forces[0])), 1.0, 6)

    def test_moduli(self):
        """Frequency and moduli of the two layers. The basis of 3 parameters is still much smaller than the number of candidates"""
        _, structure, force, index = self._create_structure(divisions=(20, 2))
        model = AffineModel.FromStructure(structure, force, lambda p: [p[1] * (1.0 + 0.01j), p[2] * (1.0 + 0.1j)])
        candidates = [(f, a, b) for f in np.linspace(5.0, 300.0, 40) for a in (0.7, 1.0, 1.3) for b in (0.5, 1.0, 2.0)]
        basis = GreedyReducedBasis(model)
        basis.Build(candidates, 1.0e-3)
        self.assertLess(model.number_of_solutions, 40)
        rng = np.random.default_rng(5)
        points = np.column_stack((rng.uniform(5.0, 300.0, 20), rng.uniform(0.7, 1.3, 20), rng.uniform(0.5, 2.0, 20)))
        errors, estimations = basis.Verify(points)
        self.assertLess(errors.max(), 2.0e-3)
        self.assertLess((errors / estimations).max(), 1.0)
        # Only one dof, with a cost that does not depend on the mesh
        observation = np.zeros(model.size)
        position = np.flatnonzero(np.array(structure.utility.CondenseVector(KM.Vector(np.eye(len(force))[index]))))[0]
        observation[position] = 1.0
        np.testing.assert_allclose(basis.Sweep(points[:3], observation)[:, 0], [basis.Solve(p)[position] for p in points[:3]], rtol=1.0e-10)


if __name__ == "__main__":
    KratosUnittest.main()
