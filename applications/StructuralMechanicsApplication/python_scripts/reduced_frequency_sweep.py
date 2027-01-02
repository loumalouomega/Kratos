"""Sweeps of many frequencies and parameters with a small basis, chosen with the residual (reduced basis method with a greedy algorithm).

    A(m) u = b,    A(m) = sum_k c_k(m) A_k

The matrices A_k are constant, and only the factors c_k depend on the parameters m: the frequency, and for example the moduli of some parts. The basis has the solutions of the complete problem for some parameters. Each new one is the candidate with the
largest residual |b - A V y| / |b|, where y is the solution in the space of the basis. The norms of the residuals are calculated in a small space that has b and the products A_k V, so a candidate costs as little as a small dense system.

A. Quarteroni, A. Manzoni, F. Negri, Reduced Basis Methods for Partial Differential Equations, 2016.
"""
import math

import numpy as np

import KratosMultiphysics as KM
from KratosMultiphysics.StructuralMechanicsApplication.complex_modes import _multiply, _split


class AffineModel:
    """The complete problem.

    matrices: real sparse matrices of Kratos, without the fixed dofs (ModalBasisUtility.Condense)
    get_coefficients: function that gives the complex factor of each matrix for some parameters (a tuple)
    force: complex vector, or a function of the parameters that gives the factors of the rows of "force" if it has several
    The vectors are scaled with the diagonal of the first matrix that has one without zeros, so displacements, rotations and other dofs can be together in a norm.
    """

    def __init__(self, matrices, get_coefficients, force, get_force_coefficients=None):
        self.matrices, self.get_coefficients = list(matrices), get_coefficients
        self.forces = np.atleast_2d(np.asarray(force, dtype=complex))
        self.get_force_coefficients = get_force_coefficients or (lambda parameters: np.ones(len(self.forces)))
        self.size = self.matrices[0].Size1()
        self.scale = np.ones(self.size)
        for matrix in self.matrices:
            diagonal = np.abs(np.array([matrix[i, i] for i in range(self.size)]))
            if diagonal.min() > 1.0e-14 * diagonal.max():
                self.scale = np.sqrt(diagonal.max() / diagonal)
                break
        self._combination = None
        self.number_of_solutions = 0

    def Multiply(self, index, vector):
        """Product with a matrix, in scaled coordinates"""
        real, imaginary = _split(np.asarray(vector * self.scale, dtype=complex))
        return self.scale * (np.array(_multiply(self.matrices[index], real)) + 1.0j * np.array(_multiply(self.matrices[index], imaginary)))

    def GetForce(self, parameters):
        return np.asarray(self.get_force_coefficients(parameters), dtype=complex) @ self.forces

    def Solve(self, parameters):
        """Solution of the complete problem"""
        if self._combination is None:
            import KratosMultiphysics.LinearSolversApplication as LinearSolvers
            self._combination = LinearSolvers.ComplexMatrixCombination(self.matrices)
        if not self._combination.Factorize([complex(c) for c in self.get_coefficients(parameters)]):
            raise Exception(f"The matrix is singular for the parameters {parameters}.")
        self.number_of_solutions += 1
        return np.array(self._combination.Solve(self.GetForce(parameters)))

    @classmethod
    def FromStructure(cls, structure, force, get_factors=None):
        """Harmonic problem of a ViscoelasticStructure, where the first parameter is the frequency in Hz.

        get_factors: E*/E of each part for some parameters, for example lambda p: p[1:]. By default they are the ones of the properties
        """
        def get_coefficients(parameters):
            coefficients = structure._get_coefficients(parameters[0])
            if get_factors is not None:
                factors = np.atleast_1d(get_factors(parameters))
                coefficients[len(coefficients) - structure.number_of_parts:] = [complex(f - 1.0) for f in factors]
            return coefficients
        return cls(structure._matrices, get_coefficients, structure._condense(np.asarray(force, dtype=complex)))


class GreedyReducedBasis:
    """
    - basis: orthonormal real vectors in rows, in scaled coordinates. The real and imaginary parts of the solutions are different vectors
    - selected: parameters of the complete solutions
    - history: largest residual of the candidates before each solution
    """

    def __init__(self, model):
        self.model = model
        self.basis, self.selected, self.history = np.zeros((0, model.size)), [], []
        self.reduced_matrices = np.zeros((len(model.matrices), 0, 0), dtype=complex)
        # Orthonormal basis of the residuals, and the components of the forces and of A_k V in it
        self._space, self._force_components, self._components = np.zeros((0, model.size), dtype=complex), [], [[] for _ in model.matrices]
        self._force_components = [self._add_to_space(model.scale * force) for force in model.forces]
        self._reduced_forces = np.zeros((len(model.forces), 0), dtype=complex)

    # Construction

    def Build(self, candidates, tolerance=1.0e-4, maximum_number_of_solutions=100):
        """candidates: list of parameters. Returns the largest relative residual of them"""
        candidates = [tuple(np.atleast_1d(c).tolist()) for c in candidates]
        excluded = set(self.selected)
        while True:
            residuals = np.array([0.0 if c in excluded else self.CalculateResidual(c) for c in candidates])
            worst = int(residuals.argmax())
            self.history.append(float(residuals[worst]))
            if residuals[worst] <= tolerance:
                return float(residuals[worst])
            if len(self.selected) >= maximum_number_of_solutions:
                KM.Logger.PrintWarning("GreedyReducedBasis", f"The residual is {residuals[worst]} with {len(self.selected)} solutions")
                return float(residuals[worst])
            self.AddSolution(candidates[worst])
            excluded.add(candidates[worst])

    def AddSolution(self, parameters):
        solution = self.model.Solve(parameters) / self.model.scale
        self.selected.append(tuple(np.atleast_1d(parameters).tolist()))
        # The phase that makes the real part the largest one, so an undamped solution adds only one vector
        solution = solution * np.exp(-0.5j * np.angle(np.sum(solution**2)))
        for part in (solution.real, solution.imag):
            self._add_vector(part, np.linalg.norm(solution))

    def AddVectors(self, vectors):
        """Other vectors, for example modes, one in each row, without the fixed dofs"""
        for vector in np.atleast_2d(vectors):
            vector = vector / self.model.scale
            self._add_vector(vector, np.linalg.norm(vector))

    def _add_vector(self, vector, reference):
        vector = np.array(vector, dtype=float)
        for _ in range(2):
            vector -= self.basis.T @ (self.basis @ vector)
        norm = np.linalg.norm(vector)
        if norm <= 1.0e-11 * reference:
            return
        vector /= norm
        old = len(self.basis)
        products = [self.model.Multiply(k, vector) for k in range(len(self.model.matrices))]
        self.basis = np.vstack((self.basis, vector))
        matrices = np.zeros((len(products), old + 1, old + 1), dtype=complex)
        matrices[:, :old, :old] = self.reduced_matrices
        for k, product in enumerate(products):
            self._components[k].append(self._add_to_space(product))
            matrices[k, :, old] = self.basis @ product
        # The rows of the new vector with the former ones. The products are in the basis of the residuals
        projection = self._space @ vector
        for k in range(len(products)):
            for j in range(old):
                component = self._components[k][j]
                matrices[k, old, j] = component @ projection[:len(component)]
        self.reduced_matrices = matrices
        self._reduced_forces = np.column_stack((self._reduced_forces, (self.model.forces * self.model.scale) @ vector))

    def _add_to_space(self, vector):
        """Components of a vector in the basis of the residuals, that grows if it is necessary"""
        vector = np.array(vector, dtype=complex)
        reference, components = np.linalg.norm(vector), np.zeros(len(self._space), dtype=complex)
        for _ in range(2):
            step = self._space.conj() @ vector
            components += step
            vector -= self._space.T @ step
        norm = np.linalg.norm(vector)
        if norm > 1.0e-14 * reference:
            self._space = np.vstack((self._space, vector / norm))
            components = np.append(components, norm)
        return components

    # Use

    def _solve(self, parameters):
        parameters = tuple(np.atleast_1d(parameters).tolist())
        coefficients, force_coefficients = np.asarray(self.model.get_coefficients(parameters), dtype=complex), np.asarray(self.model.get_force_coefficients(parameters), dtype=complex)
        matrix = np.tensordot(coefficients, self.reduced_matrices, axes=1)
        return matrix, np.linalg.solve(matrix, force_coefficients @ self._reduced_forces), coefficients, force_coefficients

    def Solve(self, parameters):
        """Approximated solution, without the fixed dofs"""
        return self.model.scale * (self._solve(parameters)[1] @ self.basis)

    def Sweep(self, parameters, observation=None):
        """One row for each element of the list of parameters. observation: matrix whose rows multiply the solution without conjugation. Then the cost does not depend on the size of the complete problem"""
        reduced = (self.basis * self.model.scale).T if observation is None else np.atleast_2d(observation) @ (self.basis * self.model.scale).T
        return np.array([reduced @ self._solve(p)[1] for p in parameters])

    def _calculate_residual(self, solution, coefficients, force_coefficients):
        residual, force = np.zeros(len(self._space), dtype=complex), np.zeros(len(self._space), dtype=complex)
        for factor, components in zip(force_coefficients, self._force_components):
            force[:len(components)] += factor * components
        residual += force
        for k, factor in enumerate(coefficients):
            for value, components in zip(solution, self._components[k]):
                residual[:len(components)] -= factor * value * components
        return np.linalg.norm(residual), np.linalg.norm(force)

    def CalculateResidual(self, parameters):
        """Norm of the residual divided by the one of the force, in scaled coordinates"""
        if len(self.basis) == 0:
            return 1.0
        _, solution, coefficients, force_coefficients = self._solve(parameters)
        residual, force = self._calculate_residual(solution, coefficients, force_coefficients)
        return residual / force

    def EstimateError(self, parameters):
        """Estimation of the relative error: the norm of the residual by the one of the inverse of the matrix. The last one is the one of the reduced matrix, so it is not a strict bound. Use Verify to check it"""
        matrix, solution, coefficients, force_coefficients = self._solve(parameters)
        residual, _ = self._calculate_residual(solution, coefficients, force_coefficients)
        return residual / (np.linalg.svd(matrix, compute_uv=False)[-1] * np.linalg.norm(solution))

    def Verify(self, parameters):
        """Solves the complete problem for some parameters, better if they are not candidates. Returns the relative errors and their estimations. The norm is the one of the scaled coordinates"""
        errors, estimations = [], []
        for p in parameters:
            p = tuple(np.atleast_1d(p).tolist())
            reference, solution = self.model.Solve(p) / self.model.scale, self.Solve(p) / self.model.scale
            errors.append(np.linalg.norm(solution - reference) / np.linalg.norm(reference))
            estimations.append(self.EstimateError(p))
        return np.array(errors), np.array(estimations)
