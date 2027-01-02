import math
import os

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA


def _split(vectors):
    """Real and imaginary parts as Kratos vectors"""
    return KM.Vector(np.ascontiguousarray(vectors.real, dtype=float)), KM.Vector(np.ascontiguousarray(vectors.imag, dtype=float))


def _multiply(matrix, vector):
    """Product of a sparse matrix and a real vector"""
    vector = vector if isinstance(vector, KM.Vector) else KM.Vector(vector)
    result = KM.Vector(matrix.Size1(), 0.0)
    KM.UblasSparseSpace().Mult(matrix, vector, result)
    return result


class ComplexModes:
    """Modes of a structure with any viscous damping: (l^2 M + l C + K) x = 0.

    They are needed with concentrated dampers or materials of different damping, when the damping matrix is not diagonal in the real modes. The dofs of a mode do not have the same phase.

    - eigenvalues: l, with positive imaginary part (the modes are conjugated pairs, and only one of each pair is here), or real, in the overcritical modes. They are sorted by |l|
    - modes: one complex vector in each row, with one component for each dof of ModalBasisUtility
    - left_modes: y, equal to the modes if the matrices are symmetric. The normalisation is y_i^T (2 l_i M + C) x_i = 1, and it is zero for two different modes, with (l_i + l_j) in place of 2 l_i
    - residuals: |(l^2 M + l C + K) x| / ((|l|^2 |M| + |l| |C| + |K|) |x|)

    The frequency is |l| / (2 pi) and the damping ratio is -Re(l) / |l|.

    Use Compute, which solves the problem with the complete matrices (it needs LinearSolversApplication), or Project, which is a small problem in the space of some real modes.

    Reference: F. Tisseur, K. Meerbergen, The quadratic eigenvalue problem, SIAM Review 43(2), 2001.
    """

    def __init__(self, utility, damping, eigenvalues, modes, left_modes, residuals, mass=None, stiffness=None):
        """damping, mass, stiffness: matrices with all the dofs. By default the mass and the stiffness of the utility"""
        self.utility, self.damping, self.mass, self.stiffness = utility, damping, mass, stiffness
        # A real value has a small imaginary part because of the rounding errors
        eigenvalues = np.where(np.abs(eigenvalues.imag) < 1.0e-9 * np.abs(eigenvalues), eigenvalues.real, eigenvalues)
        order = [i for i in np.argsort(np.abs(eigenvalues), kind="stable") if eigenvalues[i].imag >= 0.0]
        self.eigenvalues, self.modes, self.residuals = eigenvalues[order], modes[order], residuals[order]
        self._normalise(left_modes[order])

    # Construction

    @classmethod
    def Compute(cls, model, number_of_modes, shift_frequency=0.0, damping=None, stiffness=None, mass=None, tolerance=1.0e-10):
        """Modes whose frequency is the nearest to a value, in Hz.

        model: a model part, or its ModalBasisUtility
        shift_frequency: if the structure has rigid motions it must not be zero
        damping, stiffness, mass: matrices of ModalBasisUtility.AssembleMatrix, if they are not the ones of all the model part. They can be not symmetric
        """
        import KratosMultiphysics.LinearSolversApplication as LinearSolvers
        utility, model_part = cls._get_utility(model)
        matrices = [stiffness, damping, mass]
        for i, name in enumerate(("stiffness", "damping", "mass")):
            if matrices[i] is None: matrices[i] = cls._assemble(model_part, utility, name)
        condensed = [utility.Condense(matrix) for matrix in matrices]
        size, requested = condensed[0].Size1(), 2 * number_of_modes + 2
        is_symmetric = cls._check_symmetry(condensed)
        settings = KM.Parameters("""{"shift" : [0.0, 0.0]}""")
        settings["shift"].SetVector(KM.Vector([0.0, 2.0 * math.pi * shift_frequency]))
        settings.AddDouble("tolerance", tolerance)
        while True:
            requested = min(requested, 2 * size)
            settings.RemoveValue("number_of_eigenvalues")
            settings.AddInt("number_of_eigenvalues", requested)
            eigenvalues, vectors, residuals = LinearSolvers.QuadraticEigenvalueSolver(settings.Clone()).Solve(*condensed)
            # The ones with positive imaginary part, from the nearest
            positions = [i for i in range(len(eigenvalues)) if eigenvalues[i].imag > -1.0e-9 * abs(eigenvalues[i])]
            oscillations = [i for i in positions if eigenvalues[i].imag > 1.0e-9 * abs(eigenvalues[i])]
            if len(oscillations) >= number_of_modes or len(eigenvalues) < requested or requested == 2 * size: break
            requested *= 2
        if len(oscillations) >= number_of_modes:
            last = oscillations[number_of_modes - 1]
            positions = [i for i in positions if i <= last]
        if not is_symmetric:
            left_values, left_vectors, _ = LinearSolvers.QuadraticEigenvalueSolver(settings.Clone()).Solve(*condensed, transpose=True)
        else:
            left_values, left_vectors = eigenvalues, vectors
        lefts, used = [], set()
        for i in positions:
            options = [j for j in np.argsort(np.abs(left_values - eigenvalues[i]), kind="stable") if j not in used]
            if not options or abs(left_values[options[0]] - eigenvalues[i]) > 1.0e-5 * abs(eigenvalues[i]): raise Exception("The left mode of the eigenvalue {} has not been found.".format(eigenvalues[i]))
            used.add(options[0])
            lefts.append(options[0])
        expand = lambda columns, selected: np.array([cls._apply(utility.ExpandVector, columns[:, i]) for i in selected]).reshape(len(selected), utility.GetNumberOfDofs())
        modes = expand(vectors, positions)
        return cls(utility, matrices[1], eigenvalues[positions], modes, modes if is_symmetric else expand(left_vectors, lefts), residuals[positions], mass, stiffness)

    @classmethod
    def Project(cls, basis, damping=None, modal_damping=None):
        """Modes as combinations of the ones of a ModalBasis, which can have also static modes, for example for the forces of the dampers.

        damping: matrix of ModalBasisUtility.AssembleMatrix. By default the one of the model part
        modal_damping: additional damping ratio of each real mode
        """
        utility = basis.utility
        if damping is None: damping = cls._assemble(basis.model_part, utility, "damping")
        scaled = basis.modes / np.sqrt(basis.generalised_masses)[:, None]
        stiffness = scaled @ np.array([basis.MultiplyStiffness(mode) for mode in scaled]).T
        reduced_damping = scaled @ np.array([np.array(_multiply(damping, mode)) for mode in scaled]).T
        if modal_damping is not None: reduced_damping = reduced_damping + np.diag(2.0 * np.broadcast_to(modal_damping, (len(scaled),)) * basis.angular_frequencies)
        number = len(scaled)
        problem = np.block([[np.zeros((number, number)), np.eye(number)], [-stiffness, -reduced_damping]])
        eigenvalues, vectors = np.linalg.eig(problem)
        left_values, left_vectors = np.linalg.eig(np.block([[np.zeros((number, number)), np.eye(number)], [-stiffness.T, -reduced_damping.T]]))
        modes, lefts, used = [], [], set()
        for value, vector in zip(eigenvalues, vectors[:number].T):
            j = next(j for j in np.argsort(np.abs(left_values - value), kind="stable") if j not in used)
            used.add(j)
            modes.append(vector @ scaled)
            lefts.append(left_vectors[:number, j] @ scaled)
        result = cls(utility, damping, eigenvalues, np.array(modes), np.array(lefts), np.zeros(len(eigenvalues)))
        result.residuals = result._calculate_residuals()
        return result

    @staticmethod
    def _get_utility(model):
        if isinstance(model, SMA.ModalBasisUtility): return model, None
        return SMA.ModalBasisUtility(model), model

    @staticmethod
    def _assemble(model_part, utility, name):
        if model_part is None: raise Exception('Give the "{}" matrix, or the model part.'.format(name))
        return utility.AssembleMatrix(model_part, name)

    @staticmethod
    def _check_symmetry(matrices):
        generator = np.random.default_rng(0)
        a, b = (KM.Vector(generator.standard_normal(matrices[0].Size1())) for _ in range(2))
        for matrix in matrices:
            first, second = np.array(_multiply(matrix, b)), np.array(_multiply(matrix, a))
            if abs(np.array(a) @ first - np.array(b) @ second) > 1.0e-10 * (np.abs(np.array(a)) @ np.abs(first) + np.abs(np.array(b)) @ np.abs(second)): return False
        return True

    @staticmethod
    def _apply(function, vector):
        """A linear function of real vectors with a complex one"""
        real, imaginary = _split(np.asarray(vector, dtype=complex))
        return np.array(function(real)) + 1.0j * np.array(function(imaginary))

    def MultiplyMass(self, vector):
        return self._apply(self.utility.MultiplyMass if self.mass is None else lambda v: _multiply(self.mass, v), vector)

    def MultiplyStiffness(self, vector):
        return self._apply(self.utility.MultiplyStiffness if self.stiffness is None else lambda v: _multiply(self.stiffness, v), vector)

    def MultiplyDamping(self, vector):
        return self._apply(lambda v: _multiply(self.damping, v), vector)

    def _normalise(self, left_modes):
        number, size = len(self.eigenvalues), self.modes.shape[1]
        self.left_modes = np.array(left_modes, dtype=complex)
        self.modes = np.array(self.modes, dtype=complex)
        for mode in self.modes: mode /= np.abs(mode).max()
        for mode in self.left_modes: mode /= np.abs(mode).max()
        # Repeated eigenvalues are together
        groups = []
        for i, value in enumerate(self.eigenvalues):
            group = next((group for group in groups if abs(self.eigenvalues[group[0]] - value) < 1.0e-7 * abs(value)), None)
            if group is None: groups.append([i])
            else: group.append(i)
        mass = np.array([self.MultiplyMass(mode) for mode in self.modes]).reshape(number, size)
        damping = np.array([self.MultiplyDamping(mode) for mode in self.modes]).reshape(number, size)
        for group in groups:
            value = self.eigenvalues[group[0]]
            gram = self.left_modes[group] @ (2.0 * value * mass[group] + damping[group]).T
            scale = np.abs(self.left_modes[group]) @ np.abs(2.0 * value * mass[group]).T
            if abs(np.linalg.det(gram / np.sqrt(np.outer(np.diag(scale), np.diag(scale))))) < 1.0e-6**len(group):
                raise Exception("The mode of the eigenvalue {:.6g} has critical damping, and it cannot be normalised. Change slightly the damping.".format(value))
            if len(group) == 1:
                # The same factor for both, so they are still equal with symmetric matrices
                factor = np.sqrt(gram[0, 0])
                self.modes[group[0]] /= factor
                self.left_modes[group[0]] /= factor
            else:
                self.left_modes[group] = np.linalg.solve(gram, self.left_modes[group])

    def _calculate_residuals(self):
        fixed = np.array(self.utility.GetFixedDofs()) > 0.5
        result = []
        for value, mode in zip(self.eigenvalues, self.modes):
            parts = [value**2 * self.MultiplyMass(mode), value * self.MultiplyDamping(mode), self.MultiplyStiffness(mode)]
            reduced = [self._apply(self.utility.CondenseVector, np.where(fixed, 0.0, part)) for part in parts]
            result.append(np.linalg.norm(sum(reduced)) / sum(np.linalg.norm(part) for part in reduced))
        return np.array(result)

    # Results

    @property
    def number_of_modes(self):
        return len(self.eigenvalues)

    @property
    def frequencies(self):
        """|l| / (2 pi), in Hz. Without damping it is the same one"""
        return np.abs(self.eigenvalues) / (2.0 * math.pi)

    @property
    def damped_frequencies(self):
        """Im(l) / (2 pi), in Hz, the one of the free oscillations. It is zero in the overcritical modes"""
        return self.eigenvalues.imag / (2.0 * math.pi)

    @property
    def damping_ratios(self):
        return -self.eigenvalues.real / np.abs(self.eigenvalues)

    def _sum_pairs(self, coefficients, conjugated):
        """sum_i c_i x_i, with the conjugated modes"""
        oscillates = self.eigenvalues.imag > 0.0
        return coefficients @ self.modes + conjugated[..., oscillates] @ np.conj(self.modes[oscillates])

    def CalculateFreeResponse(self, times, displacement=None, velocity=None):
        """Motion from some initial values of all the dofs. One row for each time. It is exact with all the modes of the model"""
        zero = np.zeros(self.modes.shape[1])
        displacement, velocity = zero if displacement is None else np.asarray(displacement, dtype=float), zero if velocity is None else np.asarray(velocity, dtype=float)
        mass_displacement, others = self.MultiplyMass(displacement), self.MultiplyDamping(displacement) + self.MultiplyMass(velocity)
        initial = self.eigenvalues * (self.left_modes @ mass_displacement) + self.left_modes @ others
        coefficients = initial * np.exp(np.multiply.outer(np.asarray(times, dtype=float), self.eigenvalues))
        return self._sum_pairs(coefficients, np.conj(coefficients)).real

    def CalculateHarmonicResponse(self, frequencies, force):
        """Complex amplitudes for the force F exp(i w t), one row for each frequency in Hz"""
        w = 2.0j * math.pi * np.asarray(frequencies, dtype=float)
        force = np.asarray(force, dtype=complex)
        coefficients = (self.left_modes @ force) / (w[:, None] - self.eigenvalues)
        conjugated = (np.conj(self.left_modes) @ force) / (w[:, None] - np.conj(self.eigenvalues))
        return self._sum_pairs(coefficients, conjugated)

    def GetPhases(self, index):
        """Phase of each dof in degrees, between -180 and 180, with respect to the one with the largest amplitude. Real modes only have 0 and 180. It is nan in the dofs without motion"""
        mode = self.modes[index]
        largest = np.argmax(np.abs(mode))
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(np.abs(mode) > 1.0e-9 * np.abs(mode[largest]), np.degrees(np.angle(mode / mode[largest])), np.nan)

    def GetFrame(self, index, phase, scale=1.0):
        """Displacements of a mode at one phase (degrees) of its oscillation, without its decay. "scale" is the largest amplitude"""
        mode = self.modes[index]
        return (mode * scale / mode[np.argmax(np.abs(mode))] * np.exp(1.0j * math.radians(phase))).real

    def WriteAnimation(self, model_part, index, output_path, number_of_frames=24, scale=1.0, variables=("DISPLACEMENT",)):
        """VTK files with one period of the oscillation, which can be animated in ParaView. The values of the nodes do not change at the end. Returns the names of the files"""
        settings = KM.Parameters("""{"output_sub_model_parts" : false, "save_output_files_in_folder" : true}""")
        settings.AddString("model_part_name", model_part.FullName())
        settings.AddString("output_path", output_path)
        settings.AddStringArray("nodal_solution_step_data_variables", [name for name in variables if model_part.HasNodalSolutionStepVariable(KM.KratosGlobals.GetVariable(name))])
        solution, files = self.utility.GetSolution(), []
        os.makedirs(output_path, exist_ok=True)
        output = KM.VtkOutput(model_part, settings)
        try:
            for frame in range(number_of_frames):
                self.utility.SetSolution(KM.Vector(self.GetFrame(index, 360.0 * frame / number_of_frames, scale)))
                files.append("mode_{}_frame_{}".format(index + 1, frame))
                output.PrintOutput(files[-1])
        finally:
            self.utility.SetSolution(solution)
        return files

    def GetTable(self):
        lines = ["{:>5s} {:>14s} {:>14s} {:>12s} {:>12s}".format("Mode", "Frequency", "Damped freq.", "Damping", "Residual")]
        for i, values in enumerate(zip(self.frequencies, self.damped_frequencies, self.damping_ratios, self.residuals)): lines.append("{:5d} {:14.6g} {:14.6g} {:12.4%} {:12.2e}".format(i + 1, *values))
        return "\n".join(lines)
