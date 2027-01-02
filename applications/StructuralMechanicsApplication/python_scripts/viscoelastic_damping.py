import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.complex_modes import _multiply, _split


# Models of the modulus

class PronySeries:
    """E*(w) = E_inf + sum_i E_i i w tau_i / (1 + i w tau_i), which is the generalised Maxwell model in time: E(t) = E_inf + sum_i E_i exp(-t / tau_i). With one term it is the Zener model."""

    def __init__(self, long_term_modulus, moduli, times):
        self.long_term_modulus, self.moduli, self.times = float(long_term_modulus), np.atleast_1d(np.asarray(moduli, dtype=float)), np.atleast_1d(np.asarray(times, dtype=float))
        if len(self.moduli) != len(self.times): raise Exception("There are {} moduli and {} times.".format(len(self.moduli), len(self.times)))
        if (self.times <= 0.0).any() or (self.moduli < 0.0).any() or self.long_term_modulus < 0.0: raise Exception("The times of the Prony series must be positive, and the moduli cannot be negative.")

    def CalculateModulus(self, frequencies):
        """Complex modulus for some frequencies in Hz"""
        x = 2.0j * math.pi * np.multiply.outer(np.asarray(frequencies, dtype=float), self.times)
        return self.long_term_modulus + (x / (1.0 + x)) @ self.moduli

    def CalculateRelaxation(self, times):
        return self.long_term_modulus + np.exp(-np.divide.outer(np.asarray(times, dtype=float), self.times)) @ self.moduli

    def GetRatios(self):
        """Moduli of the branches relative to the long-term one, for example for VISCO_HYPERELASTIC_RATIOS with VISCO_HYPERELASTIC_TIMES = times"""
        return self.moduli / self.long_term_modulus

    @classmethod
    def Fit(cls, frequencies, moduli, times=None, terms_per_decade=1.0, with_long_term_modulus=True):
        """Moduli of the series for some data of the complex modulus, by nonnegative least squares of the relative error. By default the times cover the range of the frequencies"""
        frequencies, moduli = np.asarray(frequencies, dtype=float), np.asarray(moduli, dtype=complex)
        if (frequencies <= 0.0).any(): raise Exception("The frequencies of the data must be positive.")
        if times is None:
            first, last = (math.log10(1.0 / (2.0 * math.pi * f)) for f in (frequencies.max(), frequencies.min()))
            times = np.logspace(first, last, max(int(round((last - first) * terms_per_decade)) + 1, 1))
        times = np.asarray(times, dtype=float)
        x = 2.0j * math.pi * np.multiply.outer(frequencies, times)
        columns = x / (1.0 + x)
        if with_long_term_modulus: columns = np.column_stack((np.ones(len(frequencies)), columns))
        columns, data = columns / np.abs(moduli)[:, None], moduli / np.abs(moduli)
        solution = _solve_nonnegative_least_squares(np.vstack((columns.real, columns.imag)), np.concatenate((data.real, data.imag)))
        return cls(solution[0], solution[1:], times) if with_long_term_modulus else cls(0.0, solution, times)


class FractionalZener:
    """E*(w) = (E_0 + E_inf (i w tau)^alpha) / (1 + (i w tau)^alpha): four parameters are usually enough for many decades. See R.L. Bagley, P.J. Torvik, AIAA Journal 21(5), 1983."""

    def __init__(self, static_modulus, glassy_modulus, time, exponent):
        if not (0.0 <= static_modulus <= glassy_modulus and time > 0.0 and 0.0 < exponent <= 1.0): raise Exception("The fractional model needs 0 <= E_0 <= E_inf, a positive time and an exponent between 0 and 1.")
        self.static_modulus, self.glassy_modulus, self.time, self.exponent = static_modulus, glassy_modulus, time, exponent

    def CalculateModulus(self, frequencies):
        x = (2.0j * math.pi * np.asarray(frequencies, dtype=complex) * self.time)**self.exponent
        return (self.static_modulus + self.glassy_modulus * x) / (1.0 + x)

    @classmethod
    def Fit(cls, frequencies, moduli, maximum_iterations=200):
        """Least squares of the logarithm of the complex modulus, with the method of Levenberg and Marquardt"""
        frequencies, moduli = np.asarray(frequencies, dtype=float), np.asarray(moduli, dtype=complex)
        create = lambda p: cls(math.exp(p[0]), math.exp(p[0]) + math.exp(p[1]), math.exp(p[2]), 1.0 / (1.0 + math.exp(-p[3])))
        def residual(p):
            error = np.log(create(p).CalculateModulus(frequencies) / moduli)
            return np.concatenate((error.real, error.imag))
        loss = moduli.imag / moduli.real
        p = np.array([math.log(0.9 * moduli.real.min()), math.log(max(1.1 * moduli.real.max() - 0.9 * moduli.real.min(), 1.0e-3 * moduli.real.max())), -math.log(2.0 * math.pi * frequencies[np.argmax(loss)]), 0.5])
        error, factor = residual(p), 1.0e-2
        for _ in range(maximum_iterations):
            jacobian = np.array([(residual(p + step) - residual(p - step)) / 2.0e-6 for step in 1.0e-6 * np.eye(4)]).T
            gradient, matrix = jacobian.T @ error, jacobian.T @ jacobian
            while True:
                step = np.linalg.solve(matrix + factor * (np.diag(np.diag(matrix)) + 1.0e-12 * np.eye(4)), -gradient)
                if np.abs(step).max() < 3.0:
                    new_error = residual(p + step)
                    if new_error @ new_error <= error @ error: break
                factor *= 10.0
                if factor > 1.0e12: return create(p)
            p, error, factor = p + step, new_error, max(0.1 * factor, 1.0e-12)
            if np.abs(step).max() < 1.0e-10: break
        return create(p)


class MasterCurve:
    """A model of the modulus with the effect of the temperature: E*(f, T) = E*(a_T f, T_ref).

    shift: {"type" : "wlf", "C1", "C2", "reference_temperature"}, log10(a_T) = -C1 (T - T_ref) / (C2 + T - T_ref), or
           {"type" : "arrhenius", "activation_energy" (J/mol), "reference_temperature"} with temperatures in K, or
           {"type" : "table", "temperatures", "logarithms", "reference_temperature"}, with linear interpolation of log10(a_T)
    """

    def __init__(self, model, shift):
        self.model, self.shift = model, dict(shift)

    def CalculateShiftFactor(self, temperature):
        shift = self.shift
        difference = temperature - shift["reference_temperature"]
        if shift["type"] == "wlf":
            if shift["C2"] + difference <= 0.0: raise Exception("The temperature {} is under the range of the WLF equation.".format(temperature))
            return 10.0**(-shift["C1"] * difference / (shift["C2"] + difference))
        if shift["type"] == "arrhenius": return math.exp(shift["activation_energy"] / 8.314462618 * (1.0 / temperature - 1.0 / shift["reference_temperature"]))
        if shift["type"] == "table": return 10.0**np.interp(temperature, shift["temperatures"], shift["logarithms"])
        raise Exception('Unknown shift "{}". The options are "wlf", "arrhenius" and "table".'.format(shift["type"]))

    def CalculateModulus(self, frequencies, temperature=None):
        factor = 1.0 if temperature is None else self.CalculateShiftFactor(temperature)
        return self.model.CalculateModulus(np.asarray(frequencies, dtype=float) * factor)

    def AtTemperature(self, temperature):
        """The same model for only one temperature"""
        curve, result = self, type("ShiftedModel", (), {})()
        result.CalculateModulus = lambda frequencies: curve.CalculateModulus(frequencies, temperature)
        return result

    @staticmethod
    def FitShift(measurements, reference_temperature):
        """log10(a_T) of each temperature, from data {T : (frequencies, complex moduli)}, such that the curves are continuous. The ranges of the moduli of neighbour temperatures must overlap. Returns the settings of a "table" shift"""
        temperatures = sorted(measurements)
        if reference_temperature not in measurements: raise Exception("There is no data for the reference temperature {}.".format(reference_temperature))
        logarithms = {reference_temperature : 0.0}
        reference = temperatures.index(reference_temperature)
        def calculate_step(known, new):
            """Mean horizontal distance between the curves of the logarithm of the storage modulus"""
            (f1, e1), (f2, e2) = (tuple(np.asarray(x) for x in measurements[t]) for t in (known, new))
            x1, y1, x2, y2 = np.log10(f1), np.log10(e1.real), np.log10(f2), np.log10(e2.real)
            o1, o2 = np.argsort(y1), np.argsort(y2)
            first, last = max(y1.min(), y2.min()), min(y1.max(), y2.max())
            if last <= first: raise Exception("The data of the temperatures {} and {} do not overlap.".format(known, new))
            levels = np.linspace(first, last, 101)
            return np.mean(np.interp(levels, y1[o1], x1[o1]) - np.interp(levels, y2[o2], x2[o2]))
        for indices in (range(reference + 1, len(temperatures)), range(reference - 1, -1, -1)):
            previous = reference_temperature
            for i in indices:
                logarithms[temperatures[i]] = logarithms[previous] + calculate_step(previous, temperatures[i])
                previous = temperatures[i]
        return {"type" : "table", "reference_temperature" : reference_temperature, "temperatures" : temperatures, "logarithms" : [logarithms[t] for t in temperatures]}


def _solve_nonnegative_least_squares(matrix, vector):
    """Method of the active set. See C.L. Lawson, R.J. Hanson, Solving Least Squares Problems, 1974, chapter 23"""
    size = matrix.shape[1]
    solution, passive = np.zeros(size), np.zeros(size, dtype=bool)
    tolerance = 1.0e-13 * np.abs(matrix).sum(axis=0).max() * np.abs(vector).max()
    for _ in range(10 * size + 10):
        gradient = np.where(passive, -np.inf, matrix.T @ (vector - matrix @ solution))
        if passive.all() or gradient.max() <= tolerance: break
        passive[np.argmax(gradient)] = True
        while True:
            candidate = np.zeros(size)
            candidate[passive] = np.linalg.lstsq(matrix[:, passive], vector, rcond=None)[0]
            negative = passive & (candidate <= 0.0)
            if not negative.any(): break
            fraction = np.min(solution[negative] / np.maximum(solution[negative] - candidate[negative], 1.0e-300))
            solution = solution + fraction * (candidate - solution)
            passive &= solution > 1.0e-14 * np.abs(solution).max(initial=0.0)
            solution[~passive] = 0.0
        solution = candidate
    return solution


def AssignModulus(properties, model, frequencies):
    """Writes in the properties the tables of the storage modulus and the loss factor, for a list of frequencies in Hz. YOUNG_MODULUS is the modulus of the first frequency, if it is not defined"""
    moduli = model.CalculateModulus(frequencies)
    storage, loss = KM.PiecewiseLinearTable(), KM.PiecewiseLinearTable()
    for frequency, modulus in zip(frequencies, moduli):
        storage.AddRow(float(frequency), float(modulus.real))
        loss.AddRow(float(frequency), float(modulus.imag / modulus.real))
    properties.SetTable(SMA.FREQUENCY, KM.YOUNG_MODULUS, storage)
    properties.SetTable(SMA.FREQUENCY, SMA.LOSS_FACTOR, loss)
    if not properties.Has(KM.YOUNG_MODULUS): properties.SetValue(KM.YOUNG_MODULUS, float(moduli[0].real))


# Structures

class ViscoelasticStructure:
    """Linear dynamics in the frequency domain of a structure whose parts have a complex modulus.

    The parts are the elements of each Properties with LOSS_FACTOR, or with tables of LOSS_FACTOR or YOUNG_MODULUS with FREQUENCY (Hz), see ComplexModulusUtility. The stiffness of the structure is

        K*(w) = K + sum_m (E_m'(w) (1 + i eta_m(w)) / E_m - 1) K_m

    with the matrices computed once. The viscous damping of the elements is also used.
    """

    def __init__(self, model_part, use_viscous_damping=True):
        self.model_part, self.utility, self.parts = model_part, SMA.ModalBasisUtility(model_part), SMA.ComplexModulusUtility(model_part)
        self.number_of_parts = self.parts.NumberOfParts()
        assemble = self.utility.AssembleMatrix
        self.stiffness, self.mass = assemble(model_part, "stiffness"), assemble(model_part, "mass")
        self.damping = assemble(model_part, "damping") if use_viscous_damping else None
        self.part_stiffness = [assemble(self.parts.GetPart(i), "stiffness") for i in range(self.number_of_parts)]
        # In the free dofs
        self._matrices = [self.utility.Condense(matrix) for matrix in [self.stiffness, self.mass] + ([self.damping] if use_viscous_damping else []) + self.part_stiffness]
        self._combination = None

    def GetFactors(self, frequency):
        """E*(f) / E of each part"""
        return np.array([complex(*self.parts.CalculateFactor(i, 2.0 * math.pi * frequency)) for i in range(self.number_of_parts)])

    def _get_coefficients(self, frequency):
        w = 2.0 * math.pi * frequency
        return [1.0 + 0.0j, -w**2 + 0.0j] + ([1.0j * w] if self.damping is not None else []) + [complex(factor - 1.0) for factor in self.GetFactors(frequency)]

    def _factorise(self, coefficients):
        if self._combination is None:
            import KratosMultiphysics.LinearSolversApplication as LinearSolvers
            self._combination = LinearSolvers.ComplexMatrixCombination(self._matrices)
        return self._combination.Factorize(coefficients)

    def _condense(self, vector):
        real, imaginary = _split(np.asarray(vector, dtype=complex))
        return np.array(self.utility.CondenseVector(real)) + 1.0j * np.array(self.utility.CondenseVector(imaginary))

    def _expand(self, vector):
        real, imaginary = _split(np.asarray(vector, dtype=complex))
        return np.array(self.utility.ExpandVector(real)) + 1.0j * np.array(self.utility.ExpandVector(imaginary))

    def CalculateHarmonicResponse(self, frequencies, force, basis=None):
        """Complex amplitudes of all the dofs, one row for each frequency (Hz), for the force F exp(i w t).

        basis: vectors in rows, for example the ones of CreateBasis. The system is then only solved in its space
        """
        frequencies, force = np.atleast_1d(np.asarray(frequencies, dtype=float)), np.asarray(force, dtype=complex)
        result = []
        if basis is None:
            right_hand_side = self._condense(force)
            for frequency in frequencies:
                if not self._factorise(self._get_coefficients(frequency)): raise Exception("The matrix of the frequency {} Hz is singular.".format(frequency))
                result.append(self._expand(self._combination.Solve(right_hand_side)))
        else:
            matrices = [self.stiffness, self.mass] + ([self.damping] if self.damping is not None else []) + self.part_stiffness
            reduced = [basis @ np.array([np.array(_multiply(matrix, vector)) for vector in basis]).T for matrix in matrices]
            right_hand_side = basis @ force
            for frequency in frequencies: result.append(np.linalg.solve(sum(c * m for c, m in zip(self._get_coefficients(frequency), reduced)), right_hand_side) @ basis)
        return np.array(result)

    # Estimation with the strain energy

    def CalculateModalDamping(self, basis, maximum=None, other_loss_factors=None):
        """Damping ratio of each real mode of a ModalBasis: z_i = eta_i / 2, where eta_i is the mean of the loss factors, with the strain energy of the parts as weight (modal strain energy method).

        The loss factor and the modulus are the ones of the frequency of the mode. The energy of each part is relative to its modulus at that frequency, and so is the total one.
        maximum: upper limit of z, for example 0.3 in some codes for the soil-structure interaction
        other_loss_factors: pairs (matrix, loss factor) for more parts, such as springs of the soil. The matrices are the ones of ModalBasisUtility.AssembleMatrix
        """
        energy = lambda matrix, mode: mode @ np.array(_multiply(matrix, mode))
        ratios = []
        for frequency, mode in zip(basis.frequencies, basis.modes):
            factors, parts = self.GetFactors(frequency), np.array([energy(matrix, mode) for matrix in self.part_stiffness])
            total = energy(self.stiffness, mode) + (factors.real - 1.0) @ parts
            dissipated = factors.imag @ parts + sum(factor * energy(matrix, mode) for matrix, factor in (other_loss_factors or []))
            ratio = 0.5 * dissipated / total if total > 0.0 else 0.0
            ratios.append(ratio if maximum is None else min(ratio, maximum))
        return np.array(ratios)

    # Modes

    def _solve_real_modes(self, factors, number_of_modes, shift_frequency):
        import KratosMultiphysics.LinearSolversApplication as LinearSolvers
        offset = len(self._matrices) - self.number_of_parts
        stiffness = SMA.ModalBasisUtility.CombineMatrices([self._matrices[0]] + self._matrices[offset:], [1.0] + [float(factor - 1.0) for factor in factors])
        zero = KM.CompressedMatrix(stiffness.Size1(), stiffness.Size1())
        zero.Compress()
        settings = KM.Parameters("""{"shift" : [0.0, 0.0]}""")
        settings["shift"].SetVector(KM.Vector([0.0, 2.0 * math.pi * shift_frequency]))
        settings.AddInt("number_of_eigenvalues", min(2 * number_of_modes + (2 if shift_frequency == 0.0 else 0), 2 * stiffness.Size1()))
        values, vectors, _ = LinearSolvers.QuadraticEigenvalueSolver(settings).Solve(stiffness, zero, self._matrices[1])
        order = [i for i in np.argsort(np.abs(values), kind="stable") if values[i].imag > 0.0]
        modes = []
        for i in order:
            vector = vectors[:, i] / vectors[np.argmax(np.abs(vectors[:, i])), i]
            modes.append(vector.real)
        return np.abs(values[order]), np.array(modes)

    def CalculateModes(self, number_of_modes, maximum_iterations=50, tolerance=1.0e-10, use_complex_modes=True, energy_factor=None, initial_shift_frequency=0.0):
        """Modes of the nonlinear eigenvalue problem (K*(w) - l M) x = 0, one by one: the modulus of each mode is the one of its own frequency.

        First with a real stiffness, K' + b K'', where K*(w) = K' + i K'' and b = energy_factor. By default b = trace(K'') / trace(K'), which improves the real modes with strong damping. The n-th mode is the n-th one of the
        matrix of its own frequency. Then, with use_complex_modes, the complex mode is found from it, by inverse iteration, with w = sqrt(Re(l)).

        initial_shift_frequency: for structures with rigid motions, which need a small value
        Returns a ViscoelasticModes.
        """
        offset = len(self._matrices) - self.number_of_parts
        trace = lambda matrix: float(np.sum([matrix[i, i] for i in range(matrix.Size1())]))
        traces = [trace(matrix) for matrix in [self._matrices[0]] + self._matrices[offset:]]
        def get_real_factors(frequency):
            factors = self.GetFactors(frequency)
            real, imaginary = traces[0] + sum((f.real - 1.0) * t for f, t in zip(factors, traces[1:])), sum(f.imag * t for f, t in zip(factors, traces[1:]))
            b = imaginary / real if energy_factor is None else energy_factor
            return factors.real + b * factors.imag

        eigenvalues, modes, residuals, frequency = [], [], [], initial_shift_frequency
        for i in range(number_of_modes):
            vector = None
            for iteration in range(maximum_iterations):
                values, vectors = self._solve_real_modes(get_real_factors(frequency), i + 1, initial_shift_frequency)
                if len(values) <= i: raise Exception("There are only {} modes.".format(len(values)))
                previous, frequency, vector = frequency, values[i] / (2.0 * math.pi), vectors[i]
                if abs(frequency - previous) <= (1.0e-4 if use_complex_modes else tolerance) * frequency: break
            else: raise Exception("The frequency of the mode {} has not converged in {} iterations.".format(i + 1, maximum_iterations))
            value, mode, residual = self._refine(vector, frequency, maximum_iterations, tolerance, use_complex_modes)
            eigenvalues.append(value)
            modes.append(self._expand(mode))
            residuals.append(residual)
        return ViscoelasticModes(self, np.array(eigenvalues), np.array(modes), np.array(residuals))

    def _multiply_condensed(self, index, vector):
        real, imaginary = _split(np.asarray(vector, dtype=complex))
        return np.array(_multiply(self._matrices[index], real)) + 1.0j * np.array(_multiply(self._matrices[index], imaginary))

    def _refine(self, vector, frequency, maximum_iterations, tolerance, use_complex_modes):
        offset = len(self._matrices) - self.number_of_parts
        vector = np.asarray(vector, dtype=complex)
        def multiply_stiffness(x, f): return self._multiply_condensed(0, x) + sum((factor - 1.0) * self._multiply_condensed(offset + k, x) for k, factor in enumerate(self.GetFactors(f)))
        def calculate_quotient(x):
            """Eigenvalue of the vector, with the modulus of its own frequency"""
            f, mass = frequency, x @ self._multiply_condensed(1, x)
            for _ in range(maximum_iterations):
                value = (x @ multiply_stiffness(x, f)) / mass
                previous, f = f, math.sqrt(max(value.real, 0.0)) / (2.0 * math.pi)
                if abs(f - previous) <= 1.0e-14 * f: break
            return value, f
        def calculate_residual(x, value, f):
            stiffness, mass = multiply_stiffness(x, f), self._multiply_condensed(1, x)
            return np.linalg.norm(stiffness - value * mass) / np.linalg.norm(stiffness)
        value, f = calculate_quotient(vector)
        if use_complex_modes:
            residual = calculate_residual(vector, value, f)
            for _ in range(maximum_iterations):
                if residual <= tolerance: break
                coefficients = self._get_coefficients(f)
                coefficients[1] = -value
                if self.damping is not None: coefficients[2] = 0.0j
                if not self._factorise(coefficients): break # It already is the eigenvalue
                new_vector = self._combination.Solve(self._multiply_condensed(1, vector))
                new_vector /= np.abs(new_vector).max()
                new_value, new_f = calculate_quotient(new_vector)
                new_residual = calculate_residual(new_vector, new_value, new_f)
                if not new_residual < residual and residual < 1.0e-6: break # Rounding errors
                vector, value, f, residual = new_vector, new_value, new_f, new_residual
        return value, vector / vector[np.argmax(np.abs(vector))], calculate_residual(vector, value, f)

    def CreateBasis(self, modes, force=None):
        """Real orthonormal vectors in rows with the space of the modes, and of the static response to the force with the modulus of zero frequency"""
        vectors = [part for mode in modes.modes for part in ((mode.real, mode.imag) if np.abs(mode.imag).max() > 1.0e-9 * np.abs(mode.real).max() else (mode.real,))]
        if force is not None:
            static = self.CalculateHarmonicResponse([0.0], force)[0]
            vectors += [part for part in (static.real, static.imag) if np.abs(part).max() > 1.0e-12 * np.abs(static).max()]
        vectors = np.array([vector / np.linalg.norm(vector) for vector in vectors])
        _, values, basis = np.linalg.svd(vectors, full_matrices=False)
        return basis[values > 1.0e-8 * values[0]]


class ViscoelasticModes:
    """Modes of ViscoelasticStructure.CalculateModes: eigenvalues l = w^2 (1 + i eta), and modes in rows, equal to 1 in their largest component. The viscous damping of the elements is not in them."""

    def __init__(self, structure, eigenvalues, modes, residuals):
        self.structure, self.eigenvalues, self.modes, self.residuals = structure, eigenvalues, modes, residuals

    @property
    def frequencies(self):
        return np.sqrt(self.eigenvalues.real) / (2.0 * math.pi)

    @property
    def loss_factors(self):
        return self.eigenvalues.imag / self.eigenvalues.real

    @property
    def damping_ratios(self):
        """Equivalent viscous damping, the one with the same amplitude in the resonance"""
        return 0.5 * self.loss_factors

    def GetTable(self):
        lines = ["{:>5s} {:>14s} {:>12s} {:>12s}".format("Mode", "Frequency", "Loss factor", "Residual")]
        for i, values in enumerate(zip(self.frequencies, self.loss_factors, self.residuals)): lines.append("{:5d} {:14.6g} {:12.5g} {:12.2e}".format(i + 1, *values))
        return "\n".join(lines)
