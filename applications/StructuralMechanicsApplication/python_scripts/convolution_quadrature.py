"""Reaction of a linear medium in the time domain from its impedance in the domain of Laplace, with convolution quadrature.

    R_n = sum_k Z_k u_(n - k),    sum_k Z_k z^k = Z(d(z) / dt),    d(z) = 3/2 - 2 z + z^2 / 2

d(z) is the second order backward difference. The weights Z_k come from a discrete Fourier transform of the impedance Z(s) in some complex frequencies s, with positive real part. They are real. The displacements before the first step are zero.

C. Lubich, Convolution quadrature and discretized operational calculus I, Numerische Mathematik 52, 1988.
"""
import math

import numpy as np

import KratosMultiphysics as KM


def _get_circle(number_of_steps, tolerance):
    size = 2 * (number_of_steps + 1)
    return size, tolerance**(0.5 / (number_of_steps + 1))


def GetLaplacePoints(time_step, number_of_steps, tolerance=2.2e-16):
    """The complex frequencies in which the impedance is needed for the weights 0 to number_of_steps, for the codes of boundary elements. The other ones are the conjugated values"""
    size, radius = _get_circle(number_of_steps, tolerance)
    z = radius * np.exp(2.0j * math.pi * np.arange(size // 2 + 1) / size)
    return (1.5 - 2.0 * z + 0.5 * z**2) / time_step


def CalculateWeights(impedance, time_step, number_of_steps, tolerance=2.2e-16):
    """Weights Z_0 ... Z_N, with shape (N + 1, n, n).

    impedance: a function of s that gives a number or a matrix, or an array with the values in GetLaplacePoints (the same time step, number of steps and tolerance)
    The relative error is near the square root of the tolerance
    """
    size, radius = _get_circle(number_of_steps, tolerance)
    if callable(impedance):
        values = np.array([np.atleast_2d(np.asarray(impedance(s), dtype=complex)) for s in GetLaplacePoints(time_step, number_of_steps, tolerance)])
    else:
        values = np.asarray(impedance, dtype=complex)
        if values.ndim == 1: values = values[:, None, None]
        if len(values) != size // 2 + 1: raise Exception(f"There are {len(values)} values of the impedance, and {size // 2 + 1} are needed for {number_of_steps} steps")
    # Z_k r^k = mean of Z(s_l) exp(-2 pi i k l / L). With the conjugated values, it is the inverse real transform of conj(Z)
    weights = np.fft.irfft(values.conj(), n=size, axis=0)[:number_of_steps + 1]
    return weights / radius**np.arange(number_of_steps + 1)[:, None, None]


class RegularPart:
    """Z(s) = M s^2 + C s + K + rest. The time scheme of the structure integrates the first matrices, and the quadrature the rest"""

    def __init__(self, size, mass=None, damping=None, stiffness=None):
        create = lambda matrix: np.zeros((size, size)) if matrix is None else np.array(np.atleast_2d(matrix), dtype=float)
        self.mass, self.damping, self.stiffness = create(mass), create(damping), create(stiffness)

    def Calculate(self, s): return self.mass * s**2 + self.damping * s + self.stiffness

    def Subtract(self, impedance): return lambda s: np.atleast_2d(impedance(s)) - self.Calculate(s)

    @classmethod
    def Fit(cls, impedance, time_step, with_mass=True):
        """The limit of the impedance for high frequencies, by least squares in values of s larger than the ones of the time step"""
        points = np.geomspace(10.0, 1000.0, 9) / time_step
        values = np.array([np.atleast_2d(np.asarray(impedance(s), dtype=complex)).real for s in points])
        powers = [2, 1, 0] if with_mass else [1, 0]
        columns = np.column_stack([points**p for p in powers])
        scale = 1.0 / np.abs(columns).max(axis=1)
        solution = np.linalg.lstsq(columns * scale[:, None] / np.abs(columns * scale[:, None]).max(axis=0), values.reshape(len(points), -1) * scale[:, None], rcond=None)[0]
        solution = (solution / np.abs(columns * scale[:, None]).max(axis=0)[:, None]).reshape(len(powers), *values.shape[1:])
        # Without the rounding errors of the terms that do not exist
        total = np.abs(values[-1]).max()
        for p, matrix in zip(powers, solution): matrix[np.abs(matrix) * points[-1]**p < 1.0e-9 * total] = 0.0
        mass = solution[0] if with_mass else None
        return cls(values.shape[1], mass, solution[-2], solution[-1])


class Convolution:
    """Sum of the past, F_n = sum_(k = 1 ... n) Z_k u_(n - k).

    With a window w, only the first w weights are summed. The other ones are replaced by a recursion, Z_(w + 1 + j) = H A^j B, whose size does not grow with the time. It is a reduced model of the medium by the singular value decomposition of the
    Hankel matrix of the weights (S.Y. Kung, 1978), with its relative tolerance.
    """

    def __init__(self, weights, window=None, tolerance=1.0e-8, maximum_hankel_blocks=400):
        self.weights, self.size = weights, weights.shape[1]
        self.window = len(weights) - 1 if window is None else min(window, len(weights) - 1)
        self.history, self.number_of_steps, self.compression_error = [], 0, 0.0
        tail = weights[self.window + 1:]
        self._recursion = None
        if len(tail) > 1: self._compress(tail, tolerance, maximum_hankel_blocks)

    def _compress(self, tail, tolerance, maximum_hankel_blocks):
        n, rows = self.size, min(len(tail) // 2, maximum_hankel_blocks)
        matrix = np.block([[tail[i + j] for j in range(rows)] for i in range(rows + 1 if 2 * rows < len(tail) else rows)])
        left, values, right = np.linalg.svd(matrix, full_matrices=False)
        rank = max(int(np.count_nonzero(values > tolerance * values[0])), 1)
        root = np.sqrt(values[:rank])
        observability, controllability = left[:, :rank] * root, root[:, None] * right[:rank]
        transition = np.linalg.lstsq(observability[:-n], observability[n:], rcond=None)[0]
        if np.abs(np.linalg.eigvals(transition)).max() > 1.0 + 1.0e-6: KM.Logger.PrintWarning("Convolution", "The recursion for the old part of the history grows with the time. Use a larger window")
        self._recursion = (transition, controllability[:, :n], observability[:n])
        self._state = np.zeros(rank)
        approximation, state = np.empty_like(tail), self._recursion[1].copy()
        for k in range(len(tail)):
            approximation[k] = self._recursion[2] @ state
            state = transition @ state
        self.compression_error = float(np.linalg.norm(approximation - tail, axis=(1, 2)).sum() / np.linalg.norm(self.weights[1:], axis=(1, 2)).sum())
        if self.compression_error > 0.01: KM.Logger.PrintWarning("Convolution", f"The relative error of the compressed weights is {self.compression_error}. Use a larger window")

    @property
    def memory(self):
        """Numbers saved of the past"""
        return sum(u.size for u in self.history) + (0 if self._recursion is None else len(self._state))

    def CalculateForce(self):
        """Of the next step, without the term Z_0 u_n"""
        if self._recursion is None and self.number_of_steps >= len(self.weights): raise Exception(f"There are weights for {len(self.weights) - 1} steps, and the analysis has more")
        result = np.zeros(self.size)
        if self.history:
            past = np.array(self.history[::-1])
            result += np.einsum("kij,kj->i", self.weights[1:len(past) + 1], past)
        if self._recursion is not None: result += self._recursion[2] @ self._state
        return result

    def Append(self, displacement):
        """The displacement of a finished step"""
        self.history.append(np.array(displacement, dtype=float))
        self.number_of_steps += 1
        if len(self.history) > self.window:
            old = self.history.pop(0)
            if self._recursion is not None: self._state = self._recursion[0] @ self._state + self._recursion[1] @ old


# Impedances

def CreateDiskImpedance(shear_modulus, poisson_ratio, density, radius, directions=("horizontal", "horizontal", "vertical", "rocking", "rocking", "torsion")):
    """Impedance of a rigid disk on an elastic half-space, with the cone models: a diagonal matrix for some directions, by default the ones of X, Y, Z and the rotations.

    Translation: K (1 + t),  rotation: K (1 + t^2 / (3 (1 + t))),  with t = s z_0 / c. For Poisson ratios larger than 1/3 there is a mass of trapped soil in the vertical and rocking motions.
    The static stiffness is the exact one. The cones are an approximation in the other frequencies. The soil has no material damping.

    J.P. Wolf, Foundation Vibration Analysis Using Simple Physical Models, 1994.
    """
    g, v, r = shear_modulus, poisson_ratio, radius
    shear_velocity = math.sqrt(g / density)
    if not 0.0 <= v <= 0.5: raise Exception("The Poisson ratio must be between 0 and 0.5")
    velocity = shear_velocity * math.sqrt(2.0 * (1.0 - v) / (1.0 - 2.0 * v)) if v <= 1.0 / 3.0 else 2.0 * shear_velocity
    trapped = max(v - 1.0 / 3.0, 0.0) * density * r
    area, inertia = math.pi * r**2, 0.25 * math.pi * r**4
    data = {
        "horizontal" : (8.0 * g * r / (2.0 - v), math.pi / 8.0 * (2.0 - v) * r / shear_velocity, 0.0, False),
        "vertical"   : (4.0 * g * r / (1.0 - v), math.pi / 4.0 * (1.0 - v) * (velocity / shear_velocity)**2 * r / velocity, 2.4 * trapped * area, False),
        "rocking"    : (8.0 * g * r**3 / (3.0 * (1.0 - v)), 9.0 * math.pi / 32.0 * (1.0 - v) * (velocity / shear_velocity)**2 * r / velocity, 1.2 * trapped * inertia, True),
        "torsion"    : (16.0 * g * r**3 / 3.0, 9.0 * math.pi / 32.0 * r / shear_velocity, 0.0, True)}
    rows = [data[direction] for direction in directions]
    def impedance(s):
        result = np.zeros((len(rows), len(rows)), dtype=complex)
        for i, (stiffness, time, mass, is_rotation) in enumerate(rows):
            t = s * time
            result[i, i] = stiffness * (1.0 + (t**2 / (3.0 * (1.0 + t)) if is_rotation else t)) + mass * s**2
        return result
    return impedance
