"""Comparison of computed and measured modes, and estimation of motions and forces from a few measured points"""
import math

import numpy as np


def CalculateMAC(first_modes, second_modes, weight=None):
    """Modal assurance criterion |a^H W b|^2 / (a^H W a b^H W b) of each pair of modes. R.J. Allemang, D.L. Brown, A correlation coefficient for modal vector analysis, IMAC I, 1982.

    The modes are the rows, and they can be complex. "weight" is a matrix, or a function that multiplies a vector by it, as ModalBasis.MultiplyMass. With the mass the modes of one model are orthogonal.
    """
    a, b = np.atleast_2d(first_modes), np.atleast_2d(second_modes)
    if a.shape[1] != b.shape[1]: raise ValueError("The modes have {} and {} components.".format(a.shape[1], b.shape[1]))

    def multiply(vectors):
        if weight is None: return vectors
        if not callable(weight): return vectors @ np.asarray(weight).T
        real = np.array([weight(vector) for vector in vectors.real])
        return real + 1.0j * np.array([weight(vector) for vector in vectors.imag]) if np.iscomplexobj(vectors) else real
    weighted_a, weighted_b = multiply(a), multiply(b)
    norms_a, norms_b = np.einsum("ij,ij->i", a.conj(), weighted_a).real, np.einsum("ij,ij->i", b.conj(), weighted_b).real
    if np.any(norms_a <= 0.0) or np.any(norms_b <= 0.0): raise ValueError("One of the modes is zero in all the components.")
    return np.abs(a.conj() @ weighted_b.T)**2 / np.outer(norms_a, norms_b)


def PairModes(mac, minimum=0.6):
    """List of (row, column) with the modes that correspond to each other, sorted by the row. It takes the largest value of the matrix, removes its row and its column, and continues until the largest one is under the minimum"""
    mac, pairs = np.array(mac, dtype=float), []
    while mac.size > 0:
        i, j = np.unravel_index(np.argmax(mac), mac.shape)
        if mac[i, j] < max(minimum, 1.0e-12): break
        pairs.append((int(i), int(j)))
        mac[i, :] = mac[:, j] = -1.0
    return sorted(pairs)


class RegularisedSolver:
    """Least squares |A x - y|^2 + r |x|^2, with the singular values of A. The regularisation is relative to the square of the largest singular value.

    With "truncated_svd" the singular values lower than sqrt(r) multiplied by the largest one are not used. See P.C. Hansen, Rank-deficient and discrete ill-posed problems, SIAM, 1998.
    """

    def __init__(self, matrix, method="tikhonov"):
        if method not in ("tikhonov", "truncated_svd"): raise ValueError("The method must be \"tikhonov\" or \"truncated_svd\".")
        self.matrix, self.method = np.atleast_2d(matrix), method
        self.u, self.s, self.vh = np.linalg.svd(self.matrix, full_matrices=False)
        if self.s[0] == 0.0: raise ValueError("The matrix is zero: the measured points do not see the unknowns.")

    def GetFilters(self, regularisation):
        limit = max(regularisation, (np.finfo(float).eps * max(self.matrix.shape))**2) * self.s[0]**2
        if self.method == "truncated_svd" or regularisation <= 0.0: return np.where(self.s**2 > limit, 1.0, 0.0)
        return self.s**2 / (self.s**2 + limit)

    def _GetInverse(self, regularisation):
        filters = self.GetFilters(regularisation)
        return filters, np.divide(filters, self.s, out=np.zeros(len(self.s)), where=filters > 0.0)

    def Solve(self, values, regularisation=0.0):
        return self.vh.conj().T @ (self._GetInverse(regularisation)[1] * (self.u.conj().T @ np.asarray(values)))

    def EstimateNoise(self, values, regularisation=0.0):
        """Standard deviation of the noise, from the residual. It needs more values than unknowns"""
        values = np.asarray(values)
        free = len(values) - self.GetFilters(regularisation).sum()
        if free < 0.5: raise ValueError("The noise cannot be estimated, because there are not more values than unknowns.")
        return np.linalg.norm(self.matrix @ self.Solve(values, regularisation) - values) / math.sqrt(free)

    def GetCovariance(self, noise, regularisation=0.0):
        """Covariance of the solution caused by independent noise. The error of the regularisation is not in it"""
        factors = self._GetInverse(regularisation)[1] * noise
        root = self.vh.conj().T * factors
        return root @ root.conj().T

    def SelectRegularisation(self, values, candidates=None):
        """Generalised cross-validation. G.H. Golub, M. Heath, G. Wahba, Technometrics 21, 1979"""
        values = np.asarray(values)
        candidates = np.logspace(-14.0, 0.0, 57) if candidates is None else np.asarray(candidates)
        scores = []
        for candidate in candidates:
            free = len(values) - self.GetFilters(candidate).sum()
            scores.append(np.linalg.norm(self.matrix @ self.Solve(values, candidate) - values)**2 / free**2 if free > 1.0e-8 else math.inf)
        return float(candidates[int(np.argmin(scores))])


class ModalExpansion:
    """Motion of all the dofs from the one of some sensors, as a combination of modes: q = argmin |P Phi q - y|^2 + r |q|^2, u = Phi q.

    "sensor_modes" (one row per mode, one column per sensor) are the values of the sensors in the modes, for example the ones of CalculateSensorModes in SystemIdentificationApplication.
    """

    def __init__(self, modes, sensor_modes, regularisation=0.0, method="tikhonov"):
        self.modes, self.sensor_modes, self.regularisation = np.atleast_2d(modes), np.atleast_2d(sensor_modes), regularisation
        if len(self.modes) != len(self.sensor_modes): raise ValueError("The number of modes is not the same in the structure and in the sensors.")
        if regularisation <= 0.0 and self.sensor_modes.shape[1] < len(self.modes): raise ValueError("There are {} modes and only {} sensors. Use less modes or a regularisation.".format(*self.sensor_modes.shape))
        self.solver = RegularisedSolver(self.sensor_modes.T, method)

    def CalculateCoordinates(self, values):
        return self.solver.Solve(values, self.regularisation)

    def Expand(self, values):
        return self.CalculateCoordinates(values) @ self.modes

    def EstimateError(self, values, noise=None):
        """Standard deviation of each dof. Without the noise of the sensors it is estimated from the residual"""
        if noise is None: noise = self.solver.EstimateNoise(values, self.regularisation)
        covariance = self.solver.GetCovariance(noise, self.regularisation)
        return np.sqrt(np.maximum(np.einsum("ki,kl,li->i", self.modes, covariance, self.modes).real, 0.0))


class ModalTransferMatrix:
    """Response of the sensors to unit harmonic forces exp(i w t). "force_modes" is the work of each unit force (column) in each mode (row). "residual" is an optional static response (sensors, forces) of the modes that are not there"""

    exponents = {"displacement" : 0, "velocity" : 1, "acceleration" : 2}

    def __init__(self, angular_frequencies, damping_ratios, generalised_masses, sensor_modes, force_modes, residual=None):
        self.w, self.masses = np.asarray(angular_frequencies, dtype=float), np.asarray(generalised_masses, dtype=float)
        self.dampings = np.broadcast_to(np.asarray(damping_ratios, dtype=float), self.w.shape)
        self.sensor_modes, self.force_modes = np.atleast_2d(sensor_modes), np.atleast_2d(force_modes)
        self.residual = 0.0 if residual is None else np.asarray(residual)
        if not len(self.w) == len(self.masses) == len(self.sensor_modes) == len(self.force_modes): raise ValueError("The number of modes is not the same in all the data.")

    def __call__(self, angular_frequency, kind="displacement"):
        if kind not in self.exponents: raise ValueError("The kind of the response must be one of {}.".format(list(self.exponents)))
        w = angular_frequency
        receptances = 1.0 / (self.masses * (self.w**2 - w**2 + 2.0j * self.dampings * self.w * w))
        return ((self.sensor_modes.T * receptances) @ self.force_modes + self.residual) * (1.0j * w)**self.exponents[kind]


def IdentifyForces(transfer_matrix, angular_frequencies, responses, regularisation=None, kind="displacement", method="tikhonov"):
    """Harmonic forces from the measured responses (one row per frequency and one column per sensor): f = argmin |H f - y|^2 + r |f|^2 in each frequency.

    Without "regularisation" it is selected by cross-validation in each frequency. Returns the forces, with the same rows, and the regularisation of each one.
    """
    responses = np.atleast_2d(responses)
    forces, used = [], []
    for w, values in zip(angular_frequencies, responses):
        solver = RegularisedSolver(transfer_matrix(w, kind), method)
        used.append(solver.SelectRegularisation(values) if regularisation is None else regularisation)
        forces.append(solver.Solve(values, used[-1]))
    return np.array(forces), np.array(used)
