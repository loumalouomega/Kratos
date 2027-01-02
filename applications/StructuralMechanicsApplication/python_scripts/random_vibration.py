import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA


class SpectralDensity:
    """Power spectral density of a stationary process with zero mean. Inside, it always is one-sided and per Hz: the variance is its integral from 0 to infinity, in Hz.

    frequencies: in Hz with unit = "Hz", or angular ones with unit = "rad/s", in increasing order
    sides: "one", or "two" if the variance is the integral of the values from -infinity to infinity
    interpolation: "linear", or "logarithmic" (straight lines in a log-log plot, the usual one in tests). Out of the frequencies the density is zero
    """

    def __init__(self, frequencies, values, sides="one", unit="Hz", interpolation="linear"):
        factor = self.GetFactor(sides, unit)
        self.frequencies, self.values, self.interpolation = np.asarray(frequencies, dtype=float) / (2.0 * math.pi if unit == "rad/s" else 1.0), factor * np.asarray(values, dtype=float), interpolation
        if len(self.frequencies) != len(self.values) or (np.diff(self.frequencies) <= 0.0).any(): raise Exception("A spectral density needs one value for each frequency, with increasing frequencies.")
        if (self.values < 0.0).any(): raise Exception("The values of a spectral density cannot be negative.")
        if interpolation not in ("linear", "logarithmic"): raise Exception('The interpolation is "linear" or "logarithmic", not "{}".'.format(interpolation))
        if interpolation == "logarithmic" and ((self.values <= 0.0).any() or self.frequencies[0] <= 0.0): raise Exception("The logarithmic interpolation needs positive frequencies and values.")

    @staticmethod
    def GetFactor(sides, unit):
        """Number that multiplies the values of other conventions"""
        if sides not in ("one", "two") or unit not in ("Hz", "rad/s"): raise Exception('The sides are "one" or "two", and the unit "Hz" or "rad/s", not "{}" and "{}".'.format(sides, unit))
        return (2.0 if sides == "two" else 1.0) * (2.0 * math.pi if unit == "rad/s" else 1.0)

    @classmethod
    def CreateWhiteNoise(cls, value, maximum_frequency, minimum_frequency=0.0, sides="one", unit="Hz"):
        """Constant density. The limits of the frequencies are in Hz"""
        return cls([minimum_frequency, maximum_frequency], np.full(2, cls.GetFactor(sides, unit) * value))

    @classmethod
    def FromFunction(cls, function, frequencies):
        """From a one-sided density per Hz, of the frequency in Hz"""
        frequencies = np.asarray(frequencies, dtype=float)
        return cls(frequencies, function(frequencies))

    def __call__(self, frequencies):
        frequencies = np.asarray(frequencies, dtype=float)
        inside = (frequencies >= self.frequencies[0]) & (frequencies <= self.frequencies[-1])
        if self.interpolation == "linear": return np.where(inside, np.interp(frequencies, self.frequencies, self.values), 0.0)
        return np.where(inside, np.exp(np.interp(np.log(np.maximum(frequencies, self.frequencies[0])), np.log(self.frequencies), np.log(self.values))), 0.0)

    def CalculateMoments(self): return SpectralMoments.FromDensity(self.frequencies, self.values)

    def GenerateHistory(self, duration, time_step, seed=None):
        """One sample of the process, with random phases. The history is periodic, so its period is the duration. M. Shinozuka, C.-M. Jan, Digital simulation of random processes and its applications, Journal of Sound and Vibration 25, 1972"""
        number = int(round(duration / time_step))
        frequencies = np.fft.rfftfreq(number, time_step)
        generator = np.random.default_rng(seed)
        # Gaussian amplitudes, so that the maxima have the right distribution
        size = len(frequencies)
        spectrum = (generator.standard_normal(size) + 1.0j * generator.standard_normal(size)) * np.sqrt(self(frequencies) / (number * time_step)) * 0.5 * number
        spectrum[0] = 0.0
        if number % 2 == 0: spectrum[-1] = 0.0
        return np.arange(number) * time_step, np.fft.irfft(spectrum, number)


# Input tables. All are one-sided and per Hz

def CreateDavenportWindSpectrum(frequencies, mean_speed, friction_velocity):
    """Longitudinal turbulence, with the mean speed at 10 m: f G / u*^2 = 4 x^2 / (1 + x^2)^(4/3), x = 1200 f / U. A.G. Davenport, The spectrum of horizontal gustiness near the ground in high winds, Q. J. R. Meteorol. Soc. 87, 1961"""
    return SpectralDensity.FromFunction(lambda f: friction_velocity**2 * 4.0 * (1200.0 / mean_speed)**2 * f / (1.0 + (1200.0 * f / mean_speed)**2)**(4.0 / 3.0), frequencies)


def CreateKaimalWindSpectrum(frequencies, mean_speed, friction_velocity, height):
    """Longitudinal turbulence at a height: f G / u*^2 = 105 x / (1 + 33 x)^(5/3), x = f z / U. J.C. Kaimal et al., Spectral characteristics of surface-layer turbulence, Q. J. R. Meteorol. Soc. 98, 1972"""
    return SpectralDensity.FromFunction(lambda f: friction_velocity**2 * 105.0 * height / mean_speed / (1.0 + 33.0 * f * height / mean_speed)**(5.0 / 3.0), frequencies)


def CreateVonKarmanWindSpectrum(frequencies, mean_speed, standard_deviation, integral_length):
    """Longitudinal turbulence with a given standard deviation: f G / s^2 = 4 x / (1 + 70.8 x^2)^(5/6), x = f L / U"""
    return SpectralDensity.FromFunction(lambda f: standard_deviation**2 * 4.0 * integral_length / mean_speed / (1.0 + 70.8 * (f * integral_length / mean_speed)**2)**(5.0 / 6.0), frequencies)


def CreateRoadSpectrum(frequencies, speed, road_class="A", waviness=2.0):
    """Vertical displacement (m) of a wheel on a road: G(n) = G(n0) (n / n0)^-w, with n0 = 0.1 cycles/m and n = f / speed (m/s). The classes, from "A" to "H", have the geometric means of ISO 8608: 16e-6 m^3 in the class A, and four times more in each one"""
    if road_class not in "ABCDEFGH" or len(road_class) != 1: raise Exception('The classes of the roads are from "A" to "H", not "{}".'.format(road_class))
    roughness = 16.0e-6 * 4.0**"ABCDEFGH".index(road_class)
    return SpectralDensity.FromFunction(lambda f: roughness * (f / (0.1 * speed))**(-waviness) / speed, frequencies)


def CreateExponentialCoherence(length):
    """exp(-d / length), for any frequency"""
    return lambda frequency, distances: np.exp(-distances / length)


def CreateDavenportCoherence(decay, mean_speed):
    """exp(-decay f d / U): square root of the coherence of the wind. The decay is usually about 10"""
    return lambda frequency, distances: np.exp(-decay * frequency * distances / mean_speed)


# Statistics

class SpectralMoments:
    """m_n = integral of w^n G(f) df, with w = 2 pi f, for n = 0, 1, 2 and 4. They can be arrays"""

    def __init__(self, m0, m1, m2, m4):
        self.m0, self.m1, self.m2, self.m4 = (np.asarray(m, dtype=float) for m in (m0, m1, m2, m4))

    @classmethod
    def FromDensity(cls, frequencies, density):
        """The density can have more axes, after the one of the frequencies"""
        f = np.asarray(frequencies, dtype=float)
        weights = _get_weights(f)
        return cls(*(np.tensordot(weights * (2.0 * math.pi * f)**n, density, 1) for n in (0, 1, 2, 4)))

    @property
    def standard_deviation(self):
        return np.sqrt(np.maximum(self.m0, 0.0))

    @property
    def crossing_rate(self):
        """Crossings of zero in upward direction by unit of time"""
        return _divide(np.sqrt(np.maximum(self.m2, 0.0)), 2.0 * math.pi * self.standard_deviation)

    @property
    def peak_rate(self):
        """Maxima by unit of time"""
        return _divide(np.sqrt(np.maximum(self.m4, 0.0)), 2.0 * math.pi * np.sqrt(np.maximum(self.m2, 0.0)))

    @property
    def irregularity(self):
        """Crossings of zero divided by maxima. It is 1 in a process with only one frequency"""
        return _divide(self.crossing_rate, self.peak_rate)

    def CalculatePeakFactor(self, duration):
        """Mean of the largest value in a time, divided by the standard deviation. A.G. Davenport, Note on the distribution of the largest value of a random function with application to gust loading, Proc. Inst. Civ. Eng. 28, 1964"""
        root = np.sqrt(2.0 * np.log(np.maximum(self.crossing_rate * duration, 2.0)))
        return root + 0.5772 / root

    def CalculateMeanMaximum(self, duration): return self.CalculatePeakFactor(duration) * self.standard_deviation


def _divide(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    return np.divide(a, b, out=np.zeros(np.broadcast(a, b).shape), where=b > 0.0)[()]


def _get_weights(x):
    """Weights of the trapezoidal rule"""
    steps = np.diff(x)
    return 0.5 * (np.append(steps, 0.0) + np.insert(steps, 0, 0.0))


def CalculateDirlikParameters(moments):
    """D1, D2, D3, Q, R of the distribution of the ranges. T. Dirlik, Application of computers in fatigue analysis, PhD thesis, University of Warwick, 1985"""
    m0, m1, m2, m4 = (float(m) for m in (moments.m0, moments.m1, moments.m2, moments.m4))
    x, g = m1 / m0 * math.sqrt(m2 / m4), m2 / math.sqrt(m0 * m4)
    d1 = 2.0 * (x - g**2) / (1.0 + g**2)
    r = (g - x - d1**2) / (1.0 - g - d1 + d1**2)
    d2 = (1.0 - g - d1 + d1**2) / (1.0 - r)
    d3 = 1.0 - d1 - d2
    return d1, d2, d3, 1.25 * (g - d3 - d2 * r) / d1, r


def CalculateFatigueDamage(moments, duration, cycles_to_failure, method="dirlik", number_of_points=2000):
    """Mean of the damage in a time of one stress with some moments (not arrays).

    cycles_to_failure: function of an array with the ranges of stress (twice the amplitudes). See also CreateBasquinCurve and CreateFatigueCurve
    method: "narrow_band", where each crossing is a cycle whose amplitude has the distribution of Rayleigh, and which is an upper limit in practice, or "dirlik", for any band
    """
    deviation = float(moments.standard_deviation)
    if deviation == 0.0: return 0.0
    z = np.linspace(0.0, 12.0, number_of_points + 1)[1:] # Range / (2 standard deviations)
    density, rate = z * np.exp(-0.5 * z**2), float(moments.crossing_rate)
    if method == "dirlik":
        if moments.irregularity < 0.9999:
            d1, d2, d3, q, r = CalculateDirlikParameters(moments)
            density, rate = d1 / q * np.exp(-z / q) + d2 * z / r**2 * np.exp(-0.5 * (z / r)**2) + d3 * density, float(moments.peak_rate)
    elif method != "narrow_band": raise Exception('The method is "narrow_band" or "dirlik", not "{}".'.format(method))
    return rate * duration * float(np.sum(density / cycles_to_failure(2.0 * deviation * z)) * (z[1] - z[0]))


def CreateBasquinCurve(constant, exponent, limit=0.0):
    """N = constant / (amplitude)^exponent, infinite under the amplitude "limit" """
    def calculate(ranges):
        amplitudes = 0.5 * np.asarray(ranges, dtype=float)
        with np.errstate(divide="ignore"): return np.where(amplitudes > limit, constant * amplitudes**(-exponent), np.inf)
    return calculate


def CreateFatigueCurve(settings, mean_stress=0.0):
    """Curve of a FatigueDamageModel (see fatigue_process), with its effect of the mean stress"""
    model = SMA.FatigueDamageModel(settings)
    return lambda ranges: np.array([model.CalculateCyclesToFailure(mean_stress - 0.5 * r, mean_stress + 0.5 * r) for r in np.asarray(ranges, dtype=float)])


# Structure

class RandomLoad:
    """Some loads P_k(t) v_k, where v_k are vectors with all the dofs and P_k are stationary processes.

    vectors: in rows
    densities: one SpectralDensity, or other function of an array of frequencies in Hz, for each vector, or only one for all of them
    coherence: function (frequency, matrix of distances) -> matrix, which multiplies sqrt(G_i G_j). It can be complex, e.g. with the delay of a wave. By default the loads are independent
    distances: between the loads, or their "points". All of them are zero by default, for a coherence that does not depend on them
    motion: for the movement of the base, the same one in all the supports: rigid motion for a unit acceleration. The displacements and velocities are then relative to the base
    """

    def __init__(self, vectors, densities, coherence=None, points=None, motion=None):
        self.vectors = np.atleast_2d(np.asarray(vectors, dtype=float))
        number = len(self.vectors)
        self.densities = list(densities) if isinstance(densities, (list, tuple)) else [densities] * number
        if len(self.densities) != number: raise Exception("There are {} loads and {} densities.".format(number, len(self.densities)))
        points = np.zeros((number, 3)) if points is None else np.asarray(points, dtype=float).reshape(number, -1)
        self.distances = np.linalg.norm(points[:, None] - points[None], axis=2)
        self.coherence, self.motion = coherence, None if motion is None else np.atleast_2d(motion)

    @classmethod
    def FromBaseAcceleration(cls, basis, direction, density):
        """direction: "X", "Y", "Z"... or a vector, as in ModalBasis.GetUnitMotion"""
        motion = basis.GetUnitMotion(direction)
        return cls(-basis.MultiplyMass(motion), density, motion=motion)

    def GetMaximumFrequency(self):
        return max(getattr(density, "frequencies", [0.0])[-1] for density in self.densities)

    def CalculateDensityMatrices(self, frequencies):
        """One matrix for each frequency"""
        roots = np.sqrt(np.array([density(frequencies) for density in self.densities]))
        result = np.einsum("if,jf->fij", roots, roots).astype(complex)
        if self.coherence is None: return result * np.eye(len(roots))
        return result * np.array([self.coherence(frequency, self.distances) for frequency in frequencies])


class RandomVibration:
    """Stationary response of a linear structure to random loads, with its real modes.

    basis: ModalBasis. AddStaticModes is useful for loads in few nodes
    damping_ratios: one value, or one for each mode
    loads: list of RandomLoad, which are independent
    frequencies: points of the integrals, in Hz. More points are added around the frequencies of the modes. By default, from 0 to the largest frequency of the densities

    The vectors of a response contain the value of a linear result for each mode (rows: results, columns: modes). See GetDofs and CalculateElementStresses.

    Reference: D.E. Newland, An Introduction to Random Vibrations, Spectral and Wavelet Analysis, 1993.
    """

    def __init__(self, basis, damping_ratios, loads, frequencies=None, points_by_mode=801, number_of_points=1001):
        self.basis, self.loads = basis, list(loads) if isinstance(loads, (list, tuple)) else [loads]
        self.damping_ratios = np.broadcast_to(np.asarray(damping_ratios, dtype=float), (basis.number_of_modes,)).copy()
        if (self.damping_ratios[basis.frequencies > 0.0] <= 0.0).any(): raise Exception("All the modes need damping: without it the response is infinite.")
        if frequencies is None:
            maximum = max(load.GetMaximumFrequency() for load in self.loads)
            if maximum <= 0.0: raise Exception("The frequencies are needed, because the densities do not have a maximum one.")
            frequencies = np.linspace(0.0, maximum, number_of_points)
        frequencies = np.asarray(frequencies, dtype=float)
        # Points with the same increment of the integral of the resonance
        near = np.tan(np.linspace(-1.0, 1.0, points_by_mode) * 1.54)
        added = [f * (1.0 + z * near) for f, z in zip(basis.frequencies, self.damping_ratios) if f > 0.0]
        added += [density.frequencies for load in self.loads for density in load.densities if hasattr(density, "frequencies")]
        grid = np.unique(np.concatenate([frequencies] + added))
        self.frequencies = grid[(grid >= frequencies.min()) & (grid <= frequencies.max())]
        if basis.frequencies[0] == 0.0 and self.frequencies[0] == 0.0: self.frequencies = self.frequencies[1:]

        w = 2.0 * math.pi * self.frequencies
        natural = basis.angular_frequencies
        self.transfer = 1.0 / (basis.generalised_masses * (natural**2 - w[:, None]**2 + 2.0j * self.damping_ratios * natural * w[:, None]))
        self._force_densities, self._cross_densities = np.zeros((len(w), basis.number_of_modes, basis.number_of_modes), dtype=complex), []
        for load in self.loads:
            participations, matrices = basis.modes @ load.vectors.T, load.CalculateDensityMatrices(self.frequencies)
            self._force_densities += participations @ matrices @ participations.T
            self._cross_densities.append((participations, matrices))

    def _differentiate(self, kind):
        """Factor of each frequency for the density of a derivative"""
        orders = {"displacement" : 0, "velocity" : 1, "acceleration" : 2}
        if kind not in orders: raise Exception('Unknown response "{}". The options are {} and "absolute_acceleration".'.format(kind, list(orders)))
        return (2.0 * math.pi * self.frequencies)**(2 * orders[kind])

    def CalculateDensity(self, vectors, kind="displacement", base_values=None):
        """Density of some results, in columns, for each one of self.frequencies.

        kind: "displacement" (also for the stresses and forces), "velocity", "acceleration" or "absolute_acceleration", which is the one of the base and the relative one. It needs base_values: value of the result in the rigid motion of each load
        """
        vectors = np.atleast_2d(np.asarray(vectors, dtype=float))
        modal = vectors[None] * self.transfer[:, None]
        if kind != "absolute_acceleration": return np.einsum("fri,fij,frj->fr", modal, self._force_densities, modal.conj(), optimize=True).real * self._differentiate(kind)[:, None]
        result = np.zeros((len(self.frequencies), len(vectors)))
        for i, (load, (participations, matrices)) in enumerate(zip(self.loads, self._cross_densities)):
            transfer = -(2.0 * math.pi * self.frequencies)[:, None, None]**2 * (modal @ participations)
            if load.motion is not None:
                if base_values is None: raise Exception("The absolute acceleration needs the values of the results in the motion of the base.")
                transfer = transfer + np.asarray(base_values[i], dtype=float).reshape(len(vectors), -1)[None]
            result += np.einsum("fri,fij,frj->fr", transfer, matrices, transfer.conj(), optimize=True).real
        return result

    def CalculateMoments(self, vectors, kind="displacement", base_values=None):
        """SpectralMoments of some results"""
        return SpectralMoments.FromDensity(self.frequencies, self.CalculateDensity(vectors, kind, base_values))

    def CalculateModalMoments(self, kind="displacement"):
        """Matrices of the moments 0, 1, 2 and 4 of the modal coordinates. The moment of any result v is v^T M v"""
        weights, w, factor = _get_weights(self.frequencies), 2.0 * math.pi * self.frequencies, self._differentiate(kind)
        return [np.einsum("f,fi,fij,fj->ij", weights * factor * w**n, self.transfer, self._force_densities, self.transfer.conj(), optimize=True).real for n in (0, 1, 2, 4)]

    def GetDofs(self, node_id, variables):
        """Vectors of some dofs of a node, and their values in the motion of the base of each load, for the absolute acceleration"""
        positions = [self.basis.utility.GetDofIndex(node_id, variable) for variable in variables]
        return self.basis.modes[:, positions].T, [None if load.motion is None else load.motion[:, positions].T for load in self.loads]

    def CalculateDisplacementDeviations(self, kind="displacement"):
        """Standard deviation of each dof of the model"""
        covariance = self.CalculateModalMoments(kind)[0]
        return np.sqrt(np.maximum(np.einsum("ij,ia,ja->a", covariance, self.basis.modes, self.basis.modes, optimize=True), 0.0))

    # Stresses

    def CalculateElementStresses(self, elements, process_info=None):
        """Modal stresses (modes, points, 6 components: XX, YY, ZZ, XY, YZ, XZ), and the element of each point"""
        process_info = self.basis.model_part.ProcessInfo if process_info is None else process_info
        utility, result, owners = self.basis.utility, [], None
        solution = utility.GetSolution()
        try:
            for mode in self.basis.modes:
                utility.SetSolution(KM.Vector(mode))
                values, owners = [], []
                for element in elements:
                    stresses = SMA.ElementResultsUtilities.CalculateStresses(element, process_info)
                    values += stresses
                    owners += [element.Id] * len(stresses)
                result.append(values)
        finally: utility.SetSolution(solution)
        return np.array(result), np.array(owners)

    def CalculateVonMisesMoments(self, modal_stresses):
        """SpectralMoments of the equivalent von Mises stress of each point: a process whose density is trace(A G), where s_vm^2 = s^T A s and G is the density of the components.

        The standard deviation is the exact quadratic mean of the von Mises stress. See A. Preumont, V. Piefort, Predicting random high-cycle fatigue life with finite elements, Journal of Vibration and Acoustics 116, 1994
        """
        matrices, form = self.CalculateModalMoments(), np.diag([1.0, 1.0, 1.0, 3.0, 3.0, 3.0])
        form[:3, :3] -= 0.5 * (1.0 - np.eye(3))
        modal_stresses = np.asarray(modal_stresses)
        return SpectralMoments(*(np.einsum("ij,ipa,ab,jpb->p", matrix, modal_stresses, form, modal_stresses, optimize=True) for matrix in matrices))


def CreateSpectralDensity(settings):
    """From the JSON of random_vibration_process"""
    kind = settings["type"].GetString()
    defaults = {
        "table"       : """{"type" : "", "frequencies" : [], "values" : [], "sides" : "one", "unit" : "Hz", "interpolation" : "linear"}""",
        "white_noise" : """{"type" : "", "value" : 0.0, "minimum_frequency" : 0.0, "maximum_frequency" : 0.0, "sides" : "one", "unit" : "Hz"}""",
        "davenport"   : """{"type" : "", "mean_speed" : 0.0, "friction_velocity" : 0.0, "maximum_frequency" : 10.0}""",
        "kaimal"      : """{"type" : "", "mean_speed" : 0.0, "friction_velocity" : 0.0, "height" : 10.0, "maximum_frequency" : 10.0}""",
        "von_karman"  : """{"type" : "", "mean_speed" : 0.0, "standard_deviation" : 0.0, "integral_length" : 0.0, "maximum_frequency" : 10.0}""",
        "road"        : """{"type" : "", "speed" : 0.0, "class" : "A", "waviness" : 2.0, "minimum_frequency" : 0.1, "maximum_frequency" : 50.0}"""}
    if kind not in defaults: raise Exception('Unknown spectral density "{}". The options are {}.'.format(kind, list(defaults)))
    settings.ValidateAndAssignDefaults(KM.Parameters(defaults[kind]))
    if kind == "table": return SpectralDensity(settings["frequencies"].GetVector(), settings["values"].GetVector(), settings["sides"].GetString(), settings["unit"].GetString(), settings["interpolation"].GetString())
    get = lambda name: settings[name].GetDouble()
    if kind == "white_noise": return SpectralDensity.CreateWhiteNoise(get("value"), get("maximum_frequency"), get("minimum_frequency"), settings["sides"].GetString(), settings["unit"].GetString())
    if kind == "road": return CreateRoadSpectrum(np.geomspace(get("minimum_frequency"), get("maximum_frequency"), 2001), get("speed"), settings["class"].GetString(), get("waviness"))
    frequencies = np.concatenate(([0.0], np.geomspace(1.0e-5, get("maximum_frequency"), 2001)))
    if kind == "davenport": return CreateDavenportWindSpectrum(frequencies, get("mean_speed"), get("friction_velocity"))
    if kind == "kaimal": return CreateKaimalWindSpectrum(frequencies, get("mean_speed"), get("friction_velocity"), get("height"))
    return CreateVonKarmanWindSpectrum(frequencies, get("mean_speed"), get("standard_deviation"), get("integral_length"))
