import math

import numpy as np


class ResponseSpectrum:
    """Spectral acceleration for some frequencies, in Hz. Between them the logarithms are linear, and outside it is constant."""

    def __init__(self, frequencies, accelerations, damping=0.05):
        order = np.argsort(frequencies)
        self.frequencies = np.array(frequencies, dtype=float)[order]
        self.accelerations = np.array(accelerations, dtype=float)[order]
        self.damping = damping
        if (self.frequencies <= 0.0).any() or (self.accelerations <= 0.0).any(): raise Exception("The frequencies and the accelerations of a spectrum must be positive.")

    def __call__(self, frequencies):
        return np.exp(np.interp(np.log(frequencies), np.log(self.frequencies), np.log(self.accelerations)))

    def Scale(self, factor):
        return ResponseSpectrum(self.frequencies, factor * self.accelerations, self.damping)


def _CalculateCoefficients(w, damping, h):
    """Exact solution of u'' + 2 z w u' + w^2 u = -a in a step where a is linear: (u, u')_(n+1) = A (u, u')_n + B (a_n, a_(n+1))"""
    z = damping
    wd = w * math.sqrt(1.0 - z * z)
    e, s, c = np.exp(-z * w * h), np.sin(wd * h), np.cos(wd * h)
    f, g = z / math.sqrt(1.0 - z * z), 1.0 / wd
    a11 = e * (f * s + c)
    a12 = e * g * s
    a21 = -w / math.sqrt(1.0 - z * z) * e * s
    a22 = e * (c - f * s)
    # Particular solution for the load -(a0 + (a1 - a0) t / h): u = p + q t, with q = -(a1 - a0) / (h w^2) and p = -a0 / w^2 - 2 z q / w
    def response(a0, a1):
        q = -(a1 - a0) / (h * w**2)
        p = -a0 / w**2 - 2.0 * z * q / w
        return p + q * h - a11 * p - a12 * q, q - a21 * p - a22 * q
    b11, b21 = response(1.0, 0.0)
    b12, b22 = response(0.0, 1.0)
    return a11, a12, a21, a22, b11, b12, b21, b22


def CalculateOscillatorResponse(time_step, accelerations, frequencies, damping):
    """Relative displacement and velocity of oscillators, in an array [time, ...]. The accelerations, [time, ...], have the last dimensions of the frequencies or can be combined with them."""
    w = 2.0 * math.pi * np.asarray(frequencies, dtype=float)
    a11, a12, a21, a22, b11, b12, b21, b22 = _CalculateCoefficients(w, damping, time_step)
    accelerations = np.asarray(accelerations, dtype=float)
    shape = np.broadcast_shapes(w.shape, accelerations.shape[1:])
    u, v = np.zeros((len(accelerations),) + shape), np.zeros((len(accelerations),) + shape)
    for i in range(len(accelerations) - 1):
        u[i + 1] = a11 * u[i] + a12 * v[i] + b11 * accelerations[i] + b12 * accelerations[i + 1]
        v[i + 1] = a21 * u[i] + a22 * v[i] + b21 * accelerations[i] + b22 * accelerations[i + 1]
    return u, v


def _GetGroups(time_step, frequencies, points_per_period):
    """Groups of frequencies with the number of parts of the step that give enough points in each period"""
    divisions = np.maximum(np.ceil(points_per_period * time_step * frequencies), 1).astype(int)
    divisions = 2**np.ceil(np.log2(divisions)).astype(int)
    return [(int(n), np.flatnonzero(divisions == n)) for n in np.unique(divisions)]


def CalculateResponseSpectrum(accelerogram, frequencies, damping=0.05, kind="pseudo_acceleration", points_per_period=32):
    """Largest response of linear oscillators, N. C. Nigam, P. C. Jennings, Bull. Seism. Soc. Am. 59 (1969) 909-922.

    The solution is exact for the acceleration linear between its samples. The maximum is taken in at least "points_per_period" instants of each period (32 give an error below 0.5 %),
    and after the end of the record in the next half period, so that the slow oscillators reach their maximum.

    kind  -- "pseudo_acceleration" (w^2 |u|), "displacement" (relative), "velocity" (relative), "pseudo_velocity" (w |u|) or "acceleration" (absolute)
    """
    if not 0.0 <= damping < 1.0: raise Exception("The damping must be between 0 and 1.")
    frequencies = np.atleast_1d(np.asarray(frequencies, dtype=float))
    results = np.zeros(len(frequencies))
    for divisions, indices in _GetGroups(accelerogram.time_step, frequencies, points_per_period):
        f = frequencies[indices]
        w = 2.0 * math.pi * f
        h = accelerogram.time_step
        free_steps = int(math.ceil(0.5 / (f.min() * h))) + 1
        a = np.concatenate((accelerogram.acceleration, np.zeros(free_steps)))[:, None]
        u, v = CalculateOscillatorResponse(h, a, f, damping)
        largest = np.zeros(len(f))
        # Instants inside all the steps at the same time, from the state in their beginning
        for part in range(divisions):
            if part > 0:
                time = part * h / divisions
                a11, a12, a21, a22, b11, b12, b21, b22 = _CalculateCoefficients(w, damping, time)
                end = a[:-1] + (a[1:] - a[:-1]) * part / divisions
                u_part = a11 * u[:-1] + a12 * v[:-1] + b11 * a[:-1] + b12 * end
                v_part = a21 * u[:-1] + a22 * v[:-1] + b21 * a[:-1] + b22 * end
            else:
                u_part, v_part = u, v
            if kind == "displacement": values = u_part
            elif kind == "pseudo_velocity": values = w * u_part
            elif kind == "pseudo_acceleration": values = w**2 * u_part
            elif kind == "velocity": values = v_part
            elif kind == "acceleration": values = w**2 * u_part + 2.0 * damping * w * v_part
            else: raise Exception('Unknown kind of spectrum "{}".'.format(kind))
            largest = np.maximum(largest, np.abs(values).max(axis=0))
        results[indices] = largest
    return results


def GetFrequencies(minimum=0.2, maximum=35.0, number_per_decade=40):
    """Frequencies with the same distance in the logarithms"""
    return np.geomspace(minimum, maximum, max(int(math.ceil(number_per_decade * math.log10(maximum / minimum))) + 1, 2))


def CompareWithTarget(accelerograms, target, frequencies=None):
    """Mean spectrum of some records divided by the target, and the smallest and the largest ratios in the band"""
    if frequencies is None: frequencies = GetFrequencies(target.frequencies[0], target.frequencies[-1])
    mean = np.mean([CalculateResponseSpectrum(record, frequencies, target.damping) for record in accelerograms], axis=0)
    ratios = mean / target(frequencies)
    return frequencies, ratios, float(ratios.min()), float(ratios.max())


class DampedSpectrum:
    """Spectra for several damping ratios. Between them the logarithms of both are linear, and outside they are the nearest one."""

    def __init__(self, spectra):
        self.spectra = sorted(spectra, key=lambda spectrum: spectrum.damping)
        if len({spectrum.damping for spectrum in self.spectra}) != len(self.spectra): raise Exception("There are two spectra with the same damping.")

    def __call__(self, frequencies, damping):
        frequencies, damping = np.broadcast_arrays(np.asarray(frequencies, dtype=float), np.asarray(damping, dtype=float))
        values = np.log([spectrum(frequencies) for spectrum in self.spectra])
        if len(self.spectra) == 1: return np.exp(values[0])
        ratios = np.log([max(spectrum.damping, 1.0e-12) for spectrum in self.spectra])
        x = np.clip(np.log(np.maximum(damping, 1.0e-12)), ratios[0], ratios[-1])
        i = np.clip(np.searchsorted(ratios, x, side="right") - 1, 0, len(ratios) - 2)
        weight = (x - ratios[i]) / (ratios[i + 1] - ratios[i])
        first, second = np.take_along_axis(values, i[None], axis=0)[0], np.take_along_axis(values, i[None] + 1, axis=0)[0]
        return np.exp((1.0 - weight) * first + weight * second)


def CreateSpectrumFromTable(abscissas, values, damping=0.05, abscissa="frequency", kind="acceleration"):
    """Spectrum from a table with the frequency (Hz) or the period, and the acceleration, the pseudo-velocity or the displacement"""
    abscissas, values = np.asarray(abscissas, dtype=float), np.asarray(values, dtype=float)
    if abscissa not in ("frequency", "period"): raise Exception('The abscissa is "frequency" or "period", not "{}".'.format(abscissa))
    exponents = {"acceleration" : 0, "velocity" : 1, "displacement" : 2}
    if kind not in exponents: raise Exception('The kind of spectrum is one of {}, not "{}".'.format(list(exponents), kind))
    if (abscissas <= 0.0).any(): raise Exception("The frequencies and the periods must be positive.")
    frequencies = abscissas if abscissa == "frequency" else 1.0 / abscissas
    return ResponseSpectrum(frequencies, values * (2.0 * math.pi * frequencies)**exponents[kind], damping)


def CreateEurocode8DesignSpectrum(ground_acceleration, soil_factor, tb, tc, td, behaviour_factor, lower_bound=0.2, frequencies=None):
    """Horizontal design spectrum of EN 1998-1, 3.2.2.5, where the behaviour factor already has the damping"""
    if frequencies is None: frequencies = np.unique(np.concatenate((GetFrequencies(0.1, 50.0), 1.0 / np.array([tb, tc, td]))))
    plateau = 2.5 / behaviour_factor
    values = []
    for period in 1.0 / np.asarray(frequencies, dtype=float):
        if period < tb: shape = soil_factor * (2.0 / 3.0 + period / tb * (plateau - 2.0 / 3.0))
        elif period < tc: shape = soil_factor * plateau
        elif period < td: shape = max(soil_factor * plateau * tc / period, lower_bound)
        else: shape = max(soil_factor * plateau * tc * td / period**2, lower_bound)
        values.append(ground_acceleration * shape)
    return ResponseSpectrum(frequencies, values)


def CreateAsce7Spectrum(short_period_acceleration, one_second_acceleration, long_period=8.0, frequencies=None):
    """Design spectrum of ASCE 7, 11.4, with S_DS, S_D1 and T_L"""
    ts = one_second_acceleration / short_period_acceleration
    t0 = 0.2 * ts
    if frequencies is None: frequencies = np.unique(np.concatenate((GetFrequencies(0.1, 50.0), 1.0 / np.array([t0, ts, long_period]))))
    values = []
    for period in 1.0 / np.asarray(frequencies, dtype=float):
        if period < t0: value = short_period_acceleration * (0.4 + 0.6 * period / t0)
        elif period < ts: value = short_period_acceleration
        elif period < long_period: value = one_second_acceleration / period
        else: value = one_second_acceleration * long_period / period**2
        values.append(value)
    return ResponseSpectrum(frequencies, values)


def CreateEurocode8Spectrum(ground_acceleration, soil_factor, tb, tc, td, damping=0.05, frequencies=None):
    """Horizontal elastic spectrum of EN 1998-1, 3.2.2.2. The parameters are the ones of the soil in the National Annex."""
    if frequencies is None: frequencies = np.unique(np.concatenate((GetFrequencies(0.1, 50.0), 1.0 / np.array([tb, tc, td]))))
    eta = max(math.sqrt(10.0 / (5.0 + 100.0 * damping)), 0.55)
    values = []
    for period in 1.0 / np.asarray(frequencies, dtype=float):
        if period < tb: shape = 1.0 + period / tb * (2.5 * eta - 1.0)
        elif period < tc: shape = 2.5 * eta
        elif period < td: shape = 2.5 * eta * tc / period
        else: shape = 2.5 * eta * tc * td / period**2
        values.append(ground_acceleration * soil_factor * shape)
    return ResponseSpectrum(frequencies, values, damping)
