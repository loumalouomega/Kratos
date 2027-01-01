"""Artificial accelerograms. All the functions have the seed of the random numbers, so the results can be repeated."""
import math

import numpy as np

from KratosMultiphysics.StructuralMechanicsApplication.seismic.accelerogram import Accelerogram, standard_gravity
from KratosMultiphysics.StructuralMechanicsApplication.seismic.response_spectrum_tools import CalculateOscillatorResponse, CalculateResponseSpectrum, GetFrequencies


def CreateEnvelope(times, rise_time, strong_time, decay=None):
    """Envelope of P. C. Jennings: it grows with the square of the time, is constant during "strong_time" and decreases as an exponential, by default to 0.05 at the end"""
    end = rise_time + strong_time
    if decay is None: decay = 3.0 / max(times[-1] - end, 1.0e-12)
    return np.where(times < rise_time, (times / rise_time)**2, np.exp(-decay * np.maximum(times - end, 0.0)))


def CalculateSpectralDensity(spectrum, angular_frequencies, strong_time):
    """One-sided power density of a stationary motion whose response has the spectrum, D. A. Gasparini, E. H. Vanmarcke, MIT report R76-4 (1976).

    It is an approximation for white noise in the band of each oscillator, so it is only the first value of an iteration.
    """
    w, z = np.asarray(angular_frequencies), spectrum.damping
    dw = w[1] - w[0]
    # Largest value in the duration of a Gaussian process with the frequency w, divided by its standard deviation
    crossings = np.maximum(w * strong_time / math.pi, 1.4)
    factor = np.sqrt(2.0 * np.log(crossings)) + 0.5772 / np.sqrt(2.0 * np.log(crossings))
    squares = (spectrum(w / (2.0 * math.pi)) / factor)**2
    density, integral = np.zeros(len(w)), 0.0
    for i in range(len(w)):
        density[i] = max((squares[i] - integral) / (w[i] * (0.25 * math.pi / z - 1.0) + 0.5 * dw), 0.0)
        integral += density[i] * dw
    return density


def _GetNumberOfPoints(duration, time_step):
    return int(round(duration / time_step)) + 1


def GenerateFromSpectrum(target, duration, time_step, rise_time=None, strong_time=None, seed=0, number_of_iterations=8, correct_baseline=True, gravity=standard_gravity):
    """Record with an envelope whose response spectrum is near the target, in the band of frequencies of the target.

        a(t) = envelope(t) sum_k sqrt(2 S(w_k) dw) cos(w_k t + phase_k),    S(w) <- S(w) [target(w) / computed(w)]^2

    The best of the iterations is the one returned.
    """
    number_of_points = _GetNumberOfPoints(duration, time_step)
    times = time_step * np.arange(number_of_points)
    rise_time = 0.1 * duration if rise_time is None else rise_time
    strong_time = 0.5 * duration if strong_time is None else strong_time
    envelope = CreateEnvelope(times, rise_time, strong_time)
    size = 2**int(math.ceil(math.log2(2 * number_of_points)))
    w = 2.0 * math.pi * np.fft.rfftfreq(size, time_step)
    dw = w[1]
    lowest, highest = target.frequencies[0], min(target.frequencies[-1], 0.5 / time_step)
    band = (w >= 2.0 * math.pi * lowest) & (w <= 2.0 * math.pi * highest)
    density = np.zeros(len(w))
    density[band] = CalculateSpectralDensity(target, w[band], strong_time)
    # The density can have zeros, which the iterations would not change
    density[band] = np.maximum(density[band], 1.0e-4 * density.max())
    phases = np.exp(2.0j * math.pi * np.random.default_rng(seed).random(len(w)))

    frequencies = GetFrequencies(lowest, highest)
    objective = target(frequencies)
    best, best_error = None, math.inf
    for _ in range(max(number_of_iterations, 1)):
        coefficients = np.sqrt(2.0 * density * dw) * phases
        acceleration = envelope * np.fft.irfft(coefficients, size)[:number_of_points] * 0.5 * size
        record = Accelerogram(time_step, acceleration, gravity)
        if correct_baseline: record = record.CorrectBaseline(degree=0)
        ratios = objective / CalculateResponseSpectrum(record, frequencies, target.damping)
        error = math.sqrt(np.mean((1.0 / ratios - 1.0)**2))
        if error < best_error: best, best_error = record, error
        density[band] *= np.interp(np.log(w[band] / (2.0 * math.pi)), np.log(frequencies), ratios)**2
    return best


def MatchSpectrum(accelerogram, target, number_of_iterations=15, tolerance=0.03, relaxation=0.7, maximum_frequency=None, frequencies_per_group=20):
    """Adjusts a real record to a target spectrum with small wavelets in the instants of the largest responses, which keeps the character of the record.

    L. Al Atik, N. Abrahamson, Earthquake Spectra 26 (2010) 601-617. The wavelets are cosines with a Gaussian taper, and do not change the final velocity much. The amplitudes b solve
    C b = dR, where dR is the difference of each oscillator with the target and C the response of each oscillator to each wavelet at that instant. First scale the record to the target:
    the changes should be small.
    """
    z, h = target.damping, accelerogram.time_step
    highest = min(target.frequencies[-1], 1.0 / (6.0 * h)) if maximum_frequency is None else maximum_frequency
    all_frequencies = GetFrequencies(target.frequencies[0], highest, 20)
    times = accelerogram.times
    record = accelerogram
    best, best_error = accelerogram, math.inf
    for iteration in range(number_of_iterations + 1):
        ratios = CalculateResponseSpectrum(record, all_frequencies, z) / target(all_frequencies)
        error = np.abs(ratios - 1.0).max()
        if error < best_error: best, best_error = record, error
        if error < tolerance or iteration == number_of_iterations: break
        # Groups with separated frequencies, so that the matrix is well conditioned
        number_of_groups = int(math.ceil(len(all_frequencies) / frequencies_per_group))
        for group in range(number_of_groups):
            f = all_frequencies[group::number_of_groups]
            w = 2.0 * math.pi * f
            u, _ = CalculateOscillatorResponse(h, record.acceleration[:, None], f, z)
            response = w**2 * u
            peaks = np.abs(response).argmax(axis=0)
            values = response[peaks, np.arange(len(f))]
            differences = np.sign(values) * target(f) - values
            # Wavelets with their largest response near the instant of the peak
            wd = w * math.sqrt(1.0 - z * z)
            delays = np.arctan(math.sqrt(1.0 - z * z) / z) / wd
            local_times = times[:, None] - times[peaks] + delays
            wavelets = np.cos(wd * local_times) * np.exp(-(local_times / (1.178 * f**-0.93))**2)
            # responses[time, oscillator, wavelet]
            responses, _ = CalculateOscillatorResponse(h, wavelets[:, None, :], f[:, None], z)
            matrix = (w[:, None]**2 * responses)[peaks, np.arange(len(f)), :]
            # Less weight out of the diagonal, as the authors propose, for a stable solution
            matrix = np.where(np.eye(len(f), dtype=bool), matrix, 0.7 * matrix)
            amplitudes = np.linalg.lstsq(matrix, relaxation * differences, rcond=1.0e-3)[0]
            record = Accelerogram(h, record.acceleration + wavelets @ amplitudes, accelerogram.gravity, accelerogram.name)
    return best


def CalculateKanaiTajimiDensity(angular_frequencies, ground_frequency, ground_damping=0.6, cut_frequency=0.1, cut_damping=0.8):
    """Density of the filter of Kanai and Tajimi with the low cut of Clough and Penzien. The frequencies of the filters are in Hz. Its value is one for a white noise without filters."""
    w = np.asarray(angular_frequencies, dtype=float)
    wg, wf = 2.0 * math.pi * np.asarray(ground_frequency), 2.0 * math.pi * cut_frequency
    ground = (wg**4 + (2.0 * ground_damping * wg * w)**2) / ((wg**2 - w**2)**2 + (2.0 * ground_damping * wg * w)**2)
    return ground * w**4 / ((wf**2 - w**2)**2 + (2.0 * cut_damping * wf * w)**2)


def GenerateStochastic(duration, time_step, ground_frequency, arias_intensity, final_ground_frequency=None, ground_damping=0.6, rise_time=None, strong_time=None,
        maximum_frequency=None, seed=0, gravity=standard_gravity):
    """Record with a density that changes in the time: the frequency of the ground goes from "ground_frequency" to "final_ground_frequency", as in many real records.

    The result has the given Arias intensity. The record does not follow any spectrum, and different seeds give different peaks.
    """
    number_of_points = _GetNumberOfPoints(duration, time_step)
    times = time_step * np.arange(number_of_points)
    rise_time = 0.1 * duration if rise_time is None else rise_time
    strong_time = 0.3 * duration if strong_time is None else strong_time
    final_ground_frequency = ground_frequency if final_ground_frequency is None else final_ground_frequency
    maximum_frequency = min(0.5 / time_step, 50.0) if maximum_frequency is None else maximum_frequency
    dw = math.pi / duration
    w = dw * (np.arange(int(2.0 * math.pi * maximum_frequency / dw)) + 0.5)
    phases = 2.0 * math.pi * np.random.default_rng(seed).random(len(w))
    envelope = CreateEnvelope(times, rise_time, strong_time)
    acceleration = np.zeros(number_of_points)
    for start in range(0, number_of_points, 512):
        t = times[start:start + 512, None]
        frequencies = ground_frequency + (final_ground_frequency - ground_frequency) * t / duration
        density = CalculateKanaiTajimiDensity(w, frequencies, ground_damping)
        # Unit variance in each instant
        density /= density.sum(axis=1, keepdims=True) * dw
        acceleration[start:start + 512] = (np.sqrt(2.0 * density * dw) * np.cos(w * t + phases)).sum(axis=1)
    record = Accelerogram(time_step, envelope * acceleration, gravity).CorrectBaseline(degree=0)
    return record.Scale(math.sqrt(arias_intensity / record.arias_intensity))


def CorrelateComponents(first, independent, correlation):
    """Second component with a correlation coefficient with the first one, from an independent record with the same properties: a2 = c a1 + sqrt(1 - c^2) b.

    The part of b that by chance is correlated with a1 is removed, so the coefficient is exact. The result has the intensity of b.
    """
    if len(first.acceleration) != len(independent.acceleration): raise Exception("The records must have the same length.")
    a = first.acceleration / np.linalg.norm(first.acceleration)
    b = independent.acceleration - (independent.acceleration @ a) * a
    b /= np.linalg.norm(b)
    norm = np.linalg.norm(independent.acceleration)
    return Accelerogram(first.time_step, norm * (correlation * a + math.sqrt(1.0 - correlation**2) * b), first.gravity, independent.name)


def CalculateLucoWongCoherency(angular_frequencies, distances, alpha, shear_wave_velocity):
    """Loss of coherency between supports, J. E. Luco, H. L. Wong, Earthquake Eng. Struct. Dyn. 14 (1986) 891-908: exp(-(alpha w d / vs)^2), with alpha usually between 0.1 and 0.5"""
    w = np.asarray(angular_frequencies, dtype=float)
    return np.exp(-(alpha * w[:, None, None] * np.asarray(distances)[None, :, :] / shear_wave_velocity)**2)


def GenerateSupportMotions(record, positions, apparent_velocity=None, direction=(1.0, 0.0, 0.0), alpha=0.0, shear_wave_velocity=1.0, seed=0):
    """Motions of several supports with the spectral amplitudes of a record, the delay of a wave and the loss of coherency of Luco and Wong.

    record             -- motion of the first support, without changes
    positions          -- coordinates of the supports
    apparent_velocity  -- velocity of the wave in the surface, in the given direction. None means that it arrives everywhere at the same time
    """
    positions = np.array([list(p) + [0.0] * (3 - len(p)) for p in positions], dtype=float)
    n, number_of_points = len(positions), len(record.acceleration)
    direction = np.array(direction, dtype=float) / np.linalg.norm(direction)
    delays = np.zeros(n) if apparent_velocity is None else (positions - positions[0]) @ direction / apparent_velocity
    if (delays < 0.0).any(): raise Exception("The wave arrives to some supports before the first one. Put first the support that the wave reaches first.")
    size = 2**int(math.ceil(math.log2(2 * number_of_points + delays.max() / record.time_step)))
    w = 2.0 * math.pi * np.fft.rfftfreq(size, record.time_step)
    transform = np.fft.rfft(record.acceleration, size)
    distances = np.linalg.norm(positions[:, None, :] - positions[None, :, :], axis=2)
    coherency = CalculateLucoWongCoherency(w, distances, alpha, shear_wave_velocity)
    # The equal supports give a singular matrix
    factors = np.linalg.cholesky(coherency + 1.0e-10 * np.eye(n))

    # The independent motions have the amplitudes of the record, and phases with random changes that keep its envelope
    generator = np.random.default_rng(seed)
    envelope = np.sqrt(np.convolve(record.acceleration**2, np.ones(2 * max(int(0.25 / record.time_step), 1) + 1), "same"))
    independent = [transform]
    smooth = lambda x: np.sqrt(np.convolve(np.abs(x)**2, np.ones(2 * max(size // 512, 1) + 1), "same"))
    for _ in range(1, n):
        noise = np.fft.rfft(envelope * generator.standard_normal(number_of_points), size)
        independent.append(noise * smooth(transform) / np.maximum(smooth(noise), 1.0e-300))
    independent = np.array(independent)
    motions = np.einsum("kij,jk->ik", factors, independent) * np.exp(-1.0j * w * delays[:, None])
    length = number_of_points + int(math.ceil(delays.max() / record.time_step))
    return [Accelerogram(record.time_step, np.fft.irfft(motion, size)[:length], record.gravity, record.name) for motion in motions]
