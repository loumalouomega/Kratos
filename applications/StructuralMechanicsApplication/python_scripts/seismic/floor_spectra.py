"""Spectra of the floors of a building for its equipment, with the interaction between both"""
import math

import numpy as np

from KratosMultiphysics.StructuralMechanicsApplication.seismic.accelerogram import Accelerogram
from KratosMultiphysics.StructuralMechanicsApplication.seismic.response_spectrum_tools import CalculateResponseSpectrum, GetFrequencies, ResponseSpectrum


class Equipment:
    """Oscillators on the same floor: masses, frequencies in Hz and damping ratios.

    In the model of the building the equipment is a mass fixed to the floor. Its real force is the one of the oscillators, which move T_i = 1 + p^2 / (w_i^2 - p^2 + 2 i x_i w_i p) times the floor. With H, the absolute
    acceleration of the floor for a unit force on it in the model with the mass, the motions of both models are related by

        A_new / A = 1 / (1 + H sum_i m_i (T_i - 1))

    which is exact for any linear building. With only one mode of the building it is the factor T_B / T_A of T. Igusa, A. Der Kiureghian, Generation of floor response spectra including oscillator-structure interaction, Earthquake
    Engineering and Structural Dynamics 13, 1985, as it is in the manual of CALC_SPECTRE_IPM, R4.05.08.
    """

    def __init__(self, masses, frequencies, dampings):
        self.masses = np.atleast_1d(np.asarray(masses, dtype=float))
        self.w = 2.0 * math.pi * np.broadcast_to(np.asarray(frequencies, dtype=float), self.masses.shape)
        self.dampings = np.broadcast_to(np.asarray(dampings, dtype=float), self.masses.shape)
        if np.any(self.masses < 0.0) or np.any(self.w <= 0.0) or np.any(self.dampings < 0.0): raise ValueError("The masses and the dampings of the equipment cannot be negative, and the frequencies must be positive.")
        if np.any(self.dampings == 0.0): raise ValueError("The equipment must have damping.")

    def CalculateMotionRatios(self, p):
        """T_i for the angular frequencies p: absolute motion of each oscillator divided by the one of the floor"""
        w, z, p = self.w[:, None], self.dampings[:, None], np.atleast_1d(p)
        return 1.0 + p**2 / (w**2 - p**2 + 2.0j * z * w * p)

    def CalculateFactor(self, p, accelerance):
        """A_new / A for the angular frequencies p. "accelerance" is H"""
        return 1.0 / (1.0 + accelerance * (self.masses @ (self.CalculateMotionRatios(p) - 1.0)))

    def Correct(self, record, accelerance, quiet_time=None):
        """Motion of the floor with the real equipment, from the one of the model with its mass. "accelerance" is a function of the angular frequencies"""
        if quiet_time is None:
            # The slowest oscillator loses 99.9 % of its motion
            quiet_time = 7.0 / np.min(self.dampings * self.w)
        size = 2**int(math.ceil(math.log2(len(record.acceleration) + quiet_time / record.time_step)))
        p = 2.0 * math.pi * np.fft.rfftfreq(size, record.time_step)
        values = np.fft.irfft(np.fft.rfft(record.acceleration, size) * self.CalculateFactor(p, accelerance(p)), size)
        return Accelerogram(record.time_step, values[:len(record.acceleration)], record.gravity)


def CreateModeAccelerance(mass, frequency, damping):
    """H of a floor that moves with one mode, with its mass, that includes the equipment, and its frequency in Hz"""
    w = 2.0 * math.pi * frequency
    return lambda p: -p**2 / (mass * (w**2 - p**2 + 2.0j * damping * w * p))


def CreateModalAccelerance(angular_frequencies, dampings, generalised_masses, floor_modes, residual_flexibility=0.0):
    """H from the modes of the building, whose mass includes the equipment. "floor_modes" is the displacement of the floor in each mode, and "residual_flexibility" the static displacement for a unit force of the modes that are
    not there, which can be important because the force is only in one point"""
    w, factors = np.asarray(angular_frequencies, dtype=float)[:, None], np.asarray(floor_modes, dtype=float)**2 / np.asarray(generalised_masses, dtype=float)
    z = np.broadcast_to(np.asarray(dampings, dtype=float), factors.shape)[:, None]
    return lambda p: -p**2 * (factors @ (1.0 / (w**2 - p**2 + 2.0j * z * w * p)) + residual_flexibility)


def CalculateFloorSpectra(records, dampings, frequencies=None, kind="pseudo_acceleration"):
    """Envelope of the spectra of some records, one for each damping"""
    frequencies = GetFrequencies(0.2, 50.0) if frequencies is None else frequencies
    return [ResponseSpectrum(frequencies, np.max([CalculateResponseSpectrum(record, frequencies, damping, kind) for record in records], axis=0), damping) for damping in dampings]


def CreateEnvelope(spectra):
    """Largest values of some spectra with the same damping, in all their frequencies"""
    if len({spectrum.damping for spectrum in spectra}) != 1: raise ValueError("The spectra of an envelope must have the same damping.")
    frequencies = np.unique(np.concatenate([spectrum.frequencies for spectrum in spectra]))
    return ResponseSpectrum(frequencies, np.max([spectrum(frequencies) for spectrum in spectra], axis=0), spectra[0].damping)


def Broaden(spectrum, ratio=0.15):
    """The frequencies of the building are not known exactly: each value is moved from f (1 - ratio) to f (1 + ratio), and the result is the envelope"""
    if not 0.0 <= ratio < 1.0: raise ValueError("The ratio must be between 0 and 1.")
    f = spectrum.frequencies
    frequencies = np.unique(np.concatenate([f, f * (1.0 - ratio), f * (1.0 + ratio)]))
    values = np.maximum(spectrum(frequencies / (1.0 + ratio)), spectrum(frequencies / (1.0 - ratio)))
    for frequency, value in zip(f, spectrum.accelerations):
        inside = (frequencies >= frequency * (1.0 - ratio) * (1.0 - 1.0e-12)) & (frequencies <= frequency * (1.0 + ratio) * (1.0 + 1.0e-12))
        values[inside] = np.maximum(values[inside], value)
    return ResponseSpectrum(frequencies, values, spectrum.damping)


def Smooth(spectrum, tolerance=0.1):
    """Less points, joined by lines that are never below the curve, nor over it in more than the tolerance. The valleys disappear first"""
    x, y = np.log(spectrum.frequencies), np.log(spectrum.accelerations)
    points, limit = [0], math.log(1.0 + tolerance)
    while points[-1] < len(x) - 1:
        i, best = points[-1], points[-1] + 1
        for j in range(i + 2, len(x)):
            excess = y[i] + (y[j] - y[i]) * (x[i + 1:j] - x[i]) / (x[j] - x[i]) - y[i + 1:j]
            if excess.min() >= -1.0e-12 and excess.max() <= limit: best = j
        points.append(best)
    return ResponseSpectrum(spectrum.frequencies[points], spectrum.accelerations[points], spectrum.damping)
