"""Elastic fatigue rules of the pressure vessels with stress ranges: simplified elastic-plastic factor, pairs of events and usage factor

They are the ones of ASME III NB-3200 and RCC-M B3200. The limits and the fatigue curves of the codes are not here: they are data of the user.
"""
import json
import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.stress_linearization import CalculateTresca


def CalculateRange(first, second=None):
    """Largest Tresca norm of the differences of the stresses of two histories (times, 6), or of the times of one. The components are subtracted before the norm"""
    first = np.atleast_2d(first)
    second = first if second is None else np.atleast_2d(second)
    largest = 0.0
    for stress in first: largest = max(largest, float(CalculateTresca(stress - second).max())) # By rows, for the memory
    return largest


def CalculateElasticPlasticFactor(stress_range, design_stress, m, n):
    """K_e of the range S_n of the linear part: 1 until 3 S_m, 1 / n from 3 m S_m, and linear between them"""
    if not (m > 1.0 and 0.0 < n < 1.0): raise ValueError("m must be larger than 1, and n between 0 and 1")
    ratio = stress_range / (3.0 * design_stress)
    return 1.0 if ratio <= 1.0 else min(1.0 + (1.0 - n) / (n * (m - 1.0)) * (ratio - 1.0), 1.0 / n)


def CalculateRatchetLimit(pressure_ratio):
    """Largest range of thermal stress with a linear temperature in the wall, without ratchetting, divided by the yield stress. "pressure_ratio" is the membrane stress of the pressure divided by the yield stress

    J. Bree, Elastic-plastic behaviour of thin tubes subjected to internal pressure and intermittent high-heat fluxes, Journal of Strain Analysis 2, 1967"""
    if pressure_ratio >= 1.0: return 0.0
    if pressure_ratio <= 0.0: return math.inf
    return 1.0 / pressure_ratio if pressure_ratio <= 0.5 else 4.0 * (1.0 - pressure_ratio)


class FatigueUsageCalculator:
    """Usage factor of some events in a point

    "design_stress" is S_m, "m" and "n" are the parameters of K_e, "young_modulus" is E of the analysis and "curve_modulus" the one of the curve (E by default). "fatigue_curve" has the settings of FatigueDamageModel, and by default its values are
    amplitudes. For a table of the codes: {"curve_type" : "table", "table" : [[S, N], ...]}, with interpolation of the logarithms.

    The amplitude of a pair of events is S_alt = 0.5 (E_c / E) K_e(S_n) S_p, where S_n and S_p are the largest ranges of the linear part and of the total stress between any two times of the two events, or of the same one. The pair with the largest
    amplitude takes min(n_p, n_q) cycles of both, and so on until there are no more cycles. The order of the events does not change the result.
    """
    def __init__(self, design_stress, m, n, young_modulus, fatigue_curve, curve_modulus=None):
        self.design_stress, self.m, self.n = design_stress, m, n
        self.modulus_ratio = 1.0 if curve_modulus is None else curve_modulus / young_modulus
        fatigue_curve = fatigue_curve.Clone() if isinstance(fatigue_curve, KM.Parameters) else KM.Parameters(json.dumps(fatigue_curve))
        if not fatigue_curve.Has("curve_variable"): fatigue_curve.AddString("curve_variable", "amplitude")
        self.curve = SMA.FatigueDamageModel(fatigue_curve)
        self.events = []

    def AddEvent(self, name, number_of_cycles, linear_stresses, total_stresses):
        """The stresses have the dimensions (times, 6). The linear part is membrane and bending"""
        if number_of_cycles < 0: raise ValueError("The number of cycles of \"{}\" is negative".format(name))
        linear_stresses, total_stresses = np.atleast_2d(linear_stresses), np.atleast_2d(total_stresses)
        if linear_stresses.shape != total_stresses.shape or total_stresses.shape[1] != 6: raise ValueError("The stresses of the event \"{}\" must have the same dimensions, times x 6".format(name))
        if name in [event[0] for event in self.events]: raise ValueError("The event \"{}\" is repeated".format(name))
        self.events.append((name, number_of_cycles, linear_stresses, total_stresses))

    def CalculateAmplitude(self, first, second):
        """S_n, S_p, K_e and S_alt of two events, by index"""
        linear, total = CalculateRange(self.events[first][2], self.events[second][2]), CalculateRange(self.events[first][3], self.events[second][3])
        factor = CalculateElasticPlasticFactor(linear, self.design_stress, self.m, self.n)
        return linear, total, factor, 0.5 * self.modulus_ratio * factor * total

    def Calculate(self):
        """Usage factor, and the list of the pairs with their cycles and usage"""
        pairs = []
        for i in range(len(self.events)):
            for j in range(i, len(self.events)):
                linear, total, factor, amplitude = self.CalculateAmplitude(i, j)
                names = sorted((self.events[i][0], self.events[j][0]))
                pairs.append({"events" : names, "indices" : (i, j), "linear_range" : linear, "total_range" : total, "elastic_plastic_factor" : factor, "amplitude" : amplitude})
        # With equal amplitudes (without the round-off), first the events that have them by themselves, which leaves more cycles for the other pairs, and then by name
        pairs.sort(key=lambda pair: (-float("{:.9e}".format(pair["amplitude"])), pair["events"][0] != pair["events"][1], pair["events"]))
        cycles, usage, result = [event[1] for event in self.events], 0.0, []
        for pair in pairs:
            i, j = pair.pop("indices")
            number = min(cycles[i], cycles[j])
            if number <= 0: continue
            cycles[i] -= number
            if i != j: cycles[j] -= number
            allowed = self.curve.CalculateCyclesToFailure(-pair["amplitude"], pair["amplitude"]) if pair["amplitude"] > 0.0 else math.inf
            pair.update({"cycles" : number, "allowed_cycles" : allowed, "usage" : number / allowed})
            usage += pair["usage"]
            result.append(pair)
        return usage, result
