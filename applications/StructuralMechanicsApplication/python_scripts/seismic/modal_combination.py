"""Rules to combine the largest responses of the modes and of the directions. The responses are arrays [mode, ...] with their signs."""

import math

import numpy as np


def CalculateCQCCorrelation(angular_frequencies, damping):
    """A. Der Kiureghian, Earthquake Eng. Struct. Dyn. 9 (1981) 419-435; E. L. Wilson, A. Der Kiureghian, E. P. Bayo, ibid. 187-194"""
    w = np.asarray(angular_frequencies, dtype=float)
    z = np.broadcast_to(np.asarray(damping, dtype=float), w.shape)
    if (z <= 0.0).any(): return np.equal.outer(w, w).astype(float)
    r = w[None, :] / w[:, None]
    zi, zj = z[:, None], z[None, :]
    return 8.0 * np.sqrt(zi * zj) * (zi + r * zj) * r**1.5 / ((1.0 - r**2)**2 + 4.0 * zi * zj * r * (1.0 + r**2) + 4.0 * (zi**2 + zj**2) * r**2)


def CalculateDoubleSumCorrelation(angular_frequencies, damping, duration):
    """E. Rosenblueth, J. Elorduy, Proc. 4th World Conf. Earthquake Eng., 1969. The duration is the one of the strong motion."""
    w = np.asarray(angular_frequencies, dtype=float)
    z = np.broadcast_to(np.asarray(damping, dtype=float), w.shape)
    damped = w * np.sqrt(1.0 - z**2)
    effective = (z + 2.0 / (duration * w)) * w
    return 1.0 / (1.0 + ((damped[:, None] - damped[None, :]) / (effective[:, None] + effective[None, :]))**2)


def CalculateRigidFactors(frequencies, first_frequency, second_frequency):
    """Fraction of each modal response in phase with the ground, A. K. Gupta, Response Spectrum Method in Seismic Analysis and Design of Structures, 1990"""
    if not 0.0 < first_frequency < second_frequency: raise Exception("The two frequencies of the rule of Gupta must be positive and the second one must be larger.")
    return np.clip(np.log(np.asarray(frequencies, dtype=float) / first_frequency) / math.log(second_frequency / first_frequency), 0.0, 1.0)


def _CombineWithCorrelation(responses, correlation):
    return np.sqrt(np.maximum(np.einsum("i...,i...->...", responses, np.tensordot(correlation, responses, axes=1)), 0.0))


def CombineModes(responses, angular_frequencies, damping, rule="CQC", duration=10.0, rigid_factors=None):
    """Returns the dynamic part, always positive, and the rigid part, with sign, which is only different from zero in the rule of Gupta.

    rule -- "SRSS", "CQC", "ABS" (sum of the absolute values), "DSUM" (double sum with the duration), "TEN_PERCENT" and "GROUPING" (U.S. NRC, Regulatory Guide 1.92, revision 1), or
            "GUPTA" (the rigid part is separated, and the rest uses CQC)
    """
    responses, w = np.asarray(responses, dtype=float), np.asarray(angular_frequencies, dtype=float)
    rigid = np.zeros(responses.shape[1:])
    if rule == "SRSS":
        return np.sqrt(np.sum(responses**2, axis=0)), rigid
    if rule == "ABS":
        return np.sum(np.abs(responses), axis=0), rigid
    if rule == "CQC":
        return _CombineWithCorrelation(responses, CalculateCQCCorrelation(w, damping)), rigid
    if rule == "DSUM":
        return _CombineWithCorrelation(np.abs(responses), CalculateDoubleSumCorrelation(w, damping, duration)), rigid
    if rule == "TEN_PERCENT":
        ratios = np.maximum(w[:, None], w[None, :]) / np.minimum(w[:, None], w[None, :])
        return _CombineWithCorrelation(np.abs(responses), (ratios <= 1.1).astype(float)), rigid
    if rule == "GROUPING":
        # Each group starts in the lowest frequency without group
        correlation = np.zeros((len(w), len(w)))
        remaining = list(np.argsort(w, kind="stable"))
        while remaining:
            group = [i for i in remaining if w[i] <= 1.1 * w[remaining[0]]]
            correlation[np.ix_(group, group)] = 1.0
            remaining = remaining[len(group):]
        return _CombineWithCorrelation(np.abs(responses), correlation), rigid
    if rule == "GUPTA":
        if rigid_factors is None: raise Exception("The rule of Gupta needs the rigid factors.")
        factors = np.asarray(rigid_factors, dtype=float).reshape((-1,) + (1,) * (responses.ndim - 1))
        return _CombineWithCorrelation(np.sqrt(1.0 - factors**2) * responses, CalculateCQCCorrelation(w, damping)), np.sum(factors * responses, axis=0)
    raise Exception('Unknown rule "{}" for the modes.'.format(rule))


def CombineDirections(responses, rule="quadratic", factor=0.3):
    """Combines the responses of each direction, an array [direction, ...]. Returns an array [combination, ...] with all the combinations.

    rule -- "quadratic": square root of the sum of the squares, with both signs. "newmark": one direction plus "factor" times the other ones, with all the signs and orders. With signed
            responses all the components of a combination happen at the same time.
    """
    responses = np.asarray(responses, dtype=float)
    if rule == "quadratic":
        value = np.sqrt(np.sum(responses**2, axis=0))
        return np.stack((value, -value))
    if rule == "newmark":
        return np.tensordot(GetNewmarkFactors(len(responses), factor), responses, axes=1)
    raise Exception('Unknown rule "{}" for the directions.'.format(rule))


def GetNewmarkFactors(number_of_directions, factor=0.3):
    """Each row is a combination, with the factor of each direction"""
    rows = []
    for main in range(number_of_directions):
        for signs in np.ndindex(*(2,) * number_of_directions):
            rows.append([(1.0 - 2.0 * sign) * (1.0 if i == main else factor) for i, sign in enumerate(signs)])
    return np.unique(np.array(rows), axis=0)
