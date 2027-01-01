"""Fit of the two parameters of a Weibull distribution, P = 1 - exp(-(s / s_u)^m), to the results of tests.

The tests without failure (censored) have only the largest value that they reached. The tests can have several groups, for example one for each
temperature, with the same exponent and a reference stress for each group. The method is the one of the maximum likelihood.
"""
import math
from statistics import NormalDist


def _WeightedLogarithms(values, scale, exponent):
    """Sum of x^m, and mean and variance of ln(x) with those weights. The values are divided by a scale to avoid large powers."""
    logarithms = [math.log(value / scale) for value in values]
    weights = [math.exp(exponent * logarithm) for logarithm in logarithms]
    total = sum(weights)
    mean = sum(w * x for w, x in zip(weights, logarithms)) / total
    return total, mean, sum(w * (x - mean)**2 for w, x in zip(weights, logarithms)) / total


def FitWeibullParameters(groups, confidence=0.95):
    """Returns the exponent and the reference stresses of the groups, with their intervals of confidence.

    groups -- list of dictionaries with the list "failed" and, if there is any, the list "censored". Only a list of values is also valid, for one group without censored tests.
    The intervals are the ones of a large number of tests. With less than about 20 they are too narrow.
    """
    if not isinstance(groups[0], dict): groups = [{"failed" : groups}]
    data = []
    for group in groups:
        failed, censored = list(group["failed"]), list(group.get("censored", []))
        if len(failed) == 0: raise Exception("There must be at least a failed test in each group.")
        if min(failed + censored) <= 0.0: raise Exception("All the values must be positive.")
        data.append((failed, failed + censored, max(failed + censored)))
    number_of_failures = sum(len(failed) for failed, _, _ in data)
    if all(len(set(values)) == 1 for _, values, _ in data): raise Exception("The values of each group are the same, so there is not any exponent.")

    def slope(exponent):
        """Derivative of the logarithm of the likelihood with respect to m, with the best reference stresses. It always decreases."""
        result = number_of_failures / exponent
        for failed, values, scale in data:
            result += sum(math.log(value / scale) for value in failed) - len(failed) * _WeightedLogarithms(values, scale, exponent)[1]
        return result

    lower, upper = 1.0, 1.0
    while slope(lower) < 0.0: lower *= 0.5
    while slope(upper) > 0.0:
        upper *= 2.0
        if upper > 1.0e6: raise Exception("The likelihood does not have a maximum. Are all the censored values lower than the failed ones?")
    while upper - lower > 1.0e-13 * upper:
        middle = 0.5 * (lower + upper)
        if middle in (lower, upper): break
        if slope(middle) > 0.0: lower = middle
        else: upper = middle
    exponent = 0.5 * (lower + upper)

    factor = NormalDist().inv_cdf(0.5 * (1.0 + confidence))
    information = number_of_failures / exponent**2 + sum(len(failed) * _WeightedLogarithms(values, scale, exponent)[2] for failed, values, scale in data)
    variance = 1.0 / information
    width = math.exp(factor * math.sqrt(variance) / exponent)
    result = {"exponent" : exponent, "exponent_interval" : (exponent / width, exponent * width), "reference_stresses" : [], "reference_stress_intervals" : []}
    for failed, values, scale in data:
        total, mean, _ = _WeightedLogarithms(values, scale, exponent)
        logarithm = math.log(total / len(failed)) / exponent
        stress = scale * math.exp(logarithm)
        derivative = (mean - logarithm) / exponent
        width = math.exp(factor * math.sqrt(1.0 / (len(failed) * exponent**2) + derivative**2 * variance))
        result["reference_stresses"].append(stress)
        result["reference_stress_intervals"].append((stress / width, stress * width))
    return result


def CalibrateWeibullParameters(weibull_stresses, initial_exponent=20.0, tolerance=1.0e-6, maximum_iterations=100):
    """Fit when the values are Weibull stresses, which depend on the exponent.

    weibull_stresses -- function that receives the exponent and returns the groups of FitWeibullParameters. LocalApproachFractureUtility.CalculateWeibullStress(exponent)
    gives the value for any exponent without a new analysis.
    """
    exponent = initial_exponent
    for _ in range(maximum_iterations):
        result = FitWeibullParameters(weibull_stresses(exponent))
        if abs(result["exponent"] - exponent) < tolerance * exponent: return result
        exponent = math.sqrt(exponent * result["exponent"])
    raise Exception("The exponent has not converged in {} iterations.".format(maximum_iterations))
