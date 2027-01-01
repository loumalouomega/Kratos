import math

import numpy as np


def EurocodeCreepCoefficient(time, loading_age, mean_strength, relative_humidity, notional_size):
    """phi(t, t0) of EN 1992-1-1, annex B.1, for class N cement.

    time: days after the loading, number or array. loading_age: days. mean_strength: f_cm in MPa. relative_humidity: percent. notional_size: 2 A_c / u in mm.
    The creep strain is the coefficient multiplied by the stress, and divided by the tangent modulus at 28 days, 1.05 E_cm.
    """
    time = np.asarray(time, dtype=float)
    a1, a2, a3 = ((35.0 / mean_strength)**exponent if mean_strength > 35.0 else 1.0 for exponent in (0.7, 0.2, 0.5))
    humidity_factor = (1.0 + (1.0 - relative_humidity / 100.0) / (0.1 * notional_size**(1.0 / 3.0)) * a1) * a2
    beta_h = min(1.5 * (1.0 + (0.012 * relative_humidity)**18) * notional_size + 250.0 * a3, 1500.0 * a3)
    return humidity_factor * 16.8 / math.sqrt(mean_strength) * EurocodeAgeFactor(loading_age) * (time / (beta_h + time))**0.3


def EurocodeAgeFactor(loading_age):
    return 1.0 / (0.1 + loading_age**0.2)


def ModelCode2010CreepCoefficient(time, loading_age, mean_strength, relative_humidity, notional_size):
    """phi(t, t0) of the fib Model Code 2010, the sum of basic and drying creep, with the arguments of EurocodeCreepCoefficient.
    The creep strain is the coefficient multiplied by the stress, and divided by the modulus at 28 days."""
    time = np.asarray(time, dtype=float)
    basic = 1.8 / mean_strength**0.7 * np.log((30.0 / loading_age + 0.035)**2 * time + 1.0)
    strength_factor = math.sqrt(35.0 / mean_strength)
    beta_h = min(1.5 * notional_size + 250.0 * strength_factor, 1500.0 * strength_factor)
    exponent = 1.0 / (2.3 + 3.5 / math.sqrt(loading_age))
    drying = 412.0 / mean_strength**1.4 * (1.0 - relative_humidity / 100.0) / (0.1 * notional_size / 100.0)**(1.0 / 3.0) / (0.1 + loading_age**0.2) * (time / (beta_h + time))**exponent
    return basic + drying


def SolidificationCompliance(time, loading_age, q2, q3, q4, n=0.1, m=0.5):
    """Basic creep compliance of the solidification theory, used by the models B3 and B4 of Bazant and co-workers, without the instantaneous part q1:

        dC/dt = n (q2 t^-m + q3) / (x + x^(1 - n)) + q4 / t,    x = t - t0 in days

    The parameters have units of 1 / stress. The integral of the first term is numerical.
    """
    time = np.atleast_1d(np.asarray(time, dtype=float))
    points, weights = np.polynomial.legendre.leggauss(40)
    result = np.empty(len(time))
    for i, final in enumerate(time):
        # With y = x^n the integrand is smooth
        y = 0.5 * final**n * (1.0 + points)
        x = y**(1.0 / n)
        result[i] = 0.5 * final**n * np.sum(weights * q2 * (loading_age + x)**(-m) / (1.0 + y)) + q3 * math.log1p(final**n) + q4 * math.log((loading_age + final) / loading_age)
    return result


def _SolveNonNegativeLeastSquares(matrix, vector):
    """Algorithm of C.L. Lawson, R.J. Hanson, Solving Least Squares Problems, 1974, chapter 23."""
    size = matrix.shape[1]
    solution, is_free = np.zeros(size), np.zeros(size, dtype=bool)
    tolerance = 1.0e-12 * np.abs(matrix.T @ vector).max()
    for _ in range(10 * size):
        gradient = matrix.T @ (vector - matrix @ solution)
        candidates = np.where(is_free, -np.inf, gradient)
        if candidates.max() <= tolerance:
            break
        is_free[np.argmax(candidates)] = True
        while True:
            trial = np.zeros(size)
            trial[is_free] = np.linalg.lstsq(matrix[:, is_free], vector, rcond=None)[0]
            if trial[is_free].min() > 0.0:
                solution = trial
                break
            limited = is_free & (trial <= 0.0)
            factor = np.min(solution[limited] / (solution[limited] - trial[limited]))
            solution += factor * (trial - solution)
            is_free &= solution > 1.0e-15 * solution.max()
            solution[~is_free] = 0.0
            if not is_free.any():
                break
    return solution


def FitKelvinChain(creep_compliance, shortest_time=1.0, longest_time=36500.0, number_of_units=8):
    """Chain of Kelvin units for a creep compliance, without the elastic part.

    creep_compliance: function of an array of times after the loading. The units have times in a geometric progression, and the compliances are the ones with the smallest relative error that are not negative.
    Returns {"KELVIN_COMPLIANCES", "KELVIN_TIMES"} and the largest relative error between the two times.
    """
    times = np.geomspace(0.3 * shortest_time, 1.5 * longest_time, number_of_units)
    samples = np.geomspace(shortest_time, longest_time, 200)
    values = np.asarray(creep_compliance(samples), dtype=float)
    matrix = (1.0 - np.exp(-samples[:, None] / times[None, :])) / values[:, None]
    compliances = _SolveNonNegativeLeastSquares(matrix, np.ones(len(samples)))
    return {"KELVIN_COMPLIANCES" : list(compliances), "KELVIN_TIMES" : list(times)}, float(np.abs(matrix @ compliances - 1.0).max())


def EurocodeKelvinChain(loading_age, mean_strength, relative_humidity, notional_size, modulus, day=1.0, number_of_units=8):
    """Parameters of the Kelvin chain with ageing for EN 1992-1-1.

    modulus: E_cm. day: a day in the units of time of the analysis. loading_age: age when the analysis starts, in days. The effect of the age when each load is applied has the form of the code.
    Returns the parameters and the largest relative error.
    """
    def compliance(time):
        return EurocodeCreepCoefficient(time, 28.0, mean_strength, relative_humidity, notional_size) / (1.05 * modulus)
    parameters, error = FitKelvinChain(compliance, number_of_units=number_of_units)
    parameters["KELVIN_TIMES"] = [day * time for time in parameters["KELVIN_TIMES"]]
    parameters.update(CREEP_AGE_EXPONENT=0.2, CREEP_AGE_CONSTANT=0.1 * day**0.2, CREEP_REFERENCE_AGE=28.0 * day, CONCRETE_AGE=loading_age * day)
    return parameters, error
