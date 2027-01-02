"""Seismic fragility curves: probability of failure against the intensity of the earthquake, P_f(a) = Phi(ln(a / A_m) / b).

J.W. Baker, Efficient analytical fragility function fitting using dynamic structural analysis, Earthquake Spectra 31(1), 2015.
I. Zentner, Numerical computation of fragility curves for NPP equipment, Nuclear Engineering and Design 240, 2010.
"""

import json
import math
import os
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass, field
from multiprocessing import get_context
from statistics import NormalDist

import numpy as np

_erfc = np.vectorize(math.erfc, otypes=[float])


def _normal_cdf(x):
    return 0.5 * _erfc(-np.asarray(x, dtype=float) / math.sqrt(2.0))


class _LogNormalCdf:
    """ln Phi(x) between -30 and 30, with a table and its derivatives (cubic Hermite, error below 1e-10), because NumPy does not have the error function"""
    limit, step = 30.0, 0.01

    def __init__(self):
        x = np.linspace(-self.limit, self.limit, int(round(2.0 * self.limit / self.step)) + 1)
        self.values = np.log(_normal_cdf(x))
        self.slopes = self.step * np.exp(-0.5 * x**2 - 0.5 * math.log(2.0 * math.pi) - self.values)

    def __call__(self, x):
        position = (np.clip(x, -self.limit, self.limit) + self.limit) / self.step
        i = np.minimum(position.astype(int), len(self.values) - 2)
        t = position - i
        return ((1.0 + 2.0 * t) * self.values[i] + t * self.slopes[i]) * (1.0 - t)**2 + ((3.0 - 2.0 * t) * self.values[i + 1] + (t - 1.0) * self.slopes[i + 1]) * t**2


_log_normal_cdf = _LogNormalCdf()


@dataclass
class FragilityCurve:
    """median: intensity with a probability of 0.5. deviation: of the logarithm of the capacity. "samples" has the medians and deviations of the bootstrap"""
    median: float
    deviation: float
    log_likelihood: float = None
    samples: np.ndarray = None
    rejected_samples: int = 0    # Of the bootstrap, without a curve
    details: dict = field(default_factory=dict)

    def CalculateProbability(self, intensities):
        return _normal_cdf(np.log(np.asarray(intensities, dtype=float) / self.median) / self.deviation)

    def CalculateIntensity(self, probability):
        return self.median * math.exp(self.deviation * NormalDist().inv_cdf(probability))

    def _get_samples(self):
        if self.samples is None: raise ValueError("The curve does not have the samples of a bootstrap.")
        return self.samples

    def _get_quantiles(self, values, estimate, levels):
        """Quantiles of the samples (rows), with the correction of their bias: B. Efron, R.J. Tibshirani, An Introduction to the Bootstrap, Chapman and Hall, 1993, chapter 14. Without it the scatter of the curves is too small"""
        normal = NormalDist()
        result = np.empty((len(levels), values.shape[1]))
        for k in range(values.shape[1]):
            below = np.mean(values[:, k] < estimate[k]) + 0.5 * np.mean(values[:, k] == estimate[k])
            bias = normal.inv_cdf(min(max(below, 0.5 / len(values)), 1.0 - 0.5 / len(values)))
            result[:, k] = np.quantile(values[:, k], [normal.cdf(2.0 * bias + normal.inv_cdf(level)) for level in levels])
        return result

    def CalculateBand(self, intensities, levels=(0.05, 0.95)):
        """Quantiles of the probability in each intensity, one row for each level"""
        medians, deviations = self._get_samples().T
        intensities = np.atleast_1d(np.asarray(intensities, dtype=float))
        positions = np.log(intensities[None, :] / medians[:, None]) / deviations[:, None]
        return _normal_cdf(self._get_quantiles(positions, np.log(intensities / self.median) / self.deviation, levels))

    def GetIntervals(self, levels=(0.05, 0.95)):
        """Of the median and of the deviation"""
        return [tuple(row) for row in self._get_quantiles(self._get_samples(), (self.median, self.deviation), levels).T]

    def CalculateSafeIntensity(self, probability=0.05, confidence=0.95):
        """Intensity with a low probability of failure and a high confidence, with the scatter of the fit (the uncertainty of the model is not in it)"""
        medians, deviations = self._get_samples().T
        values = np.log(medians) + deviations * NormalDist().inv_cdf(probability)
        return math.exp(self._get_quantiles(values[:, None], [math.log(self.CalculateIntensity(probability))], [1.0 - confidence])[0, 0])


def _fit_probit(x, failures, runs):
    """Maximum likelihood of Phi(alpha + beta x), for several sets of data (rows). The likelihood is concave, so the method of Newton converges with a line search. The rows without a maximum are nan"""
    failures, runs = np.atleast_2d(failures).astype(float), np.atleast_2d(runs).astype(float)
    others = runs - failures
    infinity = np.inf
    # Without an overlap of the intensities with and without failure the curve is a step
    lowest_failure = np.where(failures > 0.0, x, infinity).min(axis=1)
    largest_failure = np.where(failures > 0.0, x, -infinity).max(axis=1)
    lowest_other = np.where(others > 0.0, x, infinity).min(axis=1)
    largest_other = np.where(others > 0.0, x, -infinity).max(axis=1)
    valid = (lowest_failure < largest_other) & (lowest_other < largest_failure)
    centre, scale = x.mean(), max(np.ptp(x), 1.0e-300)
    z = (x - centre) / scale
    parameters = np.zeros((len(failures), 2))
    # The initial value has the mean probability
    total = np.clip(failures.sum(axis=1) / runs.sum(axis=1), 1.0e-6, 1.0 - 1.0e-6)
    parameters[:, 0] = [NormalDist().inv_cdf(value) for value in total]

    def calculate(rows, values):
        u = np.clip(values[:, :1] + values[:, 1:] * z, -30.0, 30.0)
        return u, np.sum(failures[rows] * _log_normal_cdf(u) + others[rows] * _log_normal_cdf(-u), axis=1)
    rows = np.flatnonzero(valid)
    likelihood = np.full(len(failures), np.nan)
    if len(rows) > 0: likelihood[rows] = calculate(rows, parameters[rows])[1]
    for _ in range(100):
        if len(rows) == 0: break
        u, value = calculate(rows, parameters[rows])
        density = -0.5 * u**2 - 0.5 * math.log(2.0 * math.pi)
        lower, upper = np.exp(density - _log_normal_cdf(u)), np.exp(density - _log_normal_cdf(-u))
        slope = failures[rows] * lower - others[rows] * upper
        curvature = failures[rows] * lower * (lower + u) + others[rows] * upper * (upper - u)
        gradient = np.stack((slope.sum(axis=1), (slope * z).sum(axis=1)), axis=1)
        h00, h01, h11 = curvature.sum(axis=1), (curvature * z).sum(axis=1), (curvature * z**2).sum(axis=1)
        determinant = np.maximum(h00 * h11 - h01**2, 1.0e-300)
        step = np.stack((h11 * gradient[:, 0] - h01 * gradient[:, 1], h00 * gradient[:, 1] - h01 * gradient[:, 0]), axis=1) / determinant[:, None]
        factor = np.ones(len(rows))
        for _ in range(40):
            trial = calculate(rows, parameters[rows] + factor[:, None] * step)[1]
            worse = ~(trial >= value - 1.0e-12 * np.abs(value))
            if not np.any(worse): break
            factor = np.where(worse, 0.5 * factor, factor)
        parameters[rows] += factor[:, None] * step
        likelihood[rows] = trial
        rows = rows[np.abs(factor[:, None] * step).max(axis=1) > 1.0e-9]
    beta = np.where(valid, parameters[:, 1] / scale, np.nan)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        medians, deviations = np.exp(centre - scale * parameters[:, 0] / parameters[:, 1]), 1.0 / beta
    return medians, deviations, likelihood


def FitLikelihood(intensities, failures, runs=None, bootstrap=0, seed=0):
    """Fragility curve of maximum likelihood.

    failures: for each run, if it fails. Or, with "runs", the number of failures of the runs with each intensity
    bootstrap: number of samples of the runs, with replacement, for the confidence
    """
    x, failures = np.log(_check_intensities(intensities)), np.asarray(failures, dtype=float)
    runs = np.ones(len(x)) if runs is None else np.asarray(runs, dtype=float)
    if failures.shape != x.shape or runs.shape != x.shape or np.any(failures < 0.0) or np.any(failures > runs): raise ValueError("There must be a number of failures for each intensity, not larger than the one of the runs.")
    if failures.sum() == 0.0: raise ValueError("No run has failed: there is no fragility curve. Larger intensities are needed.")
    if failures.sum() == runs.sum(): raise ValueError("All the runs have failed: there is no fragility curve. Lower intensities are needed.")
    median, deviation, likelihood = _fit_probit(x, failures, runs)
    if np.isnan(deviation[0]):
        raise ValueError("The intensities with failure and without it do not overlap, so the deviation is not determined. The median is between {:.6g} and {:.6g}. More runs between them are needed.".format(
            *sorted((math.exp(x[runs > failures].max()), math.exp(x[failures > 0.0].min())))))
    if deviation[0] <= 0.0: raise ValueError("The failures decrease with the intensity: it does not describe the failure.")
    curve = FragilityCurve(float(median[0]), float(deviation[0]), float(likelihood[0]), details={"method" : "likelihood"})
    if bootstrap > 0:
        generator = np.random.default_rng(seed)
        # Each run is an individual
        positions = np.repeat(np.arange(len(x)), runs.astype(int))
        has_failed = np.concatenate([np.arange(int(total)) < count for total, count in zip(runs, failures)])
        selected = generator.integers(0, len(positions), (bootstrap, len(positions)))
        sample_runs, sample_failures = np.zeros((bootstrap, len(x))), np.zeros((bootstrap, len(x)))
        rows = np.repeat(np.arange(bootstrap), len(positions))
        np.add.at(sample_runs, (rows, positions[selected].ravel()), 1.0)
        np.add.at(sample_failures, (rows, positions[selected].ravel()), has_failed[selected].ravel().astype(float))
        # The intensities without runs in a sample do not change its likelihood
        _set_samples(curve, *_fit_probit(x, sample_failures, sample_runs)[:2])
    return curve


def FitRegression(intensities, responses, limit, limit_deviation=0.0, bootstrap=0, seed=0):
    """Fragility curve from the responses: ln Y = ln B + c ln a + error, and the failure is Y > limit. It needs less runs than the likelihood, if the relation is a line in the logarithms: look at the details.

    limit_deviation: of the logarithm of the limit, if it is random
    """
    x, y = np.log(_check_intensities(intensities)), np.asarray(responses, dtype=float)
    if y.shape != x.shape or len(x) < 3 or np.any(y <= 0.0) or limit <= 0.0: raise ValueError("There must be a positive response for each intensity, with three or more, and a positive limit.")
    y = np.log(y)

    def fit(x, y):
        """In the last axis"""
        dx, dy = x - x.mean(axis=-1, keepdims=True), y - y.mean(axis=-1, keepdims=True)
        with np.errstate(divide="ignore", invalid="ignore"): slope = np.sum(dx * dy, axis=-1) / np.sum(dx**2, axis=-1)
        error = np.sqrt(np.sum((dy - slope[..., None] * dx)**2, axis=-1) / (x.shape[-1] - 2))
        constant = y.mean(axis=-1) - slope * x.mean(axis=-1)
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            return np.exp((math.log(limit) - constant) / slope), np.sqrt(error**2 + limit_deviation**2) / slope, slope, constant, error
    if np.ptp(x) <= 0.0: raise ValueError("All the intensities are the same.")
    median, deviation, slope, constant, error = (float(value) for value in fit(x, y))
    if slope <= 0.0: raise ValueError("The response does not increase with the intensity.")
    if deviation <= 0.0: raise ValueError("The responses do not have scatter, so the curve is a step at {:.6g}.".format(median))
    correlation = float(np.corrcoef(x, y)[0, 1])
    curve = FragilityCurve(median, deviation, details={"method" : "regression", "slope" : slope, "factor" : math.exp(constant), "error" : error, "determination" : correlation**2})
    if not x.min() <= math.log(median) <= x.max(): curve.details["warning"] = "The median is out of the intensities of the runs: it is an extrapolation."
    if bootstrap > 0:
        selected = np.random.default_rng(seed).integers(0, len(x), (bootstrap, len(x)))
        _set_samples(curve, *fit(x[selected], y[selected])[:2])
    return curve


def _check_intensities(intensities):
    values = np.asarray(intensities, dtype=float)
    if values.ndim != 1 or len(values) == 0 or not np.all(values > 0.0) or not np.all(np.isfinite(values)): raise ValueError("The intensities must be positive.")
    return values


def _set_samples(curve, medians, deviations):
    valid = np.isfinite(medians) & np.isfinite(deviations) & (deviations > 0.0) & (medians > 0.0)
    curve.samples, curve.rejected_samples = np.column_stack((medians, deviations))[valid], int(np.sum(~valid))
    if len(curve.samples) < 0.5 * len(valid): raise ValueError("More than half of the samples of the bootstrap do not have a curve. More runs are needed.")


def SampleParameters(parameters, number, seed=0):
    """Latin hypercube of independent lognormal variables. parameters: {name : (median, deviation of the logarithm)}. Returns a list of dictionaries"""
    generator = np.random.default_rng(seed)
    result = [{} for _ in range(number)]
    for name, (median, deviation) in parameters.items():
        if median <= 0.0 or deviation < 0.0: raise ValueError('The median of "{}" must be positive, and its deviation not negative.'.format(name))
        probabilities = (generator.permutation(number) + generator.uniform(1.0e-12, 1.0 - 1.0e-12, number)) / number
        for values, probability in zip(result, probabilities): values[name] = median * math.exp(deviation * NormalDist().inv_cdf(probability))
    return result


class FragilityStudy:
    """Runs of a model with several earthquakes and random parameters, and their fragility curve.

    function: receives a dictionary with the data of a run, and returns its response. The data have "id", "intensity", and all that the samples have, for example the material and the number of the record. It raises an error if the
    analysis does not converge. With several processes the function has to be in a module, and not in the main program.
    samples: list of dictionaries, with "intensity" in each one
    limit: of the response
    file_name: each run is written in it when it ends, as a line. If the study stops, the next one with the same samples only calculates the other runs.
    not_converged: "failure" or "ignored", for the runs that do not converge. There is no default value, because the analyst has to decide it: near the collapse it can be a failure, but it can also be a numerical problem.
    """

    def __init__(self, function, samples, limit, file_name="", number_of_processes=1, not_converged=None):
        if not_converged not in (None, "failure", "ignored"): raise ValueError('"not_converged" must be "failure" or "ignored".')
        _check_intensities([sample["intensity"] for sample in samples])
        self.function, self.limit, self.file_name, self.number_of_processes, self.not_converged = function, limit, file_name, number_of_processes, not_converged
        self.samples = [{"id" : i, **sample} for i, sample in enumerate(samples)]
        self.results = {}

    def _read(self):
        if not self.file_name or not os.path.exists(self.file_name): return
        with open(self.file_name) as input_file:
            for line in input_file:
                try: row = json.loads(line)
                except json.JSONDecodeError: continue # The study stopped while it was writing
                if row["id"] >= len(self.samples) or row["intensity"] != self.samples[row["id"]]["intensity"]: raise ValueError("The file {} has other samples.".format(self.file_name))
                self.results[row["id"]] = row

    def _add(self, sample, response, message):
        row = {"id" : sample["id"], "intensity" : sample["intensity"], "response" : response, "message" : message}
        self.results[sample["id"]] = row
        if self.file_name:
            with open(self.file_name, "a") as output_file: output_file.write(json.dumps(row) + "\n")

    def Run(self, repeat_not_converged=False):
        """The ones that are in the file are not repeated, except the ones that did not converge if "repeat_not_converged" is true"""
        self._read()
        pending = [sample for sample in self.samples if sample["id"] not in self.results or (repeat_not_converged and self.results[sample["id"]]["response"] is None)]
        if self.number_of_processes > 1:
            with ProcessPoolExecutor(self.number_of_processes, mp_context=get_context("spawn")) as executor:
                tasks = {executor.submit(_run, self.function, sample) : sample for sample in pending}
                for task in as_completed(tasks): self._add(tasks[task], *task.result())
        else:
            for sample in pending: self._add(sample, *_run(self.function, sample))
        return self

    def GetNotConverged(self):
        return [i for i, row in sorted(self.results.items()) if row["response"] is None]

    def _get_runs(self):
        rows = [row for _, row in sorted(self.results.items())]
        if not rows: raise ValueError("There are no results. Run has to be called before.")
        number = len(self.GetNotConverged())
        if number > 0 and self.not_converged is None: raise ValueError('{} of {} runs did not converge: {}. Choose if they are "failure" or "ignored" in "not_converged".'.format(number, len(rows), self.GetNotConverged()[:10]))
        return rows

    def FitLikelihood(self, **settings):
        rows = [row for row in self._get_runs() if row["response"] is not None or self.not_converged == "failure"]
        return FitLikelihood([row["intensity"] for row in rows], [row["response"] is None or row["response"] > self.limit for row in rows], **settings)

    def FitRegression(self, **settings):
        """The runs without convergence do not have a response, so they are not used. If they are failures, the result is not safe and the likelihood is better"""
        rows = [row for row in self._get_runs() if row["response"] is not None]
        curve = FitRegression([row["intensity"] for row in rows], [row["response"] for row in rows], self.limit, **settings)
        if self.not_converged == "failure" and self.GetNotConverged(): curve.details["warning"] = "There are failures without a response, which are not in the regression."
        return curve


def _run(function, sample):
    try: response = float(function(dict(sample)))
    except Exception as error: return None, "{}: {}".format(type(error).__name__, str(error)[:200])
    return (response, "") if math.isfinite(response) else (None, "The response is not finite")
