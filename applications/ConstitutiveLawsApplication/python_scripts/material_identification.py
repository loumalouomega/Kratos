import json
import math
import re
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from statistics import NormalDist

import numpy as np

import KratosMultiphysics as KM
from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis


def _set_parameter(material, name, value):
    """A name as CHABOCHE_C[1] is a component of a vector"""
    match = re.fullmatch(r"(\w+)\[(\d+)\]", name)
    if match is None: material[name] = value
    else:
        vector, index = material.get(match[1], []), int(match[2])
        if index >= len(vector): raise Exception('The parameter "{}" needs the initial vector in "material_parameters".'.format(name))
        vector[index] = value


class MaterialPointExperiment:
    """A test of a material, and its simulation with MaterialPointAnalysis.

    The path is the measured one: each measure of the controlled components is the end of a linear part of the path, so cyclic tests and noise in the controls are not a problem. "substeps" are the steps in each part.

    controls: {component : ("strain" or "stress", values)}, with one value (constant) or one for each measure
    observations: [{"name", "values", "stress" : {component : factor}, "strain" : {component : factor}, "offset", "variable", "standard_deviation", "from_start"}]. With "from_start" the value of a very small time is subtracted.
    analysis: other settings of MaterialPointAnalysis, as "initial_stress" or "linear_conditions"
    time: of each measure. Without it, it is the number of the measure.
    """

    def __init__(self, name, constitutive_law, controls, observations, time=None, analysis=None, substeps=4, weight=1.0):
        self.name, self.weight, self.observations = name, weight, observations
        size = len(observations[0]["values"])
        for observation in observations:
            if len(observation["values"]) != size: raise Exception('The columns of the test "{}" do not have the same size.'.format(name))
            observation["values"] = np.asarray(observation["values"], dtype=float)
            if not np.all(np.isfinite(observation["values"])): raise Exception('The test "{}" has values that are not numbers.'.format(name))
        times = np.arange(1.0, size + 1.0) if time is None else np.asarray(time, dtype=float)
        if len(times) != size or times[0] < 0.0 or np.any(np.diff(times) <= 0.0): raise Exception('The times of the test "{}" must be increasing and not negative.'.format(name))
        self.has_start = bool(times[0] == 0.0)
        self.reference = any(observation.get("from_start", False) for observation in observations)
        self.times, self.substeps = times, substeps
        initial_stress = (analysis or {}).get("initial_stress", [])
        self.settings = dict(analysis or {})
        self.settings["constitutive_law"] = constitutive_law
        self.settings["controls"] = {}
        self.initial_stress = initial_stress
        for component, (kind, values) in controls.items():
            values = np.asarray(values, dtype=float)
            if values.ndim == 0: self.settings["controls"][component] = {"type" : kind, "value" : float(values)}
            else:
                if len(values) != size: raise Exception('The columns of the test "{}" do not have the same size.'.format(name))
                start = 0.0
                if kind == "stress" and len(initial_stress) > 0: start = initial_stress[MaterialPointAnalysis.components[len(initial_stress)].index(component)]
                rows = [[float(a), float(b)] for a, b in zip(times, values)]
                self.settings["controls"][component] = {"type" : kind, "table" : rows if self.has_start else [[0.0, start]] + rows}
        ends = times[1:] if self.has_start else times
        steps = [] if not self.reference else [1.0e-9 * float(ends[0])]
        previous = 0.0
        for end in ends:
            steps += [float(previous + (end - previous) * (i + 1) / substeps) for i in range(substeps)]
            previous = end
        self.settings["time_steps"] = {"times" : steps}
        self.settings["output_variables"] = [observation["variable"] for observation in observations if observation.get("variable")]
        if self.has_start and self.settings["output_variables"]: raise Exception('The test "{}" has a measure at the time zero, and internal variables.'.format(name))

    @property
    def values(self):
        return np.concatenate([observation["values"] for observation in self.observations])

    @property
    def standard_deviations(self):
        """Without them, 1 % of the largest value of each observation"""
        return np.concatenate([np.full(len(observation["values"]), observation.get("standard_deviation") or 0.01 * max(np.abs(observation["values"]).max(), 1.0e-300)) for observation in self.observations])

    def Calculate(self, material):
        settings = dict(self.settings)
        settings["material_parameters"] = material
        analysis = MaterialPointAnalysis(KM.Parameters(json.dumps(settings)))
        results = analysis.Run()
        names = analysis.components[analysis.strain_size]
        columns = []
        first = (1 if self.reference else 0) + self.substeps - 1
        for observation in self.observations:
            value = np.full(len(results["TIME"]), float(observation.get("offset", 0.0)))
            start = float(observation.get("offset", 0.0))
            for key, result in (("stress", np.array(results["CAUCHY_STRESS_VECTOR"])), ("strain", np.array(results["STRAIN"]))):
                for component, factor in observation.get(key, {}).items():
                    index = names.index(component)
                    value += factor * result[:, index]
                    if key == "stress" and len(self.initial_stress) > 0: start += factor * self.initial_stress[index]
            if observation.get("variable"): value += np.array(results[observation["variable"]], dtype=float)
            if observation.get("from_start", False): value, start = value - value[0], 0.0
            measures = value[first::self.substeps]
            columns.append(np.concatenate(([start], measures)) if self.has_start else measures)
        return np.concatenate(columns)


class FunctionExperiment:
    """A test with any model, for example a finite element analysis. "function" receives a dictionary with all the material parameters, and returns the values that are compared"""

    def __init__(self, name, function, values, standard_deviations=None, weight=1.0):
        self.name, self.function, self.values, self.weight = name, function, np.asarray(values, dtype=float), weight
        if standard_deviations is None: standard_deviations = 0.01 * np.abs(self.values).max()
        self.standard_deviations = np.broadcast_to(np.asarray(standard_deviations, dtype=float), self.values.shape)

    def Calculate(self, material):
        return np.asarray(self.function(material), dtype=float)


def CreateExperiment(constitutive_law, settings):
    """Usual tests. "data" has the columns, or "data_file" is a text file with them and their names in the first line, separated with commas.

    - "tension": strain, stress. Uniaxial stress with any path of the strain, so it is also the cyclic test ("cyclic" is the same).
    - "creep": time, strain, and "stress", which can be a column or a value. With "only_creep_strain" the strain does not have the elastic one.
    - "relaxation": time, stress, and "strain", a column or a value.
    - "triaxial": axial_strain, deviator, and, if they are measured, volumetric_strain (drained) or pore_pressure (the increment, with "undrained"). "cell_pressure" is the initial effective one. Compression is positive.
    - "oedometer": axial_stress, axial_strain. "initial_stress" is the axial one, and "lateral_ratio" the one between the initial stresses. Effective stresses, and compression is positive.

    "standard_deviation": {column : value}, of the noise of the measures. Without it the noise is 1 % of the largest value, and it only gives the weights of the columns.
    Other settings: "name", "weight", "substeps", "analysis" (settings of MaterialPointAnalysis, as "temperature").
    """
    defaults = {"type" : "", "name" : "", "data" : {}, "data_file" : "", "standard_deviation" : {}, "weight" : 1.0, "substeps" : 4, "analysis" : {}, "stress" : None, "strain" : None, "only_creep_strain" : False,
        "undrained" : False, "cell_pressure" : 0.0, "initial_stress" : 0.0, "lateral_ratio" : 1.0}
    unknown = set(settings) - set(defaults)
    if unknown: raise Exception("Unknown settings of a test: {}.".format(", ".join(sorted(unknown))))
    settings = {**defaults, **settings}
    kind, data = settings["type"], dict(settings["data"])
    if settings["data_file"]:
        table = np.genfromtxt(settings["data_file"], delimiter=",", names=True)
        data.update({name : np.atleast_1d(table[name]) for name in table.dtype.names})
    used = set()

    def get(column):
        used.add(column)
        if column not in data: raise Exception('The test "{}" needs the column "{}".'.format(kind, column))
        return np.asarray(data[column], dtype=float)

    def get_control(column): return get(column) if settings[column] is None else settings[column]

    def observe(column, **values): return {"name" : column, "values" : get(column), "standard_deviation" : settings["standard_deviation"].get(column), **values}
    analysis, time = dict(settings["analysis"]), None
    if kind in ("tension", "cyclic"):
        controls, observations = {"XX" : ("strain", get("strain"))}, [observe("stress", stress={"XX" : 1.0})]
    elif kind == "creep":
        time = get("time")
        controls, observations = {"XX" : ("stress", get_control("stress"))}, [observe("strain", strain={"XX" : 1.0}, from_start=settings["only_creep_strain"])]
    elif kind == "relaxation":
        time = get("time")
        controls, observations = {"XX" : ("strain", get_control("strain"))}, [observe("stress", stress={"XX" : 1.0})]
    elif kind == "triaxial":
        # The axis is Y, so the laws for axisymmetric solids are also valid
        pressure = settings["cell_pressure"]
        controls = {"YY" : ("strain", -get("axial_strain"))}
        observations = [observe("deviator", stress={"XX" : 1.0, "YY" : -1.0})]
        size = _get_strain_size(constitutive_law)
        analysis["initial_stress"] = [-pressure] * 3 + [0.0] * (size - 3)
        if settings["undrained"]:
            analysis["linear_conditions"] = {"XX" : {"stress_factors" : [1.0, 0.0, -1.0] + [0.0] * (size - 3), "value" : 0.0}, "ZZ" : {"strain_factors" : [1.0] * 3 + [0.0] * (size - 3), "value" : 0.0}}
            if "pore_pressure" in data: observations.append(observe("pore_pressure", stress={"XX" : 1.0}, offset=pressure))
        else:
            controls.update({"XX" : ("stress", -pressure), "ZZ" : ("stress", -pressure)})
            if "volumetric_strain" in data: observations.append(observe("volumetric_strain", strain={"XX" : -1.0, "YY" : -1.0, "ZZ" : -1.0}))
    elif kind == "oedometer":
        stress, lateral = settings["initial_stress"], settings["initial_stress"] * settings["lateral_ratio"]
        size = _get_strain_size(constitutive_law)
        analysis["initial_stress"] = [-lateral, -stress, -lateral] + [0.0] * (size - 3)
        controls = {"XX" : ("strain", 0.0), "YY" : ("stress", -get("axial_stress")), "ZZ" : ("strain", 0.0)}
        observations = [observe("axial_strain", strain={"YY" : -1.0})]
    else: raise Exception('Unknown type of test "{}". The options are "tension", "cyclic", "creep", "relaxation", "triaxial" and "oedometer".'.format(kind))
    unknown = (set(data) | set(settings["standard_deviation"])) - used - ({"stress", "strain"} if settings["data_file"] else set())
    if unknown: raise Exception('The test "{}" does not use the columns {}.'.format(kind, ", ".join(sorted(unknown))))
    return MaterialPointExperiment(settings["name"] or kind, constitutive_law, controls, observations, time, analysis, settings["substeps"], settings["weight"])


def _get_strain_size(constitutive_law):
    name = constitutive_law["name"] if isinstance(constitutive_law, dict) else constitutive_law
    size = KM.KratosGlobals.GetConstitutiveLaw(name).GetStrainSize()
    if size not in (4, 6): raise Exception("The tests of soils need laws for 3D or for axisymmetric solids.")
    return size


def _calculate(arguments):
    """It is not a method, because other processes use it. Without convergence the result is nan"""
    experiment, material = arguments
    try: return experiment.Calculate(json.loads(material))
    except RuntimeError: return np.full(len(experiment.values), np.nan)


def _student_factor(confidence, freedom):
    """Two-sided quantile of the distribution of Student, with its expansion from the normal one: M. Abramowitz, I.A. Stegun, Handbook of Mathematical Functions, 1964, 26.7.5"""
    z = NormalDist().inv_cdf(0.5 + 0.5 * confidence)
    return z + (z**3 + z) / (4.0 * freedom) + (5.0 * z**5 + 16.0 * z**3 + 3.0 * z) / (96.0 * freedom**2) + (3.0 * z**7 + 19.0 * z**5 + 17.0 * z**3 - 15.0 * z) / (384.0 * freedom**3)


class IdentificationResult:
    """Parameters and their quality.

    values: {name : value}
    relative_errors: standard deviations of the logarithms, so 0.01 is 1 %. For the parameters with linear scale they are absolute. They are infinite if the data do not see the parameter
    intervals: {name : (lower, upper)}, with the confidence of the settings
    correlation: matrix. Numbers near 1 or -1 mean that the data only see a combination of both parameters
    undetermined: names of the parameters with a relative error above the limit of the settings, or without an error
    at_bounds: parameters in one of their bounds. Their errors are not in the results
    noise: standard deviation of the residuals, relative to the one of the data. If this one is known, it must be near 1: with larger numbers the law cannot follow the data
    """

    def __init__(self, **values):
        self.__dict__.update(values)

    def GetMaterialParameters(self):
        """All the parameters of the law, as in the materials file"""
        return KM.Parameters(json.dumps(self.material))

    def __str__(self):
        lines = ["Parameter                            Value   Std. deviation   Interval of {:.0f} %".format(100.0 * self.confidence)]
        for name, value in self.values.items():
            note = "  in its bound" if name in self.at_bounds else "  NOT DETERMINED by the data" if name in self.undetermined else ""
            lines.append("{:30s} {:12.6g} {:14.3g}   {:.6g} ... {:.6g}{}".format(name, value, self.relative_errors[name], *self.intervals[name], note))
        for first, second, value in self.GetCorrelatedPairs(): lines.append("Correlation of {} and {}: {:.3f}".format(first, second, value))
        lines.append("Noise: {:.3g}. Cost: {:.6g}. Calculations: {}".format(self.noise, self.cost, self.evaluations))
        for name, error in self.experiment_errors.items(): lines.append("Mean error of {}: {:.3g} standard deviations".format(name, error))
        return "\n".join(lines)

    def GetCorrelatedPairs(self, limit=0.95):
        names = list(self.values)
        return [(names[i], names[j], self.correlation[i, j]) for i in range(len(names)) for j in range(i) if abs(self.correlation[i, j]) > limit]


class MaterialIdentification:
    """Parameters of a constitutive law from tests, with weighted least squares.

    The cost is the sum of ((y - y_measured) / standard deviation)^2, with the weight of each test. The method is the one of Levenberg and Marquardt (D.W. Marquardt, SIAM J. Appl. Math. 11, 1963) with the steps projected on the bounds,
    in the logarithms of the parameters. With "number_of_starts" it also starts from other points of a latin hypercube (M.D. McKay, R.J. Beckman, W.J. Conover, Technometrics 21, 1979) between the bounds, and takes the best result.

    "parameters": {name : {"initial", "bounds" : [lower, upper], "scale" : "log" or "linear"}}. A component of a vector is for example CHABOCHE_C[0], and its vector must be in "material_parameters".
    "material_parameters": the other parameters of the law, which are constant
    "tests": list, see CreateExperiment. Other ones, also with finite elements, are added with AddExperiment

    The covariance is the one of the linear problem in the solution, s^2 (J^T J)^-1, with the noise s of the residuals, for errors that are independent. If the law cannot follow the data the intervals are too small: look at the curves.
    """

    def __init__(self, settings):
        if isinstance(settings, KM.Parameters): settings = json.loads(settings.WriteJsonString())
        defaults = self.GetDefaultParameters()
        unknown = set(settings) - set(defaults)
        if unknown: raise Exception("Unknown settings of the identification: {}.".format(", ".join(sorted(unknown))))
        self.settings = {**defaults, **settings}
        if not self.settings["parameters"]: raise Exception("There are no parameters to identify.")
        self.names, self.is_log, lower, upper, initial = [], [], [], [], []
        for name, values in self.settings["parameters"].items():
            if set(values) - {"initial", "bounds", "scale"}: raise Exception('Unknown settings of the parameter "{}".'.format(name))
            is_log = values.get("scale", "log") == "log"
            bounds = values.get("bounds", [0.0 if is_log else -math.inf, math.inf])
            value = values["initial"]
            if not bounds[0] <= value <= bounds[1] or bounds[0] >= bounds[1]: raise Exception('The initial value of "{}" is out of its bounds.'.format(name))
            if is_log and (value <= 0.0 or bounds[0] < 0.0): raise Exception('The parameter "{}" is not positive, so it needs "scale" : "linear".'.format(name))
            self.names.append(name)
            self.is_log.append(is_log)
            transform = (lambda x: math.log(x) if x > 0.0 else -math.inf) if is_log else float
            lower.append(transform(bounds[0]))
            upper.append(transform(bounds[1]))
            initial.append(transform(value))
        self.is_log, self.lower, self.upper, self.initial = np.array(self.is_log), np.array(lower), np.array(upper), np.array(initial)
        # Increments of the linear parameters
        ranges = np.where(np.isfinite(self.upper - self.lower), self.upper - self.lower, np.maximum(np.abs(self.initial), 1.0))
        self.increments = self.settings["relative_increment"] * np.where(self.is_log, 1.0, ranges)
        self.experiments = [CreateExperiment(self.settings["constitutive_law"], test) for test in self.settings["tests"]]
        self.evaluations, self.executor = 0, None

    @staticmethod
    def GetDefaultParameters():
        return {
            "constitutive_law"    : "",
            "material_parameters" : {},
            "parameters"          : {},
            "tests"               : [],
            "number_of_starts"    : 1,
            "random_seed"         : 0,
            "max_iterations"      : 60,
            "tolerance"           : 1.0e-8,
            "relative_increment"  : 1.0e-4,
            "confidence"          : 0.95,
            "undetermined_limit"  : 0.5,
            "number_of_processes" : 1}

    def AddExperiment(self, experiment):
        self.experiments.append(experiment)

    def GetMaterial(self, x):
        material = json.loads(json.dumps(self.settings["material_parameters"]))
        for name, value, is_log in zip(self.names, x, self.is_log): _set_parameter(material, name, float(math.exp(value) if is_log else value))
        return material

    def _residuals(self, points):
        """A row for each point"""
        tasks = [(experiment, json.dumps(self.GetMaterial(x))) for x in points for experiment in self.experiments]
        self.evaluations += len(points)
        results = list(map(_calculate, tasks) if self.executor is None else self.executor.map(_calculate, tasks))
        number = len(self.experiments)
        return np.array([np.concatenate([(results[i * number + j] - experiment.values) / experiment.standard_deviations for j, experiment in enumerate(self.experiments)]) for i in range(len(points))])

    def _jacobian(self, x, residual):
        """Forward differences, or backward ones next to the upper bounds or if there is no convergence"""
        signs = np.where(x + self.increments > self.upper, -1.0, 1.0)
        points = [x + np.eye(len(x))[i] * signs[i] * self.increments[i] for i in range(len(x))]
        values = self._residuals(points)
        for i in np.nonzero(~np.all(np.isfinite(values), axis=1))[0]:
            signs[i] *= -1.0
            values[i] = self._residuals([x + np.eye(len(x))[i] * signs[i] * self.increments[i]])[0]
            if not np.all(np.isfinite(values[i])): raise Exception('The tests cannot be calculated near the value of "{}".'.format(self.names[i]))
        return ((values - residual) / (signs * self.increments)[:, None]).T

    def _minimise(self, x):
        residual = self._residuals([x])[0] * self.weights
        cost = residual @ residual
        if not np.isfinite(cost): return x, math.inf
        damping = 1.0e-2
        for _ in range(self.settings["max_iterations"]):
            jacobian = self._jacobian(x, residual / self.weights) * self.weights[:, None]
            gradient = jacobian.T @ residual
            # The parameters in a bound that want to go out of it do not move
            free = ~(((x <= self.lower) & (gradient > 0.0)) | ((x >= self.upper) & (gradient < 0.0)))
            if not np.any(free): break
            matrix = jacobian[:, free].T @ jacobian[:, free]
            diagonal = np.maximum(np.diag(matrix), 1.0e-12 * np.diag(matrix).max() + 1.0e-300)
            reduction = step = 0.0
            while damping < 1.0e12:
                change = np.zeros(len(x))
                change[free] = -np.linalg.solve(matrix + np.diag(damping * diagonal), gradient[free])
                # Steps of more than a factor 10 are not reliable
                change = np.where(self.is_log, np.clip(change, -2.3, 2.3), change)
                trial = np.clip(x + change, self.lower, self.upper)
                trial_residual = self._residuals([trial])[0] * self.weights
                trial_cost = trial_residual @ trial_residual
                if np.isfinite(trial_cost) and trial_cost <= cost:
                    reduction, step = cost - trial_cost, np.max(np.abs(trial - x) / np.where(self.is_log, 1.0, np.maximum(np.abs(x), self.increments)))
                    x, residual, cost = trial, trial_residual, trial_cost
                    damping = max(damping * 0.2, 1.0e-12)
                    break
                damping *= 5.0
            else: break
            if reduction <= self.settings["tolerance"] * max(cost, 1.0e-20 * len(residual)) or step <= self.settings["tolerance"]: break
        return x, cost

    def _get_starts(self):
        number = self.settings["number_of_starts"]
        if number <= 1: return [self.initial]
        if not np.all(np.isfinite(self.lower) & np.isfinite(self.upper)): raise Exception('With more than one start all the parameters need positive and finite "bounds".')
        generator = np.random.default_rng(self.settings["random_seed"])
        cells = np.array([generator.permutation(number - 1) for _ in self.names]).T
        return [self.initial] + list(self.lower + (cells + generator.random(cells.shape)) / (number - 1) * (self.upper - self.lower))

    def Run(self):
        if not self.experiments: raise Exception("There are no tests.")
        size = sum(len(experiment.values) for experiment in self.experiments)
        if size <= len(self.names): raise Exception("There are {} measures and {} parameters.".format(size, len(self.names)))
        self.weights = np.concatenate([np.full(len(experiment.values), math.sqrt(experiment.weight)) for experiment in self.experiments])
        self.evaluations = 0
        try:
            if self.settings["number_of_processes"] > 1:
                # A copy of the process with the threads of Kratos would not be safe
                self.executor = ProcessPoolExecutor(self.settings["number_of_processes"], mp_context=get_context("spawn"))
            solutions = [self._minimise(x) for x in self._get_starts()]
            x, cost = min(solutions, key=lambda solution: solution[1])
            if not np.isfinite(cost): raise Exception("The tests cannot be calculated with the initial parameters.")
            return self._create_result(x, cost, [solution[1] for solution in solutions])
        finally:
            if self.executor is not None: self.executor.shutdown()
            self.executor = None

    def _create_result(self, x, cost, costs):
        residual = self._residuals([x])[0]
        jacobian = self._jacobian(x, residual)
        number = len(x)
        at_bounds = (x <= self.lower) | (x >= self.upper)
        free = np.nonzero(~at_bounds)[0]
        # The weights are not errors, so they are not in the noise
        freedom = max(len(residual) - len(free), 1)
        noise = math.sqrt(residual @ residual / freedom)
        deviations, correlation = np.full(number, np.inf), np.eye(number)
        deviations[at_bounds] = 0.0
        if len(free) > 0:
            scales = np.linalg.norm(jacobian[:, free], axis=0)
            seen = free[scales > 1.0e-7 * max(scales.max(), 1.0e-300)]
            scales = np.linalg.norm(jacobian[:, seen], axis=0)
            weighted = jacobian[:, seen] / scales * self.weights[:, None]
            u, s, vh = np.linalg.svd(weighted, full_matrices=False)
            # The differences do not see smaller values
            determined = s > 1.0e-6 * s[0]
            root = vh[determined].T @ (u[:, determined].T * self.weights / s[determined][:, None]) * noise
            covariance = root @ root.T
            values = np.sqrt(np.diag(covariance))
            correlation[np.ix_(seen, seen)] = covariance / np.outer(values, values)
            values = np.where(np.any(np.abs(vh[~determined]) > 1.0e-2, axis=0), np.inf, values)
            deviations[seen] = values / scales
        factor = _student_factor(self.settings["confidence"], freedom)
        final = np.where(self.is_log, np.exp(x), x)
        intervals = {}
        with np.errstate(over="ignore"):
            for i, name in enumerate(self.names):
                limits = [x[i] - factor * deviations[i], x[i] + factor * deviations[i]]
                limits = [max(limits[0], self.lower[i]), min(limits[1], self.upper[i])]
                intervals[name] = tuple(float(np.exp(limit)) if self.is_log[i] else float(limit) for limit in limits)
        relative = np.where(self.is_log, deviations, deviations / np.maximum(np.abs(x), self.increments))
        errors, first = {}, 0
        for i, experiment in enumerate(self.experiments):
            name = experiment.name if experiment.name not in errors else "{} {}".format(experiment.name, i + 1)
            errors[name] = float(np.sqrt(np.mean(residual[first:first + len(experiment.values)]**2)))
            first += len(experiment.values)
        return IdentificationResult(values=dict(zip(self.names, map(float, final))), material=self.GetMaterial(x), relative_errors=dict(zip(self.names, map(float, deviations))), intervals=intervals, correlation=correlation,
            undetermined=[name for name, value in zip(self.names, relative) if value > self.settings["undetermined_limit"]], at_bounds=[name for name, value in zip(self.names, at_bounds) if value], noise=noise, cost=float(cost),
            costs=costs, evaluations=self.evaluations, experiment_errors=errors, confidence=self.settings["confidence"])

    def Plot(self, result, file_name):
        """The measures and the curves of the result"""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        figure, axes = plt.subplots(1, len(self.experiments), figsize=(5.0 * len(self.experiments), 4.0), squeeze=False)
        for axis, experiment in zip(axes[0], self.experiments):
            values = experiment.Calculate(json.loads(json.dumps(result.material)))
            axis.plot(experiment.values, "o", markersize=3, fillstyle="none", label="measures")
            axis.plot(values, "-", label="law")
            axis.set_title(experiment.name)
            axis.set_xlabel("number of the measure")
            axis.legend()
        figure.tight_layout()
        figure.savefig(file_name, dpi=150)
        plt.close(figure)
