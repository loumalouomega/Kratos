import typing

import numpy

import KratosMultiphysics as Kratos
import KratosMultiphysics.LinearSolversApplication
import KratosMultiphysics.StructuralMechanicsApplication as KratosSM
import KratosMultiphysics.SystemIdentificationApplication as KratosSI
from KratosMultiphysics import python_linear_solver_factory as linear_solver_factory
from KratosMultiphysics.SystemIdentificationApplication.utilities.modal_updating import PropertyFactors


class _Triplets:
    """Sparse matrix for the operations with NumPy"""
    def __init__(self, matrix: 'Kratos.CompressedMatrix | numpy.ndarray') -> None:
        if isinstance(matrix, Kratos.CompressedMatrix):
            self.size = matrix.Size1()
            pointers = numpy.array(matrix.index1_data(), dtype=int)[:self.size + 1]
            self.rows = numpy.repeat(numpy.arange(self.size), numpy.diff(pointers))
            self.columns = numpy.array(matrix.index2_data(), dtype=int)[:pointers[-1]]
            self.values = numpy.array(matrix.value_data(), dtype=float)[:pointers[-1]]
        else:
            matrix = numpy.array(matrix, dtype=float)
            self.size = len(matrix)
            self.rows, self.columns = numpy.nonzero(matrix)
            self.values = matrix[self.rows, self.columns]

    def Multiply(self, vector: numpy.ndarray) -> numpy.ndarray:
        return numpy.bincount(self.rows, weights=self.values * vector[self.columns], minlength=self.size)


class _Factorization:
    """Of a sparse matrix, which can be indefinite, from groups of rows, columns and values that can be repeated"""
    def __init__(self, size: int, groups: 'list[tuple[numpy.ndarray, numpy.ndarray, numpy.ndarray]]') -> None:
        rows, columns, values = (numpy.concatenate(items) for items in zip(*groups))
        # The complete diagonal, so there are no empty rows
        keys, inverse = numpy.unique(numpy.concatenate([rows * size + columns, numpy.arange(size) * (size + 1)]), return_inverse=True)
        values = numpy.bincount(inverse, weights=numpy.concatenate([values, numpy.zeros(size)]), minlength=len(keys))
        pointers = numpy.searchsorted(keys, numpy.arange(size + 1) * size)
        self.matrix = Kratos.CompressedMatrix(pointers.astype(numpy.uint64), (keys % size).astype(numpy.uint64), values)
        self.solver = linear_solver_factory.ConstructSolver(Kratos.Parameters("""{"solver_type" : "LinearSolversApplication.sparse_lu"}"""))
        self.solution, self.size = Kratos.Vector(size, 0.0), size
        self.solver.InitializeSolutionStep(self.matrix, self.solution, Kratos.Vector(size, 0.0))

    def Solve(self, vector: numpy.ndarray) -> numpy.ndarray:
        self.solver.PerformSolutionStep(self.matrix, self.solution, Kratos.Vector(vector))
        result = numpy.array(self.solution)
        if not numpy.all(numpy.isfinite(result)):
            raise RuntimeError("The system of the constitutive relation error is singular. The sensors and the model do not determine the motion.")
        return result


class ConstitutiveRelationError:
    """Error in the constitutive relation of a model of matrices K and M with a measured mode: the frequency w and the values y of the sensors, which see H u.

        E = min  g/2 (u - v)^T K (u - v) + (1 - g)/2 w^2 (u - z)^T M (u - z) + (1 - a)/a (H u - y)^T G (H u - y)     with    K v = w^2 M z

    u is the motion, compatible and close to the measurement, v gives the stresses and z the forces of inertia, which are in equilibrium. The first term is the error of the stiffness, and the second one of the mass. With e = u - v the
    conditions of the minimum are  u - z = -g / (1 - g) e  and a system with the unknowns e and u, which is symmetric and indefinite:

        -g (K + g / (1 - g) w^2 M) e + g (K - w^2 M) u = 0
         g (K - w^2 M) e + 2 (1 - a) / a H^T G H u     = 2 (1 - a) / a H^T G y

    See A. Deraemaeker, P. Ladeveze, P. Leconte, Reduced bases for model updating in structural dynamics based on constitutive relation error, CMAME 191, 2002.

    Args:
        stiffness, mass: Without the fixed dofs, sparse matrices of Kratos or dense ones of NumPy.
        observation (numpy.ndarray): H, with one row for each sensor.
        model_factor (float): g, between 0 and 1. With a low value the stiffness can have more error than the mass.
        measurement_factor (float): a, between 0 and 1. With a value near 1 the measurement has less weight, for noisy data. The metric G is very stiff for sensors that are near, so their noise is a large energy: with 2 % of noise
            in the modes of a plate the values 0.5 and 0.9 do not find the error of the model, and 0.99 to 0.9999 do.
    """
    def __init__(self, stiffness: 'Kratos.CompressedMatrix | numpy.ndarray', mass: 'Kratos.CompressedMatrix | numpy.ndarray', observation: numpy.ndarray, model_factor: float = 0.5, measurement_factor: float = 0.5) -> None:
        if not (0.0 < model_factor < 1.0 and 0.0 < measurement_factor < 1.0):
            raise RuntimeError(f"The factors of the model and of the measurement must be between 0 and 1, and they are {model_factor} and {measurement_factor}.")
        self.stiffness, self.mass, self.observation = _Triplets(stiffness), _Triplets(mass), numpy.atleast_2d(numpy.array(observation, dtype=float))
        if self.observation.shape[1] != self.stiffness.size:
            raise RuntimeError(f"The observation matrix has {self.observation.shape[1]} columns and the model {self.stiffness.size} unknowns.")
        self.model_factor, self.measurement_factor = model_factor, measurement_factor

    def CalculateMetric(self, angular_frequency: float) -> numpy.ndarray:
        """G: the matrix K + w^2 M condensed to the sensors, so the term of the measurement is also an energy"""
        k, m = self.stiffness, self.mass
        factorization = _Factorization(k.size, [(k.rows, k.columns, k.values), (m.rows, m.columns, angular_frequency**2 * m.values)])
        flexibility = self.observation @ numpy.array([factorization.Solve(row) for row in self.observation]).T
        if numpy.linalg.cond(flexibility) > 1e13:
            raise RuntimeError("Some sensors are repeated, or they are in fixed points.")
        result = numpy.linalg.inv(flexibility)
        return 0.5 * (result + result.T)

    def Solve(self, angular_frequency: float, values: numpy.ndarray, metric: 'numpy.ndarray | None' = None) -> 'dict[str, typing.Any]':
        """The fields u ("displacement"), v ("stress_displacement") and z ("inertia_displacement"), the three terms of the error and the sum of them ("total")."""
        k, m, w2, g = self.stiffness, self.mass, angular_frequency**2, self.model_factor
        metric = self.CalculateMetric(angular_frequency) if metric is None else numpy.array(metric, dtype=float)
        weight = (1.0 - self.measurement_factor) / self.measurement_factor
        values = numpy.array(values, dtype=float)
        columns = numpy.nonzero(numpy.any(self.observation != 0.0, axis=0))[0]
        observation = self.observation[:, columns]
        product = 2.0 * weight * observation.T @ metric @ observation
        # The unknowns of each dof are together
        groups = [(2 * k.rows, 2 * k.columns, -g * k.values), (2 * m.rows, 2 * m.columns, -g**2 / (1.0 - g) * w2 * m.values),
            (numpy.repeat(2 * columns + 1, len(columns)), numpy.tile(2 * columns + 1, len(columns)), product.flatten())]
        for i, j in ((0, 1), (1, 0)):
            groups += [(2 * k.rows + i, 2 * k.columns + j, g * k.values), (2 * m.rows + i, 2 * m.columns + j, -g * w2 * m.values)]
        force = numpy.zeros(2 * k.size)
        force[2 * columns + 1] = 2.0 * weight * observation.T @ metric @ values
        solution = _Factorization(2 * k.size, groups).Solve(force)
        error, displacement = solution[::2], solution[1::2]
        mass_error = -g / (1.0 - g) * error
        residual = self.observation @ displacement - values
        result = {"displacement" : displacement, "stress_displacement" : displacement - error, "inertia_displacement" : displacement - mass_error,
            "stiffness_error" : 0.5 * g * error @ k.Multiply(error), "mass_error" : 0.5 * (1.0 - g) * w2 * mass_error @ m.Multiply(mass_error), "measurement_error" : weight * residual @ metric @ residual}
        result["total"] = result["stiffness_error"] + result["mass_error"] + result["measurement_error"]
        return result


def CalculateObservationMatrix(list_of_sensors: 'list[KratosSI.Sensors.Sensor]', model_part: Kratos.ModelPart, utility: KratosSM.ModalBasisUtility) -> numpy.ndarray:
    """Derivatives of the sensors with respect to all the dofs of the utility, one row for each sensor."""
    solution = utility.GetSolution()
    size = max(numpy.ptp([[node.X0, node.Y0, node.Z0] for node in model_part.Nodes], axis=0).max(), 1e-300)
    result = numpy.zeros((len(list_of_sensors), utility.GetNumberOfDofs()))
    try:
        utility.SetSolution(Kratos.Vector(utility.GetNumberOfDofs(), 0.0))
        for row, sensor in zip(result, list_of_sensors):
            element = model_part.GetElement(sensor.GetNode().GetValue(KratosSI.SENSOR_ELEMENT_ID))
            for dof in element.GetDofList(model_part.ProcessInfo):
                # Small displacements, because some elements are not linear
                dof.SetSolutionStepValue(1e-6 * size)
                row[utility.GetDofIndex(dof.Id(), Kratos.KratosGlobals.GetVariable(dof.GetVariable().Name()))] = sensor.CalculateValue(model_part) / (1e-6 * size)
                dof.SetSolutionStepValue(0.0)
    finally:
        utility.SetSolution(solution)
    return result


class ModalConstitutiveRelationError:
    """ConstitutiveRelationError of a linear model part with some measured modes: J = sum_i c_i E_i / E_i,0

    E_i,0 is the energy of the motion with the initial model, so J is a relative error and the scale of the measured shapes has no effect. E_i,0 and the matrices G are the ones of the first evaluation, and they do not change with the
    properties.

    Args:
        model_part: With its dofs, and the elements initialised.
        list_of_sensors: Of any type.
        frequencies: Measured ones, in Hz.
        shapes: Values of the sensors, one row for each mode.
        weights: c_i. By default the same for all the modes, with the sum 1.
        model_factor, measurement_factor: See ConstitutiveRelationError.
    """
    def __init__(self, model_part: Kratos.ModelPart, list_of_sensors: 'list[KratosSI.Sensors.Sensor]', frequencies: 'typing.Sequence[float]', shapes: numpy.ndarray, weights: 'typing.Sequence[float] | None' = None,
                 model_factor: float = 0.5, measurement_factor: float = 0.5) -> None:
        self.model_part, self.list_of_sensors = model_part, list_of_sensors
        self.angular_frequencies, self.shapes = 2.0 * numpy.pi * numpy.array(frequencies, dtype=float), numpy.atleast_2d(numpy.array(shapes))
        if numpy.iscomplexobj(self.shapes):
            raise RuntimeError("The measured modes must be real. Use MeasuredModes.GetRealModes before.")
        number = len(self.angular_frequencies)
        if number == 0 or numpy.any(self.angular_frequencies <= 0.0):
            raise RuntimeError("The measured frequencies must be positive, and at least one.")
        if self.shapes.shape != (number, len(list_of_sensors)):
            raise RuntimeError(f"The measured shapes have the size {self.shapes.shape}, and there are {number} frequencies and {len(list_of_sensors)} sensors.")
        self.weights = numpy.full(number, 1.0 / number) if weights is None else numpy.array(weights, dtype=float)
        if len(self.weights) != number:
            raise RuntimeError(f"There are {number} measured frequencies and {len(self.weights)} weights.")
        self.factors = (model_factor, measurement_factor)
        self.metrics: 'list[numpy.ndarray]' = []
        self.references = numpy.zeros(number)
        self.solutions: 'list[dict[str, typing.Any]]' = []
        self._observation: 'numpy.ndarray | None' = None

    def CalculateValue(self) -> float:
        """With the current properties of the model part"""
        self.utility = utility = KratosSM.ModalBasisUtility(self.model_part)
        if self._observation is None:
            self._observation = CalculateObservationMatrix(self.list_of_sensors, self.model_part, utility)
        observation = numpy.array([utility.CondenseVector(Kratos.Vector(row)) for row in self._observation])
        matrices = [utility.Condense(utility.AssembleMatrix(self.model_part, name)) for name in ("stiffness", "mass")]
        problem = ConstitutiveRelationError(*matrices, observation, *self.factors)
        if not self.metrics:
            self.metrics = [problem.CalculateMetric(w) for w in self.angular_frequencies]
        self.solutions = [problem.Solve(w, shape, metric) for w, shape, metric in zip(self.angular_frequencies, self.shapes, self.metrics)]
        if not numpy.any(self.references):
            for i, (w, solution) in enumerate(zip(self.angular_frequencies, self.solutions)):
                u = solution["displacement"]
                self.references[i] = 0.5 * u @ problem.stiffness.Multiply(u) + 0.5 * w**2 * u @ problem.mass.Multiply(u)
        self.values = numpy.array([solution["total"] for solution in self.solutions]) / self.references
        return float(self.weights @ self.values)

    def _GetFields(self, name: str) -> Kratos.Matrix:
        return Kratos.Matrix(numpy.array([self.utility.ExpandVector(Kratos.Vector(solution[name])) for solution in self.solutions]))

    def _SeparateProducts(self, calculate: 'typing.Callable[[Kratos.Vector], Kratos.Matrix]') -> 'tuple[numpy.ndarray, numpy.ndarray]':
        """The ones of the stiffness, and the ones of the mass multiplied by w^2, from u^T (K -+ w^2 M) v"""
        w2 = self.angular_frequencies**2
        difference, addition = (numpy.array(calculate(Kratos.Vector(sign * w2))) for sign in (1.0, -1.0))
        return 0.5 * (addition + difference), 0.5 * (addition - difference)

    def CalculateElementErrors(self, elements: 'Kratos.ElementsArray | None' = None) -> 'tuple[numpy.ndarray, numpy.ndarray]':
        """Terms of the stiffness and of the mass in J, of each element. The large values are where the model is wrong."""
        if not self.solutions:
            raise RuntimeError("Call CalculateValue before.")
        elements = self.model_part.Elements if elements is None else elements
        u, v = (numpy.array(self._GetFields(name)) for name in ("displacement", "stress_displacement"))
        error, g = Kratos.Matrix(u - v), self.factors[0]
        stiffness, mass = self._SeparateProducts(lambda values: self.utility.CalculateElementProducts(elements, error, error, values))
        factors = self.weights / self.references
        return 0.5 * g * factors @ stiffness, 0.5 * g**2 / (1.0 - g) * factors @ mass

    def CalculateGradient(self, elements: Kratos.ElementsArray, variable: Kratos.DoubleVariable, relative_perturbation: float = 1e-4) -> numpy.ndarray:
        """Derivatives of J with respect to a property of each element.

        There is no adjoint problem, because the error is a minimum: only the matrices of the functional change,
            dE = g/2 (u^T dK u - v^T dK v) + (1 - g)/2 w^2 (u^T dM u - z^T dM z)
        """
        if not self.solutions:
            raise RuntimeError("Call CalculateValue before.")
        products = []
        for name in ("displacement", "stress_displacement", "inertia_displacement"):
            fields = self._GetFields(name)
            products.append(self._SeparateProducts(lambda values: self.utility.CalculatePropertySensitivities(elements, variable, fields, fields, values, relative_perturbation)))
        g = self.factors[0]
        return (self.weights / self.references) @ (0.5 * g * (products[0][0] - products[1][0]) + 0.5 * (1.0 - g) * (products[0][1] - products[2][1]))


class ConstitutiveRelationErrorUpdating:
    """Corrects the properties of a model only in the regions where its error is large, and repeats until the error does not decrease.

    Args:
        error (ModalConstitutiveRelationError): Of the model.
        regions (list): Pairs of model part and property variable. The unknowns are factors of the properties.
        selection_factor (float): The regions with an error larger than this factor of the largest one are corrected, all of them in the first time and in the next ones together with the previous ones.
        minimum_decrease (float): It finishes, without the last regions, if they decrease the error less than this factor.
        maximum_regions (int): Number of regions that can be corrected. By default, all.
    """
    def __init__(self, error: ModalConstitutiveRelationError, regions: 'list[tuple[Kratos.ModelPart, Kratos.DoubleVariable]]', selection_factor: float = 0.8, minimum_decrease: float = 0.2, maximum_regions: 'int | None' = None) -> None:
        self.error, self.regions = error, regions
        self.selection_factor, self.minimum_decrease = selection_factor, minimum_decrease
        self.maximum_regions = len(regions) if maximum_regions is None else maximum_regions
        self.property_factors = PropertyFactors(regions)
        self.factors = numpy.ones(len(regions))
        self.selected: 'list[int]' = []
        self.history: 'list[dict[str, typing.Any]]' = []

    def CalculateRegionErrors(self) -> numpy.ndarray:
        """Of the last evaluation, divided by J"""
        total = self.error.weights @ self.error.values
        return numpy.array([sum(numpy.sum(values) for values in self.error.CalculateElementErrors(model_part.Elements)) for model_part, _ in self.regions]) / max(total, 1e-300)

    def _Evaluate(self, factors: numpy.ndarray, selected: 'list[int]') -> 'tuple[float, numpy.ndarray]':
        """The error, and its derivatives with the logarithms of the factors"""
        self.property_factors.Apply(factors)
        value, gradient = self.error.CalculateValue(), []
        for i in selected:
            model_part, variable = self.regions[i]
            properties = numpy.array([element.Properties[variable] for element in model_part.Elements])
            gradient.append(self.error.CalculateGradient(model_part.Elements, variable) @ properties)
        return value, numpy.array(gradient)

    def _Minimise(self, factors: numpy.ndarray, selected: 'list[int]', max_iterations: int, tolerance: float) -> 'tuple[numpy.ndarray, float]':
        """Quasi-Newton method of Broyden, Fletcher, Goldfarb and Shanno"""
        factors, size = factors.copy(), len(selected)
        value, gradient = self._Evaluate(factors, selected)
        inverse = None
        for _ in range(max_iterations):
            # The first step is a change of 10 %
            direction = -0.1 * gradient / max(numpy.abs(gradient).max(), 1e-300) if inverse is None else -inverse @ gradient
            direction *= min(1.0, 0.7 / max(numpy.abs(direction).max(), 1e-300))
            if direction @ gradient >= 0.0:
                break
            for _ in range(12):
                trial = factors.copy()
                trial[selected] *= numpy.exp(direction)
                new_value, new_gradient = self._Evaluate(trial, selected)
                if new_value <= value + 1e-4 * direction @ gradient:
                    break
                direction = 0.4 * direction
            else:
                break
            change = new_gradient - gradient
            curvature = change @ direction
            if curvature > 0.0:
                if inverse is None:
                    inverse = curvature / (change @ change) * numpy.eye(size)
                projection = numpy.eye(size) - numpy.outer(direction, change) / curvature
                inverse = projection @ inverse @ projection.T + numpy.outer(direction, direction) / curvature
            factors, value, gradient = trial, new_value, new_gradient
            if inverse is not None and numpy.abs(direction).max() < tolerance:
                break
        return factors, value

    def Run(self, max_iterations: int = 50, tolerance: float = 1e-4, minimum_error: float = 1e-10) -> numpy.ndarray:
        """Changes the properties of the model, and returns the factors of all the regions. "selected" has the indices of the corrected ones."""
        value, _ = self._Evaluate(self.factors, [])
        while True:
            self.property_factors.Apply(self.factors)
            self.error.CalculateValue()
            errors = self.CalculateRegionErrors()
            self.history.append({"factors" : self.factors, "error" : value, "region_errors" : errors, "selected" : list(self.selected)})
            others = [i for i in numpy.argsort(-errors, kind="stable") if i not in self.selected]
            if value <= minimum_error or not others or len(self.selected) >= self.maximum_regions:
                break
            new = [int(i) for i in others if errors[i] >= self.selection_factor * errors[others[0]]][:self.maximum_regions - len(self.selected)]
            factors, new_value = self._Minimise(self.factors, self.selected + new, max_iterations, tolerance)
            if new_value > (1.0 - self.minimum_decrease) * value:
                break
            self.factors, self.selected, value = factors, self.selected + new, new_value
        self.property_factors.Apply(self.factors)
        return self.factors
