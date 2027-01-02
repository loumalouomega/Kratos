import typing

import numpy

import KratosMultiphysics as Kratos
from KratosMultiphysics.StructuralMechanicsApplication.modal_basis import ModalBasis
from KratosMultiphysics.StructuralMechanicsApplication.modal_correlation import RegularisedSolver
from KratosMultiphysics.SystemIdentificationApplication.utilities.modal_utils import CalculateFrequencySensitivities, FindModes


class PropertyFactors:
    """Factors that multiply properties of a linear structure, each one in all the elements of a model part. The elements are initialised again with each value."""
    def __init__(self, parameters: 'list[tuple[Kratos.ModelPart, Kratos.DoubleVariable]]') -> None:
        self.parameters = parameters
        # Each group of elements with the same parameters has its own properties
        element_parameters: 'dict[int, list[int]]' = {}
        for i, (model_part, _) in enumerate(parameters):
            for element in model_part.Elements:
                element_parameters.setdefault(element.Id, []).append(i)
        root = parameters[0][0].GetRootModelPart()
        next_id = max(properties.Id for properties in root.Properties) + 1
        groups: 'dict[tuple, Kratos.Properties]' = {}
        self.initial_values: 'list[dict[int, tuple[Kratos.Properties, float]]]' = [{} for _ in parameters]
        for element_id, indices in element_parameters.items():
            variables = [parameters[i][1].Name() for i in indices]
            if len(set(variables)) != len(variables):
                raise RuntimeError(f"The element {element_id} is in two parameters with the same variable.")
            element = root.Elements[element_id]
            key = (element.Properties.Id, tuple(indices))
            if key not in groups:
                properties = Kratos.Properties(element.Properties)
                properties.Id = next_id
                next_id += 1
                root.AddProperties(properties)
                groups[key] = properties
                for i in indices:
                    variable = parameters[i][1]
                    if not properties.Has(variable):
                        raise RuntimeError(f"The element {element_id} does not have the property {variable.Name()}.")
                    self.initial_values[i][properties.Id] = (properties, properties[variable])
            element.Properties = groups[key]
        self.elements = [root.Elements[element_id] for element_id in element_parameters]

    def Apply(self, factors: numpy.ndarray) -> None:
        for (_, variable), values, factor in zip(self.parameters, self.initial_values, factors):
            for properties, value in values.values():
                properties[variable] = value * factor
        process_info = self.parameters[0][0].ProcessInfo
        for element in self.elements:
            element.Initialize(process_info)


class FrequencyUpdating:
    """Finds a few properties of a structure from its measured frequencies, with the method of Gauss and Newton.

    Each parameter is a factor that multiplies a property in all the elements of a model part. The unknowns are the logarithms
    of the factors, so the properties do not change their sign. The elements must be linear, because they are initialised
    again with each value. For a field with one value for each element, use the optimization process with
    EigenfrequencyResponse.

    See M.I. Friswell, J.E. Mottershead, Finite Element Model Updating in Structural Dynamics, Kluwer, 1995.

    Args:
        calculate_modes (Callable): Solves the eigenvalue problem and returns its ModalBasis.
        parameters (list): Pairs of model part and property variable.
        measured_frequencies (list[float]): In Hz.
        standard_deviations (list[float]): Relative ones, of the measured frequencies. By default 1 %.
        prior_deviation (float): Standard deviation of the logarithm of the factors with respect to the initial model. By default there is no prior knowledge.
        find_modes_settings (dict): Arguments of FindModes. By default the modes are the first ones.
    """
    def __init__(self, calculate_modes: 'typing.Callable[[], ModalBasis]', parameters: 'list[tuple[Kratos.ModelPart, Kratos.DoubleVariable]]', measured_frequencies: 'list[float]',
                 standard_deviations: 'list[float] | None' = None, prior_deviation: float = numpy.inf, find_modes_settings: 'dict[str, typing.Any]' = {}) -> None:
        self.calculate_modes = calculate_modes
        self.parameters = parameters
        self.measured_frequencies = numpy.array(measured_frequencies, dtype=float)
        self.standard_deviations = numpy.broadcast_to(0.01 if standard_deviations is None else numpy.array(standard_deviations, dtype=float), self.measured_frequencies.shape)
        self.prior_deviation = prior_deviation
        self.find_modes_settings = find_modes_settings
        self.logarithms = numpy.zeros(len(parameters))
        self.history: 'list[dict[str, numpy.ndarray]]' = []
        if not numpy.isfinite(prior_deviation) and len(parameters) > len(self.measured_frequencies):
            raise RuntimeError(f"There are {len(parameters)} parameters and only {len(self.measured_frequencies)} frequencies. Use a prior deviation.")
        self.property_factors = PropertyFactors(parameters)

    @property
    def factors(self) -> numpy.ndarray:
        return numpy.exp(self.logarithms)

    def __CalculateResiduals(self) -> numpy.ndarray:
        self.property_factors.Apply(self.factors)
        self.modal_basis = self.calculate_modes()
        self.mode_indices = FindModes(self.modal_basis, len(self.measured_frequencies), **self.find_modes_settings)
        self.frequencies = self.modal_basis.frequencies[self.mode_indices]
        return (self.frequencies / self.measured_frequencies - 1.0) / self.standard_deviations

    def __CalculateJacobian(self) -> numpy.ndarray:
        columns = []
        for model_part, variable in self.parameters:
            values = numpy.array([element.Properties[variable] for element in model_part.Elements])
            columns.append(CalculateFrequencySensitivities(self.modal_basis, self.mode_indices, model_part.Elements, variable) @ values / self.measured_frequencies / self.standard_deviations)
        return numpy.array(columns).T

    def Run(self, max_iterations: int = 20, tolerance: float = 1e-6, max_step: float = 1.0) -> bool:
        """Changes the properties of the model. Returns if the last change of the logarithms is lower than the tolerance."""
        prior = 0.0 if not numpy.isfinite(self.prior_deviation) else 1.0 / self.prior_deviation
        objective = lambda residuals: numpy.sum(residuals**2) + numpy.sum((prior * self.logarithms)**2)
        residuals = self.__CalculateResiduals()
        for _ in range(max_iterations):
            jacobian = self.__CalculateJacobian()
            self.history.append({"factors" : self.factors, "frequencies" : self.frequencies, "residuals" : residuals})
            size = len(self.parameters)
            matrix = numpy.vstack([jacobian, prior * numpy.eye(size)])
            step = -RegularisedSolver(matrix).Solve(numpy.concatenate([residuals, prior * self.logarithms]), 1e-20)
            step *= min(1.0, max_step / max(numpy.abs(step).max(), 1e-300))
            start, value = self.logarithms, objective(residuals)
            for _ in range(8): # Shorter steps if the error grows
                self.logarithms = start + step
                residuals = self.__CalculateResiduals()
                if objective(residuals) <= value * (1.0 + 1e-8) + 1e-20:
                    break
                step = 0.5 * step
            if numpy.abs(step).max() < tolerance:
                self.history.append({"factors" : self.factors, "frequencies" : self.frequencies, "residuals" : residuals})
                return True
        Kratos.Logger.PrintWarning("FrequencyUpdating", f"The properties have not converged in {max_iterations} iterations.")
        return False

    def CalculateCovariance(self) -> numpy.ndarray:
        """Covariance of the logarithms of the factors caused by the deviations of the measurements, and by the prior one."""
        matrix = self.__CalculateJacobian()
        information = matrix.T @ matrix
        if numpy.isfinite(self.prior_deviation):
            information += numpy.eye(len(self.parameters)) / self.prior_deviation**2
        return numpy.linalg.inv(information)
