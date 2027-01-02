from typing import Optional

import numpy

import KratosMultiphysics as Kratos
import KratosMultiphysics.StructuralMechanicsApplication as KratosSM
from KratosMultiphysics.OptimizationApplication.responses.response_function import ResponseFunction
from KratosMultiphysics.OptimizationApplication.responses.response_function import SupportedSensitivityFieldVariableTypes
from KratosMultiphysics.OptimizationApplication.utilities.model_part_utilities import ModelPartOperation
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView
from KratosMultiphysics.StructuralMechanicsApplication.modal_basis import ModalBasis
from KratosMultiphysics.SystemIdentificationApplication.utilities.measured_modes import MeasuredModes
from KratosMultiphysics.SystemIdentificationApplication.utilities.modal_utils import CalculateFrequencySensitivities, FindModes
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import GetSensors

def Factory(model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem) -> ResponseFunction:
    if not parameters.Has("name"):
        raise RuntimeError(f"EigenfrequencyResponse instantiation requires a \"name\" in parameters [ parameters = {parameters}].")
    if not parameters.Has("settings"):
        raise RuntimeError(f"EigenfrequencyResponse instantiation requires a \"settings\" in parameters [ parameters = {parameters}].")
    return EigenfrequencyResponse(parameters["name"].GetString(), model, parameters["settings"], optimization_problem)


class EigenfrequencyResponse(ResponseFunction):
    """Difference between the computed and the measured natural frequencies: J = 1/2 sum_i w_i (f_i / f_i,measured - 1)^2

    The primal analysis is an eigenvalue analysis of StructuralMechanicsApplication. The measured modes are compared with
    the ones of "mode_numbers" (the first one is 1), by default the first ones. If "measured_modes_file_name" is given
    (a csv or unv file, see MeasuredModes), the frequencies are the ones of the file, and each measured mode is compared with the
    computed one with the most similar shape in the sensors, so the modes can change their order.
    """
    def __init__(self, name: str, model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem):
        super().__init__(name)

        default_settings = Kratos.Parameters("""{
            "primal_analysis_name"      : "",
            "evaluated_model_part_names": ["PLEASE_PROVIDE_A_MODEL_PART_NAME"],
            "measured_frequencies"      : [],
            "weights"                   : [],
            "mode_numbers"              : [],
            "measured_modes_file_name"  : "",
            "sensor_group_name"         : "",
            "minimum_mac"               : 0.6,
            "minimum_eigenvalue_gap"    : 1e-6,
            "relative_perturbation"     : 1e-4
        }""")
        parameters.ValidateAndAssignDefaults(default_settings)

        self.model = model
        self.optimization_problem = optimization_problem
        self.execution_policy = optimization_problem.GetExecutionPolicy(parameters["primal_analysis_name"].GetString())
        self.model_part_operation = ModelPartOperation(model, ModelPartOperation.OperationType.UNION, f"response_{self.GetName()}", parameters["evaluated_model_part_names"].GetStringArray(), False)
        self.model_part: Optional[Kratos.ModelPart] = None

        self.mode_numbers = [value.GetInt() for value in parameters["mode_numbers"].values()]
        self.sensor_group_name = parameters["sensor_group_name"].GetString()
        self.minimum_mac = parameters["minimum_mac"].GetDouble()
        self.minimum_gap = parameters["minimum_eigenvalue_gap"].GetDouble()
        self.relative_perturbation = parameters["relative_perturbation"].GetDouble()

        file_name = parameters["measured_modes_file_name"].GetString()
        self.measured_frequencies = numpy.array(parameters["measured_frequencies"].GetVector())
        self.measured_modes: Optional[MeasuredModes] = None
        if file_name != "":
            if len(self.measured_frequencies) != 0 or self.mode_numbers:
                raise RuntimeError(f"The frequencies of \"{file_name}\" are used, so \"measured_frequencies\" and \"mode_numbers\" must be empty. [ response name = \"{self.GetName()}\"]")
            if self.sensor_group_name == "":
                raise RuntimeError(f"The mode shapes of \"{file_name}\" need the \"sensor_group_name\". [ response name = \"{self.GetName()}\"]")
            self.measured_modes = (MeasuredModes.ReadCSV(file_name) if file_name.endswith(".csv") else MeasuredModes.ReadUNV(file_name)).GetRealModes()
            self.measured_frequencies = self.measured_modes.frequencies
        if len(self.measured_frequencies) == 0 or numpy.any(self.measured_frequencies <= 0.0):
            raise RuntimeError(f"The measured frequencies must be positive, and at least one. [ response name = \"{self.GetName()}\"]")
        self.weights = numpy.array(parameters["weights"].GetVector()) if parameters["weights"].size() > 0 else numpy.ones(len(self.measured_frequencies))
        if len(self.weights) != len(self.measured_frequencies):
            raise RuntimeError(f"There are {len(self.measured_frequencies)} measured frequencies and {len(self.weights)} weights. [ response name = \"{self.GetName()}\"]")

        self.list_of_sensors = []
        self.modal_basis: Optional[ModalBasis] = None

    def GetImplementedPhysicalKratosVariables(self) -> 'list[SupportedSensitivityFieldVariableTypes]':
        return [Kratos.YOUNG_MODULUS, Kratos.POISSON_RATIO, Kratos.DENSITY, Kratos.THICKNESS, KratosSM.CROSS_AREA]

    def Initialize(self) -> None:
        self.model_part = self.model_part_operation.GetModelPart()
        if self.measured_modes is not None:
            self.list_of_sensors = GetSensors(ComponentDataView(self.sensor_group_name, self.optimization_problem))
            self.measured_shapes = self.measured_modes.GetShapes([sensor.GetName() for sensor in self.list_of_sensors])

    def Check(self) -> None:
        pass

    def Finalize(self) -> None:
        pass

    def GetInfluencingModelPart(self) -> Kratos.ModelPart:
        return self.execution_policy.GetAnalysisModelPart()

    def CalculateValue(self) -> float:
        self.execution_policy.Execute()
        self.modal_basis = ModalBasis(self.GetInfluencingModelPart())
        self.mode_indices = FindModes(self.modal_basis, len(self.measured_frequencies), self.mode_numbers, self.list_of_sensors,
                                      None if self.measured_modes is None else self.measured_shapes, self.minimum_mac)
        self.frequencies = self.modal_basis.frequencies[self.mode_indices]
        self.residuals = self.frequencies / self.measured_frequencies - 1.0
        return float(0.5 * numpy.sum(self.weights * self.residuals**2))

    def CalculateGradient(self, physical_variable_gradient_map: 'dict[SupportedSensitivityFieldVariableTypes, Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor]') -> None:
        if self.modal_basis is None:
            raise RuntimeError(f"Please call {self.__class__.__name__}::CalculateValue first. [ response name = \"{self.GetName()}\"]")
        factors = self.weights * self.residuals / self.measured_frequencies
        for physical_variable, cta in physical_variable_gradient_map.items():
            if physical_variable.Name() not in [variable.Name() for variable in self.GetImplementedPhysicalKratosVariables()]:
                raise RuntimeError(f"The sensitivity with respect to {physical_variable.Name()} is not implemented. [ response name = \"{self.GetName()}\"]")
            for ta in cta.GetTensorAdaptors():
                ta.data[:] = factors @ CalculateFrequencySensitivities(self.modal_basis, self.mode_indices, ta.GetContainer(), physical_variable, self.relative_perturbation, self.minimum_gap)
            Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor(cta, perform_collect_data_recursively=False, copy=False).CollectData()

    def __str__(self) -> str:
        return f"Response [type = {self.__class__.__name__}, name = {self.GetName()}, model part name = {self.model_part.FullName()}]"
