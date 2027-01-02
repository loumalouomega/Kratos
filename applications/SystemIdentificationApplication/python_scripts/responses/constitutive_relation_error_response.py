from typing import Optional

import KratosMultiphysics as Kratos
import KratosMultiphysics.StructuralMechanicsApplication as KratosSM
from KratosMultiphysics.OptimizationApplication.responses.response_function import ResponseFunction
from KratosMultiphysics.OptimizationApplication.responses.response_function import SupportedSensitivityFieldVariableTypes
from KratosMultiphysics.OptimizationApplication.utilities.model_part_utilities import ModelPartOperation
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView
from KratosMultiphysics.SystemIdentificationApplication.utilities.constitutive_relation_error import ModalConstitutiveRelationError
from KratosMultiphysics.SystemIdentificationApplication.utilities.measured_modes import MeasuredModes
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import GetSensors

def Factory(model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem) -> ResponseFunction:
    if not parameters.Has("name"):
        raise RuntimeError(f"ConstitutiveRelationErrorResponse instantiation requires a \"name\" in parameters [ parameters = {parameters}].")
    if not parameters.Has("settings"):
        raise RuntimeError(f"ConstitutiveRelationErrorResponse instantiation requires a \"settings\" in parameters [ parameters = {parameters}].")
    return ConstitutiveRelationErrorResponse(parameters["name"].GetString(), model, parameters["settings"], optimization_problem)


class ConstitutiveRelationErrorResponse(ResponseFunction):
    """Error in the constitutive relation of the model with the measured modes, see ModalConstitutiveRelationError

    It does not need the modes of the model nor to pair them with the measured ones. The primal analysis only initialises the elements
    with the current properties, so any linear analysis of StructuralMechanicsApplication is valid. Its loads have no effect. The measured
    modes are in a csv or unv file, see MeasuredModes. The error of each element is in its non historical variable
    "element_error_variable_name", if it is given.
    """
    def __init__(self, name: str, model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem):
        super().__init__(name)

        default_settings = Kratos.Parameters("""{
            "primal_analysis_name"       : "",
            "evaluated_model_part_names" : ["PLEASE_PROVIDE_A_MODEL_PART_NAME"],
            "measured_modes_file_name"   : "PLEASE_PROVIDE_A_FILE_NAME",
            "sensor_group_name"          : "PLEASE_PROVIDE_A_SENSOR_GROUP_NAME",
            "weights"                    : [],
            "model_factor"               : 0.5,
            "measurement_factor"         : 0.5,
            "element_error_variable_name": "",
            "relative_perturbation"      : 1e-4
        }""")
        parameters.ValidateAndAssignDefaults(default_settings)

        self.model = model
        self.parameters = parameters
        self.optimization_problem = optimization_problem
        self.execution_policy = optimization_problem.GetExecutionPolicy(parameters["primal_analysis_name"].GetString())
        self.model_part_operation = ModelPartOperation(model, ModelPartOperation.OperationType.UNION, f"response_{self.GetName()}", parameters["evaluated_model_part_names"].GetStringArray(), False)
        self.model_part: Optional[Kratos.ModelPart] = None

        file_name = parameters["measured_modes_file_name"].GetString()
        self.measured_modes = (MeasuredModes.ReadCSV(file_name) if file_name.endswith(".csv") else MeasuredModes.ReadUNV(file_name)).GetRealModes()
        self.error: Optional[ModalConstitutiveRelationError] = None

    def GetImplementedPhysicalKratosVariables(self) -> 'list[SupportedSensitivityFieldVariableTypes]':
        return [Kratos.YOUNG_MODULUS, Kratos.POISSON_RATIO, Kratos.DENSITY, Kratos.THICKNESS, KratosSM.CROSS_AREA]

    def Initialize(self) -> None:
        self.model_part = self.model_part_operation.GetModelPart()

    def Check(self) -> None:
        pass

    def Finalize(self) -> None:
        pass

    def GetInfluencingModelPart(self) -> Kratos.ModelPart:
        return self.execution_policy.GetAnalysisModelPart()

    def CalculateValue(self) -> float:
        self.execution_policy.Execute()
        if self.error is None:
            sensors = GetSensors(ComponentDataView(self.parameters["sensor_group_name"].GetString(), self.optimization_problem))
            weights = list(self.parameters["weights"].GetVector()) or None
            self.error = ModalConstitutiveRelationError(self.GetInfluencingModelPart(), sensors, self.measured_modes.frequencies, self.measured_modes.GetShapes([sensor.GetName() for sensor in sensors]), weights,
                                                        self.parameters["model_factor"].GetDouble(), self.parameters["measurement_factor"].GetDouble())
        # The processes of the supports can free the dofs at the end of the step
        processes = self.execution_policy.analysis._GetListOfProcesses() if hasattr(self.execution_policy, "analysis") else []
        for process in processes: process.ExecuteInitializeSolutionStep()
        result = self.error.CalculateValue()
        for process in processes: process.ExecuteFinalizeSolutionStep()
        variable_name = self.parameters["element_error_variable_name"].GetString()
        if variable_name != "":
            variable, elements = Kratos.KratosGlobals.GetVariable(variable_name), self.model_part.Elements
            for element, stiffness_error, mass_error in zip(elements, *self.error.CalculateElementErrors(elements)):
                element.SetValue(variable, stiffness_error + mass_error)
        return result

    def CalculateGradient(self, physical_variable_gradient_map: 'dict[SupportedSensitivityFieldVariableTypes, Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor]') -> None:
        if self.error is None:
            raise RuntimeError(f"Please call {self.__class__.__name__}::CalculateValue first. [ response name = \"{self.GetName()}\"]")
        for physical_variable, cta in physical_variable_gradient_map.items():
            if physical_variable.Name() not in [variable.Name() for variable in self.GetImplementedPhysicalKratosVariables()]:
                raise RuntimeError(f"The sensitivity with respect to {physical_variable.Name()} is not implemented. [ response name = \"{self.GetName()}\"]")
            for ta in cta.GetTensorAdaptors():
                ta.data[:] = self.error.CalculateGradient(ta.GetContainer(), physical_variable, self.parameters["relative_perturbation"].GetDouble())
            Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor(cta, perform_collect_data_recursively=False, copy=False).CollectData()

    def __str__(self) -> str:
        return f"Response [type = {self.__class__.__name__}, name = {self.GetName()}, model part name = {self.model_part.FullName() if self.model_part is not None else ''}]"
