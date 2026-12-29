"""Standard Kratos PythonSolver wrapper for SandboxApplication JIT forms."""

from __future__ import annotations

import importlib
from typing import Optional

import KratosMultiphysics as KM
from KratosMultiphysics.python_solver import PythonSolver

from .forms import SandboxForm


def _resolve_form_from_settings(settings: KM.Parameters) -> SandboxForm:
    ff = settings["form_factory"]
    mod_name = ff["python_module"].GetString()
    fn_name = ff["function_name"].GetString()
    if not mod_name or not fn_name:
        raise ValueError(
            "SandboxSolver requires either a `sandbox_form` argument or "
            "`solver_settings.form_factory.{python_module, function_name}`."
        )
    mod = importlib.import_module(mod_name)
    factory = getattr(mod, fn_name)
    return factory(settings)


class SandboxSolver(PythonSolver):
    """Kratos PythonSolver driving a JIT-compiled SandboxForm."""

    def __init__(
        self,
        model: KM.Model,
        custom_settings: KM.Parameters,
        sandbox_form: Optional[SandboxForm] = None,
    ):
        super().__init__(model, custom_settings)
        self.sandbox_form = sandbox_form
        self.main_model_part = self.model.CreateModelPart(
            self.settings["model_part_name"].GetString()
        )
        self.main_model_part.ProcessInfo.SetValue(
            KM.DOMAIN_SIZE, self.settings["domain_size"].GetInt()
        )
        self._strategy = None

    @classmethod
    def GetDefaultParameters(cls) -> KM.Parameters:
        default_settings = KM.Parameters(r"""{
            "solver_type": "sandbox",
            "model_part_name": "SandboxDomain",
            "domain_size": 2,
            "echo_level": 0,
            "buffer_size": 2,
            "time_stepping": {
                "time_step": 1.0
            },
            "model_import_settings": {
                "input_type": "use_input_model_part",
                "input_filename": ""
            },
            "form_factory": {
                "python_module": "",
                "function_name": ""
            },
            "element_name": "",
            "condition_name": "",
            "boundary_sub_model_parts": {},
            "variables": [],
            "dofs": [],
            "max_iteration": 15,
            "residual_relative_tolerance": 1e-10,
            "residual_absolute_tolerance": 1e-12,
            "compute_reactions": false,
            "reform_dofs_at_each_step": false,
            "move_mesh_flag": false,
            "linear_solver_settings": {
                "solver_type": "skyline_lu_factorization"
            }
        }""")
        default_settings.AddMissingParameters(super().GetDefaultParameters())
        return default_settings

    def AddVariables(self) -> None:
        for var_name in self.settings["variables"].GetStringArray():
            self.main_model_part.AddNodalSolutionStepVariable(
                KM.KratosGlobals.GetVariable(var_name)
            )

    def ImportModelPart(self) -> None:
        input_type = self.settings["model_import_settings"]["input_type"].GetString()
        if input_type == "mdpa":
            self._ImportModelPart(
                self.main_model_part, self.settings["model_import_settings"]
            )
        elif input_type == "use_input_model_part":
            pass
        else:
            raise ValueError(f"Unsupported model_import_settings.input_type '{input_type}'.")

    def PrepareModelPart(self) -> None:
        if not self.main_model_part.ProcessInfo[KM.IS_RESTARTED]:
            self.main_model_part.SetBufferSize(self.settings["buffer_size"].GetInt())

        if self.sandbox_form is None:
            self.sandbox_form = _resolve_form_from_settings(self.settings)

        elem_alias = self.settings["element_name"].GetString() or None
        cond_alias = self.settings["condition_name"].GetString() or None

        boundary_map = {}
        b_params = self.settings["boundary_sub_model_parts"]
        for tag_str, sub_name_param in b_params.items():
            sub_name = sub_name_param.GetString()
            if self.main_model_part.HasSubModelPart(sub_name):
                boundary_map[int(tag_str)] = self.main_model_part.GetSubModelPart(sub_name)

        self.sandbox_form.register(
            self.main_model_part,
            element_name=elem_alias,
            condition_name=cond_alias,
            boundary_sub_model_parts=boundary_map or None,
        )

    def AddDofs(self) -> None:
        var_utils = KM.VariableUtils()
        for dof_name in self.settings["dofs"].GetStringArray():
            var_utils.AddDof(
                KM.KratosGlobals.GetVariable(dof_name),
                self.main_model_part,
            )

    def GetMinimumBufferSize(self) -> int:
        return self.settings["buffer_size"].GetInt()

    def GetComputingModelPart(self) -> KM.ModelPart:
        return self.main_model_part

    def AdvanceInTime(self, current_time: float) -> float:
        dt = self.settings["time_stepping"]["time_step"].GetDouble()
        new_time = current_time + dt
        self.main_model_part.CloneTimeStep(new_time)
        self.main_model_part.ProcessInfo[KM.TIME] = new_time
        self.main_model_part.ProcessInfo[KM.DELTA_TIME] = dt
        self.main_model_part.ProcessInfo[KM.STEP] += 1
        return new_time

    def _CreateLinearSolver(self):
        from KratosMultiphysics import python_linear_solver_factory

        return python_linear_solver_factory.ConstructSolver(
            self.settings["linear_solver_settings"]
        )

    def Initialize(self) -> None:
        dt = self.settings["time_stepping"]["time_step"].GetDouble()
        self.main_model_part.ProcessInfo[KM.DELTA_TIME] = dt
        if not self.main_model_part.ProcessInfo.Has(KM.TIME):
            self.main_model_part.ProcessInfo[KM.TIME] = 0.0

        lin_solver = self._CreateLinearSolver()
        builder_and_solver = KM.ResidualBasedBlockBuilderAndSolver(lin_solver)
        scheme = KM.ResidualBasedIncrementalUpdateStaticScheme()
        conv = KM.ResidualCriteria(
            self.settings["residual_relative_tolerance"].GetDouble(),
            self.settings["residual_absolute_tolerance"].GetDouble(),
        )
        echo = self.settings["echo_level"].GetInt()
        conv.SetEchoLevel(echo)

        self._strategy = KM.ResidualBasedNewtonRaphsonStrategy(
            self.main_model_part,
            scheme,
            conv,
            builder_and_solver,
            self.settings["max_iteration"].GetInt(),
            self.settings["compute_reactions"].GetBool(),
            self.settings["reform_dofs_at_each_step"].GetBool(),
            self.settings["move_mesh_flag"].GetBool(),
        )
        self._strategy.SetEchoLevel(echo)
        self._strategy.Initialize()

    def Check(self) -> None:
        if self._strategy is not None:
            self._strategy.Check()

    def InitializeSolutionStep(self) -> None:
        self._strategy.InitializeSolutionStep()

    def Predict(self) -> None:
        self._strategy.Predict()

    def SolveSolutionStep(self) -> bool:
        return self._strategy.SolveSolutionStep()

    def FinalizeSolutionStep(self) -> None:
        self._strategy.FinalizeSolutionStep()

    def Clear(self) -> None:
        if self._strategy is not None:
            self._strategy.Clear()
