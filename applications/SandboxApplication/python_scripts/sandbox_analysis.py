"""Standard Kratos AnalysisStage for SandboxApplication (ProjectParameters.json & CoSimulation-ready)."""

from __future__ import annotations

from typing import Optional

import KratosMultiphysics as KM
from KratosMultiphysics.analysis_stage import AnalysisStage

from .forms import SandboxForm
from .sandbox_solver import SandboxSolver


class SandboxAnalysis(AnalysisStage):
    """Kratos AnalysisStage driving a SandboxSolver from ProjectParameters.json.

    Compatible with standard Kratos processes (`constraints_process_list`,
    `loads_process_list`, `list_other_processes`, `output_processes`) and
    `CoSimulationApplication` stage wrappers.
    """

    def __init__(
        self,
        model: KM.Model,
        project_parameters: KM.Parameters,
        sandbox_form: Optional[SandboxForm] = None,
    ):
        self._sandbox_form = sandbox_form
        super().__init__(model, project_parameters)

    def _CreateSolver(self) -> SandboxSolver:
        return SandboxSolver(
            self.model,
            self.project_parameters["solver_settings"],
            sandbox_form=self._sandbox_form,
        )

    def _GetSimulationName(self) -> str:
        return "::[Sandbox Simulation]:: "


if __name__ == "__main__":
    import sys

    param_file = sys.argv[1] if len(sys.argv) > 1 else "ProjectParameters.json"
    with open(param_file, "r", encoding="utf-8") as fh:
        params = KM.Parameters(fh.read())
    SandboxAnalysis(KM.Model(), params).Run()
