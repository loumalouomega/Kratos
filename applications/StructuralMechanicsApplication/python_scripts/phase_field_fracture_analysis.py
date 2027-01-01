# Importing the Kratos Library
import KratosMultiphysics as KM

# Import base class file
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

class PhaseFieldFractureAnalysis(StructuralMechanicsAnalysis):
    """Analysis of phase_field_fracture_solver that refines the mesh where the cracks grow ("mesh_refinement" of "phase_field_settings").

    After each step, if the phase field has reached elements that are too large, they are divided and the step is solved again from its beginning. So the crack always grows in a fine mesh. Without the
    refinement any other analysis can be used.

    The conditions and the nodes of the sub model parts follow the mesh, so the processes that use them every step work. ExecuteInitialize and ExecuteBeforeSolutionLoop are not called again.
    """

    def RunSolutionLoop(self):
        solver = self._GetSolver()
        settings = solver.phase_field_settings["mesh_refinement"]
        max_refinements = settings["max_refinements_by_step"].GetInt()
        while self.KeepAdvancingSolutionLoop():
            self.time = self._AdvanceTime()
            for refinement in range(max_refinements + 1):
                self.InitializeSolutionStep()
                self.SolveSolutionStep()
                if refinement == max_refinements:
                    if settings["target_size"].GetDouble() > 0.0: KM.Logger.PrintWarning("PhaseFieldFractureAnalysis", "The mesh has been refined {} times in this step. It is not refined again.".format(max_refinements))
                elif solver.RefineMesh():
                    continue
                break
            self.FinalizeSolutionStep()
            self.OutputSolutionStep()

if __name__ == "__main__":
    from sys import argv

    parameter_file_name = argv[1] if len(argv) == 2 else "ProjectParameters.json"
    with open(parameter_file_name, 'r') as parameter_file:
        parameters = KM.Parameters(parameter_file.read())
    PhaseFieldFractureAnalysis(KM.Model(), parameters).Run()
