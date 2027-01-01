import KratosMultiphysics as Kratos
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis
from KratosMultiphysics.StructuralMechanicsApplication.step_controller import StepController, DefaultStepController, Factory

class StructuralMechanicsLoadSteppingAnalysis(StructuralMechanicsAnalysis):
    """Analysis with steps of variable size.

    The steps of the solver are divided by the controller of "step_controller_settings". When a step is repeated, the state of its beginning is taken from a copy:
        - "serializer": of the whole model part, in a file.
        - "memory": of the nodal historical variables and the positions of the nodes. It is enough, and much faster, if the elements and the laws only change their state when the step is finalized.
    By default it is the first one, and the second one with the controller of events. Use the first one with contact.
    """

    def __init__(self, model, project_parameters):
        self.uses_events = project_parameters.Has("step_controller_settings") and project_parameters["step_controller_settings"].Has("type") and \
            project_parameters["step_controller_settings"]["type"].GetString() == "event_step_controller"
        if self.uses_events:
            # The laws that do not converge reduce the step
            solver_settings = project_parameters["solver_settings"]
            if not solver_settings.Has("iteration_monitor_settings"):
                solver_settings.AddValue("iteration_monitor_settings", Kratos.Parameters("""{"check_local_integration" : true}"""))
        self.state_storage = "memory" if self.uses_events else "serializer"
        if project_parameters.Has("state_storage"):
            self.state_storage = project_parameters["state_storage"].GetString()
            if self.state_storage not in ("memory", "serializer"):
                raise Exception("\"state_storage\" must be \"memory\" or \"serializer\", and not \"{}\".".format(self.state_storage))
        super().__init__(model, project_parameters)
        self.step_controller = None

    def _CreateStepController(self, time_begin, time_end):
        if self.uses_events and self.step_controller is not None:
            # It remembers the size of the steps
            self.step_controller.SetInterval(time_begin, time_end)
        elif self.project_parameters.Has("step_controller_settings"):
            self.step_controller = Factory(time_begin, time_end, self.project_parameters["step_controller_settings"])
            if self.uses_events:
                solver = self._GetSolver()
                if solver.settings["analysis_type"].GetString() == "non_linear" and isinstance(solver._GetConvergenceCriterion(), SMA.IterationMonitorCriteria):
                    self.step_controller.SetMonitor(solver._GetConvergenceCriterion(), solver.settings["max_iteration"].GetInt())
        else:
            self.step_controller = DefaultStepController(time_begin, time_end, Kratos.Parameters("""{}"""))
        return self.step_controller

    def _SaveState(self, model_part):
        if self.state_storage == "serializer":
            Kratos.FileSerializer("serialization", Kratos.SerializerTraceType.SERIALIZER_NO_TRACE, True).Save(model_part.FullName(), model_part)
        else:
            self.saved_positions = Kratos.VariableUtils().GetCurrentPositionsVector(model_part.Nodes, 3)

    def _LoadState(self, model_part):
        if self.state_storage == "serializer":
            Kratos.FileSerializer("serialization", Kratos.SerializerTraceType.SERIALIZER_NO_TRACE, True).Load(model_part.FullName(), model_part)
            # The nodes are new, and the system must not use the old degrees of freedom
            self._GetSolver()._GetBuilderAndSolver().SetDofSetIsInitializedFlag(False)
        else:
            model_part.GetRootModelPart().OverwriteSolutionStepData(1, 0)
            Kratos.VariableUtils().SetCurrentPositionsVector(model_part.Nodes, self.saved_positions)

    def _SolveAttempt(self, step_controller, model_part):
        self.InitializeSolutionStep()
        is_converged = step_controller.IsAccepted(model_part, self._GetSolver().SolveSolutionStep())
        if is_converged and not isinstance(step_controller, DefaultStepController):
            # The processes with the method CheckSolutionStep can ask for a smaller step
            for process in self._GetListOfProcesses():
                if hasattr(process, "CheckSolutionStep") and not process.CheckSolutionStep(step_controller):
                    return False
        if is_converged:
            self._ExecuteBeforeFinalizeSolutionStep()
        return is_converged

    def RunSolutionLoop(self):
        """This function executes the solution loop of the AnalysisStage
        It can be overridden by derived classes
        """

        computing_mp: Kratos.ModelPart = self._GetSolver().GetComputingModelPart()

        self.is_converged = False
        while self.KeepAdvancingSolutionLoop():
            time_begin = self.time # current step lower bound
            # current step upper bound.
            #   - This also clones a new time step
            #   - This sets the DELTA_TIME (time_end - time_begin)
            time_end = self._AdvanceTime()

            # create the appropriate step controller
            step_controller = self._CreateStepController(time_begin, time_end)

            self._SaveState(computing_mp)

            # usually, first try to solve for the final time.
            self.time = step_controller.GetFirstStep(time_begin, time_end)
            if self.time != time_end:
                computing_mp.ProcessInfo[Kratos.TIME] = self.time
                computing_mp.ProcessInfo[Kratos.DELTA_TIME] = self.time - time_begin
            self.is_converged = self._SolveAttempt(step_controller, computing_mp)

            if not self.is_converged:
                Kratos.Logger.PrintInfo(self.__class__.__name__, f"Did not converge for time = {self.time}.")

            current_step_controller_time = self.time if self.uses_events else time_begin
            while not step_controller.IsCompleted(current_step_controller_time, self.is_converged) and not (self.is_converged and self._MustStop()):
                if self.is_converged:
                    Kratos.Logger.PrintInfo(self.__class__.__name__, f"Step at time = [{time_begin}, {self.time}] converged.")
                    # so the sub-step converged.

                    # first finalize the success full step
                    self.FinalizeSolutionStep()
                    self.OutputSolutionStep()

                    # make the next step ready for solving
                    computing_mp.ProcessInfo[Kratos.STEP] += 1

                    # here we will correctly set TIME and DELTA_TIME
                    # and put current values in the previous time step
                    time_begin = self.time
                    self.time = step_controller.GetNextStep(self.time, self.is_converged)
                    computing_mp.CloneTimeStep(self.time)

                    # now collect the nodes positions, which may have moved
                    # can be used at a later time to reset the nodal positions.
                    self._SaveState(computing_mp)
                else:
                    Kratos.Logger.PrintInfo(self.__class__.__name__, f"Step at time = {self.time} did not converge.")
                    # here we need to reset the coordinates of the mesh, if someone has used the move_mesh_flag = true
                    # reset the mesh coordinates
                    self._LoadState(computing_mp)

                    # sub_step did not converge
                    # do not advance in step. get a new sub-step
                    self.time = step_controller.GetNextStep(time_begin, self.is_converged)
                    computing_mp.ProcessInfo[Kratos.TIME] = self.time
                    computing_mp.ProcessInfo[Kratos.DELTA_TIME] = self.time - time_begin

                self.is_converged = self._SolveAttempt(step_controller, computing_mp)

                current_step_controller_time = self.time

            # we need the last finalize solution step, because once the Solver solves, and converges, and
            # [t_begin, t_end] is reached, it will no longer go in to the stepping while loop.
            if self.uses_events:
                step_controller.EndStep()
            self.FinalizeSolutionStep()
            self.OutputSolutionStep()

if __name__ == "__main__":
    from sys import argv

    if len(argv) > 2:
        err_msg =  'Too many input arguments!\n'
        err_msg += 'Use this script in the following way:\n'
        err_msg += '- With default ProjectParameters (read from "ProjectParameters.json"):\n'
        err_msg += '    "python3 structural_mechanics_analysis.py"\n'
        err_msg += '- With custom ProjectParameters:\n'
        err_msg += '    "python3 structural_mechanics_analysis.py CustomProjectParameters.json"\n'
        raise Exception(err_msg)

    if len(argv) == 2: # ProjectParameters is being passed from outside
        project_parameters_file_name = argv[1]
    else: # using default name
        project_parameters_file_name = "ProjectParameters.json"

    with open(project_parameters_file_name,'r') as parameter_file:
        parameters = Kratos.Parameters(parameter_file.read())

    model = Kratos.Model()
    simulation = StructuralMechanicsLoadSteppingAnalysis(model, parameters)
    simulation.Run()
