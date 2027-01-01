from abc import ABC, abstractmethod
import KratosMultiphysics as Kratos
import KratosMultiphysics.StructuralMechanicsApplication as SMA

class StepController(ABC):
    """\
    @brief Abstract base class for controlling the progression of steps in a simulation.

    @details
    Defines the interface used by all step controllers to manage time stepping
    behaviour during a simulation. Implementations must provide logic for
    determining the next step size, and checking completion.
    """

    def GetFirstStep(self, _: float, time_end: float) -> float:
        """\
        @brief Time of the first attempt in an interval. By default, its end.
        """
        return time_end

    def IsAccepted(self, model_part: Kratos.ModelPart, is_converged: bool) -> bool:
        """\
        @brief Called when the step is solved and it is not finalized yet. A converged step can be rejected here.
        """
        return is_converged

    @abstractmethod
    def GetNextStep(self, current_time: float, is_converged: bool) -> float:
        """\
        @brief Compute the next stepping time.

        @param[in] current_time The current simulation time.
        @param[in] is_converged True if the previous step converged successfully.

        @return The proposed time for the next step.
        """
        pass

    @abstractmethod
    def IsCompleted(self, current_time: float, is_converged: bool) -> bool:
        """\
        @brief Query whether the stepping procedure has finished.

        @param[in] current_time The current simulation time.
        @param[in] is_converged Flag indicating convergence at the current step.

        @return True when no further steps are required, false otherwise.
        """
        pass

    def Reject(self, factor: float, reason: str) -> None:
        """A process does not accept the converged step, and proposes to repeat it with its size multiplied by the factor."""

    def Resume(self) -> None:
        """The reason of Reject has finished, and the steps can have their previous size."""

class DefaultStepController(StepController):
    """\
    @brief A trivial controller that jumps directly to the final time.

    @details
    This step controller ignores intermediate steps and always returns the
    final simulation time as the next step. It is useful when no sub-stepping
    behaviour is desired.
    """

    @classmethod
    def GetDefaultParameters(cls) -> Kratos.Parameters:
        return Kratos.Parameters("""{
            "type": "default_step_controller"
        }""")

    def __init__(self, _: float, time_end: float, parameters: Kratos.Parameters) -> None:
        parameters.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.__time_end = time_end

    def GetNextStep(self, _: float, __: bool) -> float:
        return self.__time_end

    def IsCompleted(self, _: float, __: bool) -> bool:
        return True

class GeometricStepController(StepController):
    """\
    @brief Adaptive geometric time-step controller.

    @details
    A controller that modifies the time increment according to a geometric
    progression. When consecutive steps converge, the step size is multiplied
    by a convergence factor up to a maximum. Conversely, on divergence the step
    size is scaled down by a divergence factor until a minimum is reached. The
    controller also tracks the number of sub-steps and failed attempts, throwing
    runtime errors if limits are exceeded.
    """
    @classmethod
    def GetDefaultParameters(cls) -> Kratos.Parameters:
        return Kratos.Parameters("""{
            "type"                                       : "geometric_step_controller",
            "divergence_factor"                          : 0.25,
            "convergence_factor"                         : 1.5,
            "delta_t_init"                               : 1.0,
            "delta_t_min"                                : 1.0,
            "delta_t_max"                                : 1.0,
            "max_number_of_sub_steps"                    : 100,
            "number_of_successful_attempts_for_increment": 2,
            "number_of_failed_attempts_for_termination"  : 5,
            "verbosity"                                  : 0
        }""")

    def __init__(self, time_begin: float, time_end: float, settings: Kratos.Parameters) -> None:
        default_parameters = self.GetDefaultParameters()

        settings.ValidateAndAssignDefaults(default_parameters)

        self.__divergence_factor = settings["divergence_factor"].GetDouble()
        self.__convergence_factor = settings["convergence_factor"].GetDouble()
        self.__delta_t_init = settings["delta_t_init"].GetDouble()
        self.__delta_t_min = settings["delta_t_min"].GetDouble()
        self.__delta_t_max = settings["delta_t_max"].GetDouble()
        self.__verbosity = settings["verbosity"].GetInt()
        self.__max_number_of_sub_steps = settings["max_number_of_sub_steps"].GetInt()
        self.__number_of_successful_attempts_for_increment = settings["number_of_successful_attempts_for_increment"].GetInt()
        self.__number_of_failed_attempts_for_termination = settings["number_of_failed_attempts_for_termination"].GetInt()

        self.__time_begin = time_begin
        self.__time_end = time_end

        self.__sub_stepping_iteration = 0
        self.__success_full_attempts_count = 0
        self.__failed_attempts_count = 0
        self.__delta_time = self.__delta_t_init

    def GetNextStep(self, current_time: float, is_converged: bool) -> float:

        self.__sub_stepping_iteration += 1
        if self.__sub_stepping_iteration >= self.__max_number_of_sub_steps:
            raise RuntimeError(f"{self.__class__.__name__}: Reached maximum number of Load steps [ max number of Load steps = {self.__max_number_of_sub_steps} ].")

        if is_converged:
            # the sub-step is converged. So try the next Step
            self.__failed_attempts_count = 0
            self.__success_full_attempts_count += 1

            if self.__success_full_attempts_count > self.__number_of_successful_attempts_for_increment:
                # now we increment the step
                self.__delta_time = min(self.__convergence_factor * self.__delta_time, self.__delta_t_max)
                if self.__verbosity > 0:
                    Kratos.Logger.PrintInfo(self.__class__.__name__, f"Incrementing the delta time to {self.__delta_time}")

            return min(self.__time_end, current_time + self.__delta_time)
        else:
            # the sub-step is not converged.
            self.__failed_attempts_count += 1
            self.__success_full_attempts_count = 0

            if (self.__failed_attempts_count > self.__number_of_failed_attempts_for_termination):
                raise RuntimeError(f"Reached maximum number of failed attempts [ {self.__failed_attempts_count} / {self.__number_of_failed_attempts_for_termination} ]")
            else:
                self.__delta_time = self.__divergence_factor * self.__delta_time
                if self.__verbosity > 0:
                    Kratos.Logger.PrintInfo(self.__class__.__name__, f"Decrementing the delta time to {self.__delta_time}")
                if self.__delta_time <= self.__delta_t_min:
                    raise RuntimeError(f"Reached the minimum allowed delta time [ delta_time = {self.__delta_time}, allowed minimum delta_time = {self.__delta_t_min} ]")

            new_time = current_time + self.__delta_time
            if self.__verbosity > 0:
                Kratos.Logger.PrintInfo(self.__class__.__name__, f"Solving Step {self.__sub_stepping_iteration} for time = {new_time:0.6e}")
            return new_time

    def IsCompleted(self, current_time: float, is_converged: bool) -> bool:
        return is_converged and abs(current_time - self.__time_end) <= (self.__time_end - self.__time_begin) * 1e-9

class CompoundStepController(StepController):
    """\
    @brief CompoundStepController handles different step controllers over different time intervals.

    @details
    This class allows for adaptive time stepping strategies that change based on the current
    time period. It selects the appropriate step controller from a list based on which interval
    the current time falls within.

    @throws RuntimeError If no step controller is found for the given time period.
    """
    @classmethod
    def GetDefaultParameters(cls) -> Kratos.Parameters:
        return Kratos.Parameters("""{
            "type"                    : "compound_step_controller",
            "list_of_step_controllers": [
                {
                    "interval": [0.0, "End"],
                    "settings": {}
                }
            ]
        }""")

    def __init__(self, time_begin: float, time_end: float, settings: Kratos.Parameters) -> None:
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.step_controller = None
        for step_controller_setting in reversed(settings["list_of_step_controllers"].values()):
            current_settings: Kratos.Parameters = step_controller_setting.Clone()
            current_settings.ValidateAndAssignDefaults(self.GetDefaultParameters()["list_of_step_controllers"].values()[0])
            if Kratos.IntervalUtility(current_settings).IsInInterval(time_end):
                self.step_controller = Factory(time_begin, time_end, current_settings["settings"])
                break

        if self.step_controller is None:
            raise RuntimeError(f"No step controller is found for the time period [{time_begin}, {time_end}].")

    def GetNextStep(self, current_time: float, is_converged: bool) -> float:
        return self.step_controller.GetNextStep(current_time, is_converged)

    def IsCompleted(self, current_time: float, is_converged: bool) -> bool:
        return self.step_controller.IsCompleted(current_time, is_converged)

class EventStepController(StepController):
    """\
    @brief Step sizes that follow the events of each step, and not only its convergence.

    @details
    After each step:
        - If it has not converged, or its solution is not valid (see IterationMonitorCriteria), it is repeated with a smaller step. The factor is the number of iterations allowed divided by the one that
          the trend of the residual predicts, between "minimum_cut" and "maximum_cut", or "cut_factor" without that prediction.
        - Each item of "limits" has a variable, its "location" ("nodes", for the change in the step of a historical variable, or "integration_points", for a value of the law), a "target" and a
          "maximum" (0 for none). Over the maximum, the step is repeated. Otherwise the next step is multiplied by target / value.
        - With "target_iterations" N, the next step is multiplied by sqrt(N / (iterations + 1)).
        - The smallest factor is used, and "maximum_growth" at most. The step is larger only after "number_of_easy_steps" steps that allow it.

    The size of the step is kept from one interval of the analysis to the next ones, and the end of the interval is always reached. If less than two steps are left, both are equal.
    """
    @classmethod
    def GetDefaultParameters(cls) -> Kratos.Parameters:
        return Kratos.Parameters("""{
            "type"                                     : "event_step_controller",
            "delta_t_init"                             : 0.0,
            "delta_t_min"                              : 0.0,
            "delta_t_max"                              : 0.0,
            "cut_factor"                               : 0.5,
            "minimum_cut"                              : 0.1,
            "maximum_cut"                              : 0.8,
            "maximum_growth"                           : 1.5,
            "number_of_easy_steps"                     : 3,
            "target_iterations"                        : 0,
            "limits"                                   : [],
            "max_number_of_sub_steps"                  : 100000,
            "number_of_failed_attempts_for_termination": 10,
            "verbosity"                                : 0
        }""")

    @classmethod
    def GetDefaultLimitParameters(cls) -> Kratos.Parameters:
        return Kratos.Parameters("""{
            "model_part_name" : "",
            "variable"        : "PLEASE_SPECIFY",
            "location"        : "nodes",
            "target"          : 1.0,
            "maximum"         : 0.0
        }""")

    def __init__(self, time_begin: float, time_end: float, settings: Kratos.Parameters) -> None:
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.settings = {key: settings[key].GetDouble() for key in ("delta_t_init", "delta_t_min", "delta_t_max", "cut_factor", "minimum_cut", "maximum_cut", "maximum_growth")}
        self.number_of_easy_steps = settings["number_of_easy_steps"].GetInt()
        self.target_iterations = settings["target_iterations"].GetInt()
        self.maximum_number_of_steps = settings["max_number_of_sub_steps"].GetInt()
        self.maximum_number_of_failures = settings["number_of_failed_attempts_for_termination"].GetInt()
        self.verbosity = settings["verbosity"].GetInt()
        self.limits = []
        for limit in settings["limits"].values():
            limit.ValidateAndAssignDefaults(self.GetDefaultLimitParameters())
            if limit["location"].GetString() not in ("nodes", "integration_points"):
                raise Exception("The location of a limit must be \"nodes\" or \"integration_points\", and not \"{}\".".format(limit["location"].GetString()))
            if limit["target"].GetDouble() <= 0.0:
                raise Exception("The target of a limit must be positive.")
            self.limits.append((Kratos.KratosGlobals.GetVariable(limit["variable"].GetString()), limit["location"].GetString(), limit["target"].GetDouble(), limit["maximum"].GetDouble(), limit["model_part_name"].GetString()))
        self.delta_time = self.settings["delta_t_init"]
        self.monitor = None
        self.maximum_iterations = 0
        self.factor = 1.0
        self.easy_steps = 0
        self.failures = 0
        self.number_of_attempts = 0
        self.number_of_rejected_steps = 0
        self.size_before_rejection = 0.0
        self.resumes = False
        self.SetInterval(time_begin, time_end)

    def SetInterval(self, time_begin: float, time_end: float) -> None:
        self.time_begin = time_begin
        self.time_end = time_end
        self.number_of_steps = 0
        if self.delta_time <= 0.0:
            self.delta_time = time_end - time_begin

    def SetMonitor(self, monitor, maximum_iterations: int) -> None:
        """The criterion with the events and the residuals of the iterations."""
        self.monitor = monitor
        self.maximum_iterations = maximum_iterations

    def GetFirstStep(self, time_begin: float, _: float) -> float:
        return self.__GetTime(time_begin)

    def __GetTime(self, time: float) -> float:
        left = self.time_end - time
        maximum = self.settings["delta_t_max"]
        step = min(self.delta_time, maximum) if maximum > 0.0 else self.delta_time
        if step >= left * (1.0 - 1.0e-9):
            return self.time_end
        return time + (0.5 * left if 2.0 * step > left else step)

    def IsAccepted(self, model_part: Kratos.ModelPart, is_converged: bool) -> bool:
        self.number_of_attempts += 1
        self.solved_delta_time = model_part.ProcessInfo[Kratos.DELTA_TIME]
        event = self.monitor.GetEvent() if self.monitor is not None else ""
        if not is_converged:
            self.factor = self.settings["cut_factor"]
            if self.monitor is not None and event in ("", "forecast"):
                predicted = self.monitor.PredictIterations()
                if predicted < 1.0e6 and self.maximum_iterations > 0:
                    self.factor = min(max(self.maximum_iterations / predicted, self.settings["minimum_cut"]), self.settings["maximum_cut"])
            self.__Print("no convergence" + (", " + event if event else ""))
            return False

        factor = self.settings["maximum_growth"]
        if self.target_iterations > 0:
            factor = min(factor, (self.target_iterations / (model_part.ProcessInfo[Kratos.NL_ITERATION_NUMBER] + 1.0))**0.5)
        for variable, location, target, maximum, name in self.limits:
            part = model_part.GetModel()[name] if name else model_part
            value = SMA.StepControlUtility.CalculateMaximumNodalIncrement(part, variable) if location == "nodes" else SMA.StepControlUtility.CalculateMaximumOnIntegrationPoints(part, variable)
            if maximum > 0.0 and value > maximum:
                self.factor = min(max(target / value, self.settings["minimum_cut"]), self.settings["maximum_cut"])
                self.__Print("{} = {:.4g}, over its maximum {:.4g}".format(variable.Name(), value, maximum))
                return False
            if value > 0.0:
                factor = min(factor, target / value)
        self.factor = factor
        return True

    def Reject(self, factor: float, reason: str) -> None:
        if self.size_before_rejection == 0.0:
            self.size_before_rejection = self.solved_delta_time
        self.factor = min(max(factor, self.settings["minimum_cut"]), self.settings["maximum_cut"])
        self.__Print(reason)

    def Resume(self) -> None:
        self.resumes = self.size_before_rejection > 0.0

    def __Print(self, reason: str) -> None:
        if self.verbosity > 0:
            Kratos.Logger.PrintInfo(self.__class__.__name__, "The step of {:.6g} is rejected ({}). Factor: {:.3g}".format(self.solved_delta_time, reason, self.factor))

    def GetNextStep(self, current_time: float, is_converged: bool) -> float:
        self.number_of_steps += 1
        if self.number_of_steps >= self.maximum_number_of_steps:
            raise RuntimeError("EventStepController: {} steps in the interval [{}, {}].".format(self.number_of_steps, self.time_begin, self.time_end))
        if is_converged:
            self.EndStep()
        else:
            self.failures += 1
            self.number_of_rejected_steps += 1
            self.easy_steps = 0
            if self.failures > self.maximum_number_of_failures:
                raise RuntimeError("EventStepController: the step at time {} has failed {} times.".format(current_time, self.failures))
            self.delta_time = self.factor * self.solved_delta_time
            if self.delta_time < self.settings["delta_t_min"]:
                raise RuntimeError("EventStepController: the step at time {} needs {}, less than the minimum {}.".format(current_time, self.delta_time, self.settings["delta_t_min"]))
        return self.__GetTime(current_time)

    def EndStep(self) -> None:
        """The size after an accepted step."""
        self.failures = 0
        if self.resumes:
            self.delta_time = self.size_before_rejection
            self.size_before_rejection = 0.0
            self.resumes = False
            self.easy_steps = 0
            return
        # A short step at the end of an interval gives a factor for its own size
        proposed = self.factor * self.solved_delta_time
        if self.factor < 1.0:
            self.easy_steps = 0
            self.delta_time = min(self.delta_time, max(proposed, self.settings["delta_t_min"]))
        else:
            self.easy_steps += 1
            if self.easy_steps >= self.number_of_easy_steps and proposed > self.delta_time:
                self.delta_time = proposed
                self.easy_steps = 0

    def IsCompleted(self, current_time: float, is_converged: bool) -> bool:
        return is_converged and abs(current_time - self.time_end) <= (self.time_end - self.time_begin) * 1e-9

def Factory(time_begin: float, time_end: float, parameters: Kratos.Parameters) -> StepController:
    if not parameters.Has("type"):
        parameters.AddString("type", "default_step_controller")

    step_controller_map = {
        "default_step_controller": DefaultStepController,
        "geometric_step_controller": GeometricStepController,
        "compound_step_controller": CompoundStepController,
        "event_step_controller": EventStepController
    }

    controller_type = parameters["type"].GetString()
    if controller_type not in step_controller_map.keys():
        raise RuntimeError(f"Unsupported controller type = \"{controller_type}\". Followings are supported:\n\t" + "\n\t".join(step_controller_map.keys()))

    return step_controller_map[controller_type](time_begin, time_end, parameters)
