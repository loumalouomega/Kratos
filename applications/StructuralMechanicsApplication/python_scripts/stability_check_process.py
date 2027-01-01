import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics import python_linear_solver_factory
from KratosMultiphysics.kratos_utilities import CheckIfApplicationsAvailable


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return StabilityCheckProcess(model, settings["Parameters"])


class StabilityCheckProcess(KM.Process):
    """Checks that the equilibrium of the converged steps is stable. See StabilityAnalysisUtility for the formulations.

    The check counts the negative pivots of the stiffness, which needs one factorisation. The modes are only calculated if this number changes, or in all the checks with "always_calculate_modes".

    Settings:
        - "formulation": "small_displacements" for elements with linear kinematics, and "large_displacements" for the others, whose stiffness already has the effect of the stresses.
        - "step_interval" / "time_interval": a check every n steps, or when this time has passed since the last one.
        - "mode_variable": the first mode is saved in this non historical variable of the nodes.
        - "irreversible_variables": unknowns that can only grow, like the damage. The result is then the smallest value of v^T K v / v^T v with positive rates in them.
        - "cut_step": a step that makes the structure unstable is repeated with a smaller size, until it is not larger than "minimum_time_step". It needs StructuralMechanicsLoadSteppingAnalysis and a controller of steps.
        - "stop_when_unstable": the analysis ends after the first unstable step.
        - "branch_amplitude": displacement. In the step after the instability, the first mode with this amplitude is added to the initial guess, so that the solution can follow the other branch.
        - "output_file_name": a table with the results.

    Each item of "results" has TIME, the number of unstable modes, the factors and whether the check applies. The criterion needs symmetric matrices. With others (friction, non-associated plasticity), or with a mechanism, there is a warning and no result.
    """

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "model_part_name"        : "PLEASE_SPECIFY_MODEL_PART_NAME",
            "formulation"            : "PLEASE_SPECIFY",
            "step_interval"          : 1,
            "time_interval"          : 0.0,
            "always_calculate_modes" : false,
            "number_of_modes"        : 1,
            "mode_variable"          : "DISPLACEMENT",
            "irreversible_variables" : [],
            "symmetry_tolerance"     : 1e-8,
            "eigenvalue_tolerance"   : 1e-6,
            "max_iterations"         : 200,
            "cut_step"               : false,
            "minimum_time_step"      : 0.0,
            "stop_when_unstable"     : false,
            "branch_amplitude"       : 0.0,
            "output_file_name"       : "",
            "linear_solver_settings" : {}
        }""")

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.model_part = model[settings["model_part_name"].GetString()]
        self.settings = settings
        self.formulation = settings["formulation"].GetString()
        if self.formulation not in ("small_displacements", "large_displacements"):
            raise Exception("StabilityCheckProcess: \"formulation\" must be \"small_displacements\" or \"large_displacements\", and not \"{}\"".format(self.formulation))
        if settings["step_interval"].GetInt() < 1:
            raise Exception("StabilityCheckProcess: \"step_interval\" must be positive")
        self.cut_step = settings["cut_step"].GetBool()
        if self.cut_step and settings["minimum_time_step"].GetDouble() <= 0.0:
            raise Exception("StabilityCheckProcess: \"cut_step\" needs a positive \"minimum_time_step\"")
        self.irreversible_variables = [KM.KratosGlobals.GetVariable(name) for name in settings["irreversible_variables"].GetStringArray()]
        self.has_solvers_application = CheckIfApplicationsAvailable("LinearSolversApplication")
        self.utility = None
        self.solver = None
        self.results = []
        self.accepted = None
        self.current = None
        self.must_stop = False
        self.switch_branch = False
        self.last_time = None
        self.was_reported = False

    def _CreateUtility(self):
        solver_settings = self.settings["linear_solver_settings"]
        if solver_settings.Has("solver_type"):
            self.solver = python_linear_solver_factory.ConstructSolver(solver_settings)
            can_reuse = solver_settings["solver_type"].GetString().startswith("LinearSolversApplication.")
        elif self.has_solvers_application:
            self.solver = python_linear_solver_factory.ConstructSolver(KM.Parameters("""{"solver_type" : "LinearSolversApplication.sparse_lu"}"""))
            can_reuse = True
        else:
            self.solver = None
        if self.solver is None:
            self.utility = SMA.StabilityAnalysisUtility(self.model_part, self.formulation)
            self.can_reuse = False
        else:
            self.utility = SMA.StabilityAnalysisUtility(self.model_part, self.formulation, self.solver, can_reuse)
            self.can_reuse = can_reuse

    def _CountNegativePivots(self):
        matrix = self.utility.GetMatrix()
        if self.has_solvers_application:
            from KratosMultiphysics.LinearSolversApplication import CalculateSymmetricMatrixInertia
            number, _, smallest = CalculateSymmetricMatrixInertia(matrix)
        else:
            number, smallest = self.utility.CountNegativePivots(matrix)
        if smallest < 1.0e-13:
            KM.Logger.PrintWarning("StabilityCheckProcess", "The structure is at a critical point or has a mechanism: the smallest pivot is {:.2e} times the largest one".format(smallest))
        return number - self.utility.GetNumberOfSecondaryDofs()

    def _IsCheckStep(self):
        process_info = self.model_part.ProcessInfo
        interval = self.settings["time_interval"].GetDouble()
        if interval > 0.0:
            return self.last_time is None or process_info[KM.TIME] >= self.last_time + interval * (1.0 - 1.0e-9)
        return process_info[KM.STEP] % self.settings["step_interval"].GetInt() == 0

    def Calculate(self):
        """Check of the current state. The result is a dictionary."""
        if self.utility is None:
            self._CreateUtility()
        self.utility.Update()
        result = {"TIME" : self.model_part.ProcessInfo[KM.TIME], "applies" : True, "number_of_unstable_modes" : 0, "factors" : [], "is_stable" : True}
        if self.utility.GetAsymmetry() > self.settings["symmetry_tolerance"].GetDouble():
            result.update({"applies" : False, "number_of_unstable_modes" : None, "is_stable" : None})
            if not self.was_reported:
                KM.Logger.PrintWarning("StabilityCheckProcess", "The stiffness is not symmetric (relative difference {:.2e}), so the check does not apply".format(self.utility.GetAsymmetry()))
                self.was_reported = True
            return result

        if self.irreversible_variables:
            equations = [i for variable in self.irreversible_variables for i in self.utility.GetEquations(variable)]
            value, _ = self.utility.CalculateIrreversibleStability(self.utility.GetMatrix(), equations, self.solver, self.can_reuse)
            result.update({"factors" : [value], "is_stable" : value > 0.0, "number_of_unstable_modes" : int(value <= 0.0)})
            return result

        try:
            number = self._CountNegativePivots()
        except RuntimeError as error:
            KM.Logger.PrintWarning("StabilityCheckProcess", "There is no result at time {:.6g}, because the stiffness is singular, for example because of a mechanism: {}".format(result["TIME"], str(error).splitlines()[0]))
            result.update({"applies" : False, "number_of_unstable_modes" : None, "is_stable" : None})
            return result
        previous = self.accepted["number_of_unstable_modes"] if self.accepted is not None else 0
        result.update({"number_of_unstable_modes" : number, "is_stable" : number <= 0})
        if number != previous or self.settings["always_calculate_modes"].GetBool() or self.cut_step:
            factors = list(self.utility.CalculateModes(self.settings["number_of_modes"].GetInt(), self.settings["eigenvalue_tolerance"].GetDouble(), self.settings["max_iterations"].GetInt()))
            result["factors"] = factors
            if factors and self.settings["mode_variable"].GetString():
                self.utility.AssignMode(0, KM.KratosGlobals.GetVariable(self.settings["mode_variable"].GetString()))
        return result

    def _BecomesUnstable(self):
        previous = self.accepted["number_of_unstable_modes"] if self.accepted is not None else 0
        return self.current["applies"] and self.current["number_of_unstable_modes"] > previous

    def _GetCutFactor(self):
        """Part of the step until the critical point, with a linear variation of 1 / m (small displacements) or m"""
        if not self.current["factors"]:
            return 0.5
        last = self.current["factors"][0]
        if self.formulation == "small_displacements" and not self.irreversible_variables:
            first = 1.0 / self.accepted["factors"][0] if self.accepted is not None and self.accepted["factors"] else 0.0
            last = 1.0 / last
            return (1.0 - first) / (last - first) if last > 1.0 > first else 0.5
        if self.accepted is None or not self.accepted["factors"]:
            return 0.5
        first = self.accepted["factors"][0]
        return first / (first - last) if first > 0.0 > last else 0.5

    def CheckSolutionStep(self, step_controller):
        """False if the converged step must be repeated with a smaller size"""
        if not self.cut_step or not self._IsCheckStep():
            return True
        self.current = self.Calculate()
        if not self._BecomesUnstable():
            return True
        if self.model_part.ProcessInfo[KM.DELTA_TIME] > self.settings["minimum_time_step"].GetDouble() * (1.0 + 1.0e-9):
            # A little before the critical point, because the matrix is singular there
            step_controller.Reject(0.95 * self._GetCutFactor(), "the structure becomes unstable")
            self.current = None
            return False
        step_controller.Resume()
        return True

    def ExecuteInitializeSolutionStep(self):
        if self.switch_branch:
            self.switch_branch = False
            moves = self.formulation == "large_displacements"
            self.utility.AddMode(0, self.settings["branch_amplitude"].GetDouble(), moves)

    def ExecuteBeforeFinalizeSolutionStep(self):
        if not self._IsCheckStep():
            return
        if self.current is None:
            self.current = self.Calculate()
            if self.cut_step and self._BecomesUnstable():
                KM.Logger.PrintWarning("StabilityCheckProcess", "\"cut_step\" needs StructuralMechanicsLoadSteppingAnalysis with \"step_controller_settings\"")
        if self._BecomesUnstable():
            factors = ", ".join("{:.5g}".format(value) for value in self.current["factors"])
            KM.Logger.PrintWarning("StabilityCheckProcess", "The structure is unstable at time {:.6g}: {} unstable modes. Factors: {}".format(
                self.current["TIME"], self.current["number_of_unstable_modes"], factors))
            self.must_stop = self.settings["stop_when_unstable"].GetBool()
            self.switch_branch = self.settings["branch_amplitude"].GetDouble() != 0.0 and self.formulation == "large_displacements" and len(self.current["factors"]) > 0 and not self.irreversible_variables
        self.last_time = self.current["TIME"]
        self.results.append(self.current)
        self._Write()
        if self.current["applies"]:
            self.accepted = self.current
        self.current = None

    def _Write(self):
        name = self.settings["output_file_name"].GetString()
        if not name:
            return
        with open(name, "w" if len(self.results) == 1 else "a") as output:
            if len(self.results) == 1:
                output.write("# TIME  number_of_unstable_modes  factors\n")
            if self.current["applies"]:
                output.write("{:.10g} {} {}\n".format(self.current["TIME"], self.current["number_of_unstable_modes"], " ".join("{:.10g}".format(value) for value in self.current["factors"])))
            else:
                output.write("{:.10g} no result\n".format(self.current["TIME"]))
