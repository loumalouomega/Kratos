# Importing the Kratos Library
import KratosMultiphysics as KM
from KratosMultiphysics.python_linear_solver_factory import ConstructSolver
from KratosMultiphysics.StructuralMechanicsApplication.modal_basis import ModalBasis


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return ModalBasisProcess(model, settings["Parameters"])


class ModalBasisProcess(KM.Process):
    """Computes the participation of the modes after an eigenvalue analysis, prints the table and saves the modes."""

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.settings = settings
        self.model_part = model[settings["model_part_name"].GetString()]
        self.modal_basis = None

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"                   : "Computes the participation factors and the effective masses of the modes.",
            "model_part_name"        : "",
            "directions"             : ["X", "Y", "Z"],
            "center"                 : [0.0, 0.0, 0.0],
            "check_missing_modes"    : false,
            "print_table"            : true,
            "output_file_name"       : "",
            "linear_solver_settings" : {}
        }""")

    def ExecuteFinalizeSolutionStep(self):
        solver = None
        if self.settings["linear_solver_settings"].Has("solver_type"):
            solver = ConstructSolver(self.settings["linear_solver_settings"])
        self.modal_basis = ModalBasis(self.model_part, solver, list(self.settings["center"].GetVector()))

        if self.settings["print_table"].GetBool():
            KM.Logger.PrintInfo("ModalBasisProcess", "Effective masses\n" + self.modal_basis.GetTable(self.settings["directions"].GetStringArray()))

        if self.settings["check_missing_modes"].GetBool():
            missing_modes = self.modal_basis.CheckMissingModes()
            if missing_modes != 0:
                KM.Logger.PrintWarning("ModalBasisProcess", "The eigenvalue solver has missed {} modes.".format(missing_modes))

        if self.settings["output_file_name"].GetString() != "":
            self.modal_basis.Save(self.settings["output_file_name"].GetString())
