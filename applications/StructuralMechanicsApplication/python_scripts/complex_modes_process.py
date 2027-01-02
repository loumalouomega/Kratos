import KratosMultiphysics as KM
from KratosMultiphysics.StructuralMechanicsApplication.complex_modes import ComplexModes
from KratosMultiphysics.StructuralMechanicsApplication.modal_basis import ModalBasis


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return ComplexModesProcess(model, settings["Parameters"])


class ComplexModesProcess(KM.Process):
    """Complex modes of a model with its viscous damping, at the end of an analysis.

    "method": "projection" uses the real modes of an eigenvalue analysis, which has to be the analysis of this process, and "direct" solves the complete problem, after any analysis.
    "number_of_modes" and "shift_frequency" (Hz) are for the direct method. See complex_modes.py. The table of the modes is printed, and also written in "output_file_name". "animated_modes" are written in "animation_path".
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.settings, self.model_part, self.modes = settings, model[settings["model_part_name"].GetString()], None
        if settings["method"].GetString() not in ("projection", "direct"): raise Exception('The method is "projection" or "direct", not "{}".'.format(settings["method"].GetString()))

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"             : "Computes the modes with viscous damping.",
            "model_part_name"  : "",
            "method"           : "projection",
            "number_of_modes"  : 10,
            "shift_frequency"  : 0.0,
            "output_file_name" : "",
            "animated_modes"   : [],
            "animation_path"   : "complex_modes",
            "animation_frames" : 24,
            "animation_scale"  : 1.0
        }""")

    def ExecuteFinalize(self):
        if self.settings["method"].GetString() == "projection": self.modes = ComplexModes.Project(ModalBasis(self.model_part))
        else: self.modes = ComplexModes.Compute(self.model_part, self.settings["number_of_modes"].GetInt(), self.settings["shift_frequency"].GetDouble())
        table = self.modes.GetTable()
        KM.Logger.PrintInfo("ComplexModesProcess", "\n" + table)
        if self.settings["output_file_name"].GetString():
            with open(self.settings["output_file_name"].GetString(), "w") as output_file: output_file.write(table + "\n")
        for index in self.settings["animated_modes"].values():
            self.modes.WriteAnimation(self.model_part, index.GetInt() - 1, self.settings["animation_path"].GetString(), self.settings["animation_frames"].GetInt(), self.settings["animation_scale"].GetDouble())
