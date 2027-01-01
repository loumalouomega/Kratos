import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return FatigueProcess(model, settings["Parameters"])


class FatigueProcess(KM.Process):
    """Fatigue damage of the history of an analysis.

    "fatigue_settings" are the ones of FatigueAnalysisUtility, and the curves are in FatigueDamageModel. The values FATIGUE_DAMAGE and FATIGUE_LIFE are computed before each
    output and at the end. The history is the one of the analysis, and the life is the number of times that it can be repeated.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.settings = settings
        self.model_part = model[settings["model_part_name"].GetString()]
        self.utility = None
        self.maximum_damage = 0.0

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"             : "Computes the fatigue damage.",
            "model_part_name"  : "",
            "fatigue_settings" : {}
        }""")

    def ExecuteBeforeSolutionLoop(self):
        self.utility = SMA.FatigueAnalysisUtility(self.model_part, self.settings["fatigue_settings"])
        # The initial state is the first value of the history
        self.utility.Update()

    def ExecuteFinalizeSolutionStep(self):
        self.utility.Update()

    def ExecuteBeforeOutputStep(self):
        self.maximum_damage = self.utility.CalculateDamage()

    def ExecuteFinalize(self):
        self.maximum_damage = self.utility.CalculateDamage()
        life = "{:.4g} repetitions".format(1.0 / self.maximum_damage) if self.maximum_damage > 0.0 else "not limited"
        KM.Logger.PrintInfo("FatigueProcess", "Largest damage: {:.4e}. Life: {}.".format(self.maximum_damage, life))
