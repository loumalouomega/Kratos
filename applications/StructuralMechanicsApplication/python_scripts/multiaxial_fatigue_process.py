import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return MultiaxialFatigueProcess(model, settings["Parameters"])


class MultiaxialFatigueProcess(KM.Process):
    """Multiaxial fatigue of the history of an analysis.

    "fatigue_settings" are the ones of MultiaxialFatigueUtility and MultiaxialFatigueCriterion. The tensors of all the steps after "start_time" are stored, for example to use only the last cycle of a stabilised response. The results, FATIGUE_INDEX,
    FATIGUE_PLANE_NORMAL, and, if the criterion calculates them, FATIGUE_DAMAGE and FATIGUE_LIFE, are in the elements. They are computed before each output and at the end.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.settings, self.model_part, self.utility = settings, model[settings["model_part_name"].GetString()], None
        self.maximum, self.element_id, self.is_updated = 0.0, 0, False

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"             : "Computes the multiaxial fatigue index or damage.",
            "model_part_name"  : "",
            "start_time"       : 0.0,
            "fatigue_settings" : {}
        }""")

    def _update(self):
        time, start = self.model_part.ProcessInfo[KM.TIME], self.settings["start_time"].GetDouble()
        if time >= start - 1.0e-9 * max(abs(time), abs(start)):
            self.utility.Update()
            self.is_updated = False

    def _calculate(self):
        if not self.is_updated: self.maximum, self.element_id, _ = self.utility.Calculate()
        self.is_updated = True

    def ExecuteBeforeSolutionLoop(self):
        self.utility = SMA.MultiaxialFatigueUtility(self.model_part, self.settings["fatigue_settings"])
        self._update()

    def ExecuteFinalizeSolutionStep(self):
        self._update()

    def ExecuteBeforeOutputStep(self):
        self._calculate()

    def ExecuteFinalize(self):
        self._calculate()
        KM.Logger.PrintInfo("MultiaxialFatigueProcess", "Largest value: {:.4e}, in the element {}.".format(self.maximum, self.element_id))
