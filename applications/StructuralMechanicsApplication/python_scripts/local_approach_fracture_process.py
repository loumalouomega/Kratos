import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return LocalApproachFractureProcess(model, settings["Parameters"])


class LocalApproachFractureProcess(KM.Process):
    """Probability of cleavage (Beremin and Bordet) and growth of voids (Rice and Tracey) in a part of an elastoplastic model.

    The theory and "model_settings" are in LocalApproachFractureUtility. If "notch_energy_settings" has "lengths", it also computes
    the energy criterion of NotchEnergyUtility. All the steps are in the history, and there is a line in "output_file" for each one.
    """

    columns = ("TIME", "WEIBULL_STRESS", "WEIBULL_PROBABILITY", "BORDET_STRESS", "BORDET_PROBABILITY", "MEAN_VOID_GROWTH_RATIO", "MAXIMUM_VOID_GROWTH_RATIO")

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.settings = settings
        self.model_part = model[settings["model_part_name"].GetString()]
        self.utility = None
        self.file = None
        self.values = {}
        self.has_notch_energy = settings["notch_energy_settings"].Has("lengths")

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"                  : "Computes the probability of cleavage and the growth of the voids.",
            "model_part_name"       : "",
            "model_settings"        : {},
            "notch_energy_settings" : {},
            "output_file"           : ""
        }""")

    def ExecuteBeforeSolutionLoop(self):
        self.utility = SMA.LocalApproachFractureUtility(self.model_part, self.settings["model_settings"])
        file_name = self.settings["output_file"].GetString()
        if file_name != "" and self.model_part.GetCommunicator().MyPID() == 0:
            self.file = open(file_name, "w")
            self.file.write("# " + " ".join(self.columns + (("NOTCH_ENERGY",) if self.has_notch_energy else ())) + "\n")

    def ExecuteFinalizeSolutionStep(self):
        utility = self.utility
        utility.Update()
        self.values = dict(zip(self.columns, (self.model_part.ProcessInfo[KM.TIME], utility.CalculateWeibullStress(), utility.CalculateWeibullProbability(), utility.CalculateBordetStress(),
            utility.CalculateBordetProbability(), utility.CalculateMeanVoidGrowthRatio(), utility.CalculateMaximumVoidGrowthRatio())))
        if self.has_notch_energy:
            self.values["NOTCH_ENERGY"] = max(SMA.CalculateNotchEnergy(self.model_part, self.settings["notch_energy_settings"]))
        if self.file is not None:
            self.file.write(" ".join("{:.9e}".format(value) for value in self.values.values()) + "\n")
            self.file.flush()

    def ExecuteFinalize(self):
        if self.file is not None:
            self.file.close()
            self.file = None
