import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication as CLA


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return MaterialStabilityProcess(model, settings["Parameters"])


class MaterialStabilityProcess(KM.Process):
    """Values LOCALIZATION_INDICATOR, LOCALIZATION_DIRECTION and STRESS_PATH_INDICATOR of the elements, see MaterialStabilityUtility.

    There is a warning the first time that the law of an element loses its ellipticity. It needs an analysis that calls ExecuteBeforeFinalizeSolutionStep, like StructuralMechanicsAnalysis. In the other
    ones the indicators are computed with the finished step, and then the tangent of a plastic law can be the elastic one.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.model_part = model[settings["model_part_name"].GetString()]
        self.utility = CLA.MaterialStabilityUtility(self.model_part)
        self.is_done = False
        self.time_of_localization = None

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"            : "Computes indicators of the stability of the constitutive laws.",
            "model_part_name" : ""
        }""")

    def ExecuteBeforeSolutionLoop(self):
        self.utility.Initialize()

    def ExecuteBeforeFinalizeSolutionStep(self):
        self._Update()
        self.is_done = True

    def ExecuteFinalizeSolutionStep(self):
        if not self.is_done:
            self._Update()
        self.is_done = False

    def _Update(self):
        self.utility.Update()
        if self.time_of_localization is None:
            number = sum(1 for element in self.model_part.Elements if element.GetValue(CLA.LOCALIZATION_INDICATOR) <= 0.0)
            number = self.model_part.GetCommunicator().GetDataCommunicator().SumAll(number)
            if number > 0:
                self.time_of_localization = self.model_part.ProcessInfo[KM.TIME]
                KM.Logger.PrintWarning("MaterialStabilityProcess", "The law loses its ellipticity in {} elements in time {}. Without regularisation, the results depend on the mesh from here.".format(
                    number, self.time_of_localization))
