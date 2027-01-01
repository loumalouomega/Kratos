import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.reinforcement_design_process import ReinforcementDesignProcess


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return ReinforcementVerificationProcess(model, settings["Parameters"])


class ReinforcementVerificationProcess(ReinforcementDesignProcess):
    """Margin of the shells of reinforced concrete of a model part, whose steel is known.

    The steel is STEEL_AREA_X_TOP, STEEL_AREA_Y_TOP, STEEL_AREA_X_BOTTOM, STEEL_AREA_Y_BOTTOM and SHEAR_STEEL_RATIO of the elements or of the properties. "verification_settings" are the "design_settings"
    of ReinforcementDesignProcess, with the method "facets".

    The load goes from the permanent one to the one of each combination in a straight line. Without "combinations" each solution step is a combination, and with "first_step_is_permanent" the first
    one is the permanent load. With "combinations" each step is a load case, and "permanent_factors" has the factors of the cases in the permanent load. By default the permanent load is zero.

    The results are not historical values of the elements: REINFORCEMENT_MARGIN (1 with the permanent load, 0 in the limit, negative outside), REINFORCEMENT_COMBINATION and REINFORCEMENT_ANGLE of the
    smallest margin, and REINFORCEMENT_STATUS (see ReinforcementVerificationUtility). If the permanent load is already outside there is no margin: the status has a 1, and the combination is -1 if
    it happens in all of them.
    """

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"                    : "Computes the margin of shells of reinforced concrete with known steel.",
            "model_part_name"         : "",
            "combinations"            : [],
            "permanent_factors"       : [],
            "first_step_is_permanent" : false,
            "verification_settings"   : {},
            "output_process"          : {}
        }""")

    def __init__(self, model, settings):
        super().__init__(model, settings)
        self.permanent_factors = settings["permanent_factors"].GetVector() if settings["permanent_factors"].size() > 0 else None
        self.first_step_is_permanent = settings["first_step_is_permanent"].GetBool()
        if self.combinations is None and self.permanent_factors is not None:
            raise Exception("\"permanent_factors\" needs \"combinations\".")
        if self.combinations is not None and self.first_step_is_permanent:
            raise Exception("With \"combinations\" the permanent load is given with \"permanent_factors\", not with \"first_step_is_permanent\".")

    def _CreateUtility(self):
        return SMA.ReinforcementVerificationUtility(self.model_part, self.settings["verification_settings"])

    def ExecuteFinalizeSolutionStep(self):
        if self.first_step_is_permanent and self.number_of_cases == 0:
            self.utility.SetCurrentPermanentForces()
            self.number_of_cases = 1
            return
        super().ExecuteFinalizeSolutionStep()

    def _AddCombinations(self):
        if self.permanent_factors is not None:
            self.utility.SetPermanentForces(self.permanent_factors)
        super()._AddCombinations()

    def _Report(self):
        number_of_elements = self.model_part.NumberOfElements()
        margins = [element.GetValue(SMA.REINFORCEMENT_MARGIN) for element in self.model_part.Elements if element.GetValue(SMA.REINFORCEMENT_COMBINATION) >= 0]
        outside = sum(1 for margin in margins if margin < 0.0)
        wrong = sum(1 for element in self.model_part.Elements if element.GetValue(SMA.REINFORCEMENT_STATUS) != 0)
        if outside > 0:
            KM.Logger.PrintWarning("ReinforcementVerificationProcess", "{} elements of {} are outside of the limits, with a smallest margin of {}.".format(outside, number_of_elements, min(margins)))
        if wrong > 0:
            KM.Logger.PrintWarning("ReinforcementVerificationProcess", "{} elements of {} have a REINFORCEMENT_STATUS that is not zero.".format(wrong, number_of_elements))
