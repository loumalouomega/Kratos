import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication as CLA


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("expected input shall be a Parameters object, encapsulating a json string")
    return CohesiveFatigueProcess(model, settings["Parameters"])


class CohesiveFatigueProcess(KM.Process):
    """The growth of a crack with the law of Paris in an interface with MixedModeBilinearCohesive laws.

    The law divides the crack growth by the length of the process zone, and the crack is too slow with the estimations of the theory. At the end of each step this process calculates the length with which the sum of the area broken in all
    the points is the growth of the point with the largest energy, and the one of the properties (FATIGUE_PROCESS_ZONE_LENGTH) approaches it for the next steps.

    - "initial_length": an estimation, such as (E G h^3 / f^2)^(1/4) / 3 in arms with the height h, with the energy G of the load and the strength f.
    - "relaxation_factor": the part of the difference that is corrected in each step.

    There must be only one crack front in the model part, with the length "front_length": the width of the model in 2D. If the energy is very different along the front, divide the interface in several model parts with their properties.
    The crack must grow less than one element in each step.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.model_part = model[settings["model_part_name"].GetString()]
        self.front_length = settings["front_length"].GetDouble()
        self.length = settings["initial_length"].GetDouble()
        self.relaxation_factor = settings["relaxation_factor"].GetDouble()
        if self.front_length <= 0.0 or self.length <= 0.0: raise Exception("\"front_length\" and \"initial_length\" must be positive")

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"              : "Calculates the length of the process zone of the fatigue of a cohesive law, so that the crack grows with the law of Paris.",
            "model_part_name"   : "",
            "front_length"      : 1.0,
            "initial_length"    : 0.0,
            "relaxation_factor" : 0.1
        }""")

    def ExecuteInitialize(self):
        self._SetLength()

    def ExecuteFinalizeSolutionStep(self):
        process_info = self.model_part.ProcessInfo
        total, largest = 0.0, 0.0
        for element in self.model_part.Elements:
            rates = element.CalculateOnIntegrationPoints(CLA.PARIS_CRACK_GROWTH_RATE, process_info)
            if not any(rates): continue
            total += sum(weight * rate for weight, rate in zip(element.CalculateOnIntegrationPoints(KM.INTEGRATION_WEIGHT, process_info), rates))
            largest = max(largest, max(rates))
        communicator = self.model_part.GetCommunicator().GetDataCommunicator()
        total, largest = communicator.SumAll(total), communicator.MaxAll(largest)
        if largest == 0.0: return
        self.length += self.relaxation_factor * (total / (largest * self.front_length) - self.length)
        self._SetLength()

    def _SetLength(self):
        for properties in {element.Properties.Id : element.Properties for element in self.model_part.Elements}.values(): properties[CLA.FATIGUE_PROCESS_ZONE_LENGTH] = self.length
