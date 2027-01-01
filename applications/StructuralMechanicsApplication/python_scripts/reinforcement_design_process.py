import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return ReinforcementDesignProcess(model, settings["Parameters"])


class ReinforcementDesignProcess(KM.Process):
    """Steel needed by the shells of reinforced concrete of a model part.

    "design_settings" are the ones of ReinforcementDesignUtility, with the method, the limit state and the materials.

    Without "combinations" each solution step is a combination. With them, each step is a load case, and each combination has one factor for each one of the steps, in their order. This needs a
    linear problem where each step has only the loads of its case.

    The results are the largest ones of the combinations, as not historical values of the elements: STEEL_AREA_X_TOP, STEEL_AREA_Y_TOP, STEEL_AREA_X_BOTTOM and STEEL_AREA_Y_BOTTOM (area per unit
    of width), SHEAR_STEEL_RATIO (area per unit of area), REINFORCEMENT_STATUS (0 if the design is possible, see ReinforcementDesignUtility), and the combination and angle with the largest area,
    REINFORCEMENT_COMBINATION and REINFORCEMENT_ANGLE. With combinations the results only exist at the end, after the last output, so "output_process" can write them.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.settings = settings
        self.model_part = model[settings["model_part_name"].GetString()]
        self.utility = None
        self.combinations = settings["combinations"].GetMatrix() if settings["combinations"].size() > 0 else None
        self.number_of_cases = 0
        self.output = None
        if settings["output_process"].Has("python_module"):
            from KratosMultiphysics.process_factory import KratosProcessFactory
            output_list = KM.Parameters("[]")
            output_list.Append(settings["output_process"])
            self.output = KratosProcessFactory(model).ConstructListOfProcesses(output_list)[0]

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"            : "Computes the steel of shells of reinforced concrete.",
            "model_part_name" : "",
            "combinations"    : [],
            "design_settings" : {},
            "output_process"  : {}
        }""")

    def ExecuteInitialize(self):
        if self.output:
            self.output.ExecuteInitialize()

    def ExecuteBeforeSolutionLoop(self):
        self.utility = self._CreateUtility()
        self.number_of_cases = 0
        self.utility.WriteResults()
        if self.output:
            self.output.ExecuteBeforeSolutionLoop()

    def _CreateUtility(self):
        return SMA.ReinforcementDesignUtility(self.model_part, self.settings["design_settings"])

    def ExecuteFinalizeSolutionStep(self):
        if self.combinations is None:
            self.utility.AddCurrentForces()
            self.utility.WriteResults()
        else:
            self.utility.StoreUnitCase()
            self.number_of_cases += 1

    def ExecuteFinalize(self):
        if self.combinations is not None:
            if self.number_of_cases != self.combinations.Size2():
                raise Exception("The combinations have {} factors, and the analysis had {} steps.".format(self.combinations.Size2(), self.number_of_cases))
            self._AddCombinations()
            self.utility.WriteResults()
        if self.output:
            self.output.PrintOutput()
            self.output.ExecuteFinalize()
        self._Report()

    def _AddCombinations(self):
        self.utility.AddCombinations(self.combinations)

    def _Report(self):
        wrong = sum(1 for element in self.model_part.Elements if element.GetValue(SMA.REINFORCEMENT_STATUS) != 0)
        if wrong > 0:
            KM.Logger.PrintWarning("ReinforcementDesignProcess", "{} elements of {} cannot be designed with this section, see REINFORCEMENT_STATUS.".format(wrong, self.model_part.NumberOfElements()))
