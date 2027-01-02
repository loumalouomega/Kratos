import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication as CLA


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return MetallurgicalPhasesProcess(model, settings["Parameters"])


class MetallurgicalPhasesProcess(KM.Process):
    """Phases of a steel in the nodes, for the laws SmallStrainImplicitMultiphaseSteel

    It uses the nodal TEMPERATURE of the step, so it must be after the process that imposes it. When the temperature is calculated by the coupled solver of the structure and the heat, use its "metallurgy_settings" instead.
    See MetallurgicalKinetics for the settings of "kinetics". The variables of the model part are added with MetallurgicalPhasesUtility.AddVariables, or with the "auxiliary_variables_list" of the solver.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.AddMissingParameters(KM.Parameters("""{"model_part_name" : "", "phases" : {}}"""))
        for key in settings.keys():
            if key not in ("model_part_name", "phases"): raise Exception('Unknown setting "{}" of the process of the metallurgical phases.'.format(key))
        self.model_part = model[settings["model_part_name"].GetString()]
        self.settings = settings["phases"]

    def ExecuteBeforeSolutionLoop(self):
        self.utility = CLA.MetallurgicalPhasesUtility(self.model_part, self.settings)

    def ExecuteInitializeSolutionStep(self):
        self.utility.Calculate()
