import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return AbsorbingBoundaryProcess(model, settings["Parameters"])


class AbsorbingBoundaryProcess(KM.Process):
    """Puts absorbing conditions (AbsorbingBoundaryCondition) over the conditions of a model part, which can be of any type, for the base and the sides of a soil in a dynamic analysis.

    - "domain_model_part_name": the elements behind the boundary, which give the material. By default, the root model part. With "soil" ("density", "young_modulus", "poisson_ratio", "fluid_modulus"), this is the
      material of all the conditions. Use it for the materials with other parameters, and for the saturated soils.
    - "spring_thickness": of the soil out of the model, for the springs that hold the static loads and the very slow ones. 0 for no springs.
    - "release_supports": the boundary had fixed supports in a previous static stage. At the beginning of this analysis they change into their reactions, and the springs start from that state. The nodes that are also in the
      model parts of "keep_supports_model_part_names" keep their supports. The process that fixed them must not be in this stage.

    The motion of an earthquake comes from incident_wave_process.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.settings = settings
        self.model_part = model[settings["model_part_name"].GetString()]
        name = settings["domain_model_part_name"].GetString()
        self.domain = model[name] if name != "" else self.model_part.GetRootModelPart()
        self.kept = [model[name] for name in settings["keep_supports_model_part_names"].GetStringArray()]

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"                           : "Absorbs the waves that leave the model.",
            "model_part_name"                : "",
            "domain_model_part_name"         : "",
            "soil"                           : {},
            "spring_thickness"               : 0.0,
            "release_supports"               : false,
            "keep_supports_model_part_names" : []
        }""")

    def ExecuteInitialize(self):
        # After a restart, the conditions are in the model part
        if self.model_part.ProcessInfo[KM.IS_RESTARTED]: return
        names = {"density" : KM.DENSITY, "young_modulus" : KM.YOUNG_MODULUS, "poisson_ratio" : KM.POISSON_RATIO, "fluid_modulus" : SMA.ABSORBING_BOUNDARY_FLUID_MODULUS}
        soil, properties = self.settings["soil"], None
        if len(soil.keys()) > 0:
            root = self.model_part.GetRootModelPart()
            properties = root.CreateNewProperties(1 + max([0] + [item.Id for item in root.Properties]))
            for key, value in soil.items():
                if key not in names: raise Exception("\"soil\" can have {}, and not \"{}\".".format(list(names), key))
                properties[names[key]] = value.GetDouble()
        if SMA.AbsorbingBoundaryUtility.CreateConditions(self.model_part, self.domain, properties) == 0:
            raise Exception("There are not conditions in {} for the absorbing boundary.".format(self.model_part.FullName()))
        thickness = self.settings["spring_thickness"].GetDouble()
        if thickness > 0.0: KM.VariableUtils().SetNonHistoricalVariable(SMA.ABSORBING_BOUNDARY_THICKNESS, thickness, self.model_part.Conditions)

    def ExecuteBeforeSolutionLoop(self):
        if self.settings["release_supports"].GetBool() and not self.model_part.ProcessInfo[KM.IS_RESTARTED]: SMA.AbsorbingBoundaryUtility.ReleaseSupports(self.model_part, self.kept)
