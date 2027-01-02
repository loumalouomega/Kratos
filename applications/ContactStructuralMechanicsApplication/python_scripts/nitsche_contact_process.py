import KratosMultiphysics as KM
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA

def Factory(settings, model):
    if not isinstance(settings, KM.Parameters): raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return NitscheContactProcess(model, settings["Parameters"])

class NitscheContactProcess(KM.Process):
    """ Contact without multipliers, with the stress of the solid elements of the slave side (method of Nitsche), see NitscheContactCondition

    It is for the solvers of the StructuralMechanicsApplication, without "contact_settings". They need "reform_dofs_at_each_step" : true, because the pairs of faces change in each step.
    The surfaces are sub model parts with conditions, or only with nodes, and then the conditions are created in the faces of the elements with all their nodes in the part. Only the slave side needs solid elements.

    Settings:
    "symmetry_factor" -- 1 (symmetric matrix without friction, it needs a small "stabilization_factor"), 0 or -1 (stable for any value)
    "stabilization_factor" -- y_0 in y = y_0 h / E. A smaller value is nearer to a penalty method with a large stiffness, and a larger one has worse convergence with "symmetry_factor" 1 and 0
    "friction_coefficient", "friction_threshold" -- The limit of the tangential traction is the threshold, plus the coefficient multiplied by the pressure
    "search_distance" -- Largest distance between the surfaces for their pairs, in addition to the size of the faces. Necessary if the surfaces approach more than that in one step

    Results in the slave nodes: CONTACT_PRESSURE, AUGMENTED_TANGENT_CONTACT_PRESSURE (the tangential traction) and the flag ACTIVE. "force" is the total force in the slave surface. contact_offset_process and
    contact_wear_process can be used too.
    """
    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.settings = settings
        self.model_part = model[settings["model_part_name"].GetString()]
        self.names = [settings[name].GetString() for name in ("slave_model_part_name", "master_model_part_name")]
        self.model = model
        self.utility, self.force = None, [0.0, 0.0, 0.0]
        if not settings["stabilization_factor"].GetDouble() > 0.0: raise Exception("\"stabilization_factor\" has to be positive")
        for name in ("friction_coefficient", "friction_threshold", "search_distance"):
            if settings[name].GetDouble() < 0.0: raise Exception("\"{}\" is negative".format(name))

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"                   : "Contact with the method of Nitsche",
            "model_part_name"        : "Structure",
            "slave_model_part_name"  : "please_specify_model_part_name",
            "master_model_part_name" : "please_specify_model_part_name",
            "symmetry_factor"        : 0.0,
            "stabilization_factor"   : 0.3,
            "friction_coefficient"   : 0.0,
            "friction_threshold"     : 0.0,
            "search_distance"        : 0.0
        }""")

    def ExecuteInitialize(self):
        root = self.model_part.GetRootModelPart()
        for name in self.names:
            part = self.model[name]
            if part.NumberOfConditions() > 0: continue
            # The faces are the ones with the flag in all their nodes
            flagged = [node for node in root.Nodes if node.Is(KM.INTERFACE)]
            KM.VariableUtils().SetFlag(KM.INTERFACE, False, root.Nodes)
            KM.VariableUtils().SetFlag(KM.INTERFACE, True, part.Nodes)
            CSMA.InterfacePreprocessCondition(root).GenerateInterfacePart(part, KM.Parameters("""{"simplify_geometry" : false}"""))
            KM.VariableUtils().SetFlag(KM.INTERFACE, False, part.Nodes)
            for node in flagged: node.Set(KM.INTERFACE, True)
        number = 1
        while root.HasSubModelPart("NitscheContact" + str(number)): number += 1
        self.conditions = root.CreateSubModelPart("NitscheContact" + str(number))
        self.properties = root.CreateNewProperties(max((properties.Id for properties in root.Properties), default=0) + 1)
        for variable, name in ((CSMA.NITSCHE_SYMMETRY_FACTOR, "symmetry_factor"), (KM.STABILIZATION_FACTOR, "stabilization_factor"), (KM.FRICTION_COEFFICIENT, "friction_coefficient"), (CSMA.TRESCA_FRICTION_THRESHOLD, "friction_threshold")):
            self.properties[variable] = self.settings[name].GetDouble()
        # The other utilities of the contact read the pressure of this formulation
        root.ProcessInfo[CSMA.NITSCHE_SYMMETRY_FACTOR] = self.properties[CSMA.NITSCHE_SYMMETRY_FACTOR]
        self.utility = CSMA.ContactInterfaceUtility(*(self.model[name] for name in self.names), self.settings["search_distance"].GetDouble())

    def ExecuteInitializeSolutionStep(self):
        self.utility.UpdatePairs()
        self.utility.CreateNitscheConditions(self.conditions, self.properties)

    def ExecuteFinalizeSolutionStep(self):
        self.force = list(self.utility.UpdateNitscheResults(self.conditions))
