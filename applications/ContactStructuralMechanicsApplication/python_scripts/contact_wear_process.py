import KratosMultiphysics as KM
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA

def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return ContactWearProcess(model, settings["Parameters"])

class ContactWearProcess(KM.Process):
    """ Wear of the surfaces in contact by the law of Archard: the depth grows with dw/dt = k p |v|

    The coefficients are the lost volume by unit of force and sliding distance (hardness included). "wear_factors" is a list of pairs [depth, factor] of the coefficients, for a running-in. The wear of each step is in
    CONTACT_WEAR of the nodes, and with "update" : "gap" it is part of the gap of the contact. With "mesh" the nodes move after each step, which also changes their initial position.

    Each step can represent "cycles_per_step" equal cycles. With "maximum_wear_increment" the number is reduced if the wear of the step is larger. "cycles", and "volumes" of both surfaces, are the accumulated values.

    See J.F. Archard, Contact and rubbing of flat surfaces, J. Appl. Phys. 24 (1953); I.R. McColl, J. Ding, S.B. Leen, Finite element simulation and experimental validation of fretting wear, Wear 256 (2004)
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.settings = settings
        name = settings["model_part_name"].GetString()
        self.names = [settings[side + "_model_part_name"].GetString() or name + ".Contact" for side in ("slave", "master")]
        self.model, self.model_part = model, model[name]
        self.coefficients = [settings[side + "_wear_coefficient"].GetDouble() for side in ("slave", "master")]
        factors = settings["wear_factors"]
        self.factors = [(factors[i][0].GetDouble(), factors[i][1].GetDouble()) for i in range(factors.size())]
        if any(first[0] >= second[0] for first, second in zip(self.factors, self.factors[1:])): raise Exception("The depths of \"wear_factors\" must increase.")
        if settings["update"].GetString() not in ("gap", "mesh"): raise Exception("\"update\" of the wear is \"gap\" or \"mesh\", not \"{}\".".format(settings["update"].GetString()))
        self.utility, self.cycles, self.volumes = None, 0.0, [0.0, 0.0]

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"                    : "Wear of the surfaces in contact. By default they are the ones of the contact process of the model part.",
            "model_part_name"         : "Structure",
            "slave_model_part_name"   : "",
            "master_model_part_name"  : "",
            "slave_wear_coefficient"  : 0.0,
            "master_wear_coefficient" : 0.0,
            "wear_factors"            : [],
            "cycles_per_step"         : 1.0,
            "maximum_wear_increment"  : 0.0,
            "search_distance"         : 0.0,
            "update"                  : "gap"
        }""")

    def ExecuteFinalizeSolutionStep(self):
        if self.utility is None: self.utility = CSMA.ContactInterfaceUtility(*[self.model[name] for name in self.names], self.settings["search_distance"].GetDouble())
        self.utility.UpdatePairs()
        cycles, *volumes = self.utility.AddWear(*self.coefficients, self.factors, self.settings["cycles_per_step"].GetDouble(), self.settings["maximum_wear_increment"].GetDouble())
        self.cycles += cycles
        self.volumes = [total + volume for total, volume in zip(self.volumes, volumes)]
        if self.settings["update"].GetString() == "mesh": self.utility.MoveNodesByWear()
