from math import sqrt

import KratosMultiphysics as KM
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA

def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return ThermalContactProcess(model, settings["Parameters"])

class ThermalContactProcess(KM.Process):
    """ Heat between two surfaces, in contact or near, for the solvers of the ConvectionDiffusionApplication

    The heat is the one of ThermalContactCondition. In each step the pairs of faces are searched again, and the conditions are in the sub model part "ThermalContact" of "thermal_model_part_name". The solver needs
    "reform_dofs_at_each_step" if the pairs change.

    Alone, the surfaces are two model parts with conditions, and the contact is closed with "contact_pressure" (zero by default: open). In the thermomechanical solver, the surfaces are by default the ones of the contact process of
    "mechanical_model_part_name", and the pressure is the one of the last mechanical step: the thermal problem is the first one of each step. Then "friction_heat" adds the heat of the friction. "friction_heat_fraction" is the part
    of the slave surface, or "effusivity", to calculate it with the thermal materials of both sides, e1 / (e1 + e2) with e = sqrt(k rho c). If there is wear too, its process has to be after this one in the list.
    """

    def __init__(self, model, settings):
        super().__init__()
        if settings.Has("friction_heat_fraction") and settings["friction_heat_fraction"].IsNumber(): settings["friction_heat_fraction"].SetString(repr(settings["friction_heat_fraction"].GetDouble()))
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.settings, self.model = settings, model
        mechanical = settings["mechanical_model_part_name"].GetString()
        self.names = [settings[side + "_model_part_name"].GetString() or mechanical + ".Contact" for side in ("slave", "master")]
        if self.names[0].startswith("."): raise Exception("The thermal contact needs the surfaces, or \"mechanical_model_part_name\".")
        self.thermal_model_part = model[settings["thermal_model_part_name"].GetString()]
        self.is_coupled = mechanical != ""
        self.utility, self.friction_heat = None, 0.0

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"                          : "Heat between two surfaces in contact or near.",
            "thermal_model_part_name"       : "ThermalModelPart",
            "mechanical_model_part_name"    : "",
            "slave_model_part_name"         : "",
            "master_model_part_name"        : "",
            "contact_pressure"              : 0.0,
            "search_distance"               : 0.0,
            "contact_conductance"           : 0.0,
            "contact_hardness"              : 0.0,
            "contact_conductance_exponent"  : 0.95,
            "gap_conductivity"              : 0.0,
            "gap_minimum_thickness"         : 0.0,
            "radiation_coefficient"         : 0.0,
            "temperature_offset"            : 0.0,
            "friction_heat"                 : false,
            "friction_heat_fraction"        : "0.5"
        }""")

    def ExecuteInitialize(self):
        part = self.thermal_model_part
        if not part.HasSubModelPart("ThermalContact"): part.CreateSubModelPart("ThermalContact")
        root = part.GetRootModelPart()
        self.properties = root.CreateNewProperties(max((properties.Id for properties in root.Properties), default=0) + 1)
        for variable, name in ((CSMA.CONTACT_CONDUCTANCE, "contact_conductance"), (CSMA.CONTACT_HARDNESS, "contact_hardness"), (CSMA.CONTACT_CONDUCTANCE_EXPONENT, "contact_conductance_exponent"),
            (CSMA.GAP_CONDUCTIVITY, "gap_conductivity"), (CSMA.GAP_MINIMUM_THICKNESS, "gap_minimum_thickness"), (CSMA.CONTACT_RADIATION_COEFFICIENT, "radiation_coefficient"), (CSMA.CONTACT_TEMPERATURE_OFFSET, "temperature_offset")):
            self.properties[variable] = self.settings[name].GetDouble()

    def ExecuteInitializeSolutionStep(self):
        slave, master = (self.model[name] for name in self.names)
        if self.utility is None:
            self.utility = CSMA.ContactInterfaceUtility(slave, master, self.settings["search_distance"].GetDouble())
            if not self.is_coupled:
                KM.VariableUtils().SetNonHistoricalVariable(KM.CONTACT_PRESSURE, self.settings["contact_pressure"].GetDouble(), slave.Nodes)
            fraction = self.settings["friction_heat_fraction"].GetString()
            self.properties[CSMA.FRICTION_HEAT_FRACTION] = self._CalculateHeatFraction(slave, master) if fraction == "effusivity" else float(fraction)
        self.utility.UpdatePairs()
        self.utility.CreateThermalConditions(self.thermal_model_part.GetSubModelPart("ThermalContact"), self.properties)

    def ExecuteFinalizeSolutionStep(self):
        if self.is_coupled:
            self.utility.UpdatePairs()
            self.utility.UpdatePressure()
            if self.settings["friction_heat"].GetBool(): self.friction_heat = self.utility.CalculateFrictionHeat()

    def _CalculateHeatFraction(self, slave, master):
        """ With the mean effusivity of the thermal elements of each surface """
        effusivities = []
        for part, flag in ((slave, KM.SLAVE), (master, KM.MASTER)):
            ids = {node.Id for condition in part.Conditions if slave is not master or condition.Is(flag) for node in condition.GetNodes()}
            values = [sqrt(element.Properties[KM.CONDUCTIVITY] * element.Properties[KM.DENSITY] * element.Properties[KM.SPECIFIC_HEAT]) for element in self.thermal_model_part.Elements
                if any(node.Id in ids for node in element.GetNodes())]
            if not values: raise Exception("The surfaces of the thermal contact do not have thermal elements.")
            effusivities.append(sum(values) / len(values))
        return effusivities[0] / sum(effusivities)
