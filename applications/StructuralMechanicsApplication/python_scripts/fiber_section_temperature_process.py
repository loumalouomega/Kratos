import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return FiberSectionTemperatureProcess(model, settings["Parameters"])


class FiberSectionTemperatureProcess(KM.Process):
    """Temperature of the fibres of beams with fibre sections, in each step.

    "section_model_part_name" is the thermal model of the section, with TEMPERATURE in the nodes. Its coordinates X and Y are the second and the third local axes of the beam, with the origin in
    "origin". Without it, "temperature" is a function of x and y, the coordinates of the fibre, and of the time t.

    The thermal strain is zero with "reference_temperature". The sub properties of the fibres need THERMAL_EXPANSION_COEFFICIENT.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(KM.Parameters("""{
            "help"                    : "Temperature of the fibres of the beams.",
            "model_part_name"         : "",
            "section_model_part_name" : "",
            "origin"                  : [0.0, 0.0],
            "temperature"             : "0.0",
            "reference_temperature"   : 0.0
        }"""))
        self.model_part = model[settings["model_part_name"].GetString()]
        name = settings["section_model_part_name"].GetString()
        self.section = model[name] if name else None
        self.origin = settings["origin"].GetVector()
        self.function = KM.GenericFunctionUtility(settings["temperature"].GetString())
        self.reference_temperature = settings["reference_temperature"].GetDouble()

    def _GetTemperatures(self, fibers):
        # Almost always all the beams have the same section
        points = [(fibers[i, 0], fibers[i, 1]) for i in range(fibers.Size1())]
        key = tuple(points)
        if key not in self.temperatures:
            if self.section is None:
                time = self.model_part.ProcessInfo[KM.TIME]
                values = [self.function.CallFunction(y, z, 0.0, time, y, z, 0.0) for y, z in points]
            else:
                values = SMA.SectionPropertiesUtility.InterpolateVariable(self.section, KM.TEMPERATURE, KM.Matrix([[y + self.origin[0], z + self.origin[1]] for y, z in points]))
            self.temperatures[key] = KM.Vector([value - self.reference_temperature for value in values])
        return self.temperatures[key]

    def ExecuteInitializeSolutionStep(self):
        self.temperatures = {}
        for element in self.model_part.Elements:
            for law in element.CalculateOnIntegrationPoints(KM.CONSTITUTIVE_LAW, self.model_part.ProcessInfo):
                if law.Has(SMA.FIBER_TEMPERATURE):
                    law.SetValue(SMA.FIBER_TEMPERATURE, self._GetTemperatures(law.GetValue(SMA.FIBER_GEOMETRY)), self.model_part.ProcessInfo)
