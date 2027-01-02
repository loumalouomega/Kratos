import KratosMultiphysics as KM
import KratosMultiphysics.GeoMechanicsApplication as Geo


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise TypeError("expected input shall be a Parameters object, encapsulating a json string")
    return LiquefactionRatioProcess(model, settings["Parameters"])


class LiquefactionRatioProcess(KM.Process):
    """Ratio r_u between the excess of pore pressure and the initial effective stress of the elements. With 1 the soil is liquefied.

    "method": "vertical_stress", (u - u_ref) / s'_v,ref, or "mean_stress", 1 - p' / p'_ref, which also works if the total stresses change.
    "reference_time": the reference state is the one after the last step until this time, for example the end of the phase with the weight. Without steps before it, it is the initial state.
    "minimum_stress": the elements with a lower effective stress in the reference state, near the ground, have a ratio of zero.
    "vertical_axis": "X", "Y", "Z", or empty for Y in 2D and Z in 3D.

    The elements have the non-historical variables PORE_PRESSURE_RATIO and MAXIMUM_PORE_PRESSURE_RATIO (the largest one in time). "output_file_name": history of the largest ratio, its element, the part of the area or volume above
    "limit", and the ratios of "element_ids". There is a warning in the first step above the limit.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.settings, self.model_part = settings, model[settings["model_part_name"].GetString()]
        self.limit, self.history, self.has_reference, self.is_warned = settings["limit"].GetDouble(), [], False, False
        self.utility = None

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"             : "Ratio between the excess of pore pressure and the initial effective stress.",
            "model_part_name"  : "",
            "method"           : "vertical_stress",
            "vertical_axis"    : "",
            "minimum_stress"   : 0.0,
            "reference_time"   : 0.0,
            "limit"            : 0.8,
            "element_ids"      : [],
            "output_file_name" : ""
        }""")

    def ExecuteBeforeSolutionLoop(self):
        axis = self.settings["vertical_axis"].GetString().upper() or ("Y" if next(iter(self.model_part.Elements)).GetGeometry().LocalSpaceDimension() == 2 else "Z")
        if axis not in ("X", "Y", "Z"): raise Exception("The vertical axis must be X, Y or Z.")
        self.utility = Geo.LiquefactionUtility(self.model_part, self.settings["method"].GetString(), "XYZ".index(axis), self.settings["minimum_stress"].GetDouble())
        self.elements = [self.model_part.Elements[int(i)] for i in self.settings["element_ids"].GetVector()] if self.settings["element_ids"].size() > 0 else []
        self.utility.SetReference()

    def ExecuteFinalizeSolutionStep(self):
        time = self.model_part.ProcessInfo[KM.TIME]
        if time <= self.settings["reference_time"].GetDouble() * (1.0 + 1.0e-12):
            self.utility.SetReference()
            return
        ratio, element_id, size = self.utility.Update(self.limit)
        self.history.append((time, ratio, element_id, size) + tuple(element.GetValue(Geo.PORE_PRESSURE_RATIO) for element in self.elements))
        if ratio > self.limit and not self.is_warned:
            self.is_warned = True
            KM.Logger.PrintWarning("LiquefactionRatioProcess", "The ratio of pore pressure is {:.3g} in the element {} in the time {:.6g}. The soil loses its strength, and the results of methods with constant strength are not safe.".format(ratio, element_id, time))
        name = self.settings["output_file_name"].GetString()
        if name:
            is_first = len(self.history) == 1
            with open(name, "w" if is_first else "a") as output_file:
                if is_first: output_file.write("# Time, largest ratio, its element, part of the size above {:.3g}{}\n".format(self.limit, "".join(", element {}".format(element.Id) for element in self.elements)))
                output_file.write(" ".join("{:.9g}".format(value) for value in self.history[-1]) + "\n")
