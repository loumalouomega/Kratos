import json

import KratosMultiphysics as KM
from KratosMultiphysics.GeoMechanicsApplication.newmark_sliding import CalculateSlidingDisplacement, EstimateYieldAcceleration, SlipSurface


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise TypeError("expected input shall be a Parameters object, encapsulating a json string")
    return NewmarkSlidingProcess(model, settings["Parameters"])


class NewmarkSlidingProcess(KM.Process):
    """Sliding displacement of a slope in a 2D dynamic analysis, with the method of Newmark. See newmark_sliding.py.

    "points": of the slip surface, for example the ones of the critical surface of SlopeLimitEquilibrium
    "yield_acceleration": for example the critical seismic coefficient multiplied by the gravity. With 0 it is estimated from the strength and the shear force on the surface in the analysis, which has to be elastic or almost elastic
    "base_acceleration_variable": nodal variable of the acceleration of the base, in "base_node_id", which is added if the accelerations of the model are relative to the base
    "slope_settings": the ones of MeshSlope (gravity and materials)

    The mass slides to the side where the shear force of the first step pushes it. The results are in "result" at the end of the analysis, and with "output_file_name" in a file with the history.
    The displacement uses the sign of the record of the analysis, and "both_signs" also the opposite one, and gives the largest.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.settings, self.model_part = settings, model[settings["model_part_name"].GetString()]
        self.history, self.surface, self.result = [], None, None

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"                        : "Sliding displacement of a slope in a dynamic analysis, with the method of Newmark.",
            "model_part_name"             : "",
            "points"                      : [],
            "yield_acceleration"          : 0.0,
            "both_signs"                  : true,
            "base_node_id"                : 0,
            "base_acceleration_variable"  : "VOLUME_ACCELERATION",
            "slope_settings"              : {},
            "output_file_name"            : "newmark_sliding.txt"
        }""")

    def ExecuteBeforeSolutionLoop(self):
        points = [list(point.GetVector()) for point in self.settings["points"].values()]
        self.surface = SlipSurface(self.model_part, points, json.loads(self.settings["slope_settings"].WriteJsonString()))

    def ExecuteFinalizeSolutionStep(self):
        acceleration = self.surface.CalculateAcceleration()
        base = self.settings["base_node_id"].GetInt()
        if base > 0: acceleration += self.model_part.Nodes[base].GetSolutionStepValue(KM.KratosGlobals.GetVariable(self.settings["base_acceleration_variable"].GetString()))[0]
        self.history.append((self.model_part.ProcessInfo[KM.TIME], acceleration, *self.surface.CalculateForces()))

    def ExecuteFinalize(self):
        if len(self.history) < 2: return
        times, acceleration, strength, force = zip(*self.history)
        direction = 1.0 if force[0] >= 0.0 else -1.0
        # The forces of inertia are opposite to the acceleration
        driving = [-direction * value for value in acceleration]
        self.yield_acceleration = self.settings["yield_acceleration"].GetDouble()
        if self.yield_acceleration <= 0.0: self.yield_acceleration = EstimateYieldAcceleration(driving, strength, [direction * value for value in force])
        self.result = CalculateSlidingDisplacement(times, driving, self.yield_acceleration, self.settings["both_signs"].GetBool())
        KM.Logger.PrintInfo("NewmarkSlidingProcess", "Yield acceleration {:.4g}, sliding displacement {:.4g}, lowest safety factor {:.4g}".format(self.yield_acceleration, self.result.displacement, min(a / abs(b) for a, b in zip(strength, force))))
        name = self.settings["output_file_name"].GetString()
        if name:
            with open(name, "w") as output_file:
                output_file.write("# Yield acceleration {:.6g}, sliding displacement {:.6g}, sign of the record {}\n# Time, mean acceleration of the mass, strength, shear force, safety factor, sliding displacement\n".format(self.yield_acceleration, self.result.displacement, self.result.sign))
                for row, displacement in zip(self.history, self.result.displacements):
                    output_file.write(" ".join("{:.9g}".format(value) for value in (*row, row[2] / abs(row[3]), displacement)) + "\n")
