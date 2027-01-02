import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.rotor_dynamics import RotorModel, _next_id


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return RotorProcess(model, settings["Parameters"])


class RotorProcess(KM.Process):
    """Shaft that turns in the fixed frame, with any dynamic solver: gyroscopic moments, discs, bearings and unbalances

    "angular_velocity" is a number or a function of the time, in radians per unit of time. The forces of an unbalance with the angle a of the shaft are m e (W^2 r - W' s), where r and s are the radial and the tangential directions.
    The units of "angle" are degrees. The angle of the shaft is integrated with the steps of the analysis.
    """

    def __init__(self, model, settings):
        super().__init__()
        if settings.Has("angular_velocity") and settings["angular_velocity"].IsNumber():
            value = repr(settings["angular_velocity"].GetDouble())
            settings.RemoveValue("angular_velocity")
            settings.AddString("angular_velocity", value)
        settings.ValidateAndAssignDefaults(KM.Parameters("""{
            "help"                  : "Gyroscopic moments, discs, bearings and unbalances of a shaft.",
            "model_part_name"       : "",
            "shaft_model_part_name" : "",
            "axis"                  : [1.0, 0.0, 0.0],
            "angular_velocity"      : "0.0",
            "initial_angle"         : 0.0,
            "discs"                 : [],
            "bearings"              : [],
            "unbalances"            : []
        }"""))
        self.model_part = model[settings["model_part_name"].GetString()]
        self.function = KM.GenericFunctionUtility(settings["angular_velocity"].GetString())
        self.rotor = RotorModel(self.model_part, settings["axis"].GetVector())
        self.rotor.AddShaft(model[settings["shaft_model_part_name"].GetString()] if settings["shaft_model_part_name"].GetString() != "" else None)
        for disc in settings["discs"].values():
            disc.ValidateAndAssignDefaults(KM.Parameters("""{"node_id" : 0, "mass" : 0.0, "diametral_inertia" : 0.0, "polar_inertia" : 0.0}"""))
            self.rotor.AddDisc(disc["node_id"].GetInt(), disc["mass"].GetDouble(), disc["diametral_inertia"].GetDouble(), disc["polar_inertia"].GetDouble())
        for bearing in settings["bearings"].values():
            bearing.ValidateAndAssignDefaults(KM.Parameters("""{"node_id" : 0, "table" : []}"""))
            self.rotor.AddBearing(bearing["node_id"].GetInt(), table=[list(row.GetVector()) for row in bearing["table"].values()])
        self.unbalances, root = [], self.model_part.GetRootModelPart()
        for unbalance in settings["unbalances"].values():
            unbalance.ValidateAndAssignDefaults(KM.Parameters("""{"node_id" : 0, "unbalance" : 0.0, "angle" : 0.0}"""))
            condition = self.model_part.CreateNewCondition("PointLoadCondition3D1N", _next_id(root.Conditions), [unbalance["node_id"].GetInt()], self.model_part.GetProperties()[0] if self.model_part.HasProperties(0) else self.model_part.CreateNewProperties(0))
            self.unbalances.append((condition, unbalance["unbalance"].GetDouble(), math.radians(unbalance["angle"].GetDouble())))
        self.angle = math.radians(settings["initial_angle"].GetDouble())
        self.previous_time = None
        self.angular_velocity = 0.0

    def GetAngularVelocity(self, time):
        return self.function.CallFunction(0.0, 0.0, 0.0, time, 0.0, 0.0, 0.0)

    def ExecuteInitialize(self):
        self.previous_time = self.model_part.ProcessInfo[KM.TIME]
        self.rotor.SetSpeed(self.GetAngularVelocity(self.previous_time))

    def ExecuteInitializeSolutionStep(self):
        time = self.model_part.ProcessInfo[KM.TIME]
        if self.previous_time is None: self.previous_time = time
        # Simpson. The rejected steps do not change the angle of the last accepted one
        interval = time - self.previous_time
        self.new_angle = self.angle + interval / 6.0 * (self.GetAngularVelocity(self.previous_time) + 4.0 * self.GetAngularVelocity(time - 0.5 * interval) + self.GetAngularVelocity(time))
        increment = 1.0e-4 * interval if interval > 0.0 else 1.0e-6
        velocity, acceleration = self.GetAngularVelocity(time), (self.GetAngularVelocity(time + increment) - self.GetAngularVelocity(time - increment)) / (2.0 * increment)
        self.rotor.SetSpeed(velocity, acceleration)
        for condition, unbalance, angle in self.unbalances:
            cosine, sine = math.cos(self.new_angle + angle), math.sin(self.new_angle + angle)
            radial, tangential = cosine * self.rotor.first + sine * self.rotor.second, cosine * self.rotor.second - sine * self.rotor.first
            condition.SetValue(SMA.POINT_LOAD, KM.Array3(unbalance * (velocity**2 * radial - acceleration * tangential)))

    def ExecuteFinalizeSolutionStep(self):
        self.angle, self.previous_time = self.new_angle, self.model_part.ProcessInfo[KM.TIME]
