import numpy as np

import KratosMultiphysics as KM
from KratosMultiphysics.StructuralMechanicsApplication.seismic.accelerogram import Accelerogram, standard_gravity


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return SeismicBaseMotionProcess(model, settings["Parameters"])


class SeismicBaseMotionProcess(KM.Process):
    """Motion of the ground given by accelerograms.

    "formulation" is one of these:

    - "relative": the displacements are the ones relative to the ground, and the supports are fixed. The process writes VOLUME_ACCELERATION = "gravity_acceleration" - a in all the nodes of the
      model part, which must be the one with all the elements. If there are point masses, they must take the volume acceleration too.
    - "absolute": the process gives the displacement, the velocity and the acceleration of the nodes of the model part, which are the supports. Each group of supports can have its own process, with its
      own motion. The accelerogram must have a corrected baseline, because its displacement is the one of the structure.

    The accelerograms are the files of the directions "X", "Y" and "Z", with the format "AT2" (values in g) or two columns with the time and the acceleration, which "factor" multiplies. Before "initial_time"
    and after the end of the record there is not acceleration.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.settings = settings
        self.model_part = model[settings["model_part_name"].GetString()]
        self.formulation = settings["formulation"].GetString()
        if self.formulation not in ("relative", "absolute"): raise Exception('"formulation" is "relative" or "absolute", not "{}".'.format(self.formulation))
        self.initial_time = settings["initial_time"].GetDouble()
        self.gravity_acceleration = settings["gravity_acceleration"].GetVector()
        factor, gravity = settings["factor"].GetDouble(), settings["standard_gravity"].GetDouble()
        self.records = {}
        for name, file_name in settings["accelerograms"].items():
            if name not in ("X", "Y", "Z"): raise Exception('The directions are "X", "Y" and "Z", not "{}".'.format(name))
            file_name = file_name.GetString()
            if file_name.lower().endswith(".at2"): record = Accelerogram.ReadAT2(file_name, gravity).Scale(factor)
            else: record = Accelerogram.ReadTwoColumns(file_name, factor, gravity)
            self.SetAccelerogram(name, record)

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"                 : "Applies the motion of the ground.",
            "model_part_name"      : "",
            "formulation"          : "relative",
            "accelerograms"        : {},
            "factor"               : 1.0,
            "standard_gravity"     : 9.80665,
            "gravity_acceleration" : [0.0, 0.0, 0.0],
            "initial_time"         : 0.0
        }""")

    def SetAccelerogram(self, direction, record):
        """For the records created in Python"""
        self.records["XYZ".index(direction)] = (record, record.velocity, record.displacement)

    def GetMotion(self, time):
        """Acceleration, velocity and displacement of the ground"""
        motion = np.zeros((3, 3))
        for direction, (record, velocity, displacement) in self.records.items():
            t, h, a = time - self.initial_time, record.time_step, record.acceleration
            if t <= 0.0: continue
            if t >= record.duration:
                # Without acceleration the velocity does not change
                motion[:, direction] = (a[-1] if t == record.duration else 0.0, velocity[-1], displacement[-1] + velocity[-1] * (t - record.duration))
                continue
            i = int(t / h)
            s = t - i * h
            slope = (a[i + 1] - a[i]) / h
            motion[:, direction] = (a[i] + slope * s, velocity[i] + a[i] * s + 0.5 * slope * s**2, displacement[i] + velocity[i] * s + 0.5 * a[i] * s**2 + slope * s**3 / 6.0)
        return motion

    def ExecuteBeforeSolutionLoop(self):
        self.ExecuteInitializeSolutionStep()

    def ExecuteInitializeSolutionStep(self):
        acceleration, velocity, displacement = self.GetMotion(self.model_part.ProcessInfo[KM.TIME])
        utilities = KM.VariableUtils()
        if self.formulation == "relative":
            utilities.SetVariable(KM.VOLUME_ACCELERATION, KM.Array3([float(g - a) for g, a in zip(self.gravity_acceleration, acceleration)]), self.model_part.Nodes)
            return
        for direction in self.records:
            component = "XYZ"[direction]
            for name, value in (("DISPLACEMENT_", displacement), ("VELOCITY_", velocity), ("ACCELERATION_", acceleration)):
                variable = KM.KratosGlobals.GetVariable(name + component)
                if name == "DISPLACEMENT_": utilities.ApplyFixity(variable, True, self.model_part.Nodes)
                utilities.SetVariable(variable, float(value[direction]), self.model_part.Nodes)
