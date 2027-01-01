import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return RotatingBodyLoadProcess(model, settings["Parameters"])


class RotatingBodyLoadProcess(KM.Process):
    """Inertia forces of a body in a frame that rotates around an axis.

    "angular_velocity" is a number or a function of the time, in radians per unit of time. With "use_angular_acceleration" its derivative gives also the tangential force.

    - "large_displacement" : false. The process writes VOLUME_ACCELERATION in the nodes, from their initial position. It works with any element, and the force does not depend on the displacements.
      "constant_acceleration" (the gravity, for example) is added, because nothing else can write this variable. In axisymmetric problems the axis is Y.
    - "large_displacement" : true. Each solid element has a RotatingBodyLoadCondition, with the forces in the current position and their matrix, so there is quadratic convergence, and the stiffness
      is reduced. VOLUME_ACCELERATION is not used, and can have other loads. Not for axisymmetric elements, beams or shells.
    """

    def __init__(self, model, settings):
        super().__init__()
        # A number is also allowed
        if settings.Has("angular_velocity") and settings["angular_velocity"].IsNumber():
            value = repr(settings["angular_velocity"].GetDouble())
            settings.RemoveValue("angular_velocity")
            settings.AddString("angular_velocity", value)
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.model_part = model[settings["model_part_name"].GetString()]
        self.function = KM.GenericFunctionUtility(settings["angular_velocity"].GetString())
        self.use_angular_acceleration = settings["use_angular_acceleration"].GetBool()
        self.large_displacement = settings["large_displacement"].GetBool()
        self.conditions_name = settings["conditions_model_part_name"].GetString()
        self.center = KM.Array3(settings["center"].GetVector())
        self.constant_acceleration = KM.Array3(settings["constant_acceleration"].GetVector())
        axis = settings["axis"].GetVector()
        norm = axis.norm_2()
        if norm == 0.0:
            raise Exception("The axis of the rotation is zero.")
        self.axis = [component / norm for component in axis]
        if self.large_displacement and KM.Vector(self.constant_acceleration).norm_2() > 0.0:
            raise Exception("\"constant_acceleration\" is only for \"large_displacement\" : false. With true, write VOLUME_ACCELERATION in another process.")
        self.conditions = None

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"                       : "Applies the inertia forces of a rotation.",
            "model_part_name"            : "",
            "angular_velocity"           : "0.0",
            "axis"                       : [0.0, 0.0, 1.0],
            "center"                     : [0.0, 0.0, 0.0],
            "use_angular_acceleration"   : false,
            "constant_acceleration"      : [0.0, 0.0, 0.0],
            "large_displacement"         : false,
            "conditions_model_part_name" : "rotating_body_load"
        }""")

    def GetAngularVelocity(self, time):
        return self.function.CallFunction(0.0, 0.0, 0.0, time, 0.0, 0.0, 0.0)

    def ExecuteInitialize(self):
        # The solver needs the conditions before its initialization
        if self.large_displacement and self.conditions is None:
            self.conditions = SMA.RotatingBodyLoadUtility.CreateConditions(self.model_part, self.conditions_name)
        self._SetLoad()

    def ExecuteInitializeSolutionStep(self):
        self._SetLoad()

    def _SetLoad(self):
        time = self.model_part.ProcessInfo[KM.TIME]
        value, derivative = self.GetAngularVelocity(time), 0.0
        if self.use_angular_acceleration:
            increment = 1.0e-4 * max(self.model_part.ProcessInfo[KM.DELTA_TIME], 1.0e-12)
            derivative = (self.GetAngularVelocity(time + increment) - self.GetAngularVelocity(time - increment)) / (2.0 * increment)
        velocity = KM.Array3([value * component for component in self.axis])
        acceleration = KM.Array3([derivative * component for component in self.axis])
        if self.large_displacement:
            SMA.RotatingBodyLoadUtility.SetRotation(self.conditions, velocity, acceleration, self.center)
        else:
            SMA.RotatingBodyLoadUtility.SetVolumeAcceleration(self.model_part, velocity, acceleration, self.center, self.constant_acceleration)
