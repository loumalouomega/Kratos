# Importing the Kratos Library
import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication

# Other imports
import numpy as np

def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return JointUpliftProcess(model, settings["Parameters"])

class JointUpliftProcess(KM.Process):
    """Pressure of the water in the joint between a dam and its foundation, without solving the flow

    It writes WATER_PRESSURE (positive in compression) in the nodes of the joint, for the laws FrictionalJoint2DLaw and FrictionalJoint3DLaw with JOINT_UPLIFT_COEFFICIENT. The
    level of the water is linear in "direction", from the upstream side to the downstream side. With "drain_position" (distance from the upstream side) it is linear in two parts, and
    the level at the drain is the downstream one plus "drain_factor" times the difference.

    With "full_pressure_in_crack" the open part without bond that starts upstream has the upstream level. The crack is the one at the start of the step, so the steps have to be small, or
    the last one must be repeated with the same loads until the crack does not change ("crack_length" has the value).

    The levels can be numbers or functions of t, and they are measured against the gravity from the origin of coordinates.
    """

    def __init__(self, model, settings):
        super().__init__()
        default_settings = KM.Parameters("""{
            "help"                   : "Pressure of the water in the joint between a dam and its foundation",
            "model_part_name"        : "please_specify_model_part_name",
            "direction"              : [1.0, 0.0, 0.0],
            "gravity_direction"      : [0.0, -1.0, 0.0],
            "upstream_level"         : 0.0,
            "downstream_level"       : 0.0,
            "specific_weight"        : 9810.0,
            "drain_position"         : -1.0,
            "drain_factor"           : 0.33333333333333333,
            "full_pressure_in_crack" : false
        }""")
        levels = {}
        for name in ("upstream_level", "downstream_level"):
            text = settings[name].GetString() if settings.Has(name) and settings[name].IsString() else str(settings[name].GetDouble() if settings.Has(name) else 0.0)
            levels[name] = KM.GenericFunctionUtility(text)
            if settings.Has(name): settings.RemoveValue(name)
        settings.ValidateAndAssignDefaults(default_settings)
        self.levels = levels
        self.model_part = model[settings["model_part_name"].GetString()]
        self.direction = np.array(settings["direction"].GetVector())
        self.direction /= np.linalg.norm(self.direction)
        self.up = -np.array(settings["gravity_direction"].GetVector())
        self.up /= np.linalg.norm(self.up)
        self.specific_weight = settings["specific_weight"].GetDouble()
        self.drain_position = settings["drain_position"].GetDouble()
        self.drain_factor = settings["drain_factor"].GetDouble()
        self.full_pressure = settings["full_pressure_in_crack"].GetBool()
        self.crack_length = 0.0

    def ExecuteInitializeSolutionStep(self):
        nodes = list(self.model_part.Nodes)
        points = np.array([[node.X0, node.Y0, node.Z0] for node in nodes])
        positions = points @ self.direction
        origin, heights = positions.min(), points @ self.up
        positions -= origin
        length = positions.max()
        if self.full_pressure: self.crack_length = self._CalculateCrackLength(origin, length)

        time = self.model_part.ProcessInfo[KM.TIME]
        upstream, downstream = (max(self.levels[name].CallFunction(0.0, 0.0, 0.0, time, 0.0, 0.0, 0.0), heights[index]) for name, index in (("upstream_level", positions.argmin()), ("downstream_level", positions.argmax())))
        abscissas, values = [self.crack_length, length], [upstream, downstream]
        if self.crack_length < self.drain_position < length:
            abscissas.insert(1, self.drain_position)
            values.insert(1, downstream + self.drain_factor * (upstream - downstream))
        if self.crack_length >= length: abscissas, values = [0.0], [upstream]
        pressures = self.specific_weight * np.maximum(np.interp(positions, abscissas, values) - heights, 0.0)
        for node, pressure in zip(nodes, pressures): node.SetSolutionStepValue(KM.WATER_PRESSURE, pressure)

    def _CalculateCrackLength(self, origin, length):
        """Distance to the first point that touches or has bond, where the crack ends between the last open point and this one"""
        process_info = self.model_part.ProcessInfo
        points = []
        for element in self.model_part.Elements:
            coordinates = element.CalculateOnIntegrationPoints(KM.INTEGRATION_COORDINATES, process_info)
            strains = element.CalculateOnIntegrationPoints(KM.STRAIN, process_info)
            contacts, damages = (element.CalculateOnIntegrationPoints(KM.KratosGlobals.GetVariable(name), process_info) for name in ("JOINT_CONTACT_OPENING", "DAMAGE"))
            for coordinate, strain, contact, damage in zip(coordinates, strains, contacts, damages):
                points.append((np.dot(np.array(coordinate), self.direction) - origin, strain[strain.Size() - 1] - contact if damage >= 1.0 - 1.0e-9 else -np.inf))
        points.sort()
        previous = (0.0, None)
        for position, opening in points:
            if opening <= 0.0:
                if previous[1] is None: return 0.0
                fraction = previous[1] / (previous[1] - opening) if np.isfinite(opening) else 0.0
                return previous[0] + fraction * (position - previous[0])
            previous = (position, opening)
        return length
