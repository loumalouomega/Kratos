import math

import numpy as np

import KratosMultiphysics as KM
from KratosMultiphysics.StructuralMechanicsApplication.seismic.liquid_tank import LiquidTank
from KratosMultiphysics.StructuralMechanicsApplication.seismic.response_spectrum_tools import ResponseSpectrum


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("expected input shall be a Parameters object, encapsulating a json string")
    return TankSeismicPressureProcess(model, settings["Parameters"])


class TankSeismicPressureProcess(KM.Process):
    """Static pressures equivalent to an earthquake in a cylindrical tank with a liquid, anchored and with a flat bottom. See seismic/liquid_tank.py and EN 1998-4, annex A.

    "model_part_name": conditions of the wet faces of the wall and of the bottom, all with the normal to the same side (to the liquid or out of it). The process finds the side, and uses POSITIVE_FACE_PRESSURE or NEGATIVE_FACE_PRESSURE.
    The pressure is linear in each face. The one of the waves is not zero in the surface of the liquid, so the faces over it should not have conditions: with them there is an additional force in the first row.

    The accelerations (length / time^2) are numbers or spectra, [[frequency, acceleration], ...] in Hz:
    - "horizontal_ground", "vertical_ground": of the ground, A_h and A_v
    - "impulsive": spectral acceleration in "impulsive_frequency", with the damping of the tank. Zero means a rigid tank.
    - "convective": spectral acceleration of the waves, with a damping of 0.5 %. The frequency comes from the dimensions.
    - "breathing": vertical spectral acceleration in "breathing_frequency". Zero means a rigid tank.
    The frequencies of the tank with the liquid come from other analysis, and the process does not calculate them.

    "wall_shape": relative motion of the wall in the impulsive mode, [[z / H, value], ...]. If it is empty it is the same in all the height, and the impulsive mass is the one of the rigid tank. "wall_mass" is the one of the wall by unit
    of area, which only has an effect in the participation of the shape: the forces of inertia of the wall are not in the pressures.

    The pressure is p = p_hydrostatic + sign(cos theta) sqrt((p_rigid + p_flexible)^2 + sum p_convective^2) + "vertical_factor" (p_vertical + p_breathing). The factor is 0.4 or -0.4: both signs have to be calculated, and both are in the table.

    "hydrostatic_factor" and "seismic_factor": numbers or tables [[time, factor], ...], to apply the pressures in steps.
    "output_file_name": table with the parts of the pressure in each node. GetResultants gives the base shear and the overturning moments.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self._get_defaults(settings))
        self.settings, self.model_part = settings, model[settings["model_part_name"].GetString()]
        tank = settings["tank"]
        tank.ValidateAndAssignDefaults(self.GetDefaultParameters()["tank"])
        accelerations = settings["accelerations"]
        accelerations.ValidateAndAssignDefaults(self._get_defaults(accelerations, "accelerations"))
        self.tank = LiquidTank(tank["radius"].GetDouble(), tank["liquid_height"].GetDouble(), tank["liquid_density"].GetDouble(), tank["gravity"].GetDouble(), number_of_convective_modes=settings["number_of_convective_modes"].GetInt())
        self.centre, self.axis = (np.array(tank[name].GetVector()) for name in ("bottom_centre", "vertical_direction"))
        self.axis = self.axis / np.linalg.norm(self.axis)
        direction = np.array(settings["direction"].GetVector())
        direction = direction - direction.dot(self.axis) * self.axis
        if np.linalg.norm(direction) < 1.0e-6: raise Exception("The direction of the earthquake is vertical.")
        self.direction = direction / np.linalg.norm(direction)
        self.accelerations = {name : accelerations[name] for name in accelerations.keys()}
        self.factors = [self._read_factor(settings[name]) for name in ("hydrostatic_factor", "seismic_factor")]
        self.variable = None

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"                       : "Static pressures equivalent to an earthquake in a cylindrical tank with a liquid.",
            "model_part_name"            : "",
            "tank"                       : {
                "radius"             : 0.0,
                "liquid_height"      : 0.0,
                "liquid_density"     : 1000.0,
                "gravity"            : 9.81,
                "bottom_centre"      : [0.0, 0.0, 0.0],
                "vertical_direction" : [0.0, 0.0, 1.0]
            },
            "direction"                  : [1.0, 0.0, 0.0],
            "accelerations"              : {
                "horizontal_ground"   : 0.0,
                "vertical_ground"     : 0.0,
                "impulsive"           : 0.0,
                "impulsive_frequency" : 0.0,
                "convective"          : 0.0,
                "breathing"           : 0.0,
                "breathing_frequency" : 0.0
            },
            "number_of_convective_modes" : 1,
            "wall_shape"                 : [],
            "wall_mass"                  : 0.0,
            "vertical_factor"            : 0.4,
            "hydrostatic_factor"         : 1.0,
            "seismic_factor"             : 1.0,
            "output_file_name"           : ""
        }""")

    def _get_defaults(self, settings, block=None):
        """The values can be numbers or tables"""
        defaults = self.GetDefaultParameters()
        if block: defaults = defaults[block].Clone()
        for name in ("impulsive", "convective", "breathing") if block else ("hydrostatic_factor", "seismic_factor"):
            if settings.Has(name) and settings[name].IsArray(): defaults.RemoveValue(name); defaults.AddValue(name, KM.Parameters("[]"))
        return defaults

    @staticmethod
    def _read_factor(value):
        if not value.IsArray(): return lambda time, factor=value.GetDouble(): factor
        table = np.array([list(row.GetVector()) for row in value.values()])
        return lambda time: float(np.interp(time, *table.T))

    def GetAcceleration(self, name, frequency=None):
        value = self.accelerations[name]
        if not value.IsArray(): return value.GetDouble()
        if frequency is None: frequency = self.accelerations[name + "_frequency"].GetDouble()
        if frequency <= 0.0: raise Exception('The spectrum of "{0}" needs "{0}_frequency".'.format(name))
        return float(ResponseSpectrum(*np.array([list(row.GetVector()) for row in value.values()]).T)(frequency))

    def CalculatePressures(self, positions):
        """Dictionary with the parts of the pressure in some points (rows), without the factors of time"""
        x = np.asarray(positions, dtype=float) - self.centre
        z = x @ self.axis
        radial = x - z[:, None] * self.axis
        r = np.linalg.norm(radial, axis=1)
        size = max(self.tank.radius, self.tank.height)
        if np.any(r > 1.02 * self.tank.radius) or np.any(z < -1.0e-3 * size) or np.any((r < 0.9 * self.tank.radius) & (z > 1.0e-3 * size) & (z < self.tank.height)): raise Exception("The faces are not in the wall nor in the bottom of the tank.")
        z = np.maximum(z, 0.0)
        cosine = np.divide(radial @ self.direction, r, out=np.zeros(len(r)), where=r > 1.0e-9 * self.tank.radius)
        ground, vertical = self.GetAcceleration("horizontal_ground"), self.GetAcceleration("vertical_ground")
        rigid = ground * cosine * self.tank.CalculateImpulsivePressure(r, z)
        shape, participation = None, 1.0
        impulsive = max(self.GetAcceleration("impulsive") - ground, 0.0)
        if self.settings["wall_shape"].size() > 0:
            table = np.array([list(row.GetVector()) for row in self.settings["wall_shape"].values()])
            shape = lambda height: float(np.interp(height / self.tank.height, *table.T))
            participation = self.tank.CalculateParticipation(shape, self.settings["wall_mass"].GetDouble())
        flexible = impulsive * participation * cosine * self.tank.CalculateImpulsivePressure(r, z, shape)
        convective = [self.GetAcceleration("convective", self.tank.GetConvectiveFrequency(i)) * cosine * self.tank.CalculateConvectivePressure(r, z, i) for i in range(len(self.tank.wave_numbers))]
        wet = z <= self.tank.height
        depth = np.where(wet, self.tank.height - z, 0.0)
        breathing = max(self.GetAcceleration("breathing") - vertical, 0.0) * self.tank.CalculateBreathingPressure(z)
        return {"hydrostatic" : self.tank.density * self.tank.gravity * depth, "rigid_impulsive" : rigid, "flexible_impulsive" : flexible, "convective" : np.sign(cosine) * np.sqrt(np.sum(np.square(convective), axis=0)),
            "vertical" : self.tank.density * vertical * depth, "breathing" : breathing}

    def CombinePressures(self, parts, hydrostatic_factor=1.0, seismic_factor=1.0, vertical_factor=None):
        if vertical_factor is None: vertical_factor = self.settings["vertical_factor"].GetDouble()
        impulsive = parts["rigid_impulsive"] + parts["flexible_impulsive"]
        horizontal = np.sign(impulsive + parts["convective"]) * np.hypot(impulsive, parts["convective"])
        return hydrostatic_factor * parts["hydrostatic"] + seismic_factor * (horizontal + vertical_factor * (parts["vertical"] + parts["breathing"]))

    def GetWaveHeight(self):
        return self.tank.CalculateWaveHeight([self.GetAcceleration("convective", self.tank.GetConvectiveFrequency(i)) for i in range(len(self.tank.wave_numbers))])

    def GetResultants(self):
        """Base shear and overturning moments around the centre of the bottom, without and with the pressure of the bottom, of the liquid. It is the combination of the forces, and not the integral of the combined pressures, which is an upper limit"""
        ground = self.GetAcceleration("horizontal_ground")
        if self.settings["wall_shape"].size() > 0: raise Exception("The resultants are only for a wall with the same motion in all its height.")
        mass, height, total_height = self.tank.GetImpulsiveMass()
        impulsive = mass * max(self.GetAcceleration("impulsive"), ground)
        values = [[impulsive, impulsive * height, impulsive * total_height]]
        for i in range(len(self.tank.wave_numbers)):
            mass, height, total_height = self.tank.GetConvectiveMass(i)
            force = mass * self.GetAcceleration("convective", self.tank.GetConvectiveFrequency(i))
            values.append([force, force * height, force * total_height])
        return tuple(np.sqrt(np.sum(np.square(values), axis=0)))

    def _find_variable(self):
        """The liquid is inside"""
        sides, number_of_dry_faces = set(), 0
        for condition in self.model_part.Conditions:
            geometry = condition.GetGeometry()
            if geometry.LocalSpaceDimension() != 2: raise Exception("The condition {} is not a surface.".format(condition.Id))
            points = [np.array([node.X0, node.Y0, node.Z0]) for node in geometry]
            corners = points[:3 if len(points) in (3, 6) else 4]
            normal = np.cross(corners[1] - corners[0], corners[2] - corners[0]) if len(corners) == 3 else np.cross(corners[2] - corners[0], corners[3] - corners[1])
            inside = self.centre + 0.5 * self.tank.height * self.axis - np.mean(corners, axis=0)
            number_of_dry_faces += max((point - self.centre).dot(self.axis) for point in points) > self.tank.height * (1.0 + 1.0e-6)
            sides.add(bool(normal.dot(inside) > 0.0))
        if not sides: raise Exception("The model part {} does not have conditions.".format(self.model_part.FullName()))
        if len(sides) > 1: raise Exception("Some normals of {} go to the liquid and other ones out of it. Use two processes.".format(self.model_part.FullName()))
        if number_of_dry_faces > 0: KM.Logger.PrintWarning("TankSeismicPressureProcess", "{} faces of {} have points over the surface of the liquid. The pressure goes to zero in them, so the force is larger than the exact one.".format(number_of_dry_faces, self.model_part.FullName()))
        self.variable = KM.POSITIVE_FACE_PRESSURE if sides.pop() else KM.NEGATIVE_FACE_PRESSURE
        if not self.model_part.HasNodalSolutionStepVariable(self.variable): raise Exception("The model part needs the nodal variable {}.".format(self.variable.Name()))

    def ExecuteInitialize(self):
        self._find_variable()
        self.positions = np.array([[node.X0, node.Y0, node.Z0] for node in self.model_part.Nodes])
        self.parts = self.CalculatePressures(self.positions)
        wave = self.GetWaveHeight()
        KM.Logger.PrintInfo("TankSeismicPressureProcess", "Height of the waves {:.4g}. Frequency of the convective mode {:.4g}".format(wave, self.tank.GetConvectiveFrequency()))
        factor = abs(self.settings["vertical_factor"].GetDouble())
        both = [self.CombinePressures(self.parts, vertical_factor=value) for value in (factor, -factor)]
        if min(np.min(values) for values in both) < 0.0:
            KM.Logger.PrintWarning("TankSeismicPressureProcess", "There are points with negative pressure ({:.4g}), where the liquid can separate from the tank.".format(min(np.min(values) for values in both)))
        name = self.settings["output_file_name"].GetString()
        if name:
            with open(name, "w") as output_file:
                output_file.write("# Height of the waves {:.9g}\n# Node x y z {} total_plus total_minus\n".format(wave, " ".join(self.parts)))
                for i, node in enumerate(self.model_part.Nodes):
                    output_file.write("{} ".format(node.Id) + " ".join("{:.9g}".format(value) for value in (*self.positions[i], *(values[i] for values in self.parts.values()), both[0][i], both[1][i])) + "\n")

    def ExecuteInitializeSolutionStep(self):
        time = self.model_part.ProcessInfo[KM.TIME]
        for node, value in zip(self.model_part.Nodes, self.CombinePressures(self.parts, *(factor(time) for factor in self.factors))): node.SetSolutionStepValue(self.variable, float(value))
