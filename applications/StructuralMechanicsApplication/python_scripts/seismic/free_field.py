import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.seismic.accelerogram import Accelerogram, standard_gravity


class ElasticSoil:
    """Isotropic soil or rock. "fluid_modulus" is b^2 Q, for saturated soils with fast loads (see ElasticWaveMedium). Then the density is the one of the mixture"""

    def __init__(self, density, young_modulus, poisson_ratio, fluid_modulus=0.0):
        if not (density > 0.0 and young_modulus > 0.0 and -1.0 < poisson_ratio < 0.5): raise ValueError("The density and the elastic parameters of the soil are not valid.")
        self.density, self.young_modulus, self.poisson_ratio = density, young_modulus, poisson_ratio
        self.mu = 0.5 * young_modulus / (1.0 + poisson_ratio)
        self.lame = young_modulus * poisson_ratio / ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio)) + fluid_modulus
        self.pressure_velocity = math.sqrt((self.lame + 2.0 * self.mu) / density)
        self.shear_velocity = math.sqrt(self.mu / density)

    @classmethod
    def FromVelocities(cls, density, shear_velocity, pressure_velocity):
        ratio = (pressure_velocity / shear_velocity)**2
        poisson = 0.5 * (ratio - 2.0) / (ratio - 1.0)
        return cls(density, 2.0 * density * shear_velocity**2 * (1.0 + poisson), poisson)

    @classmethod
    def FromProperties(cls, properties):
        return cls(properties[KM.DENSITY], properties[KM.YOUNG_MODULUS], properties[KM.POISSON_RATIO],
            properties[SMA.ABSORBING_BOUNDARY_FLUID_MODULUS] if properties.Has(SMA.ABSORBING_BOUNDARY_FLUID_MODULUS) else 0.0)

    @classmethod
    def FromParameters(cls, settings):
        """With the names of the materials, or with "density", "shear_velocity" and "pressure_velocity" """
        value = lambda name: settings[name].GetDouble()
        if settings.Has("shear_velocity"): return cls.FromVelocities(value("density"), value("shear_velocity"), value("pressure_velocity"))
        return cls(value("density"), value("young_modulus"), value("poisson_ratio"), value("fluid_modulus") if settings.Has("fluid_modulus") else 0.0)


def CalculateHalfSpaceWaves(soil, wave_type, angle, axis=1, azimuth=0.0):
    """Polarisations and slownesses of an incident plane wave, with displacement 1, and of the reflected ones in the free surface of a homogeneous half-space

    The incident wave is the first row. "angle" is the one between its direction and the vertical, and "azimuth" the one of its horizontal projection (only in 3D, from the first horizontal axis), in degrees. The type is
    "P", "SV" or "SH". The origin of the phases must be in the free surface.
    An SV wave with more than the critical angle has a reflected P wave that is not plane, and it is an error.
    """
    if not 0.0 <= angle < 90.0: raise ValueError("The angle with the vertical must be between 0 and 90 degrees, and not {}.".format(angle))
    if axis == 1:
        horizontal, vertical, normal = np.eye(3)[0], np.eye(3)[1], np.eye(3)[2]
        if azimuth != 0.0: raise ValueError("The azimuth is only for 3D models, with the third axis as the vertical one.")
    elif axis == 2:
        cosine, sine = math.cos(math.radians(azimuth)), math.sin(math.radians(azimuth))
        horizontal, vertical, normal = np.array([cosine, sine, 0.0]), np.eye(3)[2], np.array([-sine, cosine, 0.0])
    else:
        raise ValueError("The vertical axis must be 1 (Y) or 2 (Z).")
    vp, vs = soil.pressure_velocity, soil.shear_velocity
    p = math.sin(math.radians(angle)) / (vp if wave_type == "P" else vs)
    qs = math.sqrt(1.0 / vs**2 - p**2)
    # In the plane of the horizontal and the vertical axes
    if wave_type == "SH": return np.array([normal, normal]), np.array([p * horizontal + qs * vertical, p * horizontal - qs * vertical])
    if wave_type not in ("P", "SV"): raise ValueError("The type of the wave must be \"P\", \"SV\" or \"SH\", and not \"{}\".".format(wave_type))
    if p * vp > 1.0: raise ValueError("The angle {} is larger than the critical one for the SV waves, {:.2f}.".format(angle, math.degrees(math.asin(vs / vp))))
    qp = math.sqrt(max(0.0, 1.0 / vp**2 - p**2))
    incident = (vp * np.array([p, qp]), np.array([p, qp])) if wave_type == "P" else (vs * np.array([qs, -p]), np.array([p, qs]))
    reflected = [(vp * np.array([p, -qp]), np.array([p, -qp])), (vs * np.array([qs, p]), np.array([p, -qs]))]
    traction = lambda wave: np.array([soil.mu * (wave[0][0] * wave[1][1] + wave[0][1] * wave[1][0]), soil.lame * wave[0].dot(wave[1]) + 2.0 * soil.mu * wave[0][1] * wave[1][1]])
    amplitudes = np.linalg.solve(np.column_stack([traction(wave) for wave in reflected]), -traction(incident))
    waves = [incident] + [(amplitude * wave[0], wave[1]) for amplitude, wave in zip(amplitudes, reflected)]
    to_space = lambda vector: vector[0] * horizontal + vector[1] * vertical
    return np.array([to_space(wave[0]) for wave in waves]), np.array([to_space(wave[1]) for wave in waves])


class ElasticSoilColumn:
    """Column of horizontal layers over an elastic bedrock, with the waves that go up in the vertical direction

    It has linear elements between the levels and the average acceleration method of Newmark, so it is the same solution as the one of a mesh of linear elements with the same levels and time step.
    """

    def __init__(self, levels, soils, bedrock, axis=1, use_lumped_mass=False, rayleigh_alpha=0.0, rayleigh_beta=0.0):
        """The levels are in ascending order, with the soil of each element. The bedrock is the soil below the first level. The Rayleigh coefficients can be lists, with the ones of each element"""
        self.levels, self.soils, self.bedrock, self.axis = np.array(levels, dtype=float), list(soils), bedrock, axis
        if len(self.levels) < 2 or np.any(np.diff(self.levels) <= 0.0) or len(self.soils) != len(self.levels) - 1: raise ValueError("The column needs levels in ascending order, and one soil for each interval.")
        self.use_lumped_mass, self.rayleigh_alpha, self.rayleigh_beta = use_lumped_mass, *(np.broadcast_to(np.array(values, dtype=float), len(self.soils)) for values in (rayleigh_alpha, rayleigh_beta))

    @classmethod
    def FromLayers(cls, layers, top, bedrock, element_size, **kwargs):
        """The layers are pairs (level of the bottom, soil) in ascending order"""
        bottoms = [float(layer[0]) for layer in layers] + [float(top)]
        levels, soils = [bottoms[0]], []
        for (bottom, soil), end in zip(layers, bottoms[1:]):
            number = max(1, int(math.ceil((end - bottom) / element_size - 1.0e-9)))
            levels += list(np.linspace(bottom, end, number + 1)[1:])
            soils += [soil] * number
        return cls(levels, soils, bedrock, **kwargs)

    @classmethod
    def FromBoundary(cls, model_part, bedrock=None, axis=1, **kwargs):
        """With the levels and the materials of the absorbing conditions of a lateral side. By default the bedrock is the soil of the first element"""
        levels = np.array(sorted({round(node.X0 if axis == 0 else (node.Y0 if axis == 1 else node.Z0), 9) for node in model_part.Nodes}))
        soils = [None] * (len(levels) - 1)
        coefficients = np.zeros((2, len(soils))) # The Rayleigh ones of the materials, as the elements do
        cache = {}
        for condition in model_part.Conditions:
            ends = [[node.X0, node.Y0, node.Z0][axis] for node in condition.GetNodes()]
            if max(ends) - min(ends) < 1.0e-9: continue
            properties = condition.Properties
            if properties.Id not in cache: cache[properties.Id] = ElasticSoil.FromProperties(properties)
            first, last = np.searchsorted(levels, [min(ends) - 1.0e-8, max(ends) - 1.0e-8])
            for i in range(first, last):
                soils[i] = cache[properties.Id]
                coefficients[:, i] = [properties[variable] if properties.Has(variable) else 0.0 for variable in (SMA.RAYLEIGH_ALPHA, SMA.RAYLEIGH_BETA)]
        if None in soils or len(soils) == 0: raise Exception("The conditions of {} do not give the material of all the levels.".format(model_part.FullName()))
        for name, values in zip(("rayleigh_alpha", "rayleigh_beta"), coefficients):
            if np.any(values): kwargs[name] = np.where(values > 0.0, values, kwargs.get(name, 0.0))
        return cls(levels, soils, soils[0] if bedrock is None else bedrock, axis=axis, **kwargs)

    def CalculateFrequencies(self, number=3, component=0):
        """Natural frequencies with a rigid base. The component 1 is the vertical one, and 0 the horizontal ones"""
        mass, _, stiffness = self._Matrices(component == 1)
        root = np.linalg.cholesky(mass[1:, 1:])
        matrix = np.linalg.solve(root, np.linalg.solve(root, stiffness[1:, 1:]).T)
        return np.sqrt(np.abs(np.linalg.eigvalsh(0.5 * (matrix + matrix.T))[:number])) / (2.0 * math.pi)

    def Calculate(self, time_step, accelerations, end_time):
        """Motion for the accelerations of the incident wave in the base, a function of the time for each of the three axes (or None). Returns a LayeredColumnMotion, and keeps the last results in self.results"""
        steps = int(math.ceil(end_time / time_step - 1.0e-9)) + 1
        size = len(self.levels)
        results = np.zeros((3, steps + 1, 3 * size))
        times = time_step * np.arange(steps + 1)
        for component, acceleration in enumerate(accelerations):
            if acceleration is None: continue
            is_vertical = component == self.axis
            mass, damping, stiffness = self._Matrices(is_vertical)
            impedance = self.bedrock.density * (self.bedrock.pressure_velocity if is_vertical else self.bedrock.shear_velocity)
            damping[0, 0] += impedance
            # Integral of the piecewise linear acceleration
            fine = 10
            a = np.array([acceleration(t) for t in np.linspace(0.0, times[-1], fine * steps + 1)])
            velocity = np.append(0.0, np.cumsum(0.5 * (a[1:] + a[:-1])) * time_step / fine)[::fine]
            inverse = np.linalg.inv(mass + 0.5 * time_step * damping + 0.25 * time_step**2 * stiffness)
            u, v, w = (results[i, :, component::3] for i in range(3))
            for n in range(steps):
                predicted_u, predicted_v = u[n] + time_step * v[n] + 0.25 * time_step**2 * w[n], v[n] + 0.5 * time_step * w[n]
                force = -damping.dot(predicted_v) - stiffness.dot(predicted_u)
                force[0] += 2.0 * impedance * velocity[n + 1]
                w[n + 1] = inverse.dot(force)
                v[n + 1] = predicted_v + 0.5 * time_step * w[n + 1]
                u[n + 1] = predicted_u + 0.25 * time_step**2 * w[n + 1]
        self.times, self.results = times, results
        return SMA.LayeredColumnMotion(self.axis, KM.Vector(self.levels), time_step, KM.Matrix(results[0]), KM.Matrix(results[1]), KM.Matrix(results[2]))

    def _Matrices(self, is_vertical):
        size = len(self.levels)
        mass, damping, stiffness = np.zeros((size, size)), np.zeros((size, size)), np.zeros((size, size))
        for i, (length, soil, alpha, beta) in enumerate(zip(np.diff(self.levels), self.soils, self.rayleigh_alpha, self.rayleigh_beta)):
            modulus = soil.lame + 2.0 * soil.mu if is_vertical else soil.mu
            element_mass = soil.density * length * (0.5 * np.eye(2) if self.use_lumped_mass else np.array([[2.0, 1.0], [1.0, 2.0]]) / 6.0)
            element_stiffness = modulus / length * np.array([[1.0, -1.0], [-1.0, 1.0]])
            mass[i:i + 2, i:i + 2] += element_mass
            stiffness[i:i + 2, i:i + 2] += element_stiffness
            damping[i:i + 2, i:i + 2] += alpha * element_mass + beta * element_stiffness
        return mass, damping, stiffness


def GetDefaultFreeFieldParameters():
    return KM.Parameters("""{
        "type"               : "plane_wave",
        "vertical_axis"      : 1,
        "accelerograms"      : {},
        "motion"             : "incident",
        "factor"             : 1.0,
        "standard_gravity"   : 9.80665,
        "start_time"         : 0.0,
        "soil"               : {},
        "wave_type"          : "SV",
        "angle"              : 0.0,
        "azimuth"            : 0.0,
        "surface_point"      : [0.0, 0.0, 0.0],
        "side_model_part_name" : "",
        "use_lumped_mass"    : false,
        "rayleigh_alpha"     : 0.0,
        "rayleigh_beta"      : 0.0
    }""")


def ReadAccelerogram(file_name, factor=1.0, gravity=standard_gravity):
    if file_name.lower().endswith(".at2"): return Accelerogram.ReadAT2(file_name, gravity).Scale(factor)
    return Accelerogram.ReadTwoColumns(file_name, factor, gravity)


def CreateFreeFieldMotion(model, settings, time_step, end_time):
    """Motion of the ground without the structure, from the settings. The types are:

    - "plane_wave": a homogeneous half-space ("soil") with a free surface that contains "surface_point", and an incident wave with "wave_type", "angle" and "azimuth". The accelerogram is the one of "W", in the direction of
      its polarisation, and the front starts to cross the surface point at "start_time".
    - "soil_column": the layers of a lateral side of the model ("side_model_part_name", with absorbing conditions), and waves that go up in the vertical direction with the accelerograms of "X", "Y" and "Z". They start at the
      base at "start_time". "soil" is the one under the model, by default the one of the lowest element.

    The accelerograms are the ones of the incident wave, or, with "motion" : "outcrop", the ones in the surface of the bedrock without soil over it, which are two times the incident ones.
    """
    settings.ValidateAndAssignDefaults(GetDefaultFreeFieldParameters())
    factor = settings["factor"].GetDouble()
    motion_type = settings["motion"].GetString()
    if motion_type not in ("incident", "outcrop"): raise Exception("\"motion\" must be \"incident\" or \"outcrop\", and not \"{}\".".format(motion_type))
    if motion_type == "outcrop": factor *= 0.5
    records = {name : ReadAccelerogram(value.GetString(), factor, settings["standard_gravity"].GetDouble()) for name, value in settings["accelerograms"].items()}
    axis, start_time = settings["vertical_axis"].GetInt(), settings["start_time"].GetDouble()
    soil = ElasticSoil.FromParameters(settings["soil"]) if len(settings["soil"].keys()) > 0 else None
    kind = settings["type"].GetString()
    if kind == "plane_wave":
        if list(records) != ["W"]: raise Exception("A plane wave needs one accelerogram, with the name \"W\".")
        if soil is None: raise Exception("A plane wave needs the \"soil\" of the half-space.")
        polarizations, slownesses = CalculateHalfSpaceWaves(soil, settings["wave_type"].GetString(), settings["angle"].GetDouble(), axis, settings["azimuth"].GetDouble())
        record = records["W"]
        return SMA.PlaneWavesMotion(KM.Matrix(polarizations), KM.Matrix(slownesses), KM.Array3(settings["surface_point"].GetVector()), record.time_step, KM.Vector(record.acceleration), start_time)
    if kind == "soil_column":
        if not set(records) <= {"X", "Y", "Z"} or not records: raise Exception("A soil column needs the accelerograms of \"X\", \"Y\" or \"Z\".")
        column = ElasticSoilColumn.FromBoundary(model[settings["side_model_part_name"].GetString()], soil, axis, use_lumped_mass=settings["use_lumped_mass"].GetBool(),
            rayleigh_alpha=settings["rayleigh_alpha"].GetDouble(), rayleigh_beta=settings["rayleigh_beta"].GetDouble())
        functions = [None] * 3
        for name, record in records.items():
            functions["XYZ".index(name)] = lambda t, record=record: float(np.interp(t - start_time, record.times, record.acceleration, left=0.0, right=0.0))
        return column.Calculate(time_step, functions, end_time)
    raise Exception("The type of the motion must be \"plane_wave\" or \"soil_column\", and not \"{}\".".format(kind))
