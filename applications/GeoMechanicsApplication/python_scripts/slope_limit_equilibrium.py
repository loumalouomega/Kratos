"""Safety of slopes with the method of slices.

    slope = LayeredSlope(parameters)  or  MeshSlope(model_part, parameters)
    analysis = SlopeLimitEquilibrium(slope, parameters)
    result = analysis.SearchCircles()
    result = analysis.SearchGeneralSurfaces(result)

Forces of each slice: weight, pore pressure at its base, a horizontal seismic force k W at the centre of gravity, and the forces of the other slices. Methods for the forces between the slices:
    - "ordinary" and "bishop", for circles. They use the moments about the centre, and bishop also the vertical forces without the shear between slices.
    - "spencer" and "morgenstern_price", for any surface. X = lambda f(x) E, with f = 1 or half a sine. They fulfil the forces and the moments.

References:
    A.W. Bishop, The use of the slip circle in the stability analysis of slopes, Geotechnique 5 (1955) 7-17
    N.R. Morgenstern, V.E. Price, The analysis of the stability of general slip surfaces, Geotechnique 15 (1965) 79-93
    E. Spencer, A method of analysis of the stability of embankments assuming parallel inter-slice forces, Geotechnique 17 (1967) 11-26
    D.Y. Zhu et al., A concise algorithm for computing the factor of safety using the Morgenstern-Price method, Canadian Geotechnical Journal 42 (2005) 272-278 (iteration of the factor and lambda)
"""
from dataclasses import dataclass, field

import numpy as np

import KratosMultiphysics as Kratos
import KratosMultiphysics.GeoMechanicsApplication

MATERIAL_DEFAULTS = {"unit_weight": 0.0, "saturated_unit_weight": None, "cohesion": 0.0, "friction_angle": 0.0, "pore_pressure_ratio": 0.0, "phi_b": 0.0, "retention": None}


def _Variable(name):
    return Kratos.KratosGlobals.GetVariable(name)


class _Slope:
    """Common part of the sources of data. The suction (negative pore pressure) only gives strength with "phi_b" (degrees) or "retention" ([air entry pressure, n] of van Genuchten: c + pc S_e tan(phi))"""

    def GetStrength(self, materials, pressure):
        """Cohesion, tangent of the friction angle and positive pore pressure. The materials are indices, with -1 for the points without soil"""
        table = self.strength_table[materials]
        cohesion, tangent, phi_b, entry, exponent = np.moveaxis(table, -1, 0)
        suction = np.maximum(-pressure, 0.0)
        with np.errstate(divide="ignore", invalid="ignore"):
            saturation = np.where(entry > 0.0, (1.0 + (suction / np.where(entry > 0.0, entry, 1.0))**exponent)**(1.0 / np.where(entry > 0.0, exponent, 1.0) - 1.0), 0.0)
        return cohesion + suction * (phi_b + saturation * tangent), tangent, np.maximum(pressure, 0.0)

    def _SetMaterials(self, materials):
        rows = []
        for material in materials:
            for name in material:
                if name not in MATERIAL_DEFAULTS and name not in ("top", "properties_id"):
                    raise ValueError("SlopeLimitEquilibrium: unknown material parameter \"{}\"".format(name))
            values = {**MATERIAL_DEFAULTS, **material}
            if values["cohesion"] < 0.0 or not 0.0 <= values["friction_angle"] < 90.0:
                raise ValueError("SlopeLimitEquilibrium: wrong strength of the material {}".format(material))
            entry, exponent = values["retention"] or (0.0, 2.0)
            rows.append([values["cohesion"], np.tan(np.radians(values["friction_angle"])), np.tan(np.radians(values["phi_b"])), entry, exponent])
        rows.append([0.0, 0.0, 0.0, 0.0, 2.0])
        self.strength_table = np.array(rows)
        self.strength_scale = max(row[0] for row in rows)

    def _MakeLayerSurface(self, x, bottom):
        """Surface at the bottom of a layer, where it is below the ground"""
        depth = self.GetGround(x) - bottom
        inside = np.flatnonzero(np.isfinite(depth) & (depth > 1.0e-6 * (self.limits[1] - self.limits[0])))
        if len(inside) < 2:
            return None
        first, last = max(inside[0] - 1, 0), min(inside[-1] + 1, len(x) - 1)
        y = np.where(np.isfinite(bottom), bottom, self.GetGround(x))
        points = np.column_stack([x, y])[first:last + 1]
        points[[0, -1], 1] = self.GetGround(points[[0, -1], 0])
        return points

    @staticmethod
    def _Integrate(bottom, top, unit_weight, base):
        """Weight over each base, and height of its centre of gravity. The segments are in the last axis"""
        low = np.maximum(bottom, base[..., None])
        height = np.maximum(top - low, 0.0)
        weights = unit_weight * height
        weight = weights.sum(axis=-1)
        moment = (weights * (low + 0.5 * height)).sum(axis=-1)
        return weight, np.where(weight > 0.0, moment / np.where(weight > 0.0, weight, 1.0), base)


class LayeredSlope(_Slope):
    """Outline and layers, from top to bottom

        {
            "layers"            : [{"top" : [[x, y], ...], "unit_weight" : 16.0, "cohesion" : 5.0, "friction_angle" : 20.0}, ...],
            "bottom"            : y of the base, where the surfaces cannot go through,
            "water_table"       : [[x, y], ...],
            "water_unit_weight" : 9.81
        }

    The top of the first layer is the ground. Where the top of a layer is over the one of the previous layer, the last one is the limit. The material parameters are in MATERIAL_DEFAULTS. Below the water table the
    pore pressure is hydrostatic. Each layer can also have "pore_pressure_ratio" (pore pressure divided by the vertical stress), which is added.
    """

    def __init__(self, settings):
        if isinstance(settings, Kratos.Parameters):
            import json
            settings = json.loads(settings.WriteJsonString())
        unknown = set(settings) - {"layers", "bottom", "water_table", "water_unit_weight"}
        if unknown:
            raise ValueError("LayeredSlope: unknown settings {}".format(sorted(unknown)))
        layers = settings["layers"]
        self.tops = [np.array(layer["top"], dtype=float) for layer in layers]
        for top in self.tops:
            if np.any(np.diff(top[:, 0]) < 0.0):
                raise ValueError("LayeredSlope: the points of each line must be in the order of x")
        self._SetMaterials(layers)
        self.unit_weights = np.array([layer["unit_weight"] for layer in layers])
        self.saturated_weights = np.array([layer.get("saturated_unit_weight") or layer["unit_weight"] for layer in layers])
        self.pressure_ratios = np.array([layer.get("pore_pressure_ratio", 0.0) for layer in layers])
        self.bottom = float(settings.get("bottom", -np.inf))
        self.water_table = np.array(settings["water_table"], dtype=float) if settings.get("water_table") else None
        self.water_unit_weight = settings.get("water_unit_weight", 9.81)
        if self.water_table is not None:
            x = np.unique(np.concatenate([self.water_table[:, 0], self.tops[0][:, 0]]))
            if np.any(self._Water(x) > self.GetGround(x) + 1.0e-9 * np.ptp(self.tops[0])):
                raise ValueError("LayeredSlope: the water table is over the ground, and the load of the free water is not considered")
        self.limits = self.tops[0][0, 0], self.tops[0][-1, 0]

    def GetGround(self, x):
        return np.interp(x, *self.tops[0].T)

    def GetBreaks(self):
        return self.tops[0]

    def GetLayerSurfaces(self):
        x = np.linspace(*self.limits, 401)
        # Just over the bottom of the layer
        small = 1.0e-6 * (self.limits[1] - self.limits[0])
        surfaces = [self._MakeLayerSurface(x, np.minimum(np.interp(x, *top.T) + small, self.GetGround(x))) for top in self.tops[1:]]
        return [surface for surface in surfaces if surface is not None]

    def _Water(self, x):
        return np.interp(x, *self.water_table.T)

    def Evaluate(self, x, base):
        """Weight and height of its centre, and cohesion, tangent of the friction angle and pore pressure at the base"""
        ground = self.GetGround(x)
        tops = np.stack([ground] + [np.interp(x, *top.T) for top in self.tops[1:]], axis=-1)
        tops = np.minimum.accumulate(tops, axis=-1)
        bottoms = np.concatenate([tops[..., 1:], np.full(tops[..., :1].shape, -np.inf)], axis=-1)
        material = np.sum(tops >= base[..., None], axis=-1) - 1
        pressure = np.zeros_like(x)
        if self.water_table is None:
            weight, centre = self._Integrate(bottoms, tops, self.unit_weights, base)
        else:
            water = self._Water(x)
            dry = self._Integrate(np.maximum(bottoms, water[..., None]), tops, self.unit_weights, base)
            wet = self._Integrate(bottoms, np.minimum(tops, water[..., None]), self.saturated_weights, base)
            weight = dry[0] + wet[0]
            centre = (dry[0] * dry[1] + wet[0] * wet[1]) / np.where(weight > 0.0, weight, 1.0)
            pressure = self.water_unit_weight * (water - base)
        ratio = self.pressure_ratios[np.maximum(material, 0)]
        pressure = np.where(ratio > 0.0, np.maximum(pressure, 0.0) + ratio * weight, pressure)
        is_valid = (base <= ground + 1.0e-9 * (1.0 + np.abs(ground))) & (base >= self.bottom - 1.0e-9 * (1.0 + np.abs(self.bottom) if np.isfinite(self.bottom) else 1.0))
        return (weight, centre, *self.GetStrength(np.where(is_valid, material, -1), pressure), is_valid)


class MeshSlope(_Slope):
    """Data of a 2D model part. The gravity goes in the direction -Y

        {
            "gravity"              : 9.81,
            "number_of_columns"    : 500,
            "pore_pressure"        : true,
            "materials"            : [{"properties_id" : 1, "unit_weight" : ..., "cohesion" : ..., "friction_angle" : ...}]
        }

    Each vertical column is cut by the elements, so the thin layers are not lost. The pore pressure is -WATER_PRESSURE of the nodes (historical), because the sign of the application is negative for compression.
    The materials that are not in the list take the weight from DENSITY_SOLID, POROSITY and DENSITY_WATER (saturated soil), or from DENSITY, and the strength from GEO_COHESION and GEO_FRICTION_ANGLE, COHESION and FRICTION_ANGLE, or the UMAT parameters.
    The free water over the ground is not considered.
    """

    def __init__(self, model_part, settings=None):
        if isinstance(settings, Kratos.Parameters):
            import json
            settings = json.loads(settings.WriteJsonString())
        settings = {"gravity": 9.81, "number_of_columns": 500, "pore_pressure": True, "materials": [], **(settings or {})}
        unknown = set(settings) - {"gravity", "number_of_columns", "pore_pressure", "materials"}
        if unknown:
            raise ValueError("MeshSlope: unknown settings {}".format(sorted(unknown)))
        given = {material["properties_id"]: material for material in settings["materials"]}
        materials, indices = [], {}
        triangles, triangle_materials = [], []
        coordinates = {node.Id: (node.X0, node.Y0) for node in model_part.Nodes}
        has_pressure = settings["pore_pressure"] and model_part.HasNodalSolutionStepVariable(Kratos.WATER_PRESSURE)
        pressures = {node.Id: -node.GetSolutionStepValue(Kratos.WATER_PRESSURE) if has_pressure else 0.0 for node in model_part.Nodes}
        for element in model_part.Elements:
            if element.IsDefined(Kratos.ACTIVE) and element.IsNot(Kratos.ACTIVE):
                continue
            geometry = element.GetGeometry()
            if geometry.LocalSpaceDimension() != 2 or geometry.Area() <= 0.0:
                continue
            nodes = [node.Id for node in geometry]
            # Corners
            number = {3: 3, 6: 3, 10: 3, 15: 3, 4: 4, 8: 4, 9: 4}.get(len(nodes))
            if number is None:
                raise ValueError("MeshSlope: the element {} has {} nodes".format(element.Id, len(nodes)))
            properties = element.Properties
            if properties.Id not in indices:
                indices[properties.Id] = len(materials)
                materials.append(given.get(properties.Id) or self._ReadMaterial(properties, settings["gravity"]))
            for connectivity in ([nodes[:3]] if number == 3 else [nodes[:3], [nodes[0], nodes[2], nodes[3]]]):
                triangles.append(connectivity)
                triangle_materials.append(indices[properties.Id])
        if not triangles:
            raise ValueError("MeshSlope: there are no elements of two dimensions in {}".format(model_part.FullName()))
        self._SetMaterials(materials)
        points = np.array([[coordinates[i] for i in triangle] for triangle in triangles])
        values = np.array([[pressures[i] for i in triangle] for triangle in triangles])
        triangle_materials = np.array(triangle_materials)
        unit_weights = np.array([material["unit_weight"] for material in materials])
        ratios = np.array([material.get("pore_pressure_ratio", 0.0) for material in materials])
        self.pressure_ratios = ratios
        self.limits = points[..., 0].min(), points[..., 0].max()
        length = self.limits[1] - self.limits[0]
        self.columns = self.limits[0] + length * (np.arange(settings["number_of_columns"]) + 0.5) / settings["number_of_columns"]

        segments = []
        for x in self.columns:
            crossed = (points[..., 0].min(axis=1) <= x) & (points[..., 0].max(axis=1) > x)
            p, v = points[crossed], values[crossed]
            low, high = np.full(len(p), np.inf), np.full(len(p), -np.inf)
            low_value, high_value = np.zeros(len(p)), np.zeros(len(p))
            for i, j in ((0, 1), (1, 2), (2, 0)):
                xi, xj = p[:, i, 0], p[:, j, 0]
                cut = (np.minimum(xi, xj) <= x) & (np.maximum(xi, xj) >= x) & (xi != xj)
                t = np.where(cut, (x - xi) / np.where(xi != xj, xj - xi, 1.0), 0.0)
                y, value = p[:, i, 1] + t * (p[:, j, 1] - p[:, i, 1]), v[:, i] + t * (v[:, j] - v[:, i])
                is_low, is_high = cut & (y < low), cut & (y > high)
                low, low_value = np.where(is_low, y, low), np.where(is_low, value, low_value)
                high, high_value = np.where(is_high, y, high), np.where(is_high, value, high_value)
            order = np.argsort(-high)
            segments.append([array[order] for array in (low, high, low_value, high_value, triangle_materials[crossed])])
        size = max(len(segment[0]) for segment in segments)
        self.low, self.high, self.low_value, self.high_value, self.material = (
            np.array([np.concatenate([segment[k], np.full(size - len(segment[k]), fill)]) for segment in segments]) for k, fill in enumerate((0.0, 0.0, 0.0, 0.0, -1)))
        empty = self.material < 0
        self.material = self.material.astype(int)
        self.low[empty] = self.high[empty] = -np.inf
        self.unit_weight = np.where(empty, 0.0, unit_weights[self.material])
        self.ground = self.high[:, 0]
        self.bottoms = np.where(empty, np.inf, self.low).min(axis=1)
        self.bottom = self.bottoms.min()
        # The heights of the ground at the ends are the ones of the nodes
        ends = [max(y for x, y in points.reshape(-1, 2) if abs(x - limit) <= 1.0e-9 * length) for limit in self.limits]
        self.ground_line = np.column_stack([np.concatenate([[self.limits[0]], self.columns, [self.limits[1]]]), np.concatenate([[ends[0]], self.ground, [ends[1]]])])

    @staticmethod
    def _ReadMaterial(properties, gravity):
        material = {}
        if properties.Has(_Variable("DENSITY_SOLID")):
            porosity = properties[Kratos.POROSITY]
            water = properties[Kratos.DENSITY_WATER] if properties.Has(Kratos.DENSITY_WATER) else 0.0
            material["unit_weight"] = gravity * ((1.0 - porosity) * properties[_Variable("DENSITY_SOLID")] + porosity * water)
        elif properties.Has(Kratos.DENSITY):
            material["unit_weight"] = gravity * properties[Kratos.DENSITY]
        else:
            raise ValueError("MeshSlope: the properties {} do not have a density".format(properties.Id))
        if properties.Has(_Variable("GEO_COHESION")) and properties.Has(_Variable("GEO_FRICTION_ANGLE")):
            material["cohesion"], material["friction_angle"] = properties[_Variable("GEO_COHESION")], properties[_Variable("GEO_FRICTION_ANGLE")]
        elif all(Kratos.KratosGlobals.HasVariable(name) and properties.Has(_Variable(name)) for name in ("COHESION", "FRICTION_ANGLE")):
            # Laws of the ConstitutiveLawsApplication
            material["cohesion"], material["friction_angle"] = properties[_Variable("COHESION")], properties[_Variable("FRICTION_ANGLE")]
        elif properties.Has(_Variable("UMAT_PARAMETERS")) and properties.Has(_Variable("INDEX_OF_UMAT_C_PARAMETER")) and properties.Has(_Variable("INDEX_OF_UMAT_PHI_PARAMETER")):
            parameters = properties[_Variable("UMAT_PARAMETERS")]
            material["cohesion"] = parameters[properties[_Variable("INDEX_OF_UMAT_C_PARAMETER")] - 1]
            material["friction_angle"] = parameters[properties[_Variable("INDEX_OF_UMAT_PHI_PARAMETER")] - 1]
        else:
            raise ValueError("MeshSlope: the properties {} do not have GEO_COHESION and GEO_FRICTION_ANGLE. They can be given in \"materials\"".format(properties.Id))
        return material

    def GetGround(self, x):
        return np.interp(x, *self.ground_line.T)

    def GetBreaks(self):
        return self.ground_line

    def GetLayerSurfaces(self):
        surfaces = []
        small = 1.0e-6 * (self.limits[1] - self.limits[0])
        for material in range(len(self.strength_table) - 1):
            bottom = np.where(self.material == material, self.low, np.inf).min(axis=1)
            # The layer at the base of the model does not have a surface below it
            if np.any(np.isfinite(bottom) & (bottom > self.bottoms + 1.0e-3 * (self.ground - self.bottoms))):
                surfaces.append(self._MakeLayerSurface(self.columns, bottom + small))
        return [surface for surface in surfaces if surface is not None]

    def _FindSegment(self, column, base):
        """Material and pressure in a height of some columns. The pressure is extrapolated out of the segments"""
        low, high = self.low[column], self.high[column]
        # The ends of the surface can be a little over the ground of the column, and the gaps between segments are rounding errors
        distance = np.maximum(np.maximum(low - base[..., None], base[..., None] - high), 0.0)
        segment = np.argmin(np.where(np.isfinite(low), distance, np.inf), axis=-1)
        take = lambda array: np.take_along_axis(array[column], segment[..., None], axis=-1)[..., 0]
        bottom, top = take(self.low), take(self.high)
        t = np.clip((base - bottom) / np.where(top > bottom, top - bottom, 1.0), -1.0, 2.0)
        return take(self.material), take(self.low_value) * (1.0 - t) + take(self.high_value) * t

    def Evaluate(self, x, base):
        position = np.clip((x - self.columns[0]) / (self.columns[1] - self.columns[0]), 0.0, len(self.columns) - 1.0)
        left = np.minimum(position.astype(int), len(self.columns) - 2)
        part = position - left
        ground = self.GetGround(x)
        # The depth is kept in the columns of both sides
        weight = centre = 0.0
        for column, factor in ((left, 1.0 - part), (left + 1, part)):
            values = self._Integrate(self.low[column], self.high[column], self.unit_weight[column], base + self.ground[column] - ground)
            weight = weight + factor * values[0]
            centre = centre + factor * (values[1] - self.ground[column] + ground)
        # Strength of the nearest column, and pressure between the ones of both sides
        left_material, left_pressure = self._FindSegment(left, base)
        right_material, right_pressure = self._FindSegment(left + 1, base)
        nearest = np.where(part < 0.5, left, left + 1)
        material = np.where(part < 0.5, left_material, right_material)
        pressure = (1.0 - part) * left_pressure + part * right_pressure
        pressure = pressure + self.pressure_ratios[material] * weight
        tolerance = 1.0e-9 * (1.0 + np.abs(ground))
        is_valid = (base <= ground + tolerance) & (base >= self.bottoms[nearest] - tolerance)
        return (weight, centre, *self.GetStrength(material, pressure), is_valid)


@dataclass
class SlopeResult:
    """Lowest value of a search, or value of a surface"""
    method: str
    value: float                 # Safety factor, or critical seismic coefficient
    points: np.ndarray           # Surface, from the entry to the exit
    centre: tuple = None         # Of the circle
    radius: float = None
    inter_slice_factor: float = 0.0
    slices: dict = field(default_factory=dict)
    scan: np.ndarray = None      # Entry, exit, angle and value of each circle
    is_admissible: bool = True   # False if the forces between the slices or the inclination of a base are not reasonable. The searches discard these surfaces


class SlopeLimitEquilibrium:
    """Searches the surface with the lowest safety factor, or the lowest critical seismic coefficient (the one with a safety factor of one)

        {
            "method"                : "bishop", "ordinary", "spencer" or "morgenstern_price",
            "objective"             : "safety_factor" or "critical_acceleration",
            "seismic_coefficient"   : 0.0,
            "direction"             : 0, 1 or -1. Sign of x in the movement. With 0, to the lowest end of the ground
            "number_of_slices"      : 40,
            "entry_range"           : [x, x], where the surface can start, by default all the ground
            "exit_range"            : [x, x],
            "number_of_entries"     : 24,
            "number_of_exits"       : 24,
            "number_of_angles"      : 16,
            "number_of_refinements" : 8,
            "minimum_depth"         : 0.0, depth of the surfaces that are considered. In soils without cohesion the lowest value is the one of the face of the slope
            "minimum_m_alpha"       : 0.2,
            "maximum_exit_angle"    : 60.0
        }
    """

    def __init__(self, slope, settings=None):
        if isinstance(settings, Kratos.Parameters):
            import json
            settings = json.loads(settings.WriteJsonString())
        defaults = {"method": "bishop", "objective": "safety_factor", "seismic_coefficient": 0.0, "direction": 0, "number_of_slices": 40, "entry_range": None, "exit_range": None, "number_of_entries": 24,
                    "number_of_exits": 24, "number_of_angles": 16, "number_of_refinements": 8, "minimum_depth": 0.0, "minimum_m_alpha": 0.2, "maximum_exit_angle": 60.0}
        unknown = set(settings or {}) - set(defaults)
        if unknown:
            raise ValueError("SlopeLimitEquilibrium: unknown settings {}".format(sorted(unknown)))
        self.settings = {**defaults, **(settings or {})}
        if self.settings["method"] not in ("ordinary", "bishop", "spencer", "morgenstern_price"):
            raise ValueError("SlopeLimitEquilibrium: unknown method \"{}\"".format(self.settings["method"]))
        if self.settings["objective"] not in ("safety_factor", "critical_acceleration"):
            raise ValueError("SlopeLimitEquilibrium: unknown objective \"{}\"".format(self.settings["objective"]))
        self.slope = slope
        self.direction = self.settings["direction"]
        if self.direction == 0:
            left, right = slope.GetGround(np.array(slope.limits))
            if left == right:
                raise ValueError("SlopeLimitEquilibrium: both ends of the ground have the same height, so \"direction\" is needed")
            self.direction = 1 if left > right else -1

    # Values of given surfaces. The arrays have one row for each surface

    def _GetSlices(self, x, y):
        """Data of the slices. The distances along s go in the direction of the movement"""
        middle, base = 0.5 * (x[:, 1:] + x[:, :-1]), 0.5 * (y[:, 1:] + y[:, :-1])
        width = np.abs(np.diff(x, axis=1))
        angle = np.arctan2(-np.diff(y, axis=1), width)
        weight, centre, cohesion, tangent, pressure, is_valid = self.slope.Evaluate(middle, base)
        return {"x": middle, "y": base, "width": width, "angle": angle, "weight": weight * width, "height": centre - base, "cohesion": cohesion, "tangent": tangent, "pressure": pressure,
                "is_valid": is_valid.all(axis=1)}

    def _CalculateCircles(self, slices, centre_y, radius, factor=None):
        """Ordinary and Bishop methods"""
        angle, width, weight, tangent = (slices[name] for name in ("angle", "width", "weight", "tangent"))
        sine, cosine = np.sin(angle), np.cos(angle)
        k = self.settings["seismic_coefficient"]
        driving = (weight * sine).sum(axis=1)
        seismic = (weight * (centre_y[:, None] - slices["y"] - slices["height"]) / radius[:, None]).sum(axis=1)
        is_critical = self.settings["objective"] == "critical_acceleration"
        length, uplift = width / cosine, slices["pressure"] * width / cosine
        is_valid = slices["is_valid"].copy()
        # The ones that are not valid have any denominator
        with np.errstate(divide="ignore", invalid="ignore"):
            return self._CalculateValidCircles(slices, is_valid, sine, cosine, k, driving, seismic, is_critical, length, uplift)

    def _CalculateValidCircles(self, slices, is_valid, sine, cosine, k, driving, seismic, is_critical, length, uplift):
        angle, width, weight, tangent = (slices[name] for name in ("angle", "width", "weight", "tangent"))
        if self.settings["method"] == "ordinary":
            normal = weight * cosine - uplift
            resisting = (slices["cohesion"] * length + normal * tangent).sum(axis=1)
            if is_critical:
                value = (resisting - driving) / (seismic + (weight * sine * tangent).sum(axis=1))
            else:
                value = (resisting - k * (weight * sine * tangent).sum(axis=1)) / (driving + k * seismic)
                is_valid &= driving + k * seismic > 0.0
            return value, is_valid, {"normal_force": normal - (value[:, None] if is_critical else k) * weight * sine}
        strength = slices["cohesion"] * width + (weight - slices["pressure"] * width) * tangent
        denominator = driving + k * seismic
        factor = np.ones(len(driving)) if is_critical else 1.0 + tangent.mean(axis=1)
        m_alpha = None
        with np.errstate(divide="ignore", invalid="ignore"):
            for _ in range(1 if is_critical else 100):
                m_alpha = cosine + sine * tangent / factor[:, None]
                resisting = (strength / np.maximum(m_alpha, 0.5 * self.settings["minimum_m_alpha"])).sum(axis=1)
                if is_critical:
                    break
                previous, factor = factor, np.where(denominator > 0.0, resisting / denominator, np.inf)
                factor = np.where(np.isfinite(factor), np.clip(factor, 1.0e-3, 1.0e6), 1.0e6)
                if np.all(np.abs(factor - previous) <= 1.0e-10 * factor):
                    break
            is_valid &= (m_alpha >= self.settings["minimum_m_alpha"]).all(axis=1)
            value = (resisting - driving) / seismic if is_critical else factor
        if not is_critical:
            is_valid &= denominator > 0.0
        normal = (weight - slices["pressure"] * width - slices["cohesion"] * width * np.tan(angle) / factor[:, None]) / m_alpha
        return value, is_valid, {"normal_force": normal}

    def _March(self, slices, function, factor, inter_slice, seismic):
        """Horizontal forces E in the limits of the slices, and normal effective forces"""
        angle, width, weight, tangent = (slices[name] for name in ("angle", "width", "weight", "tangent"))
        sine, cosine = np.sin(angle), np.cos(angle)
        uplift, cohesion = slices["pressure"] * width / cosine, slices["cohesion"] * width / cosine
        m_alpha = cosine + sine * tangent / factor[:, None]
        slope = (sine - cosine * tangent / factor[:, None]) / m_alpha
        vertical = weight - uplift * cosine - cohesion * sine / factor[:, None]
        horizontal = seismic[:, None] * weight + uplift * sine - cohesion * cosine / factor[:, None]
        force = np.zeros((len(factor), width.shape[1] + 1))
        for i in range(width.shape[1]):
            left = force[:, i]
            # N' m = V + lambda (f E)_left - lambda (f E)_right, and E_right = E_left + H + slope m N'
            force[:, i + 1] = (left + horizontal[:, i] + slope[:, i] * (vertical[:, i] + inter_slice * function[:, i] * left)) / (1.0 + slope[:, i] * inter_slice * function[:, i + 1])
        shear = inter_slice[:, None] * function * force
        return force, (vertical + shear[:, :-1] - shear[:, 1:]) / m_alpha, m_alpha

    def _CalculateGeneral(self, slices, x):
        """Spencer and Morgenstern-Price methods: Newton for the factor (or the seismic coefficient) and lambda, with the force and the moment at the end of the surface"""
        position = np.abs(x - x[:, :1]) / np.abs(x[:, -1:] - x[:, :1])
        function = np.ones_like(x) if self.settings["method"] == "spencer" else np.sin(np.pi * position)
        number = len(x)
        is_critical = self.settings["objective"] == "critical_acceleration"
        fixed = np.full(number, 1.0 if is_critical else self.settings["seismic_coefficient"])
        weight, width = slices["weight"], slices["width"]
        total, size = weight.sum(axis=1), weight.sum(axis=1) * width.sum(axis=1)

        def unbalance(rows, value, ratio):
            part = {name: slices[name][rows] for name in ("angle", "width", "weight", "tangent", "pressure", "cohesion")}
            factor, seismic = (fixed[rows], value) if is_critical else (value, fixed[rows])
            force, normal, m_alpha = self._March(part, function[rows], factor, ratio, seismic)
            product = (np.tan(part["angle"]) - ratio[:, None] * function[rows][:, 1:]) * force[:, 1:] + (np.tan(part["angle"]) - ratio[:, None] * function[rows][:, :-1]) * force[:, :-1]
            moment = (0.5 * part["width"] * product + seismic[:, None] * part["weight"] * slices["height"][rows]).sum(axis=1)
            return force[:, -1] / total[rows], moment / size[rows], force, normal, m_alpha

        with np.errstate(all="ignore"):
            cosine, sine = np.cos(slices["angle"]), np.sin(slices["angle"])
            length = width / cosine
            resisting = (slices["cohesion"] * length + np.maximum(weight * cosine - slices["pressure"] * length, 0.0) * slices["tangent"]).sum(axis=1)
            driving = (weight * sine).sum(axis=1)
            horizontal = (weight * cosine).sum(axis=1)
            value = (resisting - driving) / horizontal if is_critical else np.clip(1.1 * resisting / (driving + fixed * horizontal), 0.05, 50.0)
            inter_slice = np.full(number, 0.2)
            is_converged = np.zeros(number, dtype=bool)
            active = np.flatnonzero(slices["is_valid"] & np.isfinite(value))
            step = 1.0e-6
            for _ in range(40):
                if len(active) == 0:
                    break
                v, r = value[active], inter_slice[active]
                force, moment = unbalance(active, v, r)[:2]
                by_value, by_ratio = unbalance(active, v + step, r)[:2], unbalance(active, v, r + step)[:2]
                a, b, c, d = by_value[0] - force, by_ratio[0] - force, by_value[1] - moment, by_ratio[1] - moment
                determinant = a * d - b * c
                change_v, change_r = -step * (d * force - b * moment) / determinant, -step * (a * moment - c * force) / determinant
                limit = 0.5 if is_critical else 0.4 * v
                reduction = np.minimum(1.0, 1.0 / np.maximum(np.maximum(np.abs(change_v) / limit, np.abs(change_r) / 0.4), 1.0e-30))
                is_finite = np.isfinite(change_v) & np.isfinite(change_r)
                value[active], inter_slice[active] = v + reduction * change_v, r + reduction * change_r
                small = is_finite & (np.abs(change_v) <= 1.0e-8 * np.maximum(1.0, np.abs(v))) & (np.abs(change_r) <= 1.0e-7)
                is_converged[active[small]] = True
                active = active[is_finite & ~small & (np.abs(inter_slice[active]) < 5.0)]
            _, _, force, normal, m_alpha = unbalance(np.arange(number), value, inter_slice)
            # The equations have other roots without physical sense, with tractions and shear forces in the wrong direction. The cohesion gives some traction near the entry
            is_valid = slices["is_valid"] & is_converged & (m_alpha >= self.settings["minimum_m_alpha"]).all(axis=1) & np.isfinite(value)
            is_valid &= (-force.min(axis=1) < 0.2 * force.max(axis=1)) & (inter_slice > -0.1) & (inter_slice < 2.0)
            is_valid &= -np.minimum(normal, 0.0).sum(axis=1) < 0.1 * np.maximum(normal, 0.0).sum(axis=1)
        is_valid &= np.abs(value) < 5.0 if is_critical else value > 1.0e-3
        return value, is_valid, {"normal_force": normal, "inter_slice_factor": inter_slice, "inter_slice_force": force, "is_solved": is_converged}

    def _CalculateSurfaces(self, x, y, centre_y=None, radius=None, discard=True):
        slices = self._GetSlices(x, y)
        if self.settings["method"] in ("ordinary", "bishop"):
            if radius is None:
                raise ValueError("SlopeLimitEquilibrium: the method \"{}\" is only for circles".format(self.settings["method"]))
            result = self._CalculateCircles(slices, centre_y, radius)
        else:
            result = self._CalculateGeneral(slices, x)
        is_used = result[1] if discard else slices["is_valid"] & result[2].get("is_solved", True)
        value = np.where(is_used & np.isfinite(result[0]), result[0], np.inf)
        return value, slices, {**result[2], "is_admissible": result[1]}

    def _MakeCircles(self, entry, exit, angle):
        """Arcs between two points of the ground. The angle is half of the one of the arc"""
        first, second = self.slope.GetGround(entry), self.slope.GetGround(exit)
        length = np.hypot(exit - entry, second - first)
        chord = np.arctan2(first - second, self.direction * (exit - entry))
        with np.errstate(divide="ignore", invalid="ignore"):
            radius = 0.5 * length / np.sin(angle)
        # Tangent angles at the entry and the exit
        start = chord + angle
        centre_s, centre_y = radius * np.sin(start), first + radius * np.cos(start)
        s = np.linspace(0.0, 1.0, self.settings["number_of_slices"] + 1)[None, :] * np.abs(exit - entry)[:, None]
        y = centre_y[:, None] - np.sqrt(np.maximum(radius[:, None]**2 - (s - centre_s[:, None])**2, 0.0))
        y[:, 0], y[:, -1] = first, second
        # A circle can only be a surface if it does not go back
        is_valid = (self.direction * (exit - entry) > 0.0) & (chord >= 0.0) & (start < np.radians(89.0)) & (chord - angle > -np.radians(self.settings["maximum_exit_angle"])) & (angle > 0.0)
        return entry[:, None] + self.direction * s, y, entry + self.direction * centre_s, centre_y, radius, is_valid

    def _EvaluateCircles(self, entry, exit, angle):
        value = np.full(len(entry), np.inf)
        x, y, _, centre_y, radius, is_valid = self._MakeCircles(entry, exit, angle)
        if self.settings["minimum_depth"] > 0.0:
            is_valid &= (self.slope.GetGround(x) - y).max(axis=1) >= self.settings["minimum_depth"]
        if is_valid.any():
            value[is_valid] = self._CalculateSurfaces(x[is_valid], y[is_valid], centre_y[is_valid], radius[is_valid])[0]
        return value

    def _MakeResult(self, x, y, centre=None, radius=None, scan=None):
        value, slices, details = self._CalculateSurfaces(x[None, :], y[None, :], None if centre is None else np.array([centre[1]]), None if radius is None else np.array([radius]), False)
        return SlopeResult(self.settings["method"], float(value[0]), np.column_stack([x, y]), centre, radius, float(np.atleast_1d(details.get("inter_slice_factor", 0.0))[0]),
                           {name: array[0] for name, array in {**slices, **details}.items() if np.ndim(array) == 2}, scan, bool(details["is_admissible"][0]))

    def CalculateCircle(self, centre, radius):
        """Result of a circle with its centre (x, y). The limits are its intersections with the ground"""
        x = np.linspace(max(centre[0] - radius, self.slope.limits[0]), min(centre[0] + radius, self.slope.limits[1]), 4001)
        depth = self.slope.GetGround(x) - (centre[1] - np.sqrt(np.maximum(radius**2 - (x - centre[0])**2, 0.0)))
        inside = np.flatnonzero(depth > 0.0)
        if len(inside) == 0 or inside[0] == 0 or inside[-1] == len(x) - 1 or len(inside) != inside[-1] - inside[0] + 1:
            raise ValueError("SlopeLimitEquilibrium: the circle does not cut the ground in two points")
        cuts = []
        for i in (inside[0] - 1, inside[-1]):
            cuts.append(x[i] - depth[i] * (x[i + 1] - x[i]) / (depth[i + 1] - depth[i]))
        entry, exit = cuts if self.direction == 1 else cuts[::-1]
        points = np.linspace(entry, exit, self.settings["number_of_slices"] + 1)
        return self._MakeResult(points, centre[1] - np.sqrt(np.maximum(radius**2 - (points - centre[0])**2, 0.0)), tuple(centre), radius)

    def CalculateSurface(self, points):
        """Result of a polyline, with a method for general surfaces"""
        points = np.array(points, dtype=float)
        if self.direction * (points[-1, 0] - points[0, 0]) < 0.0:
            points = points[::-1]
        x, y = self._Subdivide(points[None, :, 0], points[None, :, 1])
        return self._MakeResult(x[0], y[0])

    def _Subdivide(self, x, y):
        """Slices between the points of polylines, with the same width in each segment"""
        number = max(1, int(np.ceil(self.settings["number_of_slices"] / (x.shape[1] - 1))))
        t = np.arange(number) / number
        divide = lambda a: np.concatenate([(a[:, :-1, None] * (1.0 - t) + a[:, 1:, None] * t).reshape(len(a), -1), a[:, -1:]], axis=1)
        return divide(x), divide(y)

    # Searches

    def SearchCircles(self):
        """Scan of the entries, the exits and the angles of the arcs, and then smaller scans around the best ones"""
        low, high = self.slope.limits
        ranges = [list(self.settings["entry_range"] or (low, high)), list(self.settings["exit_range"] or (low, high)), [0.0, 1.0]]
        numbers = [self.settings["number_of_entries"], self.settings["number_of_exits"], self.settings["number_of_angles"]]
        margin = 1.0e-9 * (high - low)

        def evaluate(grid):
            entry, exit, part = (array.ravel() for array in np.meshgrid(*grid, indexing="ij"))
            entry, exit = np.clip(entry, low + margin, high - margin), np.clip(exit, low + margin, high - margin)
            with np.errstate(divide="ignore", invalid="ignore"):
                chord = np.arctan2(self.slope.GetGround(entry) - self.slope.GetGround(exit), self.direction * (exit - entry))
            # The part goes from a plane to the largest angle
            largest = np.minimum(np.radians(89.0) - chord, chord + np.radians(self.settings["maximum_exit_angle"]))
            angle = np.clip(part, 1.0e-3, 0.999) * largest
            return np.column_stack([entry, exit, angle, self._EvaluateCircles(entry, exit, angle), part])

        grid = [np.linspace(*limits, number) for limits, number in zip(ranges, numbers)]
        steps = [grid[i][1] - grid[i][0] for i in range(3)]
        scan = evaluate(grid)
        if not np.isfinite(scan[:, 3]).any():
            raise RuntimeError("SlopeLimitEquilibrium: no circle is valid")
        order = np.argsort(scan[:, 3])
        # Some starts that are not neighbours
        starts = []
        for row in scan[order]:
            if len(starts) == 4 or not np.isfinite(row[3]):
                break
            if all(np.abs(row[0] - other[0]) > 2.5 * steps[0] or np.abs(row[1] - other[1]) > 2.5 * steps[1] for other in starts):
                starts.append(row)
        best = None
        for start in starts:
            current, sizes = start, list(steps)
            for _ in range(self.settings["number_of_refinements"]):
                local = [np.linspace(current[j] - size, current[j] + size, 7) for j, size in zip((0, 1, 4), sizes)]
                for j, limits in enumerate(ranges[:2]):
                    local[j] = np.clip(local[j], *limits)
                values = evaluate(local)
                candidate = values[np.argmin(values[:, 3])]
                if candidate[3] < current[3]:
                    current = candidate
                sizes = [0.5 * size for size in sizes]
            if best is None or current[3] < best[3]:
                best = current
        x, y, centre_x, centre_y, radius, _ = self._MakeCircles(*(best[[i]] for i in range(3)))
        return self._MakeResult(x[0], y[0], (float(centre_x[0]), float(centre_y[0])), float(radius[0]), scan[:, :4])

    @staticmethod
    def _Simplify(points, number):
        """Polyline with the given number of points: the ones that change less the area are removed, and the longest segments are divided"""
        points = [np.array(point, dtype=float) for point in points]
        while len(points) > number:
            areas = [abs(np.linalg.det(np.array([points[k] - points[k - 1], points[k + 1] - points[k]]))) for k in range(1, len(points) - 1)]
            del points[1 + int(np.argmin(areas))]
        while len(points) < number:
            k = int(np.argmax([abs(points[k + 1][0] - points[k][0]) for k in range(len(points) - 1)]))
            points.insert(k + 1, 0.5 * (points[k] + points[k + 1]))
        return np.array(points)

    def SearchGeneralSurfaces(self, start=None, number_of_points=8, maximum_iterations=400, population=15, seed=1):
        """Concave polylines with the lowest value, by differential evolution (SciPy). The method must be for general surfaces

        The first population has variations of the start (a result or a list of points, by default the best circle), variations of surfaces along the bottom of each layer, and random surfaces. A thin weak layer that is not
        in the first population can be missed.
        """
        from scipy.optimize import differential_evolution
        if self.settings["method"] not in ("spencer", "morgenstern_price"):
            raise ValueError("SlopeLimitEquilibrium: the general surfaces need the methods \"spencer\" or \"morgenstern_price\"")
        if start is None:
            start = self.SearchCircles()
        starts = [np.array(start.points if isinstance(start, SlopeResult) else start, dtype=float)] + self.slope.GetLayerSurfaces()
        starts = [self._Simplify(points if self.direction * (points[-1, 0] - points[0, 0]) > 0.0 else points[::-1], number_of_points) for points in starts]
        low, high = self.slope.limits
        height = np.ptp(self.slope.GetGround(np.linspace(low, high, 200)))
        entry_range, exit_range = self.settings["entry_range"] or (low, high), self.settings["exit_range"] or (low, high)
        number = number_of_points - 2

        # Variables: entry, exit, positions and depths of the inner points
        vectors = []
        for points in starts:
            vectors.append(np.concatenate([points[[0, -1], 0], (points[1:-1, 0] - points[0, 0]) / (points[-1, 0] - points[0, 0]), np.maximum(self.slope.GetGround(points[1:-1, 0]) - points[1:-1, 1], 0.0)]))
        deepest = max(1.5 * max(vector[2 + number:].max() for vector in vectors), height)
        bounds = np.array([tuple(entry_range), tuple(exit_range)] + [(0.0, 1.0)] * number + [(0.0, deepest)] * number)

        def make(variables):
            variables = np.atleast_2d(variables)
            part = np.concatenate([np.zeros((len(variables), 1)), np.sort(variables[:, 2:2 + number], axis=1), np.ones((len(variables), 1))], axis=1)
            x = variables[:, :1] + part * (variables[:, 1:2] - variables[:, :1])
            y = self.slope.GetGround(x)
            y[:, 1:-1] = np.maximum(y[:, 1:-1] - variables[:, 2 + number:], self.slope.bottom)
            # Lower convex envelope, so that the soil can move along the surface
            s = self.direction * x
            for _ in range(number_of_points):
                line = y[:, :-2] + (y[:, 2:] - y[:, :-2]) * (s[:, 1:-1] - s[:, :-2]) / np.where(s[:, 2:] > s[:, :-2], s[:, 2:] - s[:, :-2], 1.0)
                y[:, 1:-1] = np.minimum(y[:, 1:-1], line)
            return x, y

        def objective(variables):
            x, y = make(variables.T)
            value = np.full(len(x), 1.0e3)
            s = self.direction * np.diff(x, axis=1)
            is_valid = (s > 1.0e-6 * (high - low)).all(axis=1) & (np.diff(y, axis=1)[:, -1] < np.tan(np.radians(self.settings["maximum_exit_angle"])) * s[:, -1])
            if self.settings["minimum_depth"] > 0.0:
                is_valid &= (self.slope.GetGround(x) - y).max(axis=1) >= self.settings["minimum_depth"]
            if is_valid.any():
                value[is_valid] = np.minimum(self._CalculateSurfaces(*self._Subdivide(x[is_valid], y[is_valid]))[0], 1.0e3)
            return value

        # Half of the population is random
        generator = np.random.default_rng(seed)
        size = population * len(bounds)
        span = bounds[:, 1] - bounds[:, 0]
        members = bounds[:, 0] + generator.random((size, len(bounds))) * span
        for k in range(size // 2):
            amplitude = 0.0 if k < len(vectors) else 10.0**generator.uniform(-3.0, -1.0)
            members[k] = vectors[k % len(vectors)] + amplitude * span * generator.standard_normal(len(bounds))
        members = np.clip(members, *bounds.T)
        solution = differential_evolution(objective, bounds, init=members, maxiter=maximum_iterations, tol=1.0e-5, seed=seed, vectorized=True, updating="deferred", polish=False)
        if solution.fun >= 1.0e3:
            raise RuntimeError("SlopeLimitEquilibrium: no surface is valid")
        x, y = self._Subdivide(*make(solution.x))
        return self._MakeResult(x[0], y[0])

    def Plot(self, result, file_name):
        """Slope with the surface, and lowest value of the scan for each entry and exit"""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        figure, axes = plt.subplots(2 if result.scan is not None else 1, 1, layout="constrained", squeeze=False)
        axis = axes[0, 0]
        axis.plot(*self.slope.GetBreaks().T, "k")
        axis.plot(*result.points.T, "r")
        axis.set_aspect("equal")
        axis.set_title("{}: {:.3f}".format(result.method, result.value))
        if result.scan is not None:
            entries, exits = np.unique(result.scan[:, 0]), np.unique(result.scan[:, 1])
            lowest = np.full((len(entries), len(exits)), np.inf)
            np.minimum.at(lowest, (np.searchsorted(entries, result.scan[:, 0]), np.searchsorted(exits, result.scan[:, 1])), result.scan[:, 3])
            lowest[~np.isfinite(lowest)] = np.nan
            image = axes[1, 0].pcolormesh(exits, entries, np.minimum(lowest, 3.0 * np.nanmin(lowest) if np.nanmin(lowest) > 0.0 else np.nanmax(lowest)), shading="nearest")
            axes[1, 0].set_xlabel("exit")
            axes[1, 0].set_ylabel("entry")
            figure.colorbar(image)
        figure.savefig(file_name)
        plt.close(figure)
