"""Displacement of a slope in an earthquake, with the method of the sliding block.

N.M. Newmark, Effects of earthquakes on dams and embankments, Geotechnique 15, 1965.
The strength is constant. If the soil loses strength (liquefaction or softening) the displacement is too small, and a nonlinear analysis is needed.
"""

import math
from dataclasses import dataclass

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.GeoMechanicsApplication.slope_limit_equilibrium import MeshSlope


@dataclass
class SlidingResult:
    displacement: float
    maximum_velocity: float
    times: np.ndarray
    displacements: np.ndarray    # In each time
    velocities: np.ndarray
    sign: int = 1                # Of the record, if both are calculated


def CalculateSlidingDisplacement(times, acceleration, yield_acceleration, both_signs=False):
    """Block that only slides in one direction: dv/dt = a - a_y while it slides, with v >= 0. The integration is exact for an acceleration that is linear between the times.

    acceleration: of the ground, positive against the sliding direction (the forces of inertia push the block down)
    yield_acceleration: a number, or a value for each time, in the same units
    both_signs: calculates the record with both signs, and gives the one with the largest displacement
    """
    times, acceleration = np.asarray(times, dtype=float), np.asarray(acceleration, dtype=float)
    limits = np.broadcast_to(np.asarray(yield_acceleration, dtype=float), times.shape)
    if len(times) != len(acceleration) or len(times) < 2 or np.any(np.diff(times) <= 0.0): raise ValueError("The times must be increasing, with an acceleration for each one.")
    if np.any(limits <= 0.0): raise ValueError("The yield acceleration must be positive: the slope is not stable without the earthquake.")
    if both_signs:
        positive, negative = (CalculateSlidingDisplacement(times, sign * acceleration, limits) for sign in (1, -1))
        negative.sign = -1
        return positive if positive.displacement >= negative.displacement else negative
    excess = acceleration - limits
    velocities, displacements = np.zeros(len(times)), np.zeros(len(times))
    maximum = 0.0
    for i in range(1, len(times)):
        v, d = velocities[i - 1], displacements[i - 1]
        if v == 0.0 and excess[i - 1] <= 0.0 and excess[i] <= 0.0:
            displacements[i] = d
            continue
        step = times[i] - times[i - 1]
        slope = (excess[i] - excess[i - 1]) / step
        start, rate = 0.0, excess[i - 1]
        if v == 0.0 and rate <= 0.0: # It starts to slide in the step
            start, rate = -rate / slope, 0.0
        duration = step - start
        end = _find_stop(v, rate, slope, duration)
        used = duration if end is None else end
        peak = -rate / slope if slope < 0.0 else used
        peak = min(max(peak, 0.0), used)
        maximum = max(maximum, v + rate * peak + 0.5 * slope * peak**2)
        d += v * used + 0.5 * rate * used**2 + slope * used**3 / 6.0
        if end is None: v = max(v + rate * used + 0.5 * slope * used**2, 0.0)
        else:
            v, left = 0.0, duration - end
            # It can slide again before the end of the step
            if slope > 0.0 and excess[i] > 0.0:
                left = min(left, excess[i] / slope)
                v = 0.5 * slope * left**2
                d += slope * left**3 / 6.0
        velocities[i], displacements[i] = v, d
    return SlidingResult(float(displacements[-1]), float(max(maximum, velocities.max())), times, displacements, velocities)


def _find_stop(v, rate, slope, duration):
    """First time with v + rate t + slope t^2 / 2 = 0 in (0, duration)"""
    if slope == 0.0:
        root = -v / rate if rate < 0.0 else None
        return root if root is not None and root < duration else None
    roots = []
    discriminant = rate**2 - 2.0 * slope * v
    if discriminant >= 0.0:
        q = -(rate + math.copysign(math.sqrt(discriminant), rate))
        roots = [q / slope] + ([2.0 * v / q] if q != 0.0 else [])
    roots = [root for root in roots if 1.0e-14 * duration < root < duration]
    return min(roots) if roots else None


class SlipSurface:
    """Stresses, strength and acceleration of the soil over a surface, in a 2D finite element model with effective stresses.

    points: [[x, y], ...] of the surface, from one point of the ground to other, as the ones of a result of SlopeLimitEquilibrium. They must be in increasing or decreasing x
    settings: the ones of MeshSlope, and "segment_length": of the integration, by default a 200th of the surface

    The stresses are integrated along the line from the ones of the integration points of each element, and not from averages in the nodes. Each element has a linear fit of them. The normal stresses in tension do not give friction.
    The acceleration is the mean one of the mass over the surface, which is the force of inertia of the mass divided by the mass.
    """

    def __init__(self, model_part, points, settings=None):
        settings = dict(settings or {})
        length = settings.pop("segment_length", None)
        points = np.asarray(points, dtype=float)[:, :2]
        if points[0, 0] > points[-1, 0]: points = points[::-1]
        if np.any(np.diff(points[:, 0]) <= 0.0): raise ValueError("The points of the surface must have increasing or decreasing x.")
        self.model_part, self.points = model_part, points
        slope = MeshSlope(model_part, settings)
        self.gravity = settings.get("gravity", 9.81)
        self.given = {material["properties_id"] : material for material in settings.get("materials", [])}
        arcs = np.concatenate(([0.0], np.cumsum(np.linalg.norm(np.diff(points, axis=0), axis=1))))
        number = max(int(math.ceil(arcs[-1] / (length or arcs[-1] / 200.0))), 10)
        ends = np.column_stack([np.interp(np.linspace(0.0, arcs[-1], number + 1), arcs, points[:, k]) for k in range(2)])
        centres, changes = 0.5 * (ends[1:] + ends[:-1]), np.diff(ends, axis=0)
        self.lengths = np.linalg.norm(changes, axis=1)
        self.tangents = changes / self.lengths[:, None]
        # Out of the mass, which is over the line
        self.normals = np.column_stack((self.tangents[:, 1], -self.tangents[:, 0]))
        materials, _ = slope._FindSegment(np.clip(np.searchsorted(slope.columns, centres[:, 0]), 0, len(slope.columns) - 1), centres[:, 1])
        self.cohesion, self.friction = slope.strength_table[materials, 0], slope.strength_table[materials, 1]
        self._find_elements(centres)
        self._find_mass()
        self.centres = centres

    def _find_elements(self, centres):
        located = np.zeros((len(centres), 3))
        located[:, :2] = centres
        ids = np.array(SMA.EmbeddedEntityUtility.FindHostIds(KM.Matrix(located.tolist()), self.model_part, 1.0e-3), dtype=int)
        # The ends can be a little out of the ground
        known = np.flatnonzero(ids > 0)
        if len(known) < 0.9 * len(ids): raise ValueError("The surface is not in the elements of {}.".format(self.model_part.FullName()))
        ids = ids[known[np.argmin(np.abs(np.arange(len(ids))[:, None] - known[None, :]), axis=1)]]
        self.parts, self.pressure_nodes, self.pressure_factors = [], [], []
        for element_id in np.unique(ids):
            element = self.model_part.Elements[int(element_id)]
            rows = np.flatnonzero(ids == element_id)
            points = np.array([list(point)[:2] for point in element.GetIntegrationPoints()])
            base = np.column_stack((np.ones(len(points)), points))
            # The value of the nearest points without extrapolation in the elements with few points
            factors = np.full((len(rows), len(points)), 1.0 / len(points)) if len(points) < 3 else np.column_stack((np.ones(len(rows)), centres[rows])) @ np.linalg.pinv(base)
            self.parts.append((element, rows, factors))
            nodes = list(element.GetNodes())
            corners = nodes[:3 if len(nodes) in (3, 6, 10, 15) else 4]
            corner_base = np.column_stack((np.ones(len(corners)), [[node.X0, node.Y0] for node in corners]))
            self.pressure_nodes.append(corners)
            self.pressure_factors.append(np.column_stack((np.ones(len(rows)), centres[rows])) @ np.linalg.pinv(corner_base))
        self.has_pressure = self.model_part.HasNodalSolutionStepVariable(KM.WATER_PRESSURE)

    def _find_mass(self):
        """Mass of each node in the part over the surface. The triangles of the corners that it cuts are divided"""
        barycentric = np.array([(a, b, c) for n in [8] for i in range(n) for j in range(n - i)
            for a, b, c in [((i + 1.0 / 3.0) / n, (j + 1.0 / 3.0) / n, 1.0 - (i + j + 2.0 / 3.0) / n)] + ([((i + 2.0 / 3.0) / n, (j + 2.0 / 3.0) / n, 1.0 - (i + j + 4.0 / 3.0) / n)] if i + j < n - 1 else [])])
        masses, unit_weights = {}, {}
        for element in self.model_part.Elements:
            geometry = element.GetGeometry()
            if geometry.LocalSpaceDimension() != 2 or not element.IsActive(): continue
            nodes = list(geometry)
            corners = nodes[:3] if len(nodes) in (3, 6, 10, 15) else nodes[:4]
            properties = element.Properties
            if properties.Id not in unit_weights: unit_weights[properties.Id] = self._get_unit_weight(properties)
            for triangle in ([corners] if len(corners) == 3 else [corners[:3], [corners[0], corners[2], corners[3]]]):
                x = np.array([[node.X0, node.Y0] for node in triangle])
                area = 0.5 * abs((x[1, 0] - x[0, 0]) * (x[2, 1] - x[0, 1]) - (x[1, 1] - x[0, 1]) * (x[2, 0] - x[0, 0]))
                samples = barycentric @ x
                is_over = (samples[:, 0] > self.points[0, 0]) & (samples[:, 0] < self.points[-1, 0]) & (samples[:, 1] > np.interp(samples[:, 0], *self.points.T))
                if not np.any(is_over): continue
                factors = barycentric[is_over].sum(axis=0) * area / len(barycentric) * unit_weights[properties.Id] / self.gravity
                for node, factor in zip(triangle, factors): masses[node.Id] = masses.get(node.Id, 0.0) + factor
        if not masses: raise ValueError("There is no soil over the surface.")
        self.mass_nodes = [self.model_part.Nodes[i] for i in masses]
        self.masses = np.array(list(masses.values()))
        self.mass = self.masses.sum()

    def _get_unit_weight(self, properties):
        # The materials given by the user are first
        material = self.given.get(properties.Id) or MeshSlope._ReadMaterial(properties, self.gravity)
        return material["unit_weight"]

    def CalculateAcceleration(self, variable=KM.ACCELERATION):
        """Mean horizontal acceleration of the mass"""
        return float(np.dot(self.masses, [node.GetSolutionStepValue(variable)[0] for node in self.mass_nodes])) / self.mass

    def CalculateStresses(self):
        """Normal effective stress (positive in tension), shear stress in the direction of the points, and pore pressure (positive), in each segment"""
        stress, pressure = np.zeros((len(self.lengths), 3)), np.zeros(len(self.lengths))
        for (element, rows, factors), nodes, pressure_factors in zip(self.parts, self.pressure_nodes, self.pressure_factors):
            values = np.array([list(value) for value in element.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, self.model_part.ProcessInfo)])
            stress[rows] = factors @ values[:, [0, 1, -1 if values.shape[1] in (3, 4) else 3]]
            if self.has_pressure: pressure[rows] = -pressure_factors @ np.array([node.GetSolutionStepValue(KM.WATER_PRESSURE) for node in nodes])
        traction = np.column_stack((stress[:, 0] * self.normals[:, 0] + stress[:, 2] * self.normals[:, 1], stress[:, 2] * self.normals[:, 0] + stress[:, 1] * self.normals[:, 1]))
        return np.sum(traction * self.normals, axis=1), np.sum(traction * self.tangents, axis=1), pressure

    def CalculateForces(self):
        """Strength of the surface and force of the shear stresses, which is positive if the mass pushes in the direction of increasing x. Their quotient is the safety factor"""
        normal, shear, _ = self.CalculateStresses()
        strength = np.sum((self.cohesion + np.maximum(-normal, 0.0) * self.friction) * self.lengths)
        # The traction is the one of the soil below on the mass
        return float(strength), -float(np.sum(shear * self.lengths))

    def CalculateSafetyFactor(self):
        strength, force = self.CalculateForces()
        return strength / abs(force) if force != 0.0 else math.inf


def EstimateYieldAcceleration(acceleration, strength, force):
    """Acceleration with a safety factor of one, from the values of an analysis in each time: lines for the strength and the force of the shear stresses against the acceleration"""
    acceleration = np.asarray(acceleration, dtype=float)
    if np.ptp(acceleration) <= 0.0: raise ValueError("The acceleration does not change, so the yield acceleration cannot be estimated.")
    (s1, s0), (f1, f0) = (np.polyfit(acceleration, np.asarray(values, dtype=float), 1) for values in (strength, force))
    if f1 - s1 <= 0.0: raise ValueError("The shear force does not increase with the acceleration more than the strength.")
    return float((s0 - f0) / (f1 - s1))
