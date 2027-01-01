import math

import numpy as np

import KratosMultiphysics as KM


class CrackPath:
    """Points of a crack, in order. In 3D it is the cut of the crack with a plane"""

    def __init__(self, points, tangents, normals, values):
        self.points, self.tangents, self.normals, self.values = points, tangents, normals, values
        self.openings = np.full(len(points), np.nan)   # Displacement jump in the direction of the normal
        self.slidings = np.full(len(points), np.nan)   # In the direction of the tangent
        self.plane = 0

    @property
    def length(self):
        return float(np.linalg.norm(np.diff(self.points, axis=0), axis=1).sum())


class CrackPathExtraction:
    """Finds the lines where a damage field has its largest values, and the opening of the cracks that it represents.

    The line goes from the point with the largest value in both directions. In each step the next point is predicted in the last direction, and then it moves in the perpendicular line to the point with the largest smoothed
    value. The smoothing, with the weights exp(-(2 s / l)^2), is necessary because without it the line follows the sides of the elements. When a line ends, the search starts again in the rest of the mesh, and a line that
    arrives to another one ends in it: so the branches are found.

    The opening is the difference of the displacements of two points, one at each side, where the field has fallen to "opening_bound" times its value in the line.

    In 3D the same is done in parallel planes. All the coordinates are the ones of the mesh without deformation.
    """

    def __init__(self, model_part, settings):
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        settings["planes"].ValidateAndAssignDefaults(self.GetDefaultParameters()["planes"])
        self.model_part = model_part
        self.dimension = model_part.ProcessInfo[KM.DOMAIN_SIZE]
        if self.dimension not in (2, 3): raise Exception("DOMAIN_SIZE must be 2 or 3.")
        get = lambda name: settings[name].GetDouble()
        self.length = get("smoothing_length")
        if self.length <= 0.0: raise Exception("\"smoothing_length\" must be positive. Use the width of the band of damage, and at least two elements.")
        self.step = get("step_size") if get("step_size") > 0.0 else self.length
        self.width = get("search_width") if get("search_width") > 0.0 else self.length
        self.exclusion = get("minimum_distance") if get("minimum_distance") > 0.0 else 2.0 * self.length
        self.minimum_length = get("minimum_length") if get("minimum_length") > 0.0 else 2.0 * self.length
        self.opening_width = get("opening_width") if get("opening_width") > 0.0 else 3.0 * self.length
        self.start_threshold, self.threshold, self.bound = get("start_threshold"), get("end_threshold"), get("opening_bound")
        if not 0.0 < self.threshold <= self.start_threshold: raise Exception("\"end_threshold\" must be positive, and not larger than \"start_threshold\".")
        if not 0.0 < self.bound < 1.0: raise Exception("\"opening_bound\" must be between 0 and 1.")
        self.maximum_cracks, self.planes = settings["maximum_number_of_cracks"].GetInt(), settings["planes"]
        self.spacing = self.length / 10.0
        self.locator = None

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "smoothing_length"         : 0.0,
            "step_size"                : 0.0,
            "search_width"             : 0.0,
            "minimum_distance"         : 0.0,
            "minimum_length"           : 0.0,
            "opening_width"            : 0.0,
            "start_threshold"          : 0.9,
            "end_threshold"            : 0.5,
            "opening_bound"            : 0.8,
            "maximum_number_of_cracks" : 20,
            "planes"                   : {
                "normal"    : [0.0, 0.0, 1.0],
                "number"    : 1,
                "positions" : []
            }
        }""")

    def Execute(self, values, displacements=None):
        """"values" has the field in each node of the model part, and "displacements" has one row for each node. Returns the list of CrackPath"""
        self.values = np.asarray(values, dtype=float)
        if len(self.values) != self.model_part.NumberOfNodes(): raise Exception("There must be a value for each node of {}.".format(self.model_part.FullName()))
        nodes = self.model_part.Nodes
        self.coordinates = np.array(KM.VariableUtils().GetInitialPositionsVector(nodes, 3)).reshape(-1, 3)
        self.rows = np.zeros(1 + max(node.Id for node in nodes), dtype=int)
        self.rows[[node.Id for node in nodes]] = np.arange(len(nodes))
        current = KM.VariableUtils().GetCurrentPositionsVector(nodes, 3)
        KM.VariableUtils().UpdateCurrentToInitialConfiguration(nodes)
        try:
            self.locator = (KM.BinBasedFastPointLocator2D if self.dimension == 2 else KM.BinBasedFastPointLocator3D)(self.model_part)
            self.locator.UpdateSearchDatabase()
            cracks = []
            for index, (origin, axes) in enumerate(self._create_planes()):
                self.origin, self.axes = origin, axes
                found = self._find_cracks()
                for crack in found:
                    crack.plane = index
                    if displacements is not None: self._calculate_openings(crack, np.asarray(displacements, dtype=float))
                cracks += found
        finally:
            self.locator = None
            KM.VariableUtils().SetCurrentPositionsVector(nodes, current)
        for crack in cracks:
            crack.points = self.origins[crack.plane] + crack.points @ self.axes
            crack.tangents, crack.normals = crack.tangents @ self.axes, crack.normals @ self.axes
        return cracks

    def _create_planes(self):
        """Origin and two axes of each plane"""
        if self.dimension == 2:
            self.origins = [np.zeros(3)]
            return [(self.origins[0], np.eye(3)[:2])]
        normal = np.array(self.planes["normal"].GetVector())
        if len(normal) != 3 or np.linalg.norm(normal) == 0.0: raise Exception("The normal of the planes must have three components.")
        normal /= np.linalg.norm(normal)
        first = np.eye(3)[np.argmin(np.abs(normal))]
        first -= normal * (first @ normal)
        first /= np.linalg.norm(first)
        axes = np.array([first, np.cross(normal, first)])
        positions = np.array(self.planes["positions"].GetVector())
        if len(positions) == 0:
            heights = self.coordinates @ normal
            number = self.planes["number"].GetInt()
            positions = heights.min() + (np.arange(number) + 0.5) / number * (heights.max() - heights.min())
        self.origins = [position * normal for position in positions]
        return [(origin, axes) for origin in self.origins]

    def _sample(self, points, values):
        """Interpolation of nodal values in points of the plane, and if the points are in the mesh"""
        points = self.origin + np.atleast_2d(points) @ self.axes
        result, is_inside = np.zeros((len(points), *values.shape[1:])), np.zeros(len(points), dtype=bool)
        for i, point in enumerate(points):
            found, shape_functions, element = self.locator.FindPointOnMesh(KM.Array3(point.tolist()))
            if not found: continue
            is_inside[i] = True
            result[i] = np.array(shape_functions) @ values[self.rows[[node.Id for node in element.GetNodes()]]]
        return result, is_inside

    def _profile(self, point, normal, half_length, values):
        """Samples in the perpendicular line, only until the first point out of the mesh. Returns the positions and the values"""
        number = int(round(half_length / self.spacing))
        positions = self.spacing * np.arange(-number, number + 1)
        samples, is_inside = self._sample(point + np.outer(positions, normal), values)
        if not is_inside[number]: return None, None
        outside = np.nonzero(~is_inside)[0]
        first = max([i + 1 for i in outside if i < number], default=0)
        last = min([i for i in outside if i > number], default=len(positions))
        return positions[first:last], samples[first:last]

    def _correct(self, point, tangent, is_end=False):
        """Point of the perpendicular line with the largest smoothed value. At the end of the crack, if the line leaves the mesh, the point does not move, because its maximum is not the one of the crack"""
        normal = np.array([-tangent[1], tangent[0]])
        positions, samples = self._profile(point, normal, self.width + self.length, self.values)
        if positions is None: return None, 0.0
        weights = np.exp(-(2.0 * (positions[:, None] - positions[None, :]) / self.length)**2)
        smooth = weights @ samples / weights.sum(axis=1)
        candidates = np.nonzero(np.abs(positions) < self.width + 1.0e-9 * self.length)[0]
        if is_end and (positions[0] > -self.width or positions[-1] < self.width): return point, smooth[np.argmin(np.abs(positions))]
        best = candidates[np.argmax(smooth[candidates])]
        position, value = positions[best], smooth[best]
        if 0 < best < len(positions) - 1:
            left, right = smooth[best - 1], smooth[best + 1]
            curvature = left - 2.0 * value + right
            if curvature < 0.0:
                shift = np.clip(0.5 * (left - right) / curvature, -0.5, 0.5)
                position += shift * self.spacing
                value -= 0.25 * (left - right) * shift
        return point + position * normal, value

    def _find_direction(self, point):
        """Direction where the largest smoothed values are, in a circle"""
        number = 36
        angles = 2.0 * math.pi * np.arange(number) / number
        directions = np.stack([np.cos(angles), np.sin(angles)], axis=1)
        radii = self.step * np.array([0.5, 0.75, 1.0])
        samples, is_inside = self._sample((point + radii[:, None, None] * directions).reshape(-1, 2), self.values)
        values = np.where(is_inside, samples, 0.0).reshape(len(radii), number).sum(axis=0)
        values = sum(weight * np.roll(values, shift) for shift, weight in ((-2, 0.5), (-1, 0.8), (0, 1.0), (1, 0.8), (2, 0.5)))
        both = values + np.roll(values, number // 2)
        # If the point is in the boundary, only one of the sides counts
        return directions[np.argmax(both if both.max() > 1.5 * values.max() else values)]

    def _nearest(self, point, others):
        """Nearest point of the other cracks, and its distance"""
        best = (None, math.inf)
        for other in others:
            start, delta = other.points[:-1], np.diff(other.points, axis=0)
            position = np.clip(np.sum((point - start) * delta, axis=1) / np.sum(delta**2, axis=1), 0.0, 1.0)
            points = start + position[:, None] * delta
            distances = np.linalg.norm(points - point, axis=1)
            i = np.argmin(distances)
            if distances[i] < best[1]: best = (points[i], distances[i])
        return best

    def _march(self, start, tangent, others):
        points, values = [], []
        point, size = start, self.step
        largest_number = int(20.0 * np.ptp(self.coordinates, axis=0).sum() / self.step) + 10
        for _ in range(largest_number):
            if size < 0.02 * self.step: break
            new_point, value = self._correct(point + size * tangent, tangent, size < self.step)
            is_valid = new_point is not None and value >= self.threshold
            if is_valid:
                delta = new_point - point
                # A turn of more than 75 degrees is not the same crack
                is_valid = delta @ tangent > 0.25 * np.linalg.norm(delta)
            if not is_valid:
                # The end of the crack is between the last two points
                size *= 0.5
                continue
            target, distance = self._nearest(new_point, others)
            if distance < self.width:
                # Without the field of the other crack, which attracts the point
                points.append(target)
                values.append(self._sample(target, self.values)[0][0])
                break
            points.append(new_point)
            values.append(value)
            point = new_point
            if len(points) > 3 and np.linalg.norm(point - start) < 0.75 * self.step:
                points[-1], values[-1] = start, values[-1]
                break
            if size < self.step: size *= 0.5 # Near the end the direction does not change
            else: tangent = delta / np.linalg.norm(delta)
        return points, values

    def _find_cracks(self):
        if self.dimension == 2:
            candidates, values = self.coordinates[:, :2], self.values
        else:
            projections = (self.coordinates - self.origin) @ self.axes.T
            ranges = [np.arange(projections[:, i].min() + 0.25 * self.length, projections[:, i].max(), 0.5 * self.length) for i in range(2)]
            candidates = np.stack(np.meshgrid(*ranges, indexing="ij"), axis=-1).reshape(-1, 2)
            samples, is_inside = self._sample(candidates, self.values)
            candidates, values = candidates[is_inside], samples[is_inside]
        is_free = values >= self.start_threshold
        cracks = []
        while len(cracks) < self.maximum_cracks and is_free.any():
            index = np.nonzero(is_free)[0][np.argmax(values[is_free])]
            # In a zone with the same value, the nearest point to its center
            distances = np.linalg.norm(candidates - candidates[index], axis=1)
            similar = is_free & (distances < self.length) & (values > 0.999 * values[index])
            point = candidates[similar][np.argmin(np.linalg.norm(candidates[similar] - candidates[similar].mean(axis=0), axis=1))]
            is_free[index] = False
            tangent = self._find_direction(point)
            start, value = self._correct(point, tangent)
            if start is None or value < self.threshold: continue
            # A branch ends in the other cracks, but not at its beginning
            others = cracks if self._nearest(start, cracks)[1] > self.width else []
            forward, forward_values = self._march(start, tangent, others)
            if forward and np.linalg.norm(forward[-1] - start) < 1.0e-12: backward, backward_values = [], []
            else: backward, backward_values = self._march(start, (start - forward[0]) / np.linalg.norm(start - forward[0]) if forward else -tangent, others)
            points = np.array(backward[::-1] + [start] + forward)
            values_of_path = np.array(backward_values[::-1] + [value] + forward_values)
            if len(points) > 1:
                deltas = np.diff(points, axis=0)
                tangents = np.vstack([deltas[:1], deltas[1:] + deltas[:-1], deltas[-1:]])
                tangents /= np.linalg.norm(tangents, axis=1)[:, None]
                crack = CrackPath(points, tangents, np.stack([-tangents[:, 1], tangents[:, 0]], axis=1), values_of_path)
                near = np.array([self._nearest(candidate, [crack])[1] if is_candidate else math.inf for candidate, is_candidate in zip(candidates, is_free)])
                is_free &= near > self.exclusion
                if crack.length >= self.minimum_length: cracks.append(crack)
            is_free &= np.linalg.norm(candidates - start, axis=1) > self.exclusion
        return cracks

    def _calculate_openings(self, crack, displacements):
        points, fields = crack.points.copy(), np.column_stack([self.values, displacements])
        # The ends can be in the boundary of the mesh, where a point may not be found
        for end, neighbour in ((0, 1), (-1, -2)):
            delta = points[neighbour] - points[end]
            points[end] += min(0.5, 0.05 * self.step / np.linalg.norm(delta)) * delta
        for i, (point, normal, tangent) in enumerate(zip(points, crack.normals, crack.tangents)):
            positions, samples = self._profile(point, normal, self.opening_width, fields)
            if positions is None: continue
            center, field = int(np.argmin(np.abs(positions))), samples[:, 0]
            near = np.abs(positions) <= self.width
            limit, sides = self.bound * field[near].max(), []
            # From the largest value near the line to each side
            center = np.nonzero(near)[0][np.argmax(field[near] - 1.0e-6 * np.abs(positions[near]) / self.width)]
            for direction in (-1, 1):
                j = center
                while 0 <= j + direction < len(positions) and field[j + direction] >= limit: j += direction
                k = j + direction
                if not 0 <= k < len(positions):
                    sides.append(None)
                    continue
                # Between both samples there can be a node, where the slopes change
                fractions = np.linspace(0.0, 1.0, 17)
                line, _ = self._sample(point + np.outer(positions[j] + fractions * (positions[k] - positions[j]), normal), fields)
                index = int(np.argmax(line[:, 0] < limit))
                ratio = (line[index - 1, 0] - limit) / (line[index - 1, 0] - line[index, 0])
                sides.append(line[index - 1, 1:] + ratio * (line[index, 1:] - line[index - 1, 1:]))
            if sides[0] is None or sides[1] is None: continue
            jump = self.axes @ (sides[1] - sides[0])
            crack.openings[i], crack.slidings[i] = jump @ normal, jump @ tangent
