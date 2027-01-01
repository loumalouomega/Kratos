"""Geometry and losses of prestressing tendons.

The losses are the ones of EN 1992-1-1:2004, 5.10.5: P(x) = P0 exp(-mu (theta(x) + k x)) for the friction, where theta is the sum of the angular deviations, and the slip of the anchorage with friction in the opposite direction.
3.3.2 has the relaxation of the steel.
"""

import numpy as np


class TendonGeometry:
    """Curve of a tendon.

    points: array with three columns (the last one is optional).
    interpolation: "polyline", where the angles are concentrated in the points, "spline", a cubic spline with continuous curvature, or "parabolas", with a parabola for each three points (1-2-3, 3-4-5...).
    divisions: for the spline and the parabolas, number of straight lines between two points, for the lengths and the angles.
    """

    def __init__(self, points, interpolation="spline", divisions=200):
        points = np.array(points, dtype=float)
        if points.ndim != 2 or points.shape[1] not in (2, 3) or len(points) < 2: raise Exception("The tendon needs at least two points with two or three coordinates.")
        if points.shape[1] == 2: points = np.column_stack([points, np.zeros(len(points))])
        if np.any(np.linalg.norm(np.diff(points, axis=0), axis=1) == 0.0): raise Exception("Two consecutive points of the tendon are the same.")
        if len(points) == 2: interpolation = "polyline"
        self.interpolation = interpolation
        if interpolation == "polyline":
            self.coordinates = points
            lines = np.diff(points, axis=0)
            self.tangents = None
        elif interpolation == "spline":
            self.coordinates, self.tangents = self._Spline(points, divisions)
        elif interpolation == "parabolas":
            if len(points) % 2 == 0: raise Exception("The parabolas need an odd number of points.")
            coordinates, tangents = [], []
            for i in range(0, len(points) - 2, 2):
                # The parameter of the middle point is the one of its chords, so points without uniform distances are possible
                a, b = np.linalg.norm(points[i + 1] - points[i]), np.linalg.norm(points[i + 2] - points[i + 1])
                middle, t = a / (a + b), np.linspace(0.0, 1.0, 2 * divisions + 1)[:, None]
                matrix = np.array([[middle, middle**2], [1.0, 1.0]])
                linear, quadratic = np.linalg.solve(matrix, np.array([points[i + 1] - points[i], points[i + 2] - points[i]]))
                coordinates.append(points[i] + linear * t + quadratic * t**2)
                tangents.append(linear + 2.0 * quadratic * t)
            # The point that two parabolas share appears twice: there can be a concentrated angle
            self.coordinates, self.tangents = np.vstack(coordinates), np.vstack(tangents)
        else:
            raise Exception("The interpolation \"{}\" is not available. Options are: polyline, spline, parabolas".format(interpolation))

        lengths = np.linalg.norm(np.diff(self.coordinates, axis=0), axis=1)
        self.positions = np.concatenate([[0.0], np.cumsum(lengths)])
        self.length = self.positions[-1]
        if self.tangents is None:
            # Each corner appears twice, before and after the angle
            tangents = lines / lengths[:, None]
            self.positions = np.repeat(self.positions, 2)[1:-1]
            self.coordinates = np.repeat(self.coordinates, 2, axis=0)[1:-1]
            self.tangents = np.repeat(tangents, 2, axis=0)
        else:
            self.tangents = self.tangents / np.linalg.norm(self.tangents, axis=1)[:, None]
        cross = np.linalg.norm(np.cross(self.tangents[:-1], self.tangents[1:]), axis=1)
        self.angles = np.concatenate([[0.0], np.cumsum(np.arctan2(cross, np.sum(self.tangents[:-1] * self.tangents[1:], axis=1)))])

    @staticmethod
    def _Spline(points, divisions):
        """Cubic spline with the length of the chords as the parameter. The third derivative is continuous in the second and in the last but one points (without them, one parabola)"""
        t = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(points, axis=0), axis=1))])
        h, n = np.diff(t), len(points)
        matrix, rhs = np.zeros((n, n)), np.zeros((n, 3))
        for i in range(1, n - 1):
            matrix[i, i - 1:i + 2] = h[i - 1], 2.0 * (h[i - 1] + h[i]), h[i]
            rhs[i] = 6.0 * ((points[i + 1] - points[i]) / h[i] - (points[i] - points[i - 1]) / h[i - 1])
        if n == 3:
            matrix[0, :2], matrix[2, 1:] = (1.0, -1.0), (1.0, -1.0)
        else:
            matrix[0, :3] = h[1], -(h[0] + h[1]), h[0]
            matrix[-1, -3:] = h[-1], -(h[-2] + h[-1]), h[-2]
        m = np.linalg.solve(matrix, rhs)
        coordinates, tangents = [points[:1]], []
        for i in range(n - 1):
            s = np.linspace(0.0, h[i], divisions + 1)[:, None]
            slope = (points[i + 1] - points[i]) / h[i] - h[i] * (2.0 * m[i] + m[i + 1]) / 6.0
            change = (m[i + 1] - m[i]) / h[i]
            coordinates.append((points[i] + slope * s + 0.5 * m[i] * s**2 + change * s**3 / 6.0)[1:])
            tangents.append((slope + m[i] * s + 0.5 * change * s**2)[1 if i > 0 else 0:])
        return np.vstack(coordinates), np.vstack(tangents)

    def GetPoints(self, positions):
        """Coordinates in the given distances along the tendon"""
        return np.column_stack([np.interp(positions, self.positions, self.coordinates[:, k]) for k in range(3)])

    def GetCorners(self):
        """Positions with a concentrated angle"""
        repeated = np.diff(self.positions) <= 1.0e-12 * self.length
        return self.positions[:-1][repeated & (np.diff(self.angles) > 1.0e-9)]


class TendonForces:
    """Force along a tendon after the jacking and the slip of the anchorages.

    jacking_forces: the ones of both ends. Zero in an end that is not jacked.
    axial_stiffness: E A, for the slip.
    anchorage_slips: in each end. They need jacks in them.

    Without slip, P is the maximum of the forces that come from both ends. The slip of an anchorage w changes the direction of the friction in a length where the product of the forces before and after is constant. If the zones of both
    ends meet, or one gets to the point where the other jack gives the force, the friction changes in the whole tendon, and the point with the maximum force comes from both slips.
    """

    def __init__(self, geometry, jacking_forces, friction_coefficient=0.0, wobble_coefficient=0.0, axial_stiffness=None, anchorage_slips=(0.0, 0.0)):
        if min(jacking_forces) < 0.0 or max(jacking_forces) <= 0.0: raise Exception("The forces of the jacks must be positive, or zero in one end.")
        if friction_coefficient < 0.0 or wobble_coefficient < 0.0 or min(anchorage_slips) < 0.0: raise Exception("The friction and the slips must not be negative.")
        if max(anchorage_slips) > 0.0 and not axial_stiffness: raise Exception("The slip of the anchorages needs the axial stiffness.")
        for force, slip in zip(jacking_forces, anchorage_slips):
            if slip > 0.0 and force == 0.0: raise Exception("There is a slip in an anchorage without jack.")
        # More points, for the integrals
        x, angles = geometry.positions, geometry.angles
        additional = np.linspace(0.0, geometry.length, 2001)[1:-1]
        additional = additional[~np.isin(additional, x)]
        order = np.searchsorted(x, additional)
        angles = np.insert(angles, order, np.interp(additional, x, angles))
        x = np.insert(x, order, additional)
        exponent = friction_coefficient * (angles + wobble_coefficient * x)
        first, last = jacking_forces[0] * np.exp(-exponent), jacking_forces[1] * np.exp(exponent - exponent[-1])
        before = np.maximum(first, last)
        after = before.copy()
        self.slip_lengths = [0.0, 0.0]

        def integral(values): return np.concatenate([[0.0], np.cumsum(0.5 * (values[1:] + values[:-1]) * np.diff(x))])

        targets = [slip * axial_stiffness if slip > 0.0 else 0.0 for slip in anchorage_slips]
        is_local = True
        # Each zone without the other end
        for end, target in enumerate(targets):
            if target == 0.0: continue
            own = (first >= last) if end == 0 else (last >= first)
            indices = np.flatnonzero(own) if end == 0 else np.flatnonzero(own)[::-1]
            force, position = before[indices], np.abs(x[indices] - x[indices[0]])
            first_integral = np.concatenate([[0.0], np.cumsum(0.5 * (force[1:] + force[:-1]) * np.diff(position))])
            inverse = 1.0 / force
            second_integral = np.concatenate([[0.0], np.cumsum(0.5 * (inverse[1:] + inverse[:-1]) * np.diff(position))])
            slips = first_integral - force**2 * second_integral
            if slips[-1] < target:
                is_local = False
                break
            w = np.interp(target, slips, position)
            limit = np.interp(w, position, force)
            inside = position <= w
            after[indices[inside]] = limit**2 / force[inside]
            self.slip_lengths[end] = w

        if not is_local:
            # P = c_1 exp(theta) until the point with the maximum, and P = c_2 exp(-theta) after it
            growth, decay = np.exp(exponent), np.exp(exponent[-1] - exponent)
            total, sum_growth, sum_decay = integral(before), integral(growth), integral(decay)
            with np.errstate(divide="ignore", invalid="ignore"):
                c_1 = (total - targets[0]) / sum_growth
                c_2 = (total[-1] - total - targets[1]) / (sum_decay[-1] - sum_decay)
            difference = c_1 * growth - c_2 * decay
            difference[0], difference[-1] = -np.inf, np.inf
            if jacking_forces[1] == 0.0:
                value_1, value_2, peak = c_1[-1], 0.0, geometry.length
            elif jacking_forces[0] == 0.0:
                value_1, value_2, peak = 0.0, c_2[0], 0.0
            else:
                i = np.flatnonzero(difference >= 0.0)[0]
                if i == len(x) - 1: value_1, value_2, peak = c_1[-1], 0.0, geometry.length # The friction goes to one end in the whole tendon
                elif i <= 1: value_1, value_2, peak = 0.0, c_2[0], 0.0
                else:
                    factor = -difference[i - 1] / (difference[i] - difference[i - 1])
                    value_1, value_2 = [c[i - 1] + factor * (c[i] - c[i - 1]) for c in (c_1, c_2)]
                    peak = x[i - 1] + factor * (x[i] - x[i - 1])
            if max(value_1, value_2) <= 0.0: raise Exception("The slip of the anchorages removes all the force of the tendon.")
            after = np.where(x <= peak, value_1 * growth, value_2 * decay) if value_1 > 0.0 and value_2 > 0.0 else (value_1 * growth if value_1 > 0.0 else value_2 * decay)
            self.slip_lengths = [peak, geometry.length - peak]

        self.positions = x
        self.forces_before_anchorage, self.forces = before, after
        self.exponents = exponent
        self.axial_stiffness = axial_stiffness

    def GetForces(self, positions, before_anchorage=False):
        return np.interp(positions, self.positions, self.forces_before_anchorage if before_anchorage else self.forces)

    def GetAverageForces(self, positions):
        """Average between each two positions"""
        forces, x = self.forces, self.positions
        integral = np.concatenate([[0.0], np.cumsum(0.5 * (forces[1:] + forces[:-1]) * np.diff(x))])
        return np.diff(np.interp(positions, x, integral)) / np.diff(positions)

    def GetElongation(self):
        """Elongation of the tendon with the forces before the anchorage, for the control of the jacking"""
        forces, x = self.forces_before_anchorage, self.positions
        return np.sum(0.5 * (forces[1:] + forces[:-1]) * np.diff(x)) / self.axial_stiffness


def CalculateRelaxationLoss(stress, strength, loss_1000h, hours, relaxation_class=2):
    """Loss of the stress with a constant strain, EN 1992-1-1 3.3.2(7). loss_1000h is a percentage. The final loss uses 500000 hours"""
    factor, exponent = {1 : (5.39, 6.7), 2 : (0.66, 9.1), 3 : (1.98, 8.0)}[relaxation_class]
    ratio = stress / strength
    return factor * loss_1000h * np.exp(exponent * ratio) * (np.asarray(hours) / 1000.0)**(0.75 * (1.0 - ratio)) * 1.0e-5 * stress
