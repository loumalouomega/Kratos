"""Membrane, bending and peak parts of the stresses along a line through a wall, for the rules of the pressure vessels

The stresses have the components xx, yy, zz, xy, yz, xz in their last dimension. They are always separated, and subtracted, before the norm.
"""
import numpy as np

import KratosMultiphysics as KM


def CalculateTresca(stress):
    """Largest difference between the principal stresses"""
    stress = np.asarray(stress, dtype=float)
    xx, yy, zz, xy, yz, xz = np.moveaxis(stress, -1, 0)
    values = np.linalg.eigvalsh(np.stack((np.stack((xx, xy, xz), -1), np.stack((xy, yy, yz), -1), np.stack((xz, yz, zz), -1)), -2))
    return values[..., 2] - values[..., 0]


class StressLinearization:
    """Parts of the stresses in a line through the wall

    "positions" are the distances from the first face, in order, and "stresses" has the dimensions (..., positions, 6). Between the positions the stresses are linear, and the integrals are exact for it.
    The membrane part is s_m = (1 / l) integral s ds and the bending part, in the second face, s_b = (6 / l^2) integral (s - l / 2) s ds. With more than one dimension before the positions, for example the time, the results also have it.
    """
    def __init__(self, positions, stresses):
        positions, stresses = np.asarray(positions, dtype=float), np.asarray(stresses, dtype=float)
        if len(positions) < 2 or np.any(np.diff(positions) <= 0.0): raise ValueError("The positions of the line must increase, and there must be two or more of them")
        if stresses.shape[-2:] != (len(positions), 6): raise ValueError("The last dimensions of the stresses must be {} x 6, and they are {}".format(len(positions), stresses.shape[-2:]))
        x = (positions - positions[0]) / (positions[-1] - positions[0])
        h, center = np.diff(x), 0.5 * (x[1:] + x[:-1]) - 0.5
        mean, difference = 0.5 * (stresses[..., 1:, :] + stresses[..., :-1, :]), np.diff(stresses, axis=-2)
        self.membrane = np.einsum("i,...ij->...j", h, mean)
        self.bending = 6.0 * np.einsum("i,...ij->...j", h * center, mean) + 0.5 * np.einsum("i,...ij->...j", h**2, difference)
        self.total = np.stack((stresses[..., 0, :], stresses[..., -1, :]), axis=-2)

    @property
    def linear(self):
        """Membrane and bending, in the two faces (dimension before the last one)"""
        return np.stack((self.membrane - self.bending, self.membrane + self.bending), axis=-2)

    @property
    def peak(self):
        """The rest, in the two faces"""
        return self.total - self.linear


class StressLine:
    """Stresses of the elements of a model part in a line

    The stresses of the integration points are fitted around each point of the line with a polynomial of second order, with moving least squares, so the extrapolation to the faces is of second order too. Only the elements with the properties of the line
    take part, because the stresses jump between materials. A line in two materials is an error: make a line for each one.

    The coordinates are the initial ones. In 2D with three stresses, "plane_state" says if the normal stress is zero ("stress") or nu (s_xx + s_yy) ("strain").
    """
    def __init__(self, model_part, start, end, number_of_points=21, plane_state="", variable=None):
        self.model_part, self.plane_state = model_part, plane_state
        self.variable = KM.KratosGlobals.GetVariable(variable or "CAUCHY_STRESS_VECTOR")
        start, end = np.array(start, dtype=float), np.array(end, dtype=float)
        length = np.linalg.norm(end - start)
        if length == 0.0: raise ValueError("The two ends of the line are the same point")
        parameters = np.linspace(0.0, 1.0, number_of_points)
        self.positions = length * parameters
        points = start + np.outer(parameters, end - start)
        self.elements = self._FindMaterial(points)
        # Each value of the fit is the mean of some integration points. In the linear elements they are all the ones of the element, because the stress has there an error of first order, which vanishes in the mean
        number_of_linear_nodes = (3, 4) if model_part.ProcessInfo[KM.DOMAIN_SIZE] == 2 else (4, 5, 6, 8)
        groups = []
        for i, element in enumerate(self.elements):
            coordinates = np.array([list(x) for x in element.CalculateOnIntegrationPoints(KM.INTEGRATION_COORDINATES, model_part.ProcessInfo)])
            if element.GetGeometry().PointsNumber() in number_of_linear_nodes: groups.append((i, slice(None), coordinates))
            else: groups += [(i, slice(j, j + 1), coordinates[j:j + 1]) for j in range(len(coordinates))]
        self._SetOperator(points, groups)

    def _FindMaterial(self, points):
        dimension = self.model_part.ProcessInfo[KM.DOMAIN_SIZE]
        locator = KM.BinBasedFastPointLocator2D(self.model_part) if dimension == 2 else KM.BinBasedFastPointLocator3D(self.model_part)
        locator.UpdateSearchDatabase()
        materials = set()
        # The ends and the points between elements can be in any of the two sides, so the middle of each interval is used
        for point in 0.5 * (points[1:] + points[:-1]):
            found, _, element = locator.FindPointOnMesh(KM.Array3(point))
            if not found: raise RuntimeError("The point {} of the line is not in any element of \"{}\"".format(point, self.model_part.FullName()))
            materials.add(element.Properties.Id)
        if len(materials) != 1: raise RuntimeError("The line is in several materials, with the properties {}. Each line must be in only one of them".format(sorted(materials)))
        material = materials.pop()
        return [element for element in self.model_part.Elements if element.Properties.Id == material and element.IsActive()]

    def _SetOperator(self, points, groups):
        centers = np.array([group[2].mean(axis=0) for group in groups])
        extent = np.ptp(np.concatenate([group[2] for group in groups]), axis=0)
        axes = [i for i in range(3) if extent[i] > 1.0e-9 * extent.max()] or [0]
        exponents = [[], *([i] for i in range(len(axes))), *([i, j] for i in range(len(axes)) for j in range(i, len(axes)))]
        rows = []
        for point in points:
            distances = np.linalg.norm(centers - point, axis=1)
            order = np.argsort(distances, kind="stable")
            for number_of_terms in (len(exponents), len(axes) + 1, 1): # Second order, first order and constant
                number = min(3 * number_of_terms, len(order))
                if number < number_of_terms: continue
                nearest = order[:number]
                radius = 1.2 * distances[nearest[-1]] + 1.0e-30
                weights = 1.0 - (distances[nearest] / radius)**2
                matrix = np.array([[np.prod((groups[index][2][:, axes] - point[axes])[:, exponent] / radius, axis=1).mean() for exponent in exponents[:number_of_terms]] for index in nearest]) * weights[:, None]
                singular_values = np.linalg.svd(matrix, compute_uv=False)
                if singular_values[-1] < 1.0e-5 * singular_values[0]: continue
                rows.append((nearest, np.linalg.pinv(matrix)[0] * weights))
                break
        used = sorted({int(index) for nearest, _ in rows for index in nearest})
        position = {index : i for i, index in enumerate(used)}
        self.operator = np.zeros((len(points), len(used)))
        for i, (nearest, values) in enumerate(rows): self.operator[i, [position[index] for index in nearest]] = values
        self.sources = {}
        for i, index in enumerate(used): self.sources.setdefault(groups[index][0], []).append((i, groups[index][1]))

    def GetStresses(self):
        """In the points of the line, with six components"""
        values = np.zeros((self.operator.shape[1], 6))
        for owner, entries in self.sources.items():
            element = self.elements[owner]
            stresses = list(element.CalculateOnIntegrationPoints(self.variable, self.model_part.ProcessInfo))
            for row, location in entries: values[row] = np.mean([self._Complete(np.array(stress), element) for stress in stresses[location]], axis=0)
        return self.operator @ values

    def _Complete(self, stress, element):
        if len(stress) == 6: return stress
        if len(stress) == 4: return np.array([*stress, 0.0, 0.0])
        if len(stress) != 3: raise RuntimeError("The element {} has {} stresses".format(element.Id, len(stress)))
        if self.plane_state == "stress": normal = 0.0
        elif self.plane_state == "strain": normal = element.Properties[KM.POISSON_RATIO] * (stress[0] + stress[1])
        else: raise RuntimeError("The elements have three stresses, so \"plane_state\" must be \"stress\" or \"strain\"")
        return np.array([stress[0], stress[1], normal, stress[2], 0.0, 0.0])
