"""Tests of elements with manufactured solutions: an exact field is chosen, the loads that belong to it are derived with SymPy, and the order of convergence is measured.

K. Salari, P. Knupp, Code verification by the method of manufactured solutions, Sandia report SAND2000-1444, 2000. With elements of degree p and a regular
solution, the error in the values (L2) is of order p + 1 and the one in the gradients (H1) of order p.
"""
import math

import numpy as np
import sympy as sp

import KratosMultiphysics as KM

coordinates = sp.symbols("x y z", real=True)
time = sp.Symbol("t", real=True)


class ExactField:
    """Function of the coordinates and the time from an expression, or from nested lists of expressions, that can be evaluated in many points"""

    def __init__(self, expressions):
        self.expressions = np.array(expressions, dtype=object)
        arguments = (*coordinates, time)
        self.functions = [sp.lambdify(arguments, sp.sympify(e), "numpy") for e in self.expressions.reshape(-1)]

    def __call__(self, points, t=0.0):
        """points: array [n, 3]. Returns an array [n] + shape of the expressions"""
        points = np.asarray(points, dtype=float).reshape(-1, 3)
        values = [np.broadcast_to(np.asarray(f(points[:, 0], points[:, 1], points[:, 2], t), dtype=float), (len(points),)) for f in self.functions]
        return np.array(values).T.reshape((len(points),) + self.expressions.shape)


class ManufacturedHeat:
    """Transient or steady conduction, density capacity dT/dt - div(k grad T) = source. The conductivity can be a function of the temperature."""

    def __init__(self, temperature, conductivity=1.0, heat_capacity=0.0, dimension=2):
        x = coordinates[:dimension]
        k = conductivity(temperature) if callable(conductivity) else sp.sympify(conductivity)
        gradient = [sp.diff(temperature, xi) for xi in x]
        self.dimension = dimension
        self.value = ExactField(temperature)
        self.gradient = ExactField([gradient[i] if i < dimension else 0 for i in range(3)])
        self.source = ExactField(sp.simplify(heat_capacity * sp.diff(temperature, time) - sum(sp.diff(k * g, xi) for g, xi in zip(gradient, x))))
        self.conductivity = ExactField(k)
        # Heat that enters for the normal n: k grad T . n
        self.flux = ExactField([k * gradient[i] if i < dimension else 0 for i in range(3)])


class ManufacturedSolid:
    """Solid with a displacement given by expressions, all in the configuration without deformation: density d2u/dt2 - Div P = body force.

    law  -- "small_strain", "saint_venant_kirchhoff" (S = lambda tr(E) I + 2 mu E) or "neo_hookean" (S = lambda ln(J) C^-1 + mu (I - C^-1)), or a function of the gradient of the
            displacement, a 3 x 3 matrix, that returns the first Piola-Kirchhoff stress
    The plane problems are plane strain.
    """

    def __init__(self, displacement, young_modulus, poisson_ratio, law="small_strain", density=0.0):
        dimension = len(displacement)
        u = [sp.sympify(displacement[i]) if i < dimension else sp.Integer(0) for i in range(3)]
        self.dimension = dimension
        lame = young_modulus * poisson_ratio / ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio))
        mu = 0.5 * young_modulus / (1.0 + poisson_ratio)
        gradient = sp.Matrix(3, 3, lambda i, j: sp.diff(u[i], coordinates[j]))
        identity = sp.eye(3)
        if callable(law):
            stress = law(gradient)
        elif law == "small_strain":
            strain = (gradient + gradient.T) / 2
            stress = lame * strain.trace() * identity + 2 * mu * strain
        elif law == "saint_venant_kirchhoff":
            F = identity + gradient
            strain = (F.T * F - identity) / 2
            stress = F * (lame * strain.trace() * identity + 2 * mu * strain)
        elif law == "neo_hookean":
            F = identity + gradient
            inverse = F.adjugate().T / F.det()
            stress = lame * sp.log(F.det()) * inverse + mu * (F - inverse)
        else:
            raise Exception('Unknown law "{}".'.format(law))
        self.value = ExactField(u)
        self.velocity = ExactField([sp.diff(c, time) for c in u])
        self.acceleration = ExactField([sp.diff(c, time, 2) for c in u])
        self.gradient = ExactField(gradient.tolist())
        # First Piola-Kirchhoff stress. The traction for the normal n without deformation is P n
        self.stress = ExactField(stress.tolist())
        self.body_force = ExactField([density * sp.diff(u[i], time, 2) - sum(sp.diff(stress[i, j], coordinates[j]) for j in range(3)) for i in range(3)])


def CalculateErrors(model_part, variable, exact, t=0.0, order=5):
    """Norms L2 and H1 (only the gradient) of the error of a nodal variable, divided by the ones of the exact solution"""
    utility = KM.FieldSamplingUtility(model_part, order)
    points, weights = np.array(utility.GetPoints()), np.array(utility.GetWeights())
    n = len(points)
    results = []
    for computed, reference in ((utility.CalculateValues(variable), exact.value), (utility.CalculateGradients(variable), exact.gradient)):
        reference = reference(points, t).reshape(n, -1)
        norm = weights @ (reference**2).sum(axis=1)
        results.append(math.sqrt(weights @ ((np.array(computed) - reference)**2).sum(axis=1) / (norm if norm > 0.0 else 1.0)))
    return tuple(results)


def CalculateOrders(sizes, errors):
    """log(E1 / E2) / log(h1 / h2) of each pair of meshes"""
    return [math.log(errors[i] / errors[i + 1]) / math.log(sizes[i] / sizes[i + 1]) for i in range(len(sizes) - 1)]


# Parts of a square or of a cube in the coordinates 0, 1, 2, with the order of the nodes of Kratos
def _Middle(a, b): return tuple((i + j) // 2 for i, j in zip(a, b))


_square = [(0, 0, 0), (2, 0, 0), (2, 2, 0), (0, 2, 0)]
_cube = _square + [(i, j, 2) for i, j, _ in _square]
_prism_edges = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 4), (2, 5), (3, 4), (4, 5), (5, 3)]
_cube_edges = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 5), (2, 6), (3, 7), (4, 5), (5, 6), (6, 7), (7, 4)]
_cube_faces = [(1, 1, 0), (1, 0, 1), (2, 1, 1), (1, 2, 1), (0, 1, 1), (1, 1, 2), (1, 1, 1)]


def _AddMiddles(corners, edges): return corners + [_Middle(corners[i], corners[j]) for i, j in edges]


def _GetCells(dimension, number_of_nodes):
    """Lists of points of the elements in a cell"""
    triangles = [[_square[i] for i in t] for t in ((0, 1, 2), (0, 2, 3))]
    triangle_edges = [(0, 1), (1, 2), (2, 0)]
    if dimension == 2:
        if number_of_nodes == 3: return triangles
        if number_of_nodes == 6: return [_AddMiddles(t, triangle_edges) for t in triangles]
        if number_of_nodes == 4: return [_square]
        if number_of_nodes == 8: return [_AddMiddles(_square, [(0, 1), (1, 2), (2, 3), (3, 0)])]
        if number_of_nodes == 9: return [_AddMiddles(_square, [(0, 1), (1, 2), (2, 3), (3, 0)]) + [(1, 1, 0)]]
    else:
        tetrahedra = [[_cube[i] for i in t] for t in ((0, 1, 2, 6), (0, 2, 3, 6), (0, 3, 7, 6), (0, 7, 4, 6), (0, 4, 5, 6), (0, 5, 1, 6))]
        prisms = [t + [(i, j, 2) for i, j, _ in t] for t in triangles]
        if number_of_nodes == 4: return tetrahedra
        if number_of_nodes == 10: return [_AddMiddles(t, [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]) for t in tetrahedra]
        if number_of_nodes == 6: return prisms
        if number_of_nodes == 15: return [_AddMiddles(p, _prism_edges) for p in prisms]
        if number_of_nodes == 8: return [_cube]
        if number_of_nodes == 20: return [_AddMiddles(_cube, _cube_edges)]
        if number_of_nodes == 27: return [_AddMiddles(_cube, _cube_edges) + _cube_faces]
    raise Exception("There is not any element of {} nodes in {} dimensions.".format(number_of_nodes, dimension))


def CreateUnitMesh(model_part, element_name, number_of_nodes, divisions, properties, dimension=2, distortion=0.0, condition_name=None, condition_nodes=None):
    """Mesh of the unit square or cube with "divisions" cells in each direction.

    distortion      -- size of a smooth change of the position of the nodes, which keeps the boundary plane. The elements do not tend to parallelograms only if they are trapezia,
                       so a negative value moves alternate lines of nodes by that fraction of the size, with straight edges
    condition_name  -- conditions in the face x = 1. condition_nodes is the number of their nodes
    Returns the list of the nodes of the boundary without the interior of the face x = 1 if it has conditions.
    """
    cells = _GetCells(dimension, number_of_nodes)
    n = 2 * divisions
    nodes = {}

    def position(key):
        p = np.array(key, dtype=float) / n
        if distortion > 0.0:
            s = np.sin(2.0 * math.pi * p[:dimension])
            p[0] += distortion * np.prod(s)
            p[1] -= 1.5 * distortion * np.prod(s)
        elif distortion < 0.0:
            # The vertices move in y, and the rest follow the edges
            vertex = lambda k: (-1.0)**(sum(k) // 2) * (0.0 if k[1] in (0, n) else 1.0) * -distortion * 2.0 / n
            lower, upper = [2 * (k // 2) for k in key], [2 * ((k + 1) // 2) for k in key]
            corners = [(a, b, c) for a in {lower[0], upper[0]} for b in {lower[1], upper[1]} for c in {lower[2], upper[2]}]
            p[1] += np.mean([vertex(c) for c in corners])
        return p

    def get_node(key):
        if key not in nodes: nodes[key] = model_part.CreateNewNode(len(nodes) + 1, *[float(c) for c in position(key)])
        return nodes[key].Id

    element_id, condition_id = 0, 0
    for k in range(divisions if dimension == 3 else 1):
        for j in range(divisions):
            for i in range(divisions):
                for cell in cells:
                    element_id += 1
                    model_part.CreateNewElement(element_name, element_id, [get_node((2 * i + a, 2 * j + b, 2 * k + c)) for a, b, c in cell], properties)
    if condition_name is not None:
        if dimension == 2:
            faces = [[(0, 0), (2, 0), (1, 0)][:condition_nodes]]
        elif number_of_nodes in (4, 10):
            triangles = [[(0, 0), (2, 0), (2, 2)], [(0, 0), (2, 2), (0, 2)]]
            faces = [(t + [tuple((p + q) // 2 for p, q in zip(t[a], t[b])) for a, b in ((0, 1), (1, 2), (2, 0))])[:condition_nodes] for t in triangles]
        else:
            faces = [[(0, 0), (2, 0), (2, 2), (0, 2), (1, 0), (2, 1), (1, 2), (0, 1), (1, 1)][:condition_nodes]]
        for k in range(divisions if dimension == 3 else 1):
            for j in range(divisions):
                for face in faces:
                    condition_id += 1
                    model_part.CreateNewCondition(condition_name, condition_id, [get_node((n, 2 * j + a, 2 * k + b)) for a, b in face], properties)
    boundary = []
    for key, node in nodes.items():
        other = key[1:dimension]
        if key[0] == 0 or any(c in (0, n) for c in other) or (key[0] == n and condition_name is None): boundary.append(node)
    return boundary
