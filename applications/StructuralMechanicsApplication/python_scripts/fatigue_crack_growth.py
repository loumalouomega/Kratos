import json
import math
import os

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis


def _unit(vectors):
    norms = np.linalg.norm(vectors, axis=-1, keepdims=True)
    return vectors / np.where(norms > 0.0, norms, 1.0)


def _abscissas(points):
    return np.concatenate(([0.0], np.cumsum(np.linalg.norm(np.diff(points, axis=0), axis=1))))


def _interpolate(x, xs, values):
    return np.array([np.interp(x, xs, column) for column in np.asarray(values).T]).T


class CrackSurface:
    """Mesh of a crack: segments in 2D or triangles in 3D, and the points of its fronts in order (in the closed ones the last point is the first one). The settings can be:

        - {"type" : "polyline", "points" : [[x, y], ...], "tips" : ["end"]}: 2D, with a tip in its "start", in its "end", or in both.
        - {"type" : "ellipse", "center", "normal", "major_axis", "semi_axes" : [a, b], "number_of_points"}: a plane crack. It can have a part out of the body, as in a crack that starts in a surface.
        - {"type" : "straight_front", "origin", "direction", "front_direction", "length", "width"}: a rectangle with one front. The origin is the middle of the side that is opposite to the front. The
          other three sides must be out of the body, or in its boundary.
        - {"type" : "mesh", "points", "cells", "fronts"}
    """

    def __init__(self, points, cells, fronts):
        self.points = np.array(points, dtype=float)
        if self.points.shape[1] == 2:
            self.points = np.hstack((self.points, np.zeros((len(self.points), 1))))
        self.cells = [[int(i) for i in cell] for cell in cells]
        self.fronts = [[int(i) for i in front] for front in fronts]
        self.dimension = len(self.cells[0])

    @classmethod
    def FromSettings(cls, settings):
        kind = settings["type"]
        if kind == "mesh":
            return cls(settings["points"], settings["cells"], settings["fronts"])
        if kind == "polyline":
            number, tips = len(settings["points"]), settings.get("tips", ["end"])
            if number < 2 or not tips or any(tip not in ("start", "end") for tip in tips):
                raise ValueError("A polyline needs two points at least, and its \"tips\" can be \"start\" and \"end\".")
            return cls(settings["points"], [[i, i + 1] for i in range(number - 1)], [[0 if tip == "start" else number - 1] for tip in tips])
        if kind == "ellipse":
            normal = _unit(np.array(settings["normal"], dtype=float))
            first = np.array(settings["major_axis"], dtype=float) if "major_axis" in settings else np.eye(3)[np.argmin(np.abs(normal))]
            first = _unit(first - np.dot(first, normal) * normal)
            a, b = settings["semi_axes"]
            number = settings.get("number_of_points", 72)
            # Points at the same distance
            fine = np.linspace(0.0, 2.0 * math.pi, 20 * number + 1)
            curve = np.column_stack((a * np.cos(fine), b * np.sin(fine)))
            s = _abscissas(curve)
            angles = np.interp(np.linspace(0.0, s[-1], number + 1)[:-1], s, fine)
            points = np.array(settings["center"], dtype=float) + np.outer(a * np.cos(angles), first) + np.outer(b * np.sin(angles), np.cross(normal, first))
            points = np.vstack((points, settings["center"]))
            return cls(points, [[number, i, (i + 1) % number] for i in range(number)], [list(range(number)) + [0]])
        if kind == "straight_front":
            origin, direction, along = (np.array(settings[name], dtype=float) for name in ("origin", "direction", "front_direction"))
            direction, along = settings["length"] * _unit(direction), 0.5 * settings["width"] * _unit(along)
            return cls([origin - along, origin + along, origin + along + direction, origin - along + direction], [[0, 1, 2], [0, 2, 3]], [[3, 2]])
        raise ValueError("The type of crack \"{}\" is not one of polyline, ellipse, straight_front and mesh.".format(kind))

    def ToDict(self):
        return {"type" : "mesh", "points" : self.points.tolist(), "cells" : self.cells, "fronts" : self.fronts}

    def CreateInsertionUtility(self, model_part, settings):
        return SMA.CrackInsertionUtility(model_part, KM.Matrix(self.points), self.cells, self.fronts, settings)

    def GetNormals(self):
        points = self.points[self.cells]
        if self.dimension == 2:
            tangent = points[:, 1] - points[:, 0]
            return _unit(np.column_stack((-tangent[:, 1], tangent[:, 0], np.zeros(len(tangent)))))
        return _unit(np.cross(points[:, 1] - points[:, 0], points[:, 2] - points[:, 0]))

    def _GetFrontBases(self, front):
        """Normal and direction of propagation in the points of a front"""
        ids = self.fronts[front]
        cell_normals = self.GetNormals()
        normals = np.array([sum(normal for normal, cell in zip(cell_normals, self.cells) if i in cell) for i in ids])
        normals = _unit(normals)
        if self.dimension == 2:
            tangent = self.points[ids[0]] - next(self.points[j] for cell in self.cells if ids[0] in cell for j in cell if j != ids[0])
            return normals, _unit(tangent)[None, :]
        # The sign of the direction comes from a cell of the front
        cell = next(cell for cell in self.cells if ids[0] in cell and ids[1] in cell)
        opposite = next(i for i in cell if i not in ids[:2])
        sign = np.sign(np.dot(np.cross(self.points[ids[1]] - self.points[ids[0]], normals[0]), self.points[ids[0]] - self.points[opposite]))
        return normals, sign

    def SampleFront(self, front, mesh_points, spacing):
        """Points with a constant distance in the part of a front that is in the body.

        mesh_points are the nodes of this part of the front in the mesh. Returns the coordinates, the normals, the directions of propagation, the abscissa of the nodes (from 0 to 1, as the one of the points) and
        the range of the front that they have
        """
        ids = self.fronts[front]
        normals, directions = self._GetFrontBases(front)
        if self.dimension == 2:
            return self.points[ids], normals, directions, np.zeros(1), None
        sign, curve = directions, self.points[ids]
        is_closed = len(ids) > 2 and ids[0] == ids[-1]
        is_mesh_closed = np.linalg.norm(mesh_points[0] - mesh_points[-1]) < 1.0e-9 * np.ptp(curve, axis=0).max() and len(mesh_points) > 2
        s = _abscissas(curve)

        def project(point):
            edges = np.diff(curve, axis=0)
            t = np.clip(np.sum((point - curve[:-1]) * edges, axis=1) / np.sum(edges**2, axis=1), 0.0, 1.0)
            best = np.argmin(np.linalg.norm(point - curve[:-1] - t[:, None] * edges, axis=1))
            return s[best] + t[best] * (s[best + 1] - s[best])

        positions = np.array([project(point) for point in mesh_points])
        if is_closed:
            positions = np.unwrap(positions, period=s[-1])
        if is_mesh_closed:
            positions[-1] = positions[0] + math.copysign(s[-1], positions[-1] - positions[0] if abs(positions[-1] - positions[0]) > 0.5 * s[-1] else positions[1] - positions[0])
        start, end = positions[0], positions[-1]
        number = max(8, int(math.ceil(abs(end - start) / spacing)))
        samples = np.linspace(start, end, number + 1)
        if is_closed:
            # Three turns, because the range can start in any point
            extended = np.concatenate((s[:-1] - s[-1], s[:-1], s + s[-1]))
            turns = lambda values: np.concatenate((values[:-1], values[:-1], values))
        else:
            extended, turns = s, lambda values: values
        points = _interpolate(samples, extended, turns(curve))
        normals = _unit(_interpolate(samples, extended, turns(normals)))
        before, after = np.roll(points, 1, axis=0), np.roll(points, -1, axis=0)
        if is_mesh_closed:
            before[0], after[-1] = points[-2], points[1]
            tangents = after - before
        else:
            tangents = np.empty_like(points)
            tangents[1:-1] = points[2:] - points[:-2]
            tangents[0], tangents[-1] = -3.0 * points[0] + 4.0 * points[1] - points[2], 3.0 * points[-1] - 4.0 * points[-2] + points[-3]
        tangents *= math.copysign(1.0, end - start)
        directions = _unit(sign * np.cross(tangents, normals))
        return points, normals, directions, (positions - start) / (end - start), (start, end)

    def Extend(self, extensions, extrapolation):
        """Adds the new area. The fronts that do not have an extension are not fronts any more.

        extensions is a list of (front, new points, range), with the range given by SampleFront. The fronts that are not closed are extrapolated, so that their ends are out of the body
        """
        points, cells, fronts = [self.points], list(self.cells), []
        number = len(self.points)
        cell_normals = self.GetNormals()
        for front, new_points, front_range in sorted(extensions, key=lambda extension: extension[0]):
            ids = self.fronts[front]
            if self.dimension == 2:
                cell = next(cell for cell in self.cells if ids[0] in cell)
                points.append(new_points)
                cells.append([ids[0], number] if cell[1] == ids[0] else [number, ids[0]])
                fronts.append([number])
                number += 1
                continue
            s = _abscissas(self.points[ids])
            start, end = front_range
            is_closed = ids[0] == ids[-1]
            is_loop = is_closed and abs(abs(end - start) - s[-1]) < 1.0e-9 * s[-1]
            order = 1 if end > start else -1
            if is_loop:
                turn = ids[:-1]
                first = int(np.argmin(np.abs(s[:-1] - start % s[-1])))
                old = [turn[(first + order * k) % len(turn)] for k in range(len(turn) + 1)]
                new = new_points[:-1]
            else:
                low, high = min(start, end) - extrapolation, max(start, end) + extrapolation
                if is_closed:
                    turn = len(ids) - 1
                    indices = range(-turn, 2 * turn + 1)
                    position = lambda i: s[i % turn] + s[-1] * (i // turn)
                else:
                    turn = len(ids)
                    indices, position = range(turn), lambda i: s[i]
                old_indices = [i for i in indices if low <= position(i) <= high]
                # The points around the range, if there is not any other in the extrapolation
                inside = [i for i in indices if position(i) < min(start, end) + 1.0e-9 * s[-1]], [i for i in indices if position(i) > max(start, end) - 1.0e-9 * s[-1]]
                first, last = min(old_indices + inside[0][-1:]), max(old_indices + inside[1][:1])
                old = [ids[i % turn] for i in range(first, last + 1)][::order]
                ends = [new_points[i] + extrapolation * _unit(new_points[i] - new_points[j]) for i, j in ((0, 1), (-1, -2))]
                new = np.vstack((ends[0], new_points, ends[1]))
            points.append(new)
            new_ids = list(range(number, number + len(new)))
            number += len(new)
            if is_loop:
                new_ids.append(new_ids[0])
            all_points = np.vstack(points)
            reference = cell_normals[next(k for k, cell in enumerate(self.cells) if old[len(old) // 2] in cell and len(set(ids) & set(cell)) > 1)]
            first_triangle = len(cells)
            i = j = 0
            old_s, new_s = (_abscissas(all_points[nodes]) for nodes in (old, new_ids))
            while i + 1 < len(old) or j + 1 < len(new_ids):
                can_old, can_new = i + 1 < len(old), j + 1 < len(new_ids)
                if can_old and can_new:
                    can_new = old_s[i + 1] / old_s[-1] > new_s[j + 1] / new_s[-1]
                    can_old = not can_new
                triangle = [old[i], new_ids[j + 1], new_ids[j]] if can_new else [old[i], old[i + 1], new_ids[j]]
                cells.append(triangle)
                i, j = (i, j + 1) if can_new else (i + 1, j)
            # All of them have the same orientation, which must be the one of the old cells
            middle = cells[(first_triangle + len(cells)) // 2]
            normal = np.cross(all_points[middle[1]] - all_points[middle[0]], all_points[middle[2]] - all_points[middle[0]])
            if np.dot(normal, reference) < 0.0:
                cells[first_triangle:] = [[a, c, b] for a, b, c in cells[first_triangle:]]
            fronts.append(new_ids)
        return CrackSurface(np.vstack(points), cells, fronts)


class CrackGrowthLaw:
    """Velocity of a fatigue crack, in length for each cycle, with the intensity factors of the maximum load. With R the load ratio, dK = (1 - R) K, or K if R < 0 because the crack is then closed:

        paris:    C dK^m
        walker:   C (dK / (1 - R)^(1 - gamma))^m
        forman:   C dK^m / ((1 - R) K_c - dK)

    The equivalent intensity factor of the three modes can be:

        energy:   sqrt(K_I^2 + K_II^2 + K_III^2 / (1 - nu))
        tanaka:   (K_I^4 + 8 K_II^4 + 8 K_III^4 / (1 - nu))^(1/4)     K. Tanaka, Eng. Fract. Mech. 6, 1974
        mode_i:   K_I

    It is zero below "threshold". The crack is unstable, and the analysis stops, if K is larger than "fracture_toughness"
    """

    defaults = {"type" : "paris", "coefficient" : 0.0, "exponent" : 3.0, "threshold" : 0.0, "load_ratio" : 0.0, "walker_exponent" : 0.5, "fracture_toughness" : 0.0, "equivalent" : "energy"}

    def __init__(self, settings, poisson=0.0):
        _check(settings, self.defaults, "growth law")
        for name, value in {**self.defaults, **settings}.items():
            setattr(self, name, value)
        self.poisson = poisson
        if self.type not in ("paris", "walker", "forman") or self.equivalent not in ("energy", "tanaka", "mode_i"):
            raise ValueError("The growth law must be paris, walker or forman, and the equivalent intensity factor energy, tanaka or mode_i.")
        if self.coefficient <= 0.0 or self.load_ratio >= 1.0 or (self.type == "forman" and self.fracture_toughness <= 0.0):
            raise ValueError("The growth law needs a positive coefficient, a load ratio less than 1, and the fracture toughness in the law of Forman.")

    def CalculateEquivalent(self, k):
        k1, k2, k3 = np.maximum(k[..., 0], 0.0), k[..., 1], k[..., 2]
        if self.equivalent == "mode_i":
            return k1
        if self.equivalent == "tanaka":
            return (k1**4 + 8.0 * k2**4 + 8.0 * k3**4 / (1.0 - self.poisson))**0.25
        return np.sqrt(k1**2 + k2**2 + k3**2 / (1.0 - self.poisson))

    def CalculateRate(self, k):
        equivalent = self.CalculateEquivalent(k)
        amplitude = 1.0 - max(self.load_ratio, 0.0)
        increment = amplitude * equivalent
        if self.type == "walker":
            rate = self.coefficient * (increment / amplitude**(1.0 - self.walker_exponent))**self.exponent
        elif self.type == "forman":
            rate = self.coefficient * increment**self.exponent / np.maximum(amplitude * self.fracture_toughness - increment, 1.0e-12 * self.fracture_toughness)
        else:
            rate = self.coefficient * increment**self.exponent
        return np.where(increment > self.threshold, rate, 0.0)


def CalculateKinkAngle(k1, k2):
    """Angle of the largest hoop stress (F. Erdogan, G.C. Sih, J. Basic Eng. 85, 1963), from the direction of the crack to its normal"""
    k1, k2 = np.broadcast_arrays(np.maximum(np.asarray(k1, dtype=float), 0.0), np.asarray(k2, dtype=float))
    # The usual expression, 2 atan((r - sign(K_II) sqrt(r^2 + 8)) / 4) with r = K_I / K_II, without the division
    denominator = k1 + np.sqrt(k1**2 + 8.0 * k2**2)
    return 2.0 * np.arctan(np.divide(-2.0 * k2, denominator, out=np.zeros(k1.shape), where=denominator > 0.0))


def _check(settings, defaults, name):
    wrong = set(settings) - set(defaults)
    if wrong:
        raise ValueError("The settings {} of the {} do not exist. They are {}.".format(sorted(wrong), name, sorted(defaults)))


class _CrackedAnalysis(StructuralMechanicsAnalysis):
    def __init__(self, model, parameters, insert_crack):
        super().__init__(model, parameters)
        solver = self._GetSolver()
        read_mesh = solver.ImportModelPart

        def read_and_insert():
            read_mesh()
            insert_crack(solver.main_model_part)
        solver.ImportModelPart = read_and_insert


class FatigueCrackGrowth:
    """Growth of cracks with fatigue, with a new mesh for each increment.

    The crack is an object with its own mesh. In each step, it is inserted in the mesh without crack of "project_parameters" (see CrackInsertionUtility), a static analysis gives the intensity factors with the
    maximum load (see CrackFrontUtility), and the crack is extended. As the material is elastic, there are no results to take from one mesh to the next one, and the errors of the meshes do not add up. The
    increment of a point i of the front, and the cycles, are

        da_i = da_max rate_i / rate_max,    dN = da_max / rate_max,    with the average of 1 / rate_max, which is exact if the logarithm of the velocity is linear in the step

    and its direction is the one of the largest hoop stress. K_III does not change the direction.

    Settings:
        - "project_parameters": the ones of StructuralMechanicsAnalysis, or the name of its file. The mesh must have linear triangles or tetrahedra. The texts "<step>" are replaced by the number of the step, for
          example in the name of the output.
        - "crack": see CrackSurface
        - "growth_law": see CrackGrowthLaw
        - "maximum_increment": da_max
        - "number_of_steps", "maximum_cycles"
        - "is_planar": the crack does not leave its surface
        - "ring_radii": for the intensity factors. By default, from 0.3 to 0.9 times da_max. After a change of direction, the ring is only valid if its radius is not larger than the last increment.
        - "front_size": size of the elements near the front, by default a quarter of the radius of the ring
        - "front_spacing": distance between the points of the fronts of the crack. By default, the size of the front
        - "extrapolation": length of the crack out of the body, at the ends of its fronts. By default, twice da_max
        - "smoothing": of the results in the front
        - "insertion": other settings of CrackInsertionUtility. The elements become quadratic by default.
        - "mmg_refinement": the mesh is refined near the front with MMG, in the MeshingApplication, instead of with the bisection of the elements
        - "restart_file": the crack and the results are written in it in each step. If the file exists, the analysis continues from it.

    "history" has for each step a dictionary with the cycles, the maximum velocity and equivalent intensity factor, and the "fronts": the coordinates of the nodes and G, K_I, K_II, K_III. "status" says why it stopped:
    "steps", "cycles", "threshold", "unstable", "divided" (there is not any front in the body), or "failed", if the last mesh or its solution was not possible. In this case the last good step is in the history.
    """

    defaults = {"project_parameters" : None, "crack" : None, "growth_law" : None, "maximum_increment" : 0.0, "number_of_steps" : 1, "maximum_cycles" : 0.0, "is_planar" : False, "ring_radii" : [], "front_size" : 0.0,
                "front_spacing" : 0.0, "extrapolation" : 0.0, "smoothing" : {"type" : "legendre", "degree" : 5}, "insertion" : {}, "mmg_refinement" : False, "restart_file" : "", "echo_level" : 1}

    def __init__(self, settings):
        if isinstance(settings, KM.Parameters):
            settings = json.loads(settings.WriteJsonString())
        _check(settings, self.defaults, "crack growth")
        settings = {**self.defaults, **settings}
        self.settings = settings
        for name in ("project_parameters", "crack", "growth_law"):
            if settings[name] is None:
                raise ValueError("The crack growth needs \"{}\".".format(name))
        parameters = settings["project_parameters"]
        if isinstance(parameters, str):
            with open(parameters) as file:
                parameters = json.load(file)
        self.project_parameters = json.dumps(parameters)
        self.increment = settings["maximum_increment"]
        if self.increment <= 0.0:
            raise ValueError("\"maximum_increment\" must be positive.")
        self.ring_radii = settings["ring_radii"] or [0.3 * self.increment, 0.9 * self.increment]
        self.front_size = settings["front_size"] or 0.25 * self.ring_radii[1]
        self.spacing = settings["front_spacing"] or self.front_size
        self.extrapolation = settings["extrapolation"] or 2.0 * self.increment
        self.law = CrackGrowthLaw(settings["growth_law"])
        self.crack = CrackSurface.FromSettings(settings["crack"])
        self.cycles = 0.0
        self.history = []
        self.status = ""
        file_name = settings["restart_file"]
        if file_name and os.path.isfile(file_name):
            with open(file_name) as file:
                data = json.load(file)
            self.crack, self.history, self.cycles = CrackSurface.FromSettings(data["crack"]), data["history"], data["cycles"]
            KM.Logger.PrintInfo("FatigueCrackGrowth", "The analysis continues from {}, after {} steps and {:.6g} cycles.".format(file_name, len(self.history), self.cycles))

    def Run(self):
        self.status = "steps"
        while len(self.history) < self.settings["number_of_steps"]:
            results = self._SolveStep()
            if results is None:
                break
            k = [np.array(front["K"]) for front in results["fronts"]]
            rates = [self.law.CalculateRate(values) for values in k]
            results["rate"] = float(max(rate.max() for rate in rates))
            results["K_EQUIVALENT"] = float(max(self.law.CalculateEquivalent(values).max() for values in k))
            last_rate = self.history[-1]["rate"] if self.history else 0.0
            if last_rate > 0.0 and results["rate"] > 0.0:
                ratio = results["rate"] / last_rate
                self.cycles += self.increment / results["rate"] * ((ratio - 1.0) / math.log(ratio) if abs(ratio - 1.0) > 1.0e-6 else 1.0)
            results["cycles"] = self.cycles
            self.history.append(results)
            if self.settings["echo_level"] > 0:
                KM.Logger.PrintInfo("FatigueCrackGrowth", "Step {}: {:.6g} cycles, maximum K {:.6g}, maximum velocity {:.6g}".format(len(self.history), self.cycles, results["K_EQUIVALENT"], results["rate"]))
            toughness = self.law.fracture_toughness
            if toughness > 0.0 and results["K_EQUIVALENT"] >= toughness:
                self.status = "unstable"
            elif results["rate"] <= 0.0:
                self.status = "threshold"
            elif 0.0 < self.settings["maximum_cycles"] <= self.cycles:
                self.status = "cycles"
            if self.status == "steps":
                self._Extend(results, rates)
            self._Save()
            if self.status != "steps":
                break
        KM.Logger.PrintInfo("FatigueCrackGrowth", "End of the growth: {} ({} steps, {:.6g} cycles).".format(self.status, len(self.history), self.cycles))
        return self.status

    def _Save(self):
        file_name = self.settings["restart_file"]
        if not file_name:
            return
        # The old file is valid until the new one is complete
        with open(file_name + ".tmp", "w") as file:
            json.dump({"cycles" : self.cycles, "crack" : self.crack.ToDict(), "history" : self.history}, file)
        os.replace(file_name + ".tmp", file_name)

    def _SolveStep(self):
        """Solves with another mesh if there is an error, for example with a node of the crack in a bad position"""
        for factor in (1.0, 0.85, 0.7):
            try:
                return self._Solve(factor)
            except (RuntimeError, ValueError) as error:
                KM.Logger.PrintWarning("FatigueCrackGrowth", "The step {} failed with the size {:.4g} in the front: {}".format(len(self.history) + 1, factor * self.front_size, str(error)[:600]))
        self.status = "failed"
        return None

    def _Solve(self, factor):
        step = len(self.history) + 1
        model = KM.Model()
        fronts = []

        def insert_crack(model_part):
            insertion = {"quadratic" : True, "front_size" : factor * self.front_size, "refinement_radius" : 1.2 * self.ring_radii[1]}
            insertion.update(self.settings["insertion"])
            if self.settings["mmg_refinement"]:
                self._RefineWithMmg(model_part, insertion)
                insertion["front_size"] = 0.0
            utility = self.crack.CreateInsertionUtility(model_part, KM.Parameters(json.dumps(insertion)))
            fronts.extend(utility.Insert())
            self.minimum_quality = utility.GetMinimumQuality()

        analysis = _CrackedAnalysis(model, KM.Parameters(self.project_parameters.replace("<step>", str(step))), insert_crack)
        analysis.Initialize()
        if not fronts:
            self.status = "divided"
            return None
        analysis.RunSolutionLoop()
        model_part = analysis._GetSolver().main_model_part
        properties = next(iter(analysis._GetSolver().GetComputingModelPart().Elements)).Properties
        self.law.poisson = properties[KM.POISSON_RATIO]
        names = {**{"front_part" : "CrackFront", "lips_part" : "CrackLips"}, **self.settings["insertion"]}
        results = []
        for number, front in enumerate(fronts):
            crack_settings = {"crack_front_part" : "{}.{}_{}".format(model_part.Name, names["front_part"], number + 1), "crack_lips_part" : "{}.{}".format(model_part.Name, names["lips_part"]),
                              "ring_radii" : self.ring_radii, "smoothing" : self.settings["smoothing"]}
            normals = self.crack._GetFrontBases(front)[0]
            if self.crack.dimension == 2:
                crack_settings["crack_normal"] = normals[0].tolist()
            utility = SMA.CrackFrontUtility(model_part, KM.Parameters(json.dumps(crack_settings)))
            values, points = np.array(utility.Calculate(0, True)), np.array(utility.GetCoordinates())
            # The normal of the utility can be the opposite one
            surface = self.crack.points[self.crack.fronts[front]]
            nearest = [int(np.argmin(np.linalg.norm(surface - point, axis=1))) for point in points]
            sign = np.where(np.sum(np.array(utility.GetNormals()) * normals[nearest], axis=1) < 0.0, -1.0, 1.0)
            values[:, 3] *= sign
            if utility.IsClosed():
                values, points = np.vstack((values, values[:1])), np.vstack((points, points[:1]))
            results.append({"front" : front, "coordinates" : points.tolist(), "G" : values[:, 1].tolist(), "K" : values[:, 2:5].tolist()})
        analysis.Finalize()
        if not all(np.all(np.isfinite(front["K"])) for front in results):
            raise ValueError("The intensity factors are not valid.")
        return {"fronts" : results}

    def _RefineWithMmg(self, model_part, insertion):
        import KratosMultiphysics.MeshingApplication as Meshing
        growth = insertion.get("growth", 0.5)
        fronts = []
        for front in self.crack.fronts:
            points = self.crack.points[front]
            if len(points) > 1:
                s = _abscissas(points)
                points = _interpolate(np.linspace(0.0, s[-1], 2 + int(s[-1] / insertion["front_size"])), s, points)
            fronts.append(points)
        fronts = np.vstack(fronts)
        process_type = Meshing.MmgProcess2D if self.crack.dimension == 2 else Meshing.MmgProcess3D
        # The size comes from the nodes of the old mesh, so several meshes are needed if it is much larger than the one of the front
        for _ in range(6):
            KM.FindNodalHNonHistoricalProcess(model_part).Execute()
            coordinates = np.array(KM.VariableUtils().GetInitialPositionsVector(model_part.Nodes, 3)).reshape(-1, 3)
            is_ready = True
            for node, point in zip(model_part.Nodes, coordinates):
                distance = np.sqrt(np.min(np.sum((fronts - point)**2, axis=1)))
                size = insertion["front_size"] + growth * max(0.0, distance - insertion["refinement_radius"])
                old_size = node.GetValue(KM.NODAL_H)
                is_ready = is_ready and old_size < 2.0 * size
                node.SetValue(Meshing.METRIC_SCALAR, min(size, old_size))
            process_type(model_part, KM.Parameters("""{"echo_level" : 0, "save_external_files" : false, "initialize_entities" : false}""")).Execute()
            if is_ready:
                break

    def _Extend(self, results, rates):
        extensions = []
        for front, rate in zip(results["fronts"], rates):
            points, normals, directions, positions, front_range = self.crack.SampleFront(front["front"], np.array(front["coordinates"]), self.spacing)
            k = np.array(front["K"])
            if self.crack.dimension == 3:
                order = np.argsort(positions, kind="stable")
                samples = np.linspace(0.0, 1.0, len(points))
                k, rate = _interpolate(samples, positions[order], k[order]), np.interp(samples, positions[order], rate[order])
            angles = np.zeros(len(points)) if self.settings["is_planar"] else CalculateKinkAngle(k[:, 0], k[:, 1])
            lengths = self.increment * rate / results["rate"]
            extensions.append((front["front"], points + lengths[:, None] * (np.cos(angles)[:, None] * directions + np.sin(angles)[:, None] * normals), front_range))
        self.crack = self.crack.Extend(extensions, self.extrapolation)
