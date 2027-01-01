import json
import math
import os

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as kratos_utilities
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.fatigue_crack_growth import CalculateKinkAngle, CrackGrowthLaw, CrackSurface, FatigueCrackGrowth

has_linear_solvers = kratos_utilities.CheckIfApplicationsAvailable("LinearSolversApplication")
if kratos_utilities.CheckIfApplicationsAvailable("MeshingApplication"):
    import KratosMultiphysics.MeshingApplication as Meshing
    has_mmg = hasattr(Meshing, "MmgProcess2D")
else:
    has_mmg = False

PARIS = {"coefficient" : 1.0e-12, "exponent" : 3.0}


def _write_mesh(name, coordinates, get_body=None):
    """Plate of triangles or block of tetrahedra, with a sub model part for each side (X0, X1, Y0...), for some corners and for each material"""
    dimension = len(coordinates)
    shape = [len(values) for values in coordinates]
    index = lambda position: 1 + int(np.ravel_multi_index(position, shape))
    nodes = [[coordinates[d][position[d]] for d in range(dimension)] for position in np.ndindex(*shape)]
    cells, sides = [], {}
    if dimension == 2:
        for i, j in np.ndindex(shape[0] - 1, shape[1] - 1):
            a, b, c, d = index((i, j)), index((i + 1, j)), index((i + 1, j + 1)), index((i, j + 1))
            cells += [(a, b, c), (a, c, d)] if (i + j) % 2 else [(a, b, d), (b, c, d)]
    else:
        for i, j, k in np.ndindex(*[size - 1 for size in shape]):
            corner = lambda c: index((i + (c & 1), j + (c >> 1 & 1), k + (c >> 2 & 1)))
            cells += [(corner(0), corner(p), corner(q), corner(7)) for p, q in ((1, 3), (3, 2), (2, 6), (6, 4), (4, 5), (5, 1))]
    faces = ((0, 1), (1, 2), (2, 0)) if dimension == 2 else ((0, 2, 1), (0, 1, 3), (1, 2, 3), (0, 3, 2))
    node_array = np.array(nodes)
    for axis, letter in enumerate("XYZ"[:dimension]):
        for end in (0, 1):
            sides["{}{}".format(letter, end)] = set((np.flatnonzero(node_array[:, axis] == coordinates[axis][-end]) + 1).tolist())
    conditions = {side : [] for side in sides}
    for cell in cells:
        for face in faces:
            ids = [cell[i] for i in face]
            for side, side_nodes in sides.items():
                if all(i in side_nodes for i in ids):
                    conditions[side].append(ids)
    lines = ["Begin Properties 0", "End Properties", "Begin Nodes"]
    lines += ["{} {!r} {!r} {!r}".format(i + 1, *[float(x) for x in node], *([0.0] if dimension == 2 else [])) for i, node in enumerate(nodes)]
    lines += ["End Nodes", "Begin Elements SmallDisplacementElement{}".format("2D3N" if dimension == 2 else "3D4N")]
    lines += ["{} 0 {}".format(i + 1, " ".join(map(str, cell))) for i, cell in enumerate(cells)]
    lines += ["End Elements", "Begin Conditions {}".format("LineLoadCondition2D2N" if dimension == 2 else "SurfaceLoadCondition3D3N")]
    number, condition_ids = 0, {}
    for side, side_faces in conditions.items():
        condition_ids[side] = []
        for ids in side_faces:
            number += 1
            condition_ids[side].append(number)
            lines.append("{} 0 {}".format(number, " ".join(map(str, ids))))
    lines.append("End Conditions")

    def add_part(part, part_nodes, elements=(), part_conditions=()):
        lines.append("Begin SubModelPart " + part)
        for kind, ids in (("Nodes", sorted(part_nodes)), ("Elements", elements), ("Conditions", part_conditions)):
            lines.extend(["Begin SubModelPart" + kind] + [str(i) for i in ids] + ["End SubModelPart" + kind])
        lines.append("End SubModelPart")
    bodies = {}
    for i, cell in enumerate(cells):
        bodies.setdefault("Body" if get_body is None else get_body(node_array[np.array(cell) - 1].mean(axis=0)), []).append(i + 1)
    for body, elements in bodies.items():
        add_part(body, {node for element in elements for node in cells[element - 1]}, elements)
    for side, ids in condition_ids.items():
        add_part(side, sides[side], (), ids)
    for axis in range(dimension + 1):
        add_part("Corner{}".format(axis), [index(tuple((shape[d] - 1) * (d == axis - 1) for d in range(dimension)))])
    with open(name + ".mdpa", "w") as file:
        file.write("\n".join(lines) + "\n")


def _project_parameters(name, dimension, loads, young=2.0e5, poisson=0.3, bodies=("Body",)):
    """The tractions are given in each side, and the corners are only fixed against the movements of the whole body"""
    materials = [{"model_part_name" : "Structure." + body, "properties_id" : i + 1, "Material" : {"constitutive_law" : {"name" : "LinearElasticPlaneStrain2DLaw" if dimension == 2 else "LinearElastic3DLaw"},
        "Variables" : {"YOUNG_MODULUS" : young, "POISSON_RATIO" : poisson}, "Tables" : {}}} for i, body in enumerate(bodies)]
    with open(name + "_materials.json", "w") as file:
        json.dump({"properties" : materials}, file)
    fixed = [[True] * 3, [False, True, True], [True, False, True]] if dimension == 2 else [[True] * 3, [False, True, True], [False, False, True]]
    fixed = fixed[:2] if dimension == 2 else fixed
    constraints = [{"python_module" : "assign_vector_variable_process", "kratos_module" : "KratosMultiphysics", "Parameters" : {"model_part_name" : "Structure.Corner{}".format(i), "variable_name" : "DISPLACEMENT",
        "constrained" : values, "value" : [0.0 if value else None for value in values], "interval" : [0.0, "End"]}} for i, values in enumerate(fixed)]
    load_processes = [{"python_module" : "assign_vector_variable_to_conditions_process", "kratos_module" : "KratosMultiphysics", "Parameters" : {"model_part_name" : "Structure." + side,
        "variable_name" : "LINE_LOAD" if dimension == 2 else "SURFACE_LOAD", "value" : traction, "interval" : [0.0, "End"]}} for side, traction in loads.items()]
    return {
        "problem_data" : {"problem_name" : name, "parallel_type" : "OpenMP", "echo_level" : 0, "start_time" : 0.0, "end_time" : 1.0},
        "solver_settings" : {"solver_type" : "Static", "model_part_name" : "Structure", "domain_size" : dimension, "echo_level" : 0, "analysis_type" : "linear", "rotation_dofs" : False,
            "model_import_settings" : {"input_type" : "mdpa", "input_filename" : name}, "material_import_settings" : {"materials_filename" : name + "_materials.json"}, "time_stepping" : {"time_step" : 1.1},
            "linear_solver_settings" : {"solver_type" : "LinearSolversApplication.sparse_lu"} if dimension == 2 else {"solver_type" : "amgcl", "tolerance" : 1.0e-8, "max_iteration" : 1000}},
        "processes" : {"constraints" : constraints, "loads" : load_processes}, "output_processes" : {}}


def _read(name):
    model = KM.Model()
    model_part = model.CreateModelPart("Structure")
    KM.ModelPartIO(name).ReadModelPart(model_part)
    return model, model_part


def _insert(model_part, crack, **settings):
    utility = CrackSurface.FromSettings(crack).CreateInsertionUtility(model_part, KM.Parameters(json.dumps(settings)))
    return utility, utility.Insert()


def _measure(entities):
    return sum(entity.GetGeometry().DomainSize() for entity in entities)


def _coordinates(nodes):
    return np.array([[node.X0, node.Y0, node.Z0] for node in nodes])


class _WithMesh(KratosUnittest.TestCase):
    name = "fatigue_crack_growth_mesh"

    def setUp(self):
        self.severity = KM.Logger.GetDefaultOutput().GetSeverity()
        KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
        self.scope = KratosUnittest.WorkFolderScope(".", __file__)
        self.scope.__enter__()

    def tearDown(self):
        for file_name in (".mdpa", ".time", "_materials.json", "_restart.json"):
            kratos_utilities.DeleteFileIfExisting(self.name + file_name)
        self.scope.__exit__(None, None, None)
        KM.Logger.GetDefaultOutput().SetSeverity(self.severity)


class TestCrackInsertion(_WithMesh):
    def _check_connectivity(self, model_part, lips):
        """The boundary of the mesh has to be the old one and the two lips"""
        for element in model_part.Elements:
            self.assertGreater(element.GetGeometry().DomainSize(), 0.0)
        used = {node.Id for element in model_part.Elements for node in element.GetNodes()}
        self.assertEqual(used, {node.Id for node in model_part.Nodes})
        self.assertTrue({node.Id for node in lips.Nodes} <= used)

    def test_plate(self):
        _write_mesh(self.name, [np.linspace(0.0, 10.0, 11)] * 2)
        for points, size, quadratic in (([[-1.0, 4.3], [3.37, 4.9]], 0.0, False), ([[-1.0, 4.3], [3.37, 4.9]], 0.1, True), ([[-1.0, 5.0], [4.0, 5.0]], 0.0, True), ([[-1.0, 5.0], [3.4, 5.0], [5.0, 6.3]], 0.2, False)):
            _, model_part = _read(self.name)
            utility, fronts = _insert(model_part, {"type" : "polyline", "points" : points}, front_size=size, refinement_radius=3.0 * size, quadratic=quadratic, lips_condition="LineLoadCondition2D2N")
            self.assertEqual(fronts, [0])
            lips = model_part.GetSubModelPart("CrackLips")
            self._check_connectivity(model_part, lips)
            self.assertGreater(utility.GetMinimumQuality(), 0.1)
            self.assertAlmostEqual(_measure(model_part.Elements), 100.0, 9)
            front = list(model_part.GetSubModelPart("CrackFront_1").Nodes)
            self.assertEqual(len(front), 1)
            self.assertVectorAlmostEqual(KM.Vector([front[0].X, front[0].Y]), KM.Vector(points[-1]), 9)
            # The two lips have the length of the crack in the body. An angle of the crack can be cut by an element
            segments = [np.array(a) - np.array(b) for a, b in zip(points[1:], points[:-1])]
            length = sum(np.linalg.norm(segment) for segment in segments) - np.linalg.norm(segments[0]) / segments[0][0]
            self.assertAlmostEqual(_measure(lips.Conditions), 2.0 * length, delta=1.0e-9 if len(points) == 2 else 0.1)
            # The normal of the lips goes out of the body, so their sum is zero, and the one of each side has its projection
            upward = sum(condition.GetGeometry().UnitNormal(KM.Vector([0.0, 0.0, 0.0]))[1] * condition.GetGeometry().DomainSize() for condition in lips.Conditions)
            self.assertAlmostEqual(upward, 0.0, 9)
            # The sides have all their nodes, and the mouth has two
            for side, axis, value in (("X0", 0, 0.0), ("X1", 0, 10.0), ("Y0", 1, 0.0), ("Y1", 1, 10.0)):
                part = model_part.GetSubModelPart(side)
                expected = {node.Id for node in model_part.Nodes if abs([node.X, node.Y][axis] - value) < 1.0e-9}
                self.assertEqual({node.Id for node in part.Nodes}, expected)
                self.assertAlmostEqual(_measure(part.Conditions), 10.0, 9)
            mouth = [node for node in lips.Nodes if abs(node.X) < 1.0e-9]
            self.assertEqual(len(mouth), 2)
            self.assertEqual(model_part.GetSubModelPart("Corner0").NumberOfNodes(), 1)
            self.assertEqual(model_part.GetSubModelPart("Body").NumberOfElements(), model_part.NumberOfElements())
            number_of_nodes = 6 if quadratic else 3
            self.assertTrue(all(len(element.GetNodes()) == number_of_nodes for element in model_part.Elements))

    def test_materials_and_values(self):
        """The boundary of the materials does not move, and the old values are interpolated"""
        _write_mesh(self.name, [np.linspace(0.0, 10.0, 11)] * 2, lambda center: "Left" if center[0] < 5.0 else "Right")
        model = KM.Model()
        model_part = model.CreateModelPart("Structure")
        model_part.AddNodalSolutionStepVariable(KM.TEMPERATURE)
        model_part.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
        KM.ModelPartIO(self.name).ReadModelPart(model_part)
        function = lambda x, y: 2.0 * x - 3.0 * y + 1.0
        for node in model_part.Nodes:
            node.SetSolutionStepValue(KM.TEMPERATURE, function(node.X, node.Y))
            node.SetSolutionStepValue(KM.DISPLACEMENT, [function(node.X, node.Y), 0.0, 0.0])
        _insert(model_part, {"type" : "polyline", "points" : [[1.2, 4.1], [8.3, 5.05]], "tips" : ["start", "end"]}, front_size=0.3, refinement_radius=0.5, snapping_ratio=0.0)
        for node in model_part.Nodes:
            self.assertAlmostEqual(node.GetSolutionStepValue(KM.TEMPERATURE), function(node.X, node.Y), 9)
            self.assertAlmostEqual(node.GetSolutionStepValue(KM.DISPLACEMENT_X), function(node.X, node.Y), 9)
        _, model_part = _read(self.name)
        _, fronts = _insert(model_part, {"type" : "polyline", "points" : [[1.2, 4.1], [8.3, 5.05]], "tips" : ["start", "end"]}, front_size=0.3, refinement_radius=0.5)
        self.assertEqual(sorted(fronts), [0, 1])
        for part, sign in (("Left", -1.0), ("Right", 1.0)):
            self.assertAlmostEqual(_measure(model_part.GetSubModelPart(part).Elements), 50.0, 9)
            self.assertGreater(min(sign * (node.X - 5.0) for node in model_part.GetSubModelPart(part).Nodes), -1.0e-9)

    def test_block(self):
        _write_mesh(self.name, [np.linspace(-5.0, 5.0, 6)] * 3)
        # Inside of the body, and with its center in a side
        for center, factor, size, quadratic in (([0.3, 0.1, 0.2], 1.0, 0.6, False), ([0.3, 0.1, 0.0], 1.0, 0.4, True), ([-5.0, 0.1, 0.2], 0.5, 0.4, True)):
            _, model_part = _read(self.name)
            crack = {"type" : "ellipse", "center" : center, "normal" : [0.0, 0.3, 1.0], "major_axis" : [0.0, 1.0, -0.3], "semi_axes" : [2.0, 1.5], "number_of_points" : 90}
            utility, fronts = _insert(model_part, crack, front_size=size, refinement_radius=size, quadratic=quadratic, lips_condition="SurfaceLoadCondition3D3N")
            self.assertEqual(fronts, [0])
            lips = model_part.GetSubModelPart("CrackLips")
            self._check_connectivity(model_part, lips)
            self.assertGreater(utility.GetMinimumQuality(), 0.03)
            self.assertAlmostEqual(_measure(model_part.Elements), 1000.0, 7)
            self.assertAlmostEqual(_measure(lips.Conditions) / (2.0 * factor * math.pi * 3.0), 1.0, delta=0.05)
            # The nodes of the front are in the ellipse, and each one of the other nodes of the lips is there two times
            normal = np.array([0.0, 0.3, 1.0]) / math.sqrt(1.09)
            first = np.array([0.0, 1.0, -0.3]) / math.sqrt(1.09)
            front_ids = {node.Id for node in model_part.GetSubModelPart("CrackFront_1").Nodes}
            front = _coordinates(model_part.GetSubModelPart("CrackFront_1").Nodes) - center
            radii = np.hypot(front @ first / 2.0, front @ np.cross(normal, first) / 1.5)
            self.assertLess(np.abs(front @ normal).max(), 1.0e-9)
            self.assertLess(np.abs(radii - 1.0).max(), 0.05)
            points = np.round(_coordinates([node for node in lips.Nodes if node.Id not in front_ids]), 8)
            self.assertEqual(len(np.unique(points, axis=0)) * 2, len(points))
            for side in ("X0", "X1", "Y0", "Z1"):
                self.assertAlmostEqual(_measure(model_part.GetSubModelPart(side).Conditions), 100.0, 8)

    def test_wrong_cracks(self):
        _write_mesh(self.name, [np.linspace(0.0, 10.0, 11)] * 2)
        for crack, message in (({"type" : "polyline", "points" : [[2.0, 4.3], [6.0, 4.9]]}, "A border of the crack that is not a front is inside of the body"),
                               ({"type" : "polyline", "points" : [[-2.0, 4.3], [-1.0, 4.9]]}, "The crack does not cut the mesh"),
                               ({"type" : "mesh", "points" : [[0.0, 1.0], [2.0, 1.0], [3.0, 2.0]], "cells" : [[0, 1], [1, 2]], "fronts" : [[1]]}, "is not in a border of the crack")):
            _, model_part = _read(self.name)
            with self.assertRaisesRegex(RuntimeError, message):
                _insert(model_part, crack)


class TestCrackGrowthTools(KratosUnittest.TestCase):
    def test_kink_angle(self):
        reference = -math.degrees(2.0 * math.atan(math.sqrt(8.0) / 4.0))
        self.assertAlmostEqual(reference, -70.53, 2)
        self.assertVectorAlmostEqual(KM.Vector(np.degrees(CalculateKinkAngle([0.0, 0.0, 1.0, 0.0], [2.0, -2.0, 0.0, 0.0]))), KM.Vector([reference, -reference, 0.0, 0.0]), 9)
        for k1, k2 in ((1.0, 0.3), (1.0, -0.8), (0.2, 1.0)):
            # It is the largest hoop stress, with the shear equal to zero
            angle = float(CalculateKinkAngle(k1, k2))
            hoop = lambda t: math.cos(t / 2)**2 * (k1 * math.cos(t / 2) - 3.0 * k2 * math.sin(t / 2))
            self.assertAlmostEqual(angle, max(np.linspace(-math.pi / 2, math.pi / 2, 200001), key=hoop), 4)

    def test_growth_laws(self):
        k = np.array([[300.0, 40.0, 0.0], [-10.0, 0.0, 0.0]])
        equivalent = math.hypot(300.0, 40.0)
        rate = lambda **settings: CrackGrowthLaw({**PARIS, **settings}, 0.3).CalculateRate(k)[0]
        self.assertAlmostEqual(rate() / (1.0e-12 * equivalent**3), 1.0, 12)
        self.assertAlmostEqual(rate(load_ratio=0.5) / (1.0e-12 * (0.5 * equivalent)**3), 1.0, 12)
        self.assertAlmostEqual(rate(load_ratio=-1.0) / (1.0e-12 * equivalent**3), 1.0, 12)
        self.assertAlmostEqual(rate(type="walker", load_ratio=0.5, walker_exponent=0.5) / (1.0e-12 * (math.sqrt(0.5) * equivalent)**3), 1.0, 12)
        self.assertAlmostEqual(rate(type="forman", load_ratio=0.5, fracture_toughness=1000.0) / (1.0e-12 * (0.5 * equivalent)**3 / (500.0 - 0.5 * equivalent)), 1.0, 12)
        self.assertAlmostEqual(rate(equivalent="tanaka") / (1.0e-12 * (300.0**4 + 8.0 * 40.0**4)**0.75), 1.0, 12)
        self.assertEqual(rate(threshold=400.0), 0.0)
        self.assertEqual(CrackGrowthLaw(PARIS).CalculateRate(k)[1], 0.0)
        for settings in ({"type" : "other"}, {"coefficient" : 0.0}, {"type" : "forman"}, {"wrong" : 1.0}):
            with self.assertRaises(ValueError):
                CrackGrowthLaw({**PARIS, **settings})

    def test_extension_of_circles(self):
        """A circle with an uniform growth is still a circle, also if only a part of it is in the body"""
        normal = np.array([0.3, -0.2, 1.0]) / math.sqrt(1.13)
        crack = CrackSurface.FromSettings({"type" : "ellipse", "center" : [1.0, 2.0, 3.0], "normal" : normal.tolist(), "semi_axes" : [2.0, 2.0], "number_of_points" : 100})
        center = np.array([1.0, 2.0, 3.0])
        circle = crack.points[:100]
        for nodes, is_loop in ((np.vstack((circle[30:], circle[:31])), True), (np.vstack((circle[30:], circle[:31]))[::-1], True), (np.vstack((circle[80:], circle[:30])), False), (circle[10:60][::-1], False)):
            surface, front_nodes = crack, nodes
            for step in range(3):
                points, normals, directions, positions, front_range = surface.SampleFront(0, front_nodes, 0.2)
                self.assertTrue(np.all(np.diff(positions) > 0.0) and positions[0] == 0.0 and abs(positions[-1] - 1.0) < 1.0e-12)
                self.assertLess(np.abs(np.abs(normals @ normal) - 1.0).max(), 1.0e-9)
                self.assertLess(np.linalg.norm(directions - (points - center) / np.linalg.norm(points - center, axis=1)[:, None], axis=1).max(), 0.02)
                new_points = points + 0.3 * directions
                surface = surface.Extend([(0, new_points, front_range)], 0.5)
                front_nodes = new_points
                self.assertLess(np.abs(np.linalg.norm(new_points - center, axis=1) - 2.3 - 0.3 * step).max(), 0.01)
                self.assertEqual(surface.fronts[0][0] == surface.fronts[0][-1], is_loop)
            # All the triangles have the same orientation, and the new area is the one of the ring
            triangles = surface.points[surface.cells]
            areas = 0.5 * np.cross(triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0]) @ normal
            self.assertGreater(areas.min() * np.sign(areas.sum()), 0.0)
            if is_loop:
                self.assertAlmostEqual(abs(areas.sum()) / (math.pi * 2.9**2), 1.0, delta=0.01)

    def test_wrong_settings(self):
        for settings in ({"type" : "other"}, {"type" : "polyline", "points" : [[0.0, 0.0]]}, {"type" : "polyline", "points" : [[0.0, 0.0], [1.0, 0.0]], "tips" : ["middle"]}):
            with self.assertRaises(ValueError):
                CrackSurface.FromSettings(settings)
        good = {"project_parameters" : {}, "crack" : {"type" : "polyline", "points" : [[0.0, 0.0], [1.0, 0.0]]}, "growth_law" : PARIS, "maximum_increment" : 1.0}
        FatigueCrackGrowth(good)
        for change in ({"maximum_increment" : 0.0}, {"crack" : None}, {"other" : 1}):
            with self.assertRaises(ValueError):
                FatigueCrackGrowth({**good, **change})


@KratosUnittest.skipUnless(has_linear_solvers, "It needs the LinearSolversApplication")
class TestFatigueCrackGrowth(_WithMesh):
    def _plate(self, loads, half_width=100.0, divisions=15):
        _write_mesh(self.name, [np.linspace(-half_width, half_width, divisions)] * 2)
        return _project_parameters(self.name, 2, loads)

    def _run(self, parameters, crack, **settings):
        growth = FatigueCrackGrowth({"project_parameters" : parameters, "crack" : crack, "growth_law" : PARIS, "echo_level" : 0, **settings})
        growth.Run()
        return growth

    def test_cycles_of_a_centre_crack(self):
        """From 1 mm to 10 mm with 100 MPa: 245593 cycles in an infinite plate"""
        parameters = self._plate({"Y0" : [0.0, -100.0, 0.0], "Y1" : [0.0, 100.0, 0.0]})
        crack = {"type" : "polyline", "points" : [[-1.0, 0.0], [1.0, 0.0]], "tips" : ["start", "end"]}
        growth = self._run(parameters, crack, maximum_increment=0.5, number_of_steps=19, ring_radii=[0.3, 0.8], front_size=0.15)
        self.assertEqual(growth.status, "steps")
        reference = 2.0 / (1.0e-12 * (100.0 * math.sqrt(math.pi))**3) * (1.0 - 1.0 / math.sqrt(10.0))
        self.assertAlmostEqual(reference, 245593.0, delta=1.0)
        for i, step in enumerate(growth.history):
            for front in step["fronts"]:
                a = 1.0 + 0.5 * i
                self.assertVectorAlmostEqual(KM.Vector(np.abs(front["coordinates"][0])), KM.Vector([a, 0.0, 0.0]), 6)
                # The width and the height increase it a little
                self.assertAlmostEqual(front["K"][0][0] / (100.0 * math.sqrt(math.pi * a / math.cos(math.pi * a / 200.0))), 1.0, delta=0.01)
                self.assertLess(abs(front["K"][0][1]), 1.0e-6 * front["K"][0][0])
        self.assertAlmostEqual(growth.cycles / reference, 1.0, delta=0.01)

    def test_kink_in_mode_two(self):
        """Tension and compression in the directions of the sides are a shear in the crack at 45 degrees"""
        parameters = self._plate({"X0" : [100.0, 0.0, 0.0], "X1" : [-100.0, 0.0, 0.0], "Y0" : [0.0, -100.0, 0.0], "Y1" : [0.0, 100.0, 0.0]})
        c = 5.0 / math.sqrt(2.0)
        growth = self._run(parameters, {"type" : "polyline", "points" : [[-c, -c], [c, c]], "tips" : ["start", "end"]}, maximum_increment=1.0, number_of_steps=3)
        for front in growth.history[0]["fronts"]:
            self.assertAlmostEqual(abs(front["K"][0][1]) / (100.0 * math.sqrt(5.0 * math.pi)), 1.0, delta=0.01)
            self.assertLess(abs(front["K"][0][0]), 2.0)
        end = [next(np.array(front["coordinates"][0][:2]) for front in step["fronts"] if front["front"] == 1) for step in growth.history]
        direction = end[1] - end[0]
        self.assertAlmostEqual(np.linalg.norm(direction), 1.0, 6)
        # The new direction is at 70.53 degrees of the old one, to the side with less compression
        self.assertAlmostEqual(math.degrees(math.atan2(direction[1], direction[0])), 45.0 - 70.53, delta=0.6)
        # In this direction there is almost no K_II
        for front in growth.history[1]["fronts"]:
            self.assertLess(abs(front["K"][0][1]), 0.02 * front["K"][0][0])
        # With the same mesh in both sides the crack has a point of symmetry
        other = [next(np.array(front["coordinates"][0][:2]) for front in step["fronts"] if front["front"] == 0) for step in growth.history]
        for a, b in zip(end, other):
            self.assertLess(np.linalg.norm(a + b), 0.02)

    def test_edge_crack_with_kink_and_rupture(self):
        """The crack crosses the plate. It is the fracture toughness, or the lack of a front, what stops it"""
        loads = {"Y0" : [0.0, -100.0, 0.0], "Y1" : [0.0, 100.0, 0.0]}
        parameters = self._plate(loads, 20.0, 9)
        crack = {"type" : "polyline", "points" : [[-25.0, 2.0], [-12.0, 0.0]]}
        growth = self._run(parameters, crack, maximum_increment=3.0, number_of_steps=50)
        self.assertEqual(growth.status, "divided")
        y = [step["fronts"][0]["coordinates"][0][1] for step in growth.history]
        self.assertLess(np.ptp(y), 2.5)
        self.assertTrue(all(b["K_EQUIVALENT"] > a["K_EQUIVALENT"] for a, b in zip(growth.history[1:-2], growth.history[2:-1])))
        toughness = 0.5 * (growth.history[3]["K_EQUIVALENT"] + growth.history[4]["K_EQUIVALENT"])
        growth = self._run(parameters, crack, maximum_increment=3.0, number_of_steps=50, growth_law={**PARIS, "fracture_toughness" : toughness})
        self.assertEqual((growth.status, len(growth.history)), ("unstable", 5))
        growth = self._run(parameters, crack, maximum_increment=3.0, number_of_steps=50, growth_law={**PARIS, "threshold" : toughness})
        self.assertEqual((growth.status, len(growth.history)), ("threshold", 1))
        growth = self._run(parameters, crack, maximum_increment=3.0, number_of_steps=50, maximum_cycles=1.0)
        self.assertEqual((growth.status, len(growth.history)), ("cycles", 2))

    def test_restart_and_failure(self):
        parameters = self._plate({"Y0" : [0.0, -100.0, 0.0], "Y1" : [0.0, 100.0, 0.0]}, 20.0, 9)
        crack = {"type" : "polyline", "points" : [[-25.0, 2.0], [-12.0, 0.0]]}
        reference = self._run(parameters, crack, maximum_increment=2.0, number_of_steps=4)
        file_name = self.name + "_restart.json"
        self._run(parameters, crack, maximum_increment=2.0, number_of_steps=2, restart_file=file_name)
        growth = self._run(parameters, crack, maximum_increment=2.0, number_of_steps=4, restart_file=file_name)
        self.assertEqual(len(growth.history), 4)
        self.assertAlmostEqual(growth.cycles / reference.cycles, 1.0, 12)
        self.assertVectorAlmostEqual(KM.Vector(growth.crack.points.ravel()), KM.Vector(reference.crack.points.ravel()), 12)
        # An error in the next step does not lose the results
        os.rename(self.name + ".mdpa", self.name + "_old.mdpa")
        KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.ERROR if hasattr(KM.Logger.Severity, "ERROR") else KM.Logger.Severity.WARNING)
        try:
            growth = self._run(parameters, crack, maximum_increment=2.0, number_of_steps=6, restart_file=file_name)
        finally:
            os.rename(self.name + "_old.mdpa", self.name + ".mdpa")
        self.assertEqual((growth.status, len(growth.history)), ("failed", 4))
        growth = self._run(parameters, crack, maximum_increment=2.0, number_of_steps=5, restart_file=file_name)
        self.assertEqual((growth.status, len(growth.history)), ("steps", 5))

    def _block(self):
        _write_mesh(self.name, [np.linspace(-50.0, 50.0, 9)] * 3)
        return _project_parameters(self.name, 3, {"Z0" : [0.0, 0.0, -100.0], "Z1" : [0.0, 0.0, 100.0]})

    def test_ellipse_becomes_a_circle(self):
        parameters = self._block()
        crack = {"type" : "ellipse", "center" : [1.0, 2.0, 0.0], "normal" : [0.0, 0.0, 1.0], "major_axis" : [1.0, 0.0, 0.0], "semi_axes" : [8.0, 4.0]}
        growth = self._run(parameters, crack, maximum_increment=2.0, number_of_steps=3, is_planar=True, front_size=1.0, ring_radii=[0.8, 2.2])
        # K = stress sqrt(pi b) / E(k) (sin^2 + (b/a)^2 cos^2)^(1/4)
        integral = np.mean(np.sqrt(1.0 - 0.75 * np.sin(np.linspace(0.0, 0.5 * math.pi, 10000))**2)) * 0.5 * math.pi
        front = growth.history[0]["fronts"][0]
        points, k = np.array(front["coordinates"]) - [1.0, 2.0, 0.0], np.array(front["K"])
        sine, cosine = points[:, 1] / 4.0, points[:, 0] / 8.0
        reference = 100.0 * math.sqrt(4.0 * math.pi) / integral * (sine**2 + 0.25 * cosine**2)**0.25
        self.assertLess(np.abs(k[:, 0] / reference - 1.0).max(), 0.04)
        ratios = []
        for step in growth.history:
            points = np.array(step["fronts"][0]["coordinates"]) - [1.0, 2.0, 0.0]
            self.assertLess(np.abs(points[:, 2]).max(), 1.0e-9)
            ratios.append(np.ptp(points[:, 0]) / np.ptp(points[:, 1]))
        self.assertAlmostEqual(np.ptp(points[:, 1]), 16.0, delta=0.15)
        self.assertTrue(ratios[0] > ratios[1] > ratios[2])
        self.assertLess(ratios[2], 1.27)

    def test_surface_crack_with_kink(self):
        """Crack with the shape of a half coin and an inclination of 30 degrees. In the deepest point it turns to the normal of the tension"""
        parameters = self._block()
        angle = math.radians(30.0)
        crack = {"type" : "ellipse", "center" : [-50.0, 0.5, 1.0], "normal" : [-math.sin(angle), 0.0, math.cos(angle)], "semi_axes" : [8.0, 8.0]}
        growth = self._run(parameters, crack, maximum_increment=3.0, number_of_steps=2, front_size=1.2, ring_radii=[0.9, 2.7])
        self.assertEqual(growth.status, "steps")
        first, second = (np.array(step["fronts"][0]["coordinates"]) for step in growth.history)
        for points in (first, second):
            self.assertAlmostEqual(points[0, 0], -50.0, 9)
            self.assertAlmostEqual(points[-1, 0], -50.0, 9)
        deepest = [points[np.argmax(points[:, 0])] for points in (first, second)]
        k = np.array(growth.history[0]["fronts"][0]["K"])[np.argmax(first[:, 0])]
        direction = deepest[1] - deepest[0]
        new_angle = math.atan2(direction[2], direction[0])
        # As in a plate, K_I and K_II are near the ones of the components of the stress
        self.assertAlmostEqual(new_angle, angle - abs(float(CalculateKinkAngle(k[0], k[1]))), delta=math.radians(4.0))
        self.assertLess(new_angle, math.radians(0.0))
        self.assertGreater(new_angle, math.radians(-20.0))

    @KratosUnittest.skipUnless(has_mmg, "It needs the MeshingApplication with MMG")
    def test_mmg_refinement(self):
        parameters = self._plate({"Y0" : [0.0, -100.0, 0.0], "Y1" : [0.0, 100.0, 0.0]})
        c = 5.0 / math.sqrt(2.0)
        crack = {"type" : "polyline", "points" : [[-c, -c], [c, c]], "tips" : ["start", "end"]}
        results = [self._run(parameters, crack, maximum_increment=1.0, number_of_steps=2, mmg_refinement=mmg).history for mmg in (False, True)]
        for a, b in zip(*results):
            for front, other in zip(sorted(a["fronts"], key=lambda x: x["front"]), sorted(b["fronts"], key=lambda x: x["front"])):
                self.assertLess(np.linalg.norm(np.array(front["K"]) - other["K"]), 0.01 * np.linalg.norm(front["K"]))
                self.assertLess(np.linalg.norm(np.array(front["coordinates"]) - other["coordinates"]), 0.01)


if __name__ == "__main__":
    KratosUnittest.main()
