import json
import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as kratos_utilities
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.crack_path_extraction import CrackPathExtraction
from KratosMultiphysics.StructuralMechanicsApplication.crack_path_extraction_process import CrackPathExtractionProcess

from test_phase_field_fracture import _grid, _run_notched_plate, STEEL


def _create_model(xs, ys, kind="triangles", move=0.0):
    """Mesh of a rectangle. The interior nodes can move, so the mesh is not regular"""
    points, cells = _grid(xs, ys)
    generator = np.random.default_rng(3)
    size = xs[1] - xs[0]
    model = KM.Model()
    model_part = model.CreateModelPart("Solid")
    model_part.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
    model_part.ProcessInfo[KM.DOMAIN_SIZE] = 2
    for i, (x, y) in enumerate(points):
        if xs[0] < x < xs[-1] and ys[0] < y < ys[-1]: x, y = (x, y) + move * size * generator.uniform(-1.0, 1.0, 2)
        model_part.CreateNewNode(i + 1, float(x), float(y), 0.0)
    properties = model_part.CreateNewProperties(1)
    number = 0
    for a, b, c, d in np.array(cells) + 1:
        for nodes in ([[a, b, c], [a, c, d]] if kind == "triangles" else [[a, b, c, d]]):
            number += 1
            model_part.CreateNewElement("Element2D{}N".format(len(nodes)), number, [int(i) for i in nodes], properties)
    return model, model_part


def _extract(model_part, field, displacement=None, **settings):
    """"field" and "displacement" are functions of the coordinates"""
    positions = [(node.X0, node.Y0, node.Z0) for node in model_part.Nodes]
    displacements = None if displacement is None else np.array([displacement(*position) for position in positions])
    return CrackPathExtraction(model_part, KM.Parameters(json.dumps(settings))).Execute([field(*position) for position in positions], displacements)


class TestCrackPathExtraction(KratosUnittest.TestCase):

    def test_curved_ridge(self):
        """The position of a curved crack has an error less than a third of the element size. It does not follow the sides of the elements"""
        size, width = 0.05, 0.1
        ridge = lambda x: 1.0 + 0.3 * np.sin(1.5 * x)
        slope = lambda x: 0.45 * np.cos(1.5 * x)
        field = lambda x, y, z: math.exp(-abs(y - ridge(x)) / math.sqrt(1.0 + slope(x)**2) / width)
        for kind in ("triangles", "quadrilaterals"):
            _, model_part = _create_model(np.linspace(0.0, 4.0, 81), np.linspace(0.0, 2.0, 41), kind, 0.25)
            cracks = _extract(model_part, field, smoothing_length=0.2, start_threshold=0.8)
            self.assertEqual(len(cracks), 1)
            x, y = cracks[0].points[:, 0], cracks[0].points[:, 1]
            # Distance to the exact line
            errors = np.abs(y - ridge(x)) / np.sqrt(1.0 + slope(x)**2)
            self.assertLess(errors.max(), size / 3.0)
            # It arrives to both sides of the mesh
            self.assertLess(x.min(), 0.02)
            self.assertGreater(x.max(), 3.98)
            lengths = np.linspace(0.0, 4.0, 1001)
            self.assertAlmostEqual(cracks[0].length / np.trapezoid(np.sqrt(1.0 + slope(lengths)**2), lengths), 1.0, 2)

    def test_several_cracks(self):
        """Two parallel cracks, one of them with its end inside, and a crack with a branch"""
        _, model_part = _create_model(np.linspace(0.0, 4.0, 81), np.linspace(0.0, 2.0, 41), "triangles", 0.2)
        segment = lambda x, y, a, b: np.linalg.norm(np.array([x, y]) - a - np.clip((np.array([x, y]) - a) @ (b - a) / ((b - a) @ (b - a)), 0.0, 1.0) * (b - a))
        exponential = lambda *distances: math.exp(-min(distances) / 0.1)
        a, b, c, d = np.array([0.0, 0.5]), np.array([4.0, 0.5]), np.array([0.0, 1.4]), np.array([2.5, 1.4])
        cracks = _extract(model_part, lambda x, y, z: exponential(segment(x, y, a, b), segment(x, y, c, d)), smoothing_length=0.15)
        self.assertEqual(len(cracks), 2)
        cracks.sort(key=lambda crack: crack.length)
        for crack, length, y in zip(cracks, (2.5, 4.0), (1.4, 0.5)):
            self.assertAlmostEqual(crack.length, length, delta=0.12)
            self.assertLess(np.abs(crack.points[:, 1] - y).max(), 0.05 / 3.0)

        b, d = np.array([4.0, 0.9]), np.array([4.0, 1.7])
        a, c = np.array([0.0, 0.9]), np.array([2.0, 0.9])
        cracks = _extract(model_part, lambda x, y, z: exponential(segment(x, y, a, b), segment(x, y, c, d)), smoothing_length=0.15)
        self.assertEqual(len(cracks), 2)
        cracks.sort(key=lambda crack: crack.length)
        branch, main = cracks
        self.assertAlmostEqual(main.length, 4.0, delta=0.15)
        # One of the ends of the branch is in the other crack
        ends = [branch.points[0], branch.points[-1]]
        self.assertLess(min(np.linalg.norm(end[:2] - d) for end in ends), 0.1)
        self.assertLess(min(min(np.linalg.norm(main.points - end, axis=1)) for end in ends), 0.15)
        self.assertLess(min(np.linalg.norm(end[:2] - c) for end in ends), 0.5)

        # Without damage there are no cracks
        self.assertEqual(_extract(model_part, lambda x, y, z: 0.3, smoothing_length=0.15), [])

    def test_closed_crack(self):
        _, model_part = _create_model(np.linspace(0.0, 2.0, 41), np.linspace(0.0, 2.0, 41), "triangles", 0.2)
        cracks = _extract(model_part, lambda x, y, z: math.exp(-abs(math.hypot(x - 1.0, y - 1.0) - 0.6) / 0.1), smoothing_length=0.15)
        self.assertEqual(len(cracks), 1)
        self.assertAlmostEqual(cracks[0].length / (2.0 * math.pi * 0.6), 1.0, delta=0.02)
        np.testing.assert_allclose(cracks[0].points[0], cracks[0].points[-1])

    def test_opening(self):
        """Band of width l with a uniform strain e, and without strains out of it: the opening is e l, and it is exact if the sides of the band are in the mesh. The coordinates of the mesh can be the deformed ones"""
        width, strain, shear = 0.1, 0.02, 0.01
        _, model_part = _create_model(np.linspace(0.0, 2.0, 81), np.linspace(0.0, 2.0, 81), "quadrilaterals")
        for angle, bound, tolerance in ((0.0, 0.8, 1.0e-6), (0.3, 0.3, 0.05)):
            normal = np.array([math.sin(angle), math.cos(angle)])
            distance = lambda x, y: normal @ np.array([x - 1.0, y - 1.0])
            field = lambda x, y, z: max(0.0, min(1.0, 1.0 - (abs(distance(x, y)) - 0.5 * width) / 0.025))
            jump = strain * normal + shear * np.array([normal[1], -normal[0]])
            displacement = lambda x, y, z: [*(np.clip(distance(x, y), -0.5 * width, 0.5 * width) * jump), 0.0]
            for is_moved in (False, True):
                for node in model_part.Nodes: node.X, node.Y = (1.5 * node.X0 + 3.0, node.Y0 - node.X0) if is_moved else (node.X0, node.Y0)
                moved = [node.X for node in model_part.Nodes]
                cracks = _extract(model_part, field, displacement, smoothing_length=0.15, opening_bound=bound)
                self.assertEqual(len(cracks), 1)
                inside = np.abs(cracks[0].points[:, 0] - 1.0) < 0.9
                np.testing.assert_allclose(np.abs(cracks[0].slidings[inside]), shear * width, rtol=2.0 * tolerance)
                np.testing.assert_allclose(cracks[0].openings[inside], strain * width, rtol=tolerance)
                self.assertEqual(moved, [node.X for node in model_part.Nodes])

    def test_planes(self):
        """Crack surface in a solid: z is the normal of the planes, and y = 1 + z / 2"""
        model = KM.Model()
        model_part = model.CreateModelPart("Solid")
        model_part.ProcessInfo[KM.DOMAIN_SIZE] = 3
        xs, ys, zs = np.linspace(0.0, 2.0, 11), np.linspace(0.0, 2.0, 21), np.linspace(0.0, 1.0, 6)
        shape = (len(xs), len(ys), len(zs))
        index = lambda *position: 1 + int(np.ravel_multi_index(position, shape))
        for i, j, k in np.ndindex(*shape): model_part.CreateNewNode(index(i, j, k), float(xs[i]), float(ys[j]), float(zs[k]))
        properties = model_part.CreateNewProperties(1)
        for number, (i, j, k) in enumerate(np.ndindex(*[n - 1 for n in shape])):
            model_part.CreateNewElement("Element3D8N", number + 1, [index(i + a, j + b, k + c) for c in (0, 1) for a, b in ((0, 0), (1, 0), (1, 1), (0, 1))], properties)
        angle = math.cos(math.atan(0.5))
        field = lambda x, y, z: math.exp(-abs(y - 0.8 - 0.5 * z) * angle / 0.15)
        displacement = lambda x, y, z: [0.0, 0.01 * (y > 0.8 + 0.5 * z), 0.0]
        cracks = _extract(model_part, field, displacement, smoothing_length=0.3, start_threshold=0.7, opening_bound=0.3, planes={"normal" : [0.0, 0.0, 2.0], "number" : 4})
        self.assertEqual(len(cracks), 4)
        for i, crack in enumerate(cracks):
            z = (i + 0.5) / 4.0
            np.testing.assert_allclose(crack.points[:, 2], z, atol=1.0e-12)
            self.assertLess(np.abs(crack.points[:, 1] - 0.8 - 0.5 * z).max(), 0.1 / 3.0)
            self.assertAlmostEqual(crack.length, 2.0, delta=0.05)
            np.testing.assert_allclose(np.abs(crack.openings), 0.01, rtol=1.0e-3)

    def test_process(self):
        """With the values of the nodes, the model part of the results and the file"""
        model, model_part = _create_model(np.linspace(0.0, 2.0, 41), np.linspace(0.0, 1.0, 21))
        for node in model_part.Nodes:
            node.SetValue(KM.TEMPERATURE, math.exp(-abs(node.Y0 - 0.5) / 0.05))
            node.SetSolutionStepValue(KM.DISPLACEMENT, KM.Array3([0.0, 0.003 if node.Y0 > 0.501 else 0.0, 0.0]))
        name = "crack_path_extraction"
        settings = {"model_part_name" : "Solid", "variable_name" : "TEMPERATURE", "variable_location" : "node_non_historical", "output_file_name" : name, "output_interval" : 2, "extraction_settings" :
            {"smoothing_length" : 0.1, "opening_bound" : 0.3}}
        with KratosUnittest.WorkFolderScope(".", __file__):
            try:
                process = CrackPathExtractionProcess(model, KM.Parameters(json.dumps(settings)))
                for step in range(1, 5):
                    model_part.ProcessInfo[KM.STEP], model_part.ProcessInfo[KM.TIME] = step, 0.5 * step
                    if process.IsOutputStep(): process.PrintOutput()
                with open(name + ".json") as file: results = json.load(file)
            finally:
                kratos_utilities.DeleteFileIfExisting(name + ".json")
        self.assertEqual([result["time"] for result in results], [1.0, 2.0])
        self.assertAlmostEqual(results[-1]["cracks"][0]["length"], 2.0, delta=0.05)
        output = model["Cracks"]
        self.assertEqual(output.NumberOfElements(), output.NumberOfNodes() - 1)
        for node in output.Nodes:
            self.assertAlmostEqual(node.Y, 0.5, 6)
            self.assertAlmostEqual(node.GetSolutionStepValue(KM.CRACK_OPENING), 0.003, 9)
            self.assertAlmostEqual(node.GetValue(KM.DISPLACEMENT)[1], 0.003, 9)

    def test_integration_points(self):
        """The value is the strain energy of a law. Only a row of elements has strains"""
        model = KM.Model()
        model_part = model.CreateModelPart("Solid")
        for variable in (KM.DISPLACEMENT, KM.VOLUME_ACCELERATION, KM.REACTION): model_part.AddNodalSolutionStepVariable(variable)
        model_part.ProcessInfo[KM.DOMAIN_SIZE] = 2
        points, cells = _grid(np.linspace(0.0, 2.0, 21), np.linspace(0.0, 1.1, 12))
        for i, (x, y) in enumerate(points): model_part.CreateNewNode(i + 1, float(x), float(y), 0.0).SetSolutionStepValue(KM.DISPLACEMENT, [0.0, 0.01 if y > 0.55 else 0.0, 0.0])
        properties = model_part.CreateNewProperties(1)
        properties[KM.YOUNG_MODULUS], properties[KM.POISSON_RATIO], properties[KM.THICKNESS], properties[KM.DENSITY] = 200.0, 0.0, 1.0, 0.0
        properties[KM.CONSTITUTIVE_LAW] = SMA.LinearElasticPlaneStrain2DLaw()
        for i, cell in enumerate(cells):
            element = model_part.CreateNewElement("SmallDisplacementElement2D4N", i + 1, [j + 1 for j in cell], properties)
            element.Initialize(model_part.ProcessInfo)
        process = CrackPathExtractionProcess(model, KM.Parameters(json.dumps({"model_part_name" : "Solid", "variable_name" : "STRAIN_ENERGY", "extraction_settings" :
            {"smoothing_length" : 0.2, "start_threshold" : 0.4, "end_threshold" : 0.2}})))
        process.PrintOutput()
        self.assertEqual(len(process.cracks), 1)
        np.testing.assert_allclose(process.cracks[0].points[:, 1], 0.55, atol=1.0e-6)
        # The values of the nodes are the half of the one of the elements, 1. The bound is out of the row
        np.testing.assert_allclose(process.cracks[0].values, 0.45, atol=0.06)
        np.testing.assert_allclose(process.cracks[0].openings, 0.01, rtol=1.0e-9)

    def test_errors(self):
        model, model_part = _create_model(np.linspace(0.0, 1.0, 3), np.linspace(0.0, 1.0, 3))
        for settings, message in (({}, "must be positive"), ({"smoothing_length" : 1.0, "end_threshold" : 0.95}, "not larger than"), ({"smoothing_length" : 1.0, "opening_bound" : 1.0}, "between 0 and 1")):
            with self.assertRaisesRegex(Exception, message): _extract(model_part, lambda x, y, z: 1.0, **settings)
        with self.assertRaisesRegex(Exception, "a value for each node"): CrackPathExtraction(model_part, KM.Parameters('{"smoothing_length" : 1.0}')).Execute([1.0])
        with self.assertRaisesRegex(Exception, "\"variable_location\" must be"):
            CrackPathExtractionProcess(model, KM.Parameters('{"model_part_name" : "Solid", "variable_name" : "TEMPERATURE", "variable_location" : "other"}'))


@KratosUnittest.skipIfApplicationsNotAvailable("ConstitutiveLawsApplication")
class TestCrackPathPhaseField(KratosUnittest.TestCase):

    def test_notched_plate(self):
        """Phase field in a notched plate after its rupture. The plate has no load, so the opening is the displacement of its side"""
        length = 0.06
        ys = np.concatenate([np.linspace(0.0, 0.35, 8)[:-1], np.linspace(0.35, 0.65, 21), np.linspace(0.65, 1.0, 8)[1:]])
        points, cells = _grid(np.linspace(0.0, 1.0, 31), ys, (0.5, 0.5))
        solver, results, _ = _run_notched_plate(points, cells, STEEL, {"model" : "AT2", "length_scale" : length, "staggered_tolerance" : 1.0e-3}, [4.0e-3, 8.0e-3, 1.2e-2])
        self.assertLess(results[-1, 1], 0.05 * results[:, 1].max())
        model_part = solver.main_model_part
        settings = {"model_part_name" : "Structure", "variable_name" : "CRACK_PHASE_FIELD", "variable_location" : "node_historical", "extraction_settings" : {"smoothing_length" : length, "minimum_length" : 0.2,
            "opening_width" : 0.3, "opening_bound" : 0.5}}
        process = CrackPathExtractionProcess(solver.model, KM.Parameters(json.dumps(settings)))
        process.PrintOutput()
        self.assertEqual(len(process.cracks), 1)
        crack = process.cracks[0]
        self.assertAlmostEqual(crack.points[:, 0].max(), 1.0, delta=0.01)
        self.assertLess(crack.points[:, 0].min(), 0.52)
        # It is in the row of elements that is broken
        self.assertLess(np.abs(crack.points[crack.points[:, 0] > 0.55, 1] - 0.5).max(), 0.01)
        openings = np.abs(crack.openings[(crack.points[:, 0] > 0.55) & (crack.points[:, 0] < 0.95)])
        np.testing.assert_allclose(openings, 1.2e-2, rtol=0.01)


if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
