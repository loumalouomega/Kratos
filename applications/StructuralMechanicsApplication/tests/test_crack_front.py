import math
import os

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as kratos_utilities
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.compute_energy_release_rate_process import ComputeEnergyReleaseRateProcess
from test_rotating_body_and_energy import _run, _settings

has_claw = kratos_utilities.CheckIfApplicationsAvailable("ConstitutiveLawsApplication")
if has_claw:
    import KratosMultiphysics.ConstitutiveLawsApplication as CLA


def _graded(half_length, size, number_uniform, growth):
    """Distances from 0 to half_length, with uniform elements near 0 and then larger and larger."""
    values = [size * i for i in range(number_uniform + 1)]
    step = size
    while values[-1] < half_length:
        step *= growth
        values.append(values[-1] + step)
    values = np.array(values)
    uniform = size * number_uniform
    values[values > uniform] = uniform + (values[values > uniform] - uniform) * (half_length - uniform) / (values[-1] - uniform)
    return values


def _crack_coordinates(a, width, size, number_uniform=10, growth=1.25):
    """Coordinates from the centre of the crack to the side, with small elements around the tip at a."""
    inside = a - _graded(a, size, number_uniform, growth)[::-1]
    return np.concatenate((inside[:-1], a + _graded(width - a, size, number_uniform, growth)))


class _Plate:
    """Plate with quadrilaterals and a crack in y = 0. The nodes of the lips are duplicated, and "side" says which one is used."""

    def __init__(self, model_part, xs, ys, is_lip, element, law, quadratic=False, **properties):
        self.model_part = model_part
        values = model_part.CreateNewProperties(1)
        values[KM.YOUNG_MODULUS] = properties.get("young", 2.0e11)
        values[KM.POISSON_RATIO] = properties.get("poisson", 0.3)
        values[KM.DENSITY] = properties.get("density", 7800.0)
        values[KM.CONSTITUTIVE_LAW] = law
        for variable, value in properties.get("others", {}).items():
            values[variable] = value
        self.is_lip = is_lip
        self.nodes = {}
        self.values = values
        factor = 2 if quadratic else 1
        refine = lambda x: np.sort(np.concatenate((x, 0.5 * (x[1:] + x[:-1])))) if quadratic else x
        self.xs, self.ys = refine(np.asarray(xs)), refine(np.asarray(ys))
        self.lips = model_part.CreateSubModelPart("Lips")
        self.front = model_part.CreateSubModelPart("Front")
        offsets = [(0, 0), (2, 0), (2, 2), (0, 2), (1, 0), (2, 1), (1, 2), (0, 1)] if quadratic else [(0, 0), (1, 0), (1, 1), (0, 1)]
        number = 0
        self.elements = {}
        for j in range(0, len(self.ys) - 1, factor):
            side = 1 if self.ys[j] > -1.0e-12 * abs(self.ys[-1]) else -1
            for i in range(0, len(self.xs) - 1, factor):
                number += 1
                self.elements[i, j] = [self.node(i + p, j + q, side) for p, q in offsets]
                model_part.CreateNewElement(element, number, self.elements[i, j], values)

    def node(self, i, j, side):
        x, y = self.xs[i], self.ys[j]
        on_line = abs(y) < 1.0e-12 * abs(self.ys[-1])
        key = (i, j, side if on_line and self.is_lip(x) else 0)
        if key not in self.nodes:
            self.nodes[key] = len(self.nodes) + 1
            self.model_part.CreateNewNode(self.nodes[key], x, y, 0.0)
            if key[2] != 0:
                self.lips.AddNode(self.model_part.GetNode(self.nodes[key]), 0)
        return self.nodes[key]

    def set_front(self, x):
        for node in self.model_part.Nodes:
            if abs(node.X - x) < 1.0e-9 * abs(self.xs[-1]) and abs(node.Y) < 1.0e-12 * abs(self.ys[-1]):
                self.front.AddNode(node, 0)

    def boundary_loads(self, stress):
        """Nodal loads of an uniform stress in the four sides, for elements with four or eight nodes."""
        lumping = [0.5, 0.5] if len(next(iter(self.elements.values()))) == 4 else [1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0]
        step = len(lumping) - 1
        n_x, n_y = len(self.xs) - 1, len(self.ys) - 1
        for coordinates, count, get in ((self.ys, n_y, lambda k, end: (n_x if end else 0, k)), (self.xs, n_x, lambda k, end: (k, n_y if end else 0))):
            axis = 0 if coordinates is self.ys else 1
            for end in (False, True):
                traction = np.array(stress)[:, axis] * (1.0 if end else -1.0)
                for k in range(0, count, step):
                    length = coordinates[k + step] - coordinates[k]
                    for p, weight in enumerate(lumping):
                        i, j = get(k + p, end)
                        load_node(self.model_part, self.node(i, j, 1), weight * length * traction)

    def lip_pressure(self, pressure, condition="LineLoadCondition2D2N"):
        """Pressure in both lips, positive when it opens the crack."""
        values = self.model_part.GetProperties(1)
        number = 0
        middle = int(np.argmin(np.abs(self.ys)))
        for i in range(len(self.xs) - 1):
            if not self.is_lip(0.5 * (self.xs[i] + self.xs[i + 1])):
                continue
            for side in (1, -1):
                if side == -1 and middle == 0:
                    continue
                nodes = [self.node(i, middle, side), self.node(i + 1, middle, side)]
                number += 1
                self.lips.AddNodes([node for node in nodes if not self.lips.HasNode(node)])
                condition_object = self.lips.CreateNewCondition(condition, number, nodes if side == 1 else nodes[::-1], values)
                # The normal of the first one points into the solid
                condition_object.SetValue(KM.PRESSURE, pressure)


def load_node(model_part, node_id, force):
    node = model_part.GetNode(node_id)
    current = model_part.GetNode(node_id).GetValue(SMA.POINT_LOAD)
    node.SetValue(SMA.POINT_LOAD, KM.Array3([current[0] + force[0], current[1] + force[1], current[2]]))


def _create_point_loads(model_part, condition="PointLoadCondition2D1N"):
    number = 100000
    for node in model_part.Nodes:
        force = node.GetValue(SMA.POINT_LOAD)
        if force.norm_2() > 0.0:
            number += 1
            model_part.CreateNewCondition(condition, number, [node.Id], model_part.GetProperties(1))
            node.SetSolutionStepValue(SMA.POINT_LOAD, force)


def _crack_settings(radii, **others):
    settings = KM.Parameters("""{"model_part_name" : "Structure", "crack_front_part" : "Structure.Front", "crack_lips_part" : "Structure.Lips"}""")
    settings.AddValue("ring_radii", KM.Parameters(str([list(ring) for ring in radii])))
    for key, value in others.items():
        settings.AddValue(key, KM.Parameters(value if isinstance(value, str) else str(value).lower()))
    return settings


def _solve(build, crack_settings, apply=None, **settings):
    """Returns the process, after all the steps."""
    process_list = [("compute_energy_release_rate_process", crack_settings.WriteJsonString())]
    analysis, model_part = _run(_settings(settings.pop("end_time", 1.0), settings.pop("time_step", 1.0), processes=process_list, **settings), build, apply)
    process = [process for process in analysis._GetListOfProcesses() if isinstance(process, ComputeEnergyReleaseRateProcess)][0]
    return process, model_part


class TestCrackFrontGeometry(KratosUnittest.TestCase):
    def _create(self, points, quadratic, closed, normal, centre):
        """A ring of hexahedra around the front would be needed for the results, but not for the front."""
        model = KM.Model()
        model_part = model.CreateModelPart("Structure")
        model_part.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
        front, lips = model_part.CreateSubModelPart("Front"), model_part.CreateSubModelPart("Lips")
        properties = model_part.CreateNewProperties(1)
        size = len(points)
        order = [(7 * i) % size for i in range(size)] if math.gcd(7, size) == 1 else list(range(size))
        ids = [order[i] + 1 for i in range(size)]
        for i, point in zip(ids, points):
            front.CreateNewNode(i, *point)
            inner = np.array(point) + 0.1 * (np.array(centre) - point)
            lips.CreateNewNode(i + size, *(inner))
            model_part.CreateNewNode(i + 2 * size, *(np.array(point) + 0.1 * np.array(normal)))
        number = size if closed else size - 1
        for i in range(0, number, 2 if quadratic else 1):
            if quadratic:
                front.CreateNewCondition("LineLoadCondition3D3N", i + 1, [ids[i], ids[(i + 2) % size], ids[i + 1]], properties)
            else:
                front.CreateNewCondition("LineLoadCondition3D2N", i + 1, [ids[i], ids[(i + 1) % size]], properties)
            k = (i + (2 if quadratic else 1)) % size
            model_part.CreateNewElement("SmallDisplacementElement3D4N", i + 1, [ids[i], ids[k], ids[i] + size, ids[i] + 2 * size], properties)
        return model, SMA.CrackFrontUtility(model_part, _crack_settings_without_model([[0.05, 0.15]])), ids

    def _check(self, utility, ids, points, closed):
        found = utility.GetNodeIds()
        self.assertEqual(sorted(found), sorted(ids))
        positions = [ids.index(i) for i in found]
        steps = {(b - a) % len(ids) for a, b in zip(positions[:-1], positions[1:])}
        self.assertIn(steps, ({1}, {len(ids) - 1}))
        self.assertEqual(utility.IsClosed(), closed)
        return np.array(points)[positions]

    def test_straight(self):
        points = [[0.3 * i, 0.0, 0.1 * i] for i in range(8)]
        model, utility, ids = self._create(points, False, False, [0.0, 1.0, 0.0], [1.0e3, 0.0, -3.0e3])
        self._check(utility, ids, points, False)
        self.assertAlmostEqual(utility.GetLength(), 7.0 * math.hypot(0.3, 0.1), 12)
        direction = -np.array([0.1, 0.0, -0.3]) / math.hypot(0.3, 0.1)
        np.testing.assert_allclose(np.array(utility.GetNormals()), np.tile([0.0, 1.0, 0.0], (8, 1)), atol=1.0e-12)
        np.testing.assert_allclose(np.array(utility.GetDirections()), np.tile(direction, (8, 1)), atol=1.0e-9)

    def test_circle_in_an_inclined_plane(self):
        for quadratic in (False, True):
            angles = 2.0 * math.pi * np.arange(60) / 60
            e1, e2 = np.array([1.0, 0.0, 0.0]), np.array([0.0, 0.6, 0.8])
            points = [(2.0 * math.cos(t) * e1 + 2.0 * math.sin(t) * e2).tolist() for t in angles]
            normal = np.cross(e1, e2)
            model, utility, ids = self._create(points, quadratic, True, normal, [0.0, 0.0, 0.0])
            sorted_points = self._check(utility, ids, points, True)
            self.assertAlmostEqual(utility.GetLength(), 120 * 2.0 * math.sin(math.pi / 60), 10)
            normals, directions = np.array(utility.GetNormals()), np.array(utility.GetDirections())
            np.testing.assert_allclose(normals, np.tile(normal if normal[np.argmax(abs(normal))] > 0 else -normal, (60, 1)), atol=1.0e-10)
            np.testing.assert_allclose(directions, sorted_points / 2.0, atol=1.0e-10)
            np.testing.assert_allclose(np.cross(directions, normals), np.array(utility.GetTangents()), atol=1.0e-10)

    def test_ellipse(self):
        a, b, n = 3.0, 1.0, 200
        angles = 0.5 * math.pi * np.arange(n + 1) / n
        points = [[a * math.cos(t), b * math.sin(t), 0.0] for t in angles]
        model, utility, ids = self._create(points, False, False, [0.0, 0.0, 1.0], [0.0, 0.0, 0.0])
        sorted_points = self._check(utility, ids, points, False)
        m = 1.0 - (b / a)**2
        integral = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
        fine = np.linspace(0.0, 0.5 * math.pi, 20001)
        self.assertAlmostEqual(utility.GetLength(), integral(a * np.sqrt(1.0 - m * np.sin(fine)**2), fine), delta=1.0e-4)
        exact = sorted_points / np.array([a * a, b * b, 1.0])
        exact /= np.linalg.norm(exact, axis=1)[:, None]
        np.testing.assert_allclose(np.array(utility.GetDirections()), exact, atol=1.0e-4)

    def test_wrong_fronts(self):
        model = KM.Model()
        model_part = model.CreateModelPart("Structure")
        front, lips = model_part.CreateSubModelPart("Front"), model_part.CreateSubModelPart("Lips")
        properties = model_part.CreateNewProperties(1)
        for i, x in enumerate((0.0, 1.0, 2.0, 3.0)):
            front.CreateNewNode(i + 1, x, 0.0, 0.0)
            lips.CreateNewNode(i + 5, x, -1.0, 0.0)
        model_part.CreateNewNode(9, 0.0, 0.0, 1.0)
        model_part.CreateNewElement("SmallDisplacementElement3D4N", 1, [1, 2, 5, 9], properties)
        front.CreateNewCondition("LineLoadCondition3D2N", 1, [1, 2], properties)
        front.CreateNewCondition("LineLoadCondition3D2N", 2, [3, 4], properties)
        with self.assertRaisesRegex(Exception, "more than one part"):
            SMA.CrackFrontUtility(model_part, _crack_settings_without_model([[0.5, 1.5]]))


def _crack_settings_without_model(radii, **others):
    settings = _crack_settings(radii, **others)
    settings.RemoveValue("model_part_name")
    return settings


class TestCrack2D(KratosUnittest.TestCase):
    """Centre crack, or a part of it, in a plate."""
    young = 2.0e11
    poisson = 0.3

    def _build_half(self, model_part, a, width, height, size, law, element="SmallDisplacementElement2D4N", quadratic=False, loads=None, uniform=10, **properties):
        """Right half of the plate, with the symmetry in x = 0 and both lips."""
        xs = _crack_coordinates(a, width, size, uniform)
        half = _graded(height, size, uniform, 1.25)
        ys = np.concatenate((-half[:0:-1], half))
        plate = _Plate(model_part, xs, ys, lambda x: x < a * (1.0 - 1.0e-9), element, law, quadratic, **properties)
        plate.set_front(a)
        for node in model_part.Nodes:
            if node.X == 0.0:
                node.Fix(KM.DISPLACEMENT_X)
        corner = model_part.GetNode(plate.node(len(plate.xs) - 1, len(plate.ys) // 2, 0))
        corner.Fix(KM.DISPLACEMENT_Y)
        if loads:
            loads(plate)
        return plate

    def _tension(self, stress):
        def loads(plate):
            top = len(plate.ys) - 1
            lumping = [0.5, 0.5] if len(next(iter(plate.elements.values()))) == 4 else [1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0]
            step = len(lumping) - 1
            for j, sign in ((top, 1.0), (0, -1.0)):
                for i in range(0, len(plate.xs) - 1, step):
                    for p, weight in enumerate(lumping):
                        load_node(plate.model_part, plate.node(i + p, j, 1), [0.0, sign * stress * weight * (plate.xs[i + step] - plate.xs[i]), 0.0])
            _create_point_loads(plate.model_part)
        return loads

    def test_centre_crack(self):
        """a = 100 mm, W = 1000 mm and 100 MPa: K_I = 1817.5 MPa sqrt(mm). G does not change with the ring."""
        a, stress = 100.0, 100.0
        reference = stress * math.sqrt(math.pi * a / math.cos(math.pi * a / 1000.0))
        young = 2.0e5
        for quadratic in (False, True):
            for plane_stress in (False, True):
                law = SMA.LinearElasticPlaneStress2DLaw() if plane_stress else SMA.LinearElasticPlaneStrain2DLaw()
                element = "SmallDisplacementElement2D8N" if quadratic else "SmallDisplacementElement2D4N"
                build = lambda model_part: self._build_half(model_part, a, 500.0, 1000.0, 4.0 if quadratic else 2.0, law, element, quadratic, self._tension(stress), young=young)
                process, _ = _solve(build, _crack_settings([[5.0, 15.0], [10.0, 30.0], [20.0, 50.0]]))
                time, results = process.history[-1]
                modulus = young if plane_stress else young / (1.0 - 0.09)
                g, k1, k2, t_stress, irwin = results[:, 0, 1], results[:, 0, 2], results[:, 0, 3], results[:, 0, 5], results[:, 0, 6]
                np.testing.assert_allclose(g, reference**2 / modulus, rtol=0.01)
                np.testing.assert_allclose(k1, reference, rtol=0.01)
                np.testing.assert_allclose(irwin, g, rtol=0.01)
                self.assertLess(np.ptp(g), 0.005 * g.mean())
                self.assertLess(abs(k2).max(), 1.0e-6 * reference)
                np.testing.assert_allclose(t_stress, -stress, rtol=0.06) # It is a bit larger in a plate with this width

    def test_thickness(self):
        """G is for each unit of length of the front. The line loads are not multiplied by the thickness."""
        values = []
        for thickness in (1.0, 0.25):
            def build(model_part):
                self._build_half(model_part, 1.0, 5.0, 5.0, 0.05, SMA.LinearElasticPlaneStress2DLaw(), loads=lambda plate: plate.lip_pressure(1.0e6 * thickness), others={KM.THICKNESS: thickness})
            process, _ = _solve(build, _crack_settings([[0.1, 0.4]]))
            values.append(process.history[-1][1][0, 0])
        np.testing.assert_allclose(values[0], values[1], rtol=1.0e-3, atol=1.0e-3 * abs(values[0]).max())

    def test_lip_pressure(self):
        """Pressure in the lips gives the same as the same tension far away, and the T-stress is also the same, because the difference is an uniform stress normal to the crack."""
        law, a, stress = SMA.LinearElasticPlaneStrain2DLaw, 1.0, 1.0e6
        build = lambda loads: lambda model_part: self._build_half(model_part, a, 6.0, 6.0, 0.03, law(), loads=loads)
        settings = lambda: _crack_settings([[0.05, 0.15], [0.1, 0.4]])
        remote = _solve(build(self._tension(stress)), settings())[0].history[-1][1]
        pressure = _solve(build(lambda plate: plate.lip_pressure(stress)), settings())[0].history[-1][1]
        np.testing.assert_allclose(pressure[:, 0, 1:3], remote[:, 0, 1:3], rtol=5.0e-3)
        np.testing.assert_allclose(pressure[:, 0, 5], remote[:, 0, 5], rtol=0.01)

    def test_inclined_crack(self):
        """37 degrees with a = 1 mm: K_I = 3.57497e6, K_II = 2.69393e6 and G = 100.188. Here the crack is horizontal and the load turns."""
        a, stress, angle = 1.0e-3, 1.0e8, math.radians(37.0)
        normal = np.array([math.sin(angle), math.cos(angle), 0.0])
        tensor = stress * np.outer(normal, normal)
        def build(model_part):
            width = 20.0 * a
            right = _crack_coordinates(a, width, 0.08 * a, 6)
            xs = np.concatenate((-right[:0:-1], right))
            half = _graded(width, 0.08 * a, 6, 1.25)
            ys = np.concatenate((-half[:0:-1], half))
            plate = _Plate(model_part, xs, ys, lambda x: abs(x) < a * (1.0 - 1.0e-9), "SmallDisplacementElement2D8N", SMA.LinearElasticPlaneStress2DLaw(), True)
            plate.set_front(a)
            plate.boundary_loads(tensor)
            _create_point_loads(model_part)
            middle, last = len(plate.ys) // 2, len(plate.xs) - 1
            for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y):
                model_part.GetNode(plate.node(0, middle, 0)).Fix(variable)
            model_part.GetNode(plate.node(last, middle, 0)).Fix(KM.DISPLACEMENT_Y)
        process, _ = _solve(build, _crack_settings([[0.1 * a, 0.3 * a], [0.2 * a, 0.6 * a]], extrapolation_distance=0.2 * a, quarter_points=True))
        for values in process.history[-1][1][:, 0]:
            self.assertAlmostEqual(values[2], 3.57497e6, delta=0.01 * 3.57497e6)
            self.assertAlmostEqual(values[3], 2.69393e6, delta=0.01 * 2.69393e6)
            self.assertAlmostEqual(values[1], 100.188, delta=1.5)
            self.assertAlmostEqual(values[6], values[1], delta=0.01 * values[1])
            # Stress parallel to the crack far away minus the normal one
            self.assertAlmostEqual(values[5], tensor[0, 0] - tensor[1, 1], delta=0.02 * stress)
        extrapolation = process.extrapolation[-1][1][0]
        self.assertAlmostEqual(extrapolation[1], 3.57497e6, delta=0.03 * 3.57497e6)
        self.assertAlmostEqual(extrapolation[2], 2.69393e6, delta=0.03 * 2.69393e6)

    def test_quarter_points(self):
        """In a coarse quadratic mesh the displacement extrapolation is much better with the quarter points."""
        a, stress = 1.0, 1.0e6
        reference = stress * math.sqrt(math.pi * a / math.cos(math.pi * a / 20.0))
        errors = {}
        for quarter_points in (False, True):
            build = lambda model_part: self._build_half(model_part, a, 10.0, 20.0, 0.1, SMA.LinearElasticPlaneStress2DLaw(), "SmallDisplacementElement2D8N", True, self._tension(stress), uniform=3)
            process, _ = _solve(build, _crack_settings([[0.1, 0.3]], extrapolation_distance=0.11, quarter_points=quarter_points))
            errors[quarter_points] = (abs(process.extrapolation[-1][1][0, 1] / reference - 1.0), abs(process.history[-1][1][0, 0, 2] / reference - 1.0))
        self.assertLess(errors[True][0], 0.05)
        self.assertGreater(errors[False][0], 5.0 * errors[True][0])
        self.assertLess(max(errors[False][1], errors[True][1]), 0.01)

    def test_body_force(self):
        """Body force that changes linearly: the same as in a model with finite differences of the energy."""
        size, young = 0.02, 1.0e9
        energies, results = {}, None
        for a in (1.0 - size, 1.0, 1.0 + size):
            def build(model_part):
                xs = np.linspace(0.0, 2.0, 101)
                half = np.linspace(0.0, 1.0, 51)
                plate = _Plate(model_part, xs, np.concatenate((-half[:0:-1], half)), lambda x: x < a - 1.0e-9, "SmallDisplacementElement2D4N", SMA.LinearElasticPlaneStrain2DLaw(), young=young, density=1.0)
                plate.set_front(a)
                for node in model_part.Nodes:
                    node.SetSolutionStepValue(KM.VOLUME_ACCELERATION, KM.Array3([2.0e5 * node.X, 1.0e6 * (node.Y + 0.5 * math.copysign(1.0, node.Y)) * (1.0 + 0.5 * node.X) if node.Y != 0.0 else 0.0, 0.0]))
                    if node.X > 2.0 - 1.0e-9:
                        node.Fix(KM.DISPLACEMENT_X)
                        node.Fix(KM.DISPLACEMENT_Y)
            process, model_part = _solve(build, _crack_settings([[0.1, 0.3], [0.2, 0.6]]))
            # Potential energy: minus the elastic one
            energies[a] = -SMA.ElementResultsUtilities.CalculateIntegral(model_part, KM.STRAIN_ENERGY)
            if a == 1.0:
                results = process.history[-1][1][:, 0]
        keys = sorted(energies)
        reference = -(energies[keys[2]] - energies[keys[0]]) / (2.0 * size)
        np.testing.assert_allclose(results[:, 1], reference, rtol=0.01)
        np.testing.assert_allclose(results[:, 6], results[:, 1], rtol=0.01)

    def test_modal_superposition(self):
        """The sum of all the modes, with the static modal displacements, is the static result."""
        model = KM.Model()
        model_part = model.CreateModelPart("Structure")
        for variable in (KM.DISPLACEMENT, KM.VELOCITY, KM.ACCELERATION, KM.REACTION, KM.VOLUME_ACCELERATION, SMA.POINT_LOAD):
            model_part.AddNodalSolutionStepVariable(variable)
        model_part.ProcessInfo[KM.DOMAIN_SIZE] = 2
        xs, half = np.linspace(0.0, 2.0, 11), np.linspace(0.0, 1.0, 6)
        plate = _Plate(model_part, xs, np.concatenate((-half[:0:-1], half)), lambda x: x < 1.0 - 1.0e-9, "SmallDisplacementElement2D4N", SMA.LinearElasticPlaneStrain2DLaw())
        plate.set_front(1.0)
        for node in model_part.Nodes:
            for variable, reaction in ((KM.DISPLACEMENT_X, KM.REACTION_X), (KM.DISPLACEMENT_Y, KM.REACTION_Y)):
                node.AddDof(variable, reaction)
                if node.X > 2.0 - 1.0e-9:
                    node.Fix(variable)
        number_of_modes = 2 * sum(1 for node in model_part.Nodes if not node.IsFixed(KM.DISPLACEMENT_X))
        eigenvalues = _dense_modes(model_part, number_of_modes)
        utility = SMA.CrackFrontUtility(model_part, _crack_settings_without_model([[0.1, 0.5]]))
        for node in model_part.Nodes:
            node.SetSolutionStepValue(KM.DISPLACEMENT, KM.Array3([0.1, 0.2, 0.0]))
        modes = np.array([np.array(mode)[0] for mode in utility.CalculateModes(KM.Vector(list(eigenvalues)))])
        for node in model_part.Nodes:
            np.testing.assert_allclose(list(node.GetSolutionStepValue(KM.DISPLACEMENT)), [0.1, 0.2, 0.0])
        # Forces that open the crack
        load = 1.0e6
        top, bottom = plate.node(0, 10, 1), plate.node(0, 0, 1)
        modal = np.array([load * (model_part.GetNode(top).GetValue(SMA.EIGENVECTOR_MATRIX)[k, 1] - model_part.GetNode(bottom).GetValue(SMA.EIGENVECTOR_MATRIX)[k, 1]) for k in range(number_of_modes)]) / eigenvalues
        displacements = {node.Id: modal @ np.array([[node.GetValue(SMA.EIGENVECTOR_MATRIX)[k, j] for j in range(2)] for k in range(number_of_modes)]) for node in model_part.Nodes}
        for node in model_part.Nodes:
            node.SetSolutionStepValue(KM.DISPLACEMENT, KM.Array3([*displacements[node.Id], 0.0]))
            node.SetSolutionStepValue(KM.ACCELERATION, KM.Array3([0.0, 0.0, 0.0]))
        static = np.array(utility.Calculate(0, True))[0]
        # The inertia of the modes is the applied load, which is not in the ring
        combined = modal @ modes[:, 2:]
        np.testing.assert_allclose(combined[:2], static[2:4], rtol=0.02, atol=0.02 * abs(static[2]))
        self.assertGreater(static[2], 0.0)

    @KratosUnittest.skipIfApplicationsNotAvailable("ConstitutiveLawsApplication")
    def test_temperature(self):
        """A temperature that only changes with y, in a plate that cannot move in its sides, is the same as its stress in the lips."""
        young, poisson, expansion, a, width, height = 2.0e11, 0.3, 1.0e-5, 0.5, 2.0, 1.0
        temperature = lambda x: -100.0 * (1.0 + 0.5 * x)
        for plane_stress in (False, True):
            # Without the crack and with all the sides fixed there is an equilibrium with stress -E alpha T / (1 - nu) and body force grad(stress), so the energy must be the reference
            law = (lambda: CLA.ThermalLinearPlaneStress()) if plane_stress else (lambda: CLA.ThermalLinearPlaneStrain())
            size, energies = 0.02, {}
            for length in (a - size, a, a + size):
                def build(model_part):
                    half = np.linspace(0.0, height, 51)
                    plate = _Plate(model_part, np.linspace(0.0, width, 101), np.concatenate((-half[:0:-1], half)), lambda x: x < length - 1.0e-9, "SmallDisplacementElement2D4N", law(), young=young, poisson=poisson,
                        others={KM.THERMAL_EXPANSION_COEFFICIENT: expansion, KM.REFERENCE_TEMPERATURE: 0.0})
                    plate.set_front(length)
                    for node in model_part.Nodes:
                        node.SetSolutionStepValue(KM.TEMPERATURE, temperature(node.X))
                        if node.X > width - 1.0e-9 or abs(node.Y) > height - 1.0e-9:
                            node.Fix(KM.DISPLACEMENT_X)
                            node.Fix(KM.DISPLACEMENT_Y)
                process, model_part = _solve(build, _crack_settings([[0.1, 0.25], [0.15, 0.4]]), temperature=True)
                energies[length] = _mechanical_energy(model_part, young, poisson, expansion, plane_stress)
                if length == a:
                    results = process.history[-1][1][:, 0]
            keys = sorted(energies)
            reference = -(energies[keys[2]] - energies[keys[0]]) / (2.0 * size)
            np.testing.assert_allclose(results[:, 1], reference, rtol=0.01)
            np.testing.assert_allclose(results[:, 6], results[:, 1], rtol=0.03)
            self.assertLess(np.ptp(results[:, 5]), 0.03 * abs(results[:, 5]).max())

    def test_penny_crack_axisymmetric(self):
        """Crack with the shape of a coin, a = 2: G = 11.5865 and T = -stress (1 + 2 nu) / 2."""
        a, stress = 2.0, 1.0e6
        build = lambda model_part: self._build_half(model_part, a, 20.0, 20.0, 0.025, SMA.LinearElasticAxisym2DLaw(), "AxisymSmallDisplacementElement2D4N", uniform=16, loads=lambda plate: self._axisymmetric_tension(plate, stress))
        process, _ = _solve(build, _crack_settings([[0.05, 0.2], [0.1, 0.4]]))
        for values in process.history[-1][1][:, 0]:
            self.assertAlmostEqual(values[1], 11.5865, delta=0.01 * 11.5865)
            self.assertAlmostEqual(values[2], 2.0 * stress * math.sqrt(a / math.pi), delta=0.01 * 2.0 * stress * math.sqrt(a / math.pi))
            self.assertAlmostEqual(values[6], values[1], delta=0.01 * values[1])
            self.assertAlmostEqual(values[5], -0.8 * stress, delta=0.05 * stress)

    def _axisymmetric_tension(self, plate, stress):
        top = len(plate.ys) - 1
        for j, sign in ((top, 1.0), (0, -1.0)):
            for i in range(len(plate.xs) - 1):
                r1, r2 = plate.xs[i], plate.xs[i + 1]
                for p, mean in ((0, (2.0 * r1 + r2) / 3.0), (1, (r1 + 2.0 * r2) / 3.0)):
                    load_node(plate.model_part, plate.node(i + p, j, 1), [0.0, sign * stress * math.pi * mean * (r2 - r1), 0.0])
        _create_point_loads(plate.model_part, "PointLoadCondition2D1N")

    def test_finite_strain(self):
        """With large displacements J is minus the change of the potential energy with the size of the crack."""
        young, size = 1.0e3, 0.05
        energies = {}
        for a in (1.0 - size, 1.0, 1.0 + size):
            def build(model_part):
                half = np.linspace(0.0, 2.0, 41)
                plate = _Plate(model_part, half, np.concatenate((-half[:0:-1], half)), lambda x: x < a - 1.0e-9, "TotalLagrangianElement2D4N", SMA.LinearElasticPlaneStrain2DLaw(), young=young)
                plate.set_front(a)
                for node in model_part.Nodes:
                    if node.X == 0.0:
                        node.Fix(KM.DISPLACEMENT_X)
                    if abs(node.Y) > 2.0 - 1.0e-9:
                        node.Fix(KM.DISPLACEMENT_X)
                        node.Fix(KM.DISPLACEMENT_Y)
            def apply(model_part, time):
                for node in model_part.Nodes:
                    if abs(node.Y0) > 2.0 - 1.0e-9:
                        node.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0.2 * time * math.copysign(1.0, node.Y0))
            settings = _crack_settings([[0.1, 0.4], [0.2, 0.7]], accumulated_work=True, finite_strain=True, compute_modes=False, output_file='"test_crack_front.dat"')
            process, model_part = _solve(build, settings, apply, time_step=0.1, nonlinear=True)
            # The displacements are prescribed, so the loads have no potential
            energies[a] = SMA.ElementResultsUtilities.CalculateIntegral(model_part, KM.STRAIN_ENERGY)
            if a == 1.0:
                results = process.history[-1][1][:, 0, 1]
                table = np.loadtxt("test_crack_front.dat")
            kratos_utilities.DeleteFileIfExisting("test_crack_front.dat")
        keys = sorted(energies)
        # The model has the right half, with the two lips, and the length of the front is one
        np.testing.assert_allclose(results, -(energies[keys[2]] - energies[keys[0]]) / (2.0 * size), rtol=0.02)
        self.assertEqual(table.shape, (20, 10))
        np.testing.assert_allclose(table[-2:, 4], results, rtol=1.0e-8)

    @KratosUnittest.skipIfApplicationsNotAvailable("ConstitutiveLawsApplication")
    def test_plasticity(self):
        """J with accumulated work: in elasticity it is G, in the plastic range it is larger and does not change with the ring, and the unloading is detected."""
        def solve(law, stress, others, unload=False, elastic=False):
            def build(model_part):
                self._build_half(model_part, 1.0, 5.0, 5.0, 0.05, law(), "SmallDisplacementBbarElement2D4N" if not elastic else "SmallDisplacementElement2D4N", loads=self._tension(stress), young=2.0e5, others=others)
                self.loads = {node.Id: node.GetValue(SMA.POINT_LOAD)[1] for node in model_part.Nodes}
            def apply(model_part, time):
                factor = min(time, 2.0 - time) if unload else time
                for condition in model_part.Conditions:
                    node = condition.GetNodes()[0]
                    node.SetSolutionStepValue(SMA.POINT_LOAD_Y, factor * self.loads[node.Id])
            return _solve(build, _crack_settings([[0.1, 0.3], [0.2, 0.6], [0.4, 0.9]], accumulated_work=True), apply, end_time=1.5 if unload else 1.0, time_step=0.1, nonlinear=True)[0]

        others = {KM.YIELD_STRESS: 200.0, KM.ISOTROPIC_HARDENING_MODULUS: 2000.0, CLA.EXPONENTIAL_SATURATION_YIELD_STRESS: 200.0, KM.HARDENING_EXPONENT: 1.0}
        elastic = solve(SMA.LinearElasticPlaneStrain2DLaw, 120.0, {}, elastic=True)
        first, last = elastic.history[0][1][:, 0], elastic.history[-1][1][:, 0]
        np.testing.assert_allclose(last[:, 1], last[:, 6], rtol=0.01)
        np.testing.assert_allclose(last[:, 1], 100.0 * first[:, 1], rtol=1.0e-6)
        self.assertLess(elastic.utility.GetNonProportionality(), 1.0e-9)
        plastic = solve(CLA.SmallStrainJ2PlasticityPlaneStrain2DLaw, 120.0, others)
        j = plastic.history[-1][1][:, 0, 1]
        self.assertLess(np.ptp(j), 0.01 * j.mean())
        self.assertGreater(j.min(), 1.05 * last[:, 1].max())
        self.assertLess(plastic.utility.GetNonProportionality(), 0.1)
        unloaded = solve(CLA.SmallStrainJ2PlasticityPlaneStrain2DLaw, 120.0, others, unload=True)
        self.assertGreater(unloaded.utility.GetNonProportionality(), 1.9)


class _Solid:
    """Structured mesh of hexahedra with the directions u, v and w, and a crack in v = 0. "transform" gives the position of a node. If "has_axis", the nodes with u = 0 are the same for all the w."""

    def __init__(self, model_part, us, vs, ws, is_lip, transform, front_u, has_axis=False, closed=False, young=2.0e11, poisson=0.3):
        self.model_part = model_part
        values = model_part.CreateNewProperties(1)
        values[KM.YOUNG_MODULUS] = young
        values[KM.POISSON_RATIO] = poisson
        values[KM.CONSTITUTIVE_LAW] = SMA.LinearElastic3DLaw()
        self.us, self.vs, self.ws = us, vs, ws
        self.is_lip, self.transform, self.has_axis, self.closed = is_lip, transform, has_axis, closed
        self.nodes, self.parameters = {}, {}
        self.lips = model_part.CreateSubModelPart("Lips")
        self.front = model_part.CreateSubModelPart("Front")
        number = 0
        for j in range(len(vs) - 1):
            side = 1 if vs[j] > -1.0e-12 else -1
            for i in range(len(us) - 1):
                for k in range(len(ws) - 1):
                    face = [(i, k), (i + 1, k), (i + 1, k + 1)] + ([] if has_axis and i == 0 else [(i, k + 1)])
                    nodes = [self.node(p, j + q, r, side) for q in (0, 1) for p, r in face]
                    number += 1
                    model_part.CreateNewElement("SmallDisplacementElement3D{}N".format(len(nodes)), number, nodes, values)
        self.front.AddNodes([node for node, (u, v, _) in self.parameters.items() if abs(u - front_u) < 1.0e-9 and abs(v) < 1.0e-9])

    def node(self, i, j, k, side):
        if self.has_axis and i == 0 or self.closed and k == len(self.ws) - 1:
            k = 0
        u, v, w = self.us[i], self.vs[j], self.ws[k]
        on_lip = abs(v) < 1.0e-12 and self.is_lip(u)
        key = (i, j, k, side if on_lip else 0)
        if key not in self.nodes:
            self.nodes[key] = len(self.nodes) + 1
            self.parameters[self.nodes[key]] = (u, v, w)
            self.model_part.CreateNewNode(self.nodes[key], *self.transform(u, v, w))
            if on_lip:
                self.lips.AddNodes([self.nodes[key]])
        return self.nodes[key]


def _asymptotic_displacement(x, y, side, k1, k2, k3, t, young, poisson):
    """Plane strain field around a front, in the local axes, with a T-stress."""
    mu, kappa = young / (2.0 * (1.0 + poisson)), 3.0 - 4.0 * poisson
    r, angle = math.hypot(x, y), (math.pi * side if y == 0.0 and x < 0.0 else math.atan2(y, x))
    c, cosine, half_cosine, half_sine = math.sqrt(r / (2.0 * math.pi)) / (2.0 * mu), math.cos(angle), math.cos(0.5 * angle), math.sin(0.5 * angle)
    strain = t * (1.0 - poisson**2) / young
    return np.array([
        c * (k1 * half_cosine * (kappa - cosine) + k2 * half_sine * (kappa + 2.0 + cosine)) + strain * x,
        c * (k1 * half_sine * (kappa - cosine) - k2 * half_cosine * (kappa - 2.0 + cosine)) - poisson / (1.0 - poisson) * strain * y,
        4.0 * c * k3 * half_sine])


class TestCrack3D(KratosUnittest.TestCase):
    young = 2.0e11
    poisson = 0.3

    def test_modes_in_a_rotated_block(self):
        """The displacement of the asymptotic solution in the boundary gives its intensity factors in all the front, for any position of the crack.

        The direction of the front is Y. The ends of the block have no work: they are fixed in Y with the modes I and II, and in the other directions with the mode III."""
        angle = 0.7
        b, n, t = (np.array(v) for v in ((math.cos(angle), 0.0, math.sin(angle)), (-math.sin(angle), 0.0, math.cos(angle)), (0.0, -1.0, 0.0)))
        np.testing.assert_allclose(np.cross(b, n), t, atol=1.0e-12)
        half = _graded(0.5, 0.04, 5, 1.3)
        line = np.concatenate((-half[:0:-1], half))
        for k1, k2, k3, t_stress in ((3.0e6, 2.0e6, 0.0, 1.0e7), (0.0, 0.0, 2.0e6, 0.0)):
            def build(model_part):
                solid = _Solid(model_part, line, line, np.linspace(0.0, 0.6, 5), lambda u: u < -1.0e-9, lambda u, v, w: u * b + v * n - w * t, 0.0, young=self.young, poisson=self.poisson)
                for (i, j, k, side), number in solid.nodes.items():
                    u, v, _ = solid.parameters[number]
                    fields = _asymptotic_displacement(u, v, side, k1, k2, k3, t_stress, self.young, self.poisson)
                    displacement = fields[0] * b + fields[1] * n + fields[2] * t
                    variables = []
                    if i in (0, len(line) - 1) or j in (0, len(line) - 1):
                        variables = [KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z]
                    elif k in (0, 4):
                        variables = [KM.DISPLACEMENT_Y] if k3 == 0.0 else [KM.DISPLACEMENT_X, KM.DISPLACEMENT_Z]
                    node = model_part.GetNode(number)
                    node.SetSolutionStepValue(KM.DISPLACEMENT, KM.Array3(displacement.tolist()))
                    for variable in variables:
                        node.Fix(variable)
            g = (k1**2 + k2**2) * (1.0 - self.poisson**2) / self.young + (1.0 + self.poisson) * k3**2 / self.young
            scale = max(k1, k2, k3)
            for smoothing in ('{"type" : "legendre", "degree" : 2}', '{"type" : "linear"}', '{"type" : "linear", "number_of_points" : 2}'):
                process, _ = _solve(build, _crack_settings([[0.04, 0.2], [0.08, 0.3]], smoothing=smoothing, extrapolation_distance=0.2, crack_normal=str(n.tolist())), dimension=3)
                results = process.history[-1][1]
                np.testing.assert_allclose(np.diff(results[0, :, 0]), 0.15, rtol=1.0e-9)
                np.testing.assert_allclose(results[:, :, 1], g, rtol=0.04)
                direction = np.sign(np.array(process.utility.GetTangents())[0] @ t)
                for column, value in ((2, k1), (3, k2), (4, direction * k3)):
                    np.testing.assert_allclose(results[:, :, column], value, atol=0.025 * scale)
                np.testing.assert_allclose(results[:, :, 5], t_stress, atol=0.05 * 1.0e7)
                np.testing.assert_allclose(process.extrapolation[-1][1][:, 1:], np.tile([k1, k2, direction * k3], (5, 1)), atol=0.15 * scale)
            np.testing.assert_allclose(np.array(process.utility.GetDirections()), np.tile(b, (5, 1)), atol=1.0e-9)

    def _penny(self, model_part, a, size, number_of_sectors, symmetry, angle=0.5 * math.pi, uniform=6):
        us = _crack_coordinates(a, 8.0 * a, size, uniform, 1.5)
        half = _graded(8.0 * a, size, uniform, 1.5)
        vs = half if symmetry else np.concatenate((-half[:0:-1], half))
        return _Solid(model_part, us, vs, np.linspace(0.0, angle, number_of_sectors + 1), lambda u: u < a * (1.0 - 1.0e-9), lambda u, v, w: (u * math.cos(w), u * math.sin(w), v), a, True, angle > 6.0)

    def test_penny_crack(self):
        """a = 2 and 1 MPa: G = 11.5865 and T = -stress (1 + 2 nu) / 2, with the two kinds of smoothing, and with a closed front."""
        a, stress = 2.0, 1.0e6
        for closed, smoothing in ((False, '{"type" : "legendre", "degree" : 2}'), (False, '{"type" : "linear", "number_of_points" : 4}'), (True, '{"type" : "legendre", "degree" : 1}')):
            sectors = 20 if closed else 8
            def build(model_part):
                solid = self._penny(model_part, a, 0.1 if closed else 0.05, sectors, True, 2.0 * math.pi if closed else 0.5 * math.pi)
                values, number = model_part.GetProperties(1), 0
                top = len(solid.vs) - 1
                for i in range(len(solid.us) - 1):
                    for k in range(sectors):
                        nodes = [solid.node(i, top, k, 1), solid.node(i + 1, top, k, 1), solid.node(i + 1, top, k + 1, 1)] + ([] if i == 0 else [solid.node(i, top, k + 1, 1)])
                        number += 1
                        model_part.CreateNewCondition("SurfaceLoadCondition3D{}N".format(len(nodes)), number, nodes, values).SetValue(SMA.SURFACE_LOAD, KM.Array3([0.0, 0.0, stress]))
                for (i, j, k, _), node_id in solid.nodes.items():
                    node = model_part.GetNode(node_id)
                    if j == 0 and solid.us[i] >= a * (1.0 - 1.0e-9):
                        node.Fix(KM.DISPLACEMENT_Z)
                    if abs(node.X) < 1.0e-9:
                        node.Fix(KM.DISPLACEMENT_X)
                    if abs(node.Y) < 1.0e-9:
                        node.Fix(KM.DISPLACEMENT_Y)
            process, _ = _solve(build, _crack_settings([[0.1, 0.4], [0.2, 0.6]], smoothing=smoothing, symmetry=True), dimension=3)
            self.assertEqual(process.utility.IsClosed(), closed)
            results = process.history[-1][1]
            np.testing.assert_allclose(results[:, :, 1], 11.5865, rtol=0.07 if closed else 0.04) # The energy of a coarse mesh is small
            np.testing.assert_allclose(results[:, :, 2], 2.0 * stress * math.sqrt(a / math.pi), rtol=0.03 if closed else 0.02)
            np.testing.assert_allclose(results[:, :, 6], results[:, :, 1], rtol=0.07 if closed else 0.04)
            np.testing.assert_allclose(results[:, :, 5], -0.8 * stress, rtol=0.12)

    def test_penny_crack_shear(self):
        """Uniform shear: K_II = 4 / (2 - nu) tau sqrt(a / pi) cos(angle) and K_III = 4 (1 - nu) / (2 - nu) tau sqrt(a / pi) sin(angle)."""
        a, stress, nu = 1.0, 1.0e6, self.poisson
        mu = self.young / (2.0 * (1.0 + nu))
        def build(model_part):
            solid = self._penny(model_part, a, 0.06, 8, False)
            for (i, j, k, _), node_id in solid.nodes.items():
                node = model_part.GetNode(node_id)
                if j in (0, len(solid.vs) - 1) or i == len(solid.us) - 1:
                    node.SetSolutionStepValue(KM.DISPLACEMENT_X, stress / mu * node.Z)
                    for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z):
                        node.Fix(variable)
                if abs(node.X) < 1.0e-9:
                    node.Fix(KM.DISPLACEMENT_Y)
                    node.Fix(KM.DISPLACEMENT_Z)
                if abs(node.Y) < 1.0e-9:
                    node.Fix(KM.DISPLACEMENT_Y)
        process, _ = _solve(build, _crack_settings([[0.06, 0.25], [0.12, 0.4]], smoothing='{"type" : "legendre", "degree" : 3}', crack_normal="[0.0, 0.0, 1.0]"), dimension=3)
        factor = 4.0 / (2.0 - nu) * stress * math.sqrt(a / math.pi)
        coordinates, results = np.array(process.utility.GetCoordinates()), process.history[-1][1]
        for ring in results:
            np.testing.assert_allclose(ring[:, 2], 0.0, atol=0.01 * factor)
            np.testing.assert_allclose(ring[:, 3], factor * coordinates[:, 0], atol=0.025 * factor)
            np.testing.assert_allclose(abs(ring[:, 4]), factor * (1.0 - nu) * coordinates[:, 1], atol=0.025 * factor)
            np.testing.assert_allclose(ring[:, 6], ring[:, 1], rtol=0.08)


def _mechanical_energy(model_part, young, poisson, expansion, plane_stress):
    """Integral of half of the stress multiplied by the strain without the thermal one."""
    energy = 0.0
    info = model_part.ProcessInfo
    for element in model_part.Elements:
        stresses = element.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, info)
        weights = SMA.ElementResultsUtilities.CalculateWeights(element, info)
        geometry = element.GetGeometry()
        shape = np.array(geometry.ShapeFunctionsValues())
        temperatures = shape @ [node.GetSolutionStepValue(KM.TEMPERATURE) for node in element.GetNodes()]
        for stress, weight, temperature in zip(stresses, weights, temperatures):
            s_z = 0.0 if plane_stress else poisson * (stress[0] + stress[1]) - young * expansion * temperature
            product = stress[0]**2 + stress[1]**2 + s_z**2 - 2.0 * poisson * (stress[0] * stress[1] + (stress[0] + stress[1]) * s_z) + 2.0 * (1.0 + poisson) * stress[2]**2
            # Energy with the strain of the thickness, which is zero, and works with the thermal one
            energy += 0.5 * weight * product / young
    return energy


def _dense_modes(model_part, number_of_modes):
    """Modes with unit modal mass, with dense matrices."""
    nodes = list(model_part.Nodes)
    index = {node.Id: 2 * i for i, node in enumerate(nodes)}
    size = 2 * len(nodes)
    stiffness, mass = np.zeros((size, size)), np.zeros((size, size))
    info = model_part.ProcessInfo
    for element in model_part.Elements:
        element.Initialize(info)
        lhs, rhs, element_mass = KM.Matrix(), KM.Vector(), KM.Matrix()
        element.CalculateLocalSystem(lhs, rhs, info)
        element.CalculateMassMatrix(element_mass, info)
        rows = np.concatenate([[index[node.Id], index[node.Id] + 1] for node in element.GetNodes()])
        stiffness[np.ix_(rows, rows)] += np.array(lhs)
        mass[np.ix_(rows, rows)] += np.array(element_mass)
    free = [index[node.Id] + j for node in nodes for j in range(2) if not node.IsFixed(KM.DISPLACEMENT_X)]
    factor = np.linalg.cholesky(mass[np.ix_(free, free)])
    inverse = np.linalg.inv(factor)
    eigenvalues, vectors = np.linalg.eigh(inverse @ stiffness[np.ix_(free, free)] @ inverse.T)
    modes = np.zeros((size, len(free)))
    modes[free] = inverse.T @ vectors
    for node in nodes:
        matrix = KM.Matrix(number_of_modes, 2)
        for k in range(number_of_modes):
            for j in range(2):
                matrix[k, j] = modes[index[node.Id] + j, k]
        node.SetValue(SMA.EIGENVECTOR_MATRIX, matrix)
    return eigenvalues[:number_of_modes]


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
