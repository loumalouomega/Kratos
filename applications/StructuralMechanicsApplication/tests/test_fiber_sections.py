import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.fiber_section_temperature_process import FiberSectionTemperatureProcess
from KratosMultiphysics.StructuralMechanicsApplication.section_properties_solver import SectionPropertiesSolver
from beam_test_utilities import CreateBeam, CreateBeamStrategy, SolveStep


def _create_section(rectangles, size, model=None, moduli=(1.0,), element="Element2D4N"):
    """Mesh of rectangles (y_1, y_2, z_1, z_2, properties id) with a given size of the elements"""
    model = KM.Model() if model is None else model
    mp = model.CreateModelPart("Section")
    mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
    for i, modulus in enumerate(moduli):
        mp.CreateNewProperties(i + 1).SetValue(KM.YOUNG_MODULUS, modulus)
        mp.GetProperties()[i + 1].SetValue(KM.POISSON_RATIO, 0.2)
    nodes = {}

    def get_node(y, z):
        key = (round(y, 9), round(z, 9))
        if key not in nodes:
            nodes[key] = len(nodes) + 1
            mp.CreateNewNode(nodes[key], y, z, 0.0)
        return nodes[key]

    for y1, y2, z1, z2, material in rectangles:
        ny, nz = max(1, round((y2 - y1) / size)), max(1, round((z2 - z1) / size))
        for i in range(ny):
            for j in range(nz):
                a, b = y1 + (y2 - y1) * i / ny, y1 + (y2 - y1) * (i + 1) / ny
                c, d = z1 + (z2 - z1) * j / nz, z1 + (z2 - z1) * (j + 1) / nz
                corners = [(a, c), (b, c), (b, d), (a, d)]
                if element == "Element2D8N": corners += [(0.5 * (a + b), c), (b, 0.5 * (c + d)), (0.5 * (a + b), d), (a, 0.5 * (c + d))]
                mp.CreateNewElement(element, mp.NumberOfElements() + 1, [get_node(*p) for p in corners], mp.GetProperties()[material])
    return model, mp


class TestSectionProperties(KratosUnittest.TestCase):
    def test_rectangles(self):
        square = SectionPropertiesSolver(_create_section([(0.0, 1.0, 0.0, 1.0, 1)], 0.1, element="Element2D8N")[1]).results
        self.assertAlmostEqual(square["torsion_constant"], 0.140577, delta=1.0e-5)
        rectangle = SectionPropertiesSolver(_create_section([(0.0, 1.0, 0.0, 2.0, 1)], 0.1, element="Element2D8N")[1]).results
        self.assertAlmostEqual(rectangle["torsion_constant"], 0.22868 * 2.0, 4)
        for name, value in (("area", 2.0), ("I22", 8.0 / 12.0), ("I33", 2.0 / 12.0), ("I23", 0.0), ("shear_area_y", 5.0 / 3.0), ("shear_area_z", 5.0 / 3.0), ("principal_angle", 0.0), ("shear_coupling", 0.0)):
            self.assertAlmostEqual(rectangle[name], value, delta=1.0e-4 if "shear" in name else 1.0e-9)
        for name in ("centroid", "shear_center"):
            np.testing.assert_allclose(rectangle[name], (0.5, 1.0), atol=1.0e-8)

    def test_rotated_section(self):
        """The constants do not depend on the axes, and the principal angle is the one of the rotation."""
        _, mp = _create_section([(0.0, 0.3, 0.0, 0.05, 1), (0.0, 0.05, 0.05, 0.2, 1)], 0.0125)
        reference = SectionPropertiesSolver(mp).results
        angle = 0.3
        for node in mp.Nodes:
            y, z = node.X0, node.Y0
            node.X0, node.Y0 = y * math.cos(angle) - z * math.sin(angle), y * math.sin(angle) + z * math.cos(angle)
        rotated = SectionPropertiesSolver(mp).results
        for name in ("area", "largest_inertia", "smallest_inertia", "torsion_constant", "warping_constant"):
            self.assertAlmostEqual(rotated[name] / reference[name], 1.0, 8)
        self.assertAlmostEqual(rotated["principal_angle"] - reference["principal_angle"], angle, 8)
        center = reference["shear_center"]
        np.testing.assert_allclose(rotated["shear_center"], (center[0] * math.cos(angle) - center[1] * math.sin(angle), center[0] * math.sin(angle) + center[1] * math.cos(angle)), atol=1.0e-9)

    def test_thin_walled_sections(self):
        """Channel and double T, with the formulas of thin walls."""
        h, b, t = 1.0, 0.5, 0.02
        e = 0.5 * t
        channel = [(-e, e, -0.5 * h + e, 0.5 * h - e, 1)] + [limits + (1,) for s in (-1, 1) for limits in ((-e, e, s * 0.5 * h - e, s * 0.5 * h + e), (e, b, s * 0.5 * h - e, s * 0.5 * h + e))]
        results = SectionPropertiesSolver(_create_section(channel, 0.01)[1]).results
        self.assertAlmostEqual(results["shear_center"][0] / (-3.0 * b**2 / (h + 6.0 * b)), 1.0, delta=0.02)
        self.assertAlmostEqual(results["shear_center"][1], 0.0, 8)
        self.assertAlmostEqual(results["torsion_constant"] / ((h + 2.0 * b) * t**3 / 3.0), 1.0, delta=0.04)
        self.assertAlmostEqual(results["warping_constant"] / (t * b**3 * h**2 / 12.0 * (3.0 * b + 2.0 * h) / (6.0 * b + h)), 1.0, delta=0.03)
        double_t = [(-e, e, -0.5 * h + e, 0.5 * h - e, 1)] + [limits + (1,) for s in (-1, 1) for limits in ((-0.5 * b, -e, s * 0.5 * h - e, s * 0.5 * h + e), (-e, e, s * 0.5 * h - e, s * 0.5 * h + e),
            (e, 0.5 * b, s * 0.5 * h - e, s * 0.5 * h + e))]
        results = SectionPropertiesSolver(_create_section(double_t, 0.01)[1]).results
        np.testing.assert_allclose(results["shear_center"], (0.0, 0.0), atol=1.0e-9)
        self.assertAlmostEqual(results["warping_constant"] / (t * b**3 / 12.0 * h**2 / 2.0), 1.0, delta=0.01)
        # The web takes the vertical shear force
        self.assertAlmostEqual(results["shear_area_z"] / (h * t), 1.0, delta=0.08)

    def test_two_materials(self):
        """A strip with a modulus of 10 is like a width of 10 for the axial force and the bending."""
        composite = SectionPropertiesSolver(_create_section([(-0.5, 0.5, 0.0, 1.0, 1), (-0.5, 0.5, 1.0, 1.1, 2)], 0.05, moduli=(3.0, 30.0))[1], 3.0, 0.2).results
        self.assertAlmostEqual(composite["area"], 2.0, 10)
        center = (0.5 + 1.05) / 2.0
        self.assertAlmostEqual(composite["centroid"][1], center, 10)
        self.assertAlmostEqual(composite["I22"], 1.0 / 12.0 + (center - 0.5)**2 + 0.001 / 12.0 * 10.0 + (center - 1.05)**2, 10)
        same = SectionPropertiesSolver(_create_section([(-0.5, 0.5, 0.0, 1.0, 1), (-0.5, 0.5, 1.0, 1.1, 2)], 0.05, moduli=(6.0, 6.0))[1], 3.0, 0.2).results
        one = SectionPropertiesSolver(_create_section([(-0.5, 0.5, 0.0, 1.0, 1), (-0.5, 0.5, 1.0, 1.1, 2)], 0.05, moduli=(6.0, 6.0))[1]).results
        for name in ("area", "I22", "torsion_constant", "shear_area_y", "warping_constant"): self.assertAlmostEqual(same[name] / one[name], 2.0, 8)


modulus = 2.0e11
width, height = 0.2, 0.3
variables = {"YOUNG_MODULUS" : modulus, "POISSON_RATIO" : 0.25, "DENSITY" : 7850.0, "CROSS_AREA" : width * height, "I22" : width * height**3 / 12.0, "I33" : height * width**3 / 12.0, "IT" : 4.0e-4,
             "AREA_EFFECTIVE_Y" : 0.05, "AREA_EFFECTIVE_Z" : 0.05}
steel = (2, "TrussConstitutiveLaw", {"YOUNG_MODULUS" : modulus, "DENSITY" : 7850.0, "THERMAL_EXPANSION_COEFFICIENT" : 1.2e-5})


def _rectangle_law(divisions, center=(0.0, 0.0), name="FiberSectionConstitutiveLaw"):
    return {"name" : name, "section" : {"patches" : [{"type" : "rectangle", "y" : [center[0] - 0.5 * width, center[0] + 0.5 * width], "z" : [center[1] - 0.5 * height, center[1] + 0.5 * height],
            "divisions" : divisions, "properties_id" : 2}]}}


def _calculate_law(mp, strain):
    """Stress and tangent of the law of the first element"""
    law = mp.GetElement(1).CalculateOnIntegrationPoints(KM.CONSTITUTIVE_LAW, mp.ProcessInfo)[0]
    return _calculate_response(law, mp, strain)


def _calculate_response(law, mp, strain):
    size = law.GetStrainSize()
    values = KM.ConstitutiveLawParameters()
    strain, stress, tangent, F = KM.Vector(strain), KM.Vector(size), KM.Matrix(size, size), KM.Matrix(3, 3)
    options = KM.Flags()
    options.Set(KM.ConstitutiveLaw.COMPUTE_STRESS, True)
    options.Set(KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR, True)
    values.SetOptions(options)
    values.SetStrainVector(strain)
    values.SetStressVector(stress)
    values.SetConstitutiveMatrix(tangent)
    values.SetMaterialProperties(mp.GetProperties()[1])
    values.SetElementGeometry(mp.GetElement(1).GetGeometry())
    values.SetProcessInfo(mp.ProcessInfo)
    law.CalculateMaterialResponseCauchy(values)
    return np.array(values.GetStressVector()), np.array(values.GetConstitutiveMatrix())


class TestFiberSectionLaw(KratosUnittest.TestCase):
    def test_elastic_section(self):
        """The error of the inertia is 1/n^2."""
        for n in (4, 20):
            _, mp, _ = CreateBeam("LinearTimoshenkoBeamElement3D2N", 1.0, variables, _rectangle_law([n, n]), [steel])
            mp.GetElement(1).Initialize(mp.ProcessInfo)
            strain = np.array([1.0e-3, 2.0e-3, -1.0e-3, 3.0e-3, 1.0e-4, 2.0e-4])
            stress, tangent = _calculate_law(mp, strain)
            reference = np.diag([modulus * variables["CROSS_AREA"], 0.4 * modulus * variables["IT"], modulus * variables["I22"] * (1.0 - 1.0 / n**2), modulus * variables["I33"] * (1.0 - 1.0 / n**2),
                                 0.4 * modulus * 0.05, 0.4 * modulus * 0.05])
            np.testing.assert_allclose(tangent, reference, atol=1.0e-9 * reference.max())
            np.testing.assert_allclose(stress, reference @ strain, rtol=1.0e-9)

    def test_shear_settings(self):
        """The values of the law are used instead of the ones of the properties."""
        law = dict(_rectangle_law([2, 2]), shear={"model" : "elastic", "area_y" : 0.01, "area_z" : 0.02, "torsion_constant" : 3.0e-4})
        _, mp, _ = CreateBeam("LinearTimoshenkoBeamElement3D2N", 1.0, variables, law, [steel])
        mp.GetElement(1).Initialize(mp.ProcessInfo)
        _, tangent = _calculate_law(mp, [0.0] * 6)
        np.testing.assert_allclose(np.diag(tangent)[[1, 4, 5]], 0.4 * modulus * np.array([3.0e-4, 0.01, 0.02]))

    def test_patches(self):
        section = {"patches" : [
            {"type" : "circle", "center" : [1.0, 2.0], "radius" : 0.5, "inner_radius" : 0.2, "divisions" : [10, 40], "properties_id" : 2},
            {"type" : "quadrilateral", "points" : [[0.0, 0.0], [2.0, 0.0], [1.0, 1.0], [0.0, 1.0]], "divisions" : [20, 20], "properties_id" : 2}],
            "bars" : [{"start" : [0.0, 0.0], "end" : [0.0, 3.0], "number" : 4, "diameter" : 0.02, "properties_id" : 3, "displaced_properties_id" : 2}, {"y" : 5.0, "z" : 6.0, "area" : 0.01, "properties_id" : 3}],
            "fibers" : [[1.0, 1.0, 0.5, 3]]}
        _, mp, _ = CreateBeam("LinearTimoshenkoBeamElement3D2N", 1.0, variables, {"name" : "FiberSectionConstitutiveLaw", "section" : section}, [steel, (3,) + steel[1:]])
        mp.GetElement(1).Initialize(mp.ProcessInfo)
        fibers = np.array(mp.GetElement(1).CalculateOnIntegrationPoints(KM.CONSTITUTIVE_LAW, mp.ProcessInfo)[0].GetValue(SMA.FIBER_GEOMETRY))
        y, z, area, material = fibers.T
        circle, quadrilateral = slice(0, 400), slice(400, 800)
        self.assertAlmostEqual(area[circle].sum(), math.pi * 0.21, 10)
        self.assertAlmostEqual((area * (y - 1.0)**2)[circle].sum(), math.pi * (0.5**4 - 0.2**4) / 4.0, delta=1.0e-3 * math.pi * 0.06 / 4.0 * 5.0)
        self.assertAlmostEqual(area[quadrilateral].sum(), 1.5, 10)
        self.assertAlmostEqual((area * y)[quadrilateral].sum(), 0.5 + 1.0 / 3.0 * 2.0, 10)
        bars = fibers[800:]
        np.testing.assert_allclose(bars[:8:2, 1], [0.0, 1.0, 2.0, 3.0])
        np.testing.assert_allclose(bars[:8:2, 2] + bars[1:8:2, 2], 0.0)
        np.testing.assert_allclose(bars[8:], [[5.0, 6.0, 0.01, 3.0], [1.0, 1.0, 0.5, 3.0]])

    def test_errors(self):
        for law, message in (({"name" : "FiberSectionConstitutiveLaw", "section" : {}}, "does not have fibres"), ({"name" : "FiberSectionConstitutiveLaw", "section" : {"patches" : [{"type" : "star"}]}}, "star")):
            with self.assertRaisesRegex(Exception, message): CreateBeam("LinearTimoshenkoBeamElement3D2N", 1.0, variables, law, [steel])
        _, mp, _ = CreateBeam("LinearTimoshenkoBeamElement3D2N", 1.0, variables, _rectangle_law([2, 2]), [(7,) + steel[1:]])
        with self.assertRaisesRegex(Exception, "sub properties 2"): mp.GetElement(1).Initialize(mp.ProcessInfo)

    def test_fibers_from_a_mesh(self):
        _, section = _create_section([(0.0, width, 0.0, height, 2)], 0.02, moduli=(1.0, 1.0))
        solver = SectionPropertiesSolver(section)
        settings = solver.CreateFiberSectionSettings(2)
        _, mp, _ = CreateBeam("LinearTimoshenkoBeamElement3D2N", 1.0, variables, _rectangle_law([2, 2]), [steel])
        solver.AssignToProperties(mp.GetProperties()[1])
        for name in ("CROSS_AREA", "I22", "I33"): self.assertAlmostEqual(mp.GetProperties()[1][KM.KratosGlobals.GetVariable(name)] / variables[name], 1.0, 8)
        law = SMA.FiberSectionConstitutiveLaw().Create(settings)
        law.InitializeMaterial(mp.GetProperties()[1], mp.GetElement(1).GetGeometry(), KM.Vector())
        _, tangent = _calculate_response(law, mp, [0.0] * 6)
        reference = np.diag([variables["CROSS_AREA"], 0.4 * solver.results["torsion_constant"], variables["I22"], variables["I33"], 0.4 * solver.results["shear_area_y"], 0.4 * solver.results["shear_area_z"]])
        np.testing.assert_allclose(tangent / modulus, reference, atol=1.0e-10)


class TestBeamsWithFiberSections(KratosUnittest.TestCase):
    length = 2.0
    elements = ("LinearTimoshenkoBeamElement3D2N", "NonLinearTimoshenkoBeamElement3D2N", "LinearTimoshenkoCurvedBeamElement3D3N", "ForceBasedBeamElement3D2N")
    elements_2d = ("LinearTimoshenkoBeamElement2D2N", "NonLinearTimoshenkoBeamElement2D2N", "LinearTimoshenkoBeamElement2D3N", "LinearTimoshenkoCurvedBeamElement2D3N", "ForceBasedBeamElement2D2N")

    def _run(self, element, law, loads=(), direction=(1.0, 0.0, 0.0), number_of_elements=1, body=None, prepare=None, values=variables, tolerance=None):
        model, mp, last = CreateBeam(element, self.length, values, law, [steel], number_of_elements, direction)
        for variable, value in loads: last.SetSolutionStepValue(variable, KM.Array3([float(x) for x in value]))
        if body is not None:
            for node in mp.Nodes: node.SetSolutionStepValue(KM.VOLUME_ACCELERATION, KM.Array3([float(x) for x in body]))
        strategy = CreateBeamStrategy(mp, tolerance=1.0e-9 if tolerance is None else tolerance)
        if prepare is not None: prepare(model, mp)
        self.assertTrue(SolveStep(strategy, mp), element)
        return mp, np.array(list(last.GetSolutionStepValue(KM.DISPLACEMENT)) + list(last.GetSolutionStepValue(KM.ROTATION)))

    def test_eccentric_section(self):
        """The axis is out of the centroid, so the moments give axial displacements. It checks the signs of all the elements."""
        n, center, L = 10, (0.07, 0.11), self.length
        inertia_y, inertia_z = (variables[name] * (1.0 - 1.0 / n**2) for name in ("I22", "I33"))
        moment = np.array([0.0, 2000.0, -3000.0])
        for element in self.elements:
            with self.subTest(element=element):
                # Rows with the axes of the section. The second one of a curved element is in the plane of the curve, and Z if it is straight
                axes = np.array([[1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]]) if "Curved" in element else np.eye(3)
                _, my, mz = axes @ moment
                ky, kz = my / (modulus * inertia_y), mz / (modulus * inertia_z)
                # The centroid does not have strain: e + z k_y - y k_z = 0
                displacement = np.array([-(center[1] * ky - center[0] * kz) * L, 0.5 * kz * L**2, -0.5 * ky * L**2])
                reference = np.concatenate((axes.T @ displacement, axes.T @ np.array([0.0, ky * L, kz * L])))
                # The element with linear functions for the deflection needs several elements, and its residual has more rounding errors
                number, tolerance = (40, 1.0e-6) if "NonLinear" in element else (2, 1.0e-9)
                _, solution = self._run(element, _rectangle_law([n, n], center), [(SMA.POINT_MOMENT, moment)], number_of_elements=number, tolerance=tolerance)
                np.testing.assert_allclose(solution, reference, atol=2.0e-3 * np.abs(reference).max())
        mz = -3000.0
        kz = mz / (modulus * inertia_z)
        for element in self.elements_2d:
            with self.subTest(element=element):
                _, solution = self._run(element, _rectangle_law([n, 1], center, "FiberSectionConstitutiveLaw2D"), [(SMA.POINT_MOMENT, (0.0, 0.0, mz))], number_of_elements=10, tolerance=1.0e-6)
                np.testing.assert_allclose(solution, [center[0] * kz * L, 0.5 * kz * L**2, 0.0, 0.0, 0.0, kz * L], atol=2.0e-3 * abs(kz * L**2))

    def test_directions(self):
        """The same beam in any direction, with forces in the three axes."""
        load = np.array([1.0e5, 2.0e3, -3.0e3])
        R = np.array([[0.36, 0.48, -0.8], [-0.8, 0.6, 0.0], [0.48, 0.64, 0.6]])
        for element in ("LinearTimoshenkoBeamElement3D2N", "NonLinearTimoshenkoBeamElement3D2N", "ForceBasedBeamElement3D2N"):
            with self.subTest(element=element):
                _, reference = self._run(element, _rectangle_law([4, 4], (0.02, 0.03)), [(SMA.POINT_LOAD, load)])

                def prepare(model, mp):
                    SMA.SetCartesianLocalAxesProcess(mp, KM.Parameters('{"cartesian_local_axis" : %s}' % [[float(x) for x in R[:, i]] for i in (0, 1)])).ExecuteInitialize()

                _, solution = self._run(element, _rectangle_law([4, 4], (0.02, 0.03)), [(SMA.POINT_LOAD, R @ load)], direction=R[:, 0], prepare=prepare)
                np.testing.assert_allclose(solution, np.concatenate((R @ reference[:3], R @ reference[3:])), atol=1.0e-7 * np.abs(reference).max())
        # A column from the top to the bottom is parallel to the default second axis
        _, solution = self._run("LinearTimoshenkoBeamElement3D2N", _rectangle_law([4, 4]), [(SMA.POINT_LOAD, (0.0, -1.0e5, 0.0))], direction=(0.0, -1.0, 0.0))
        self.assertAlmostEqual(solution[1] / (-1.0e5 * self.length / (modulus * variables["CROSS_AREA"])), 1.0, 8)

    def test_force_based_element(self):
        """One element is exact in an elastic beam with forces and distributed loads, like the Timoshenko beam with cubic functions."""
        loads = [(SMA.POINT_LOAD, (1.0e5, 2.0e3, -3.0e3)), (SMA.POINT_MOMENT, (500.0, 200.0, -300.0))]
        body = (3.0, 50.0, -70.0)
        for law in ({"name" : "TimoshenkoBeamElasticConstitutiveLaw3D"}, _rectangle_law([4, 4], (0.02, 0.03))):
            mp, solution = self._run("ForceBasedBeamElement3D2N", law, loads, body=body)
            _, reference = self._run("LinearTimoshenkoBeamElement3D2N", law, loads, body=body, number_of_elements=8)
            np.testing.assert_allclose(solution, reference, rtol=5.0e-3)
        # Forces of the sections in equilibrium
        element, L, weight = mp.GetElement(1), self.length, 7850.0 * width * height
        x = np.array([point[0] for point in element.CalculateOnIntegrationPoints(KM.INTEGRATION_COORDINATES, mp.ProcessInfo)])
        x *= L / x[-1]
        get = lambda variable: np.array(element.CalculateOnIntegrationPoints(variable, mp.ProcessInfo))
        np.testing.assert_allclose(get(SMA.AXIAL_FORCE), 1.0e5 + weight * 3.0 * (L - x))
        np.testing.assert_allclose(get(SMA.SHEAR_FORCE_Y), 2.0e3 + weight * 50.0 * (L - x))
        np.testing.assert_allclose(get(SMA.BENDING_MOMENT_Z), -300.0 + 2.0e3 * (L - x) + weight * 25.0 * (L - x)**2)
        np.testing.assert_allclose(get(SMA.BENDING_MOMENT_Y), 200.0 + 3.0e3 * (L - x) + weight * 35.0 * (L - x)**2)
        np.testing.assert_allclose(get(SMA.BENDING_MOMENT_X), 500.0)
        self.assertAlmostEqual(get(KM.INTEGRATION_WEIGHT).sum(), L, 12)
        reaction = mp.GetNode(1).GetSolutionStepValue(KM.REACTION)
        self.assertAlmostEqual(reaction[1] / -(2.0e3 + weight * 50.0 * L), 1.0, 8)

    def test_force_based_element_2d(self):
        law = {"name" : "TimoshenkoBeamElasticConstitutiveLaw"}
        for direction in ((1.0, 0.0, 0.0), (0.6, 0.8, 0.0), (0.0, -1.0, 0.0)):
            _, solution = self._run("ForceBasedBeamElement2D2N", law, [(SMA.POINT_LOAD, (1.0e5, 2.0e3, 0.0))], direction, body=(3.0, 50.0, 0.0))
            _, reference = self._run("LinearTimoshenkoBeamElement2D2N", law, [(SMA.POINT_LOAD, (1.0e5, 2.0e3, 0.0))], direction, 8, body=(3.0, 50.0, 0.0))
            np.testing.assert_allclose(solution, reference, rtol=5.0e-3, atol=1.0e-12)

    def test_mass(self):
        for element, other in (("ForceBasedBeamElement3D2N", "NonLinearTimoshenkoBeamElement3D2N"),):
            matrices = []
            for name in (element, other):
                _, mp, _ = CreateBeam(name, self.length, variables, {"name" : "TimoshenkoBeamElasticConstitutiveLaw3D"}, direction=(0.6, 0.0, 0.8))
                mp.GetElement(1).Initialize(mp.ProcessInfo)
                matrix = KM.Matrix()
                mp.GetElement(1).CalculateMassMatrix(matrix, mp.ProcessInfo)
                matrices.append(np.array(matrix))
            np.testing.assert_allclose(*matrices, atol=1.0e-9 * matrices[0].max())

    def test_plastic_hinge_rule(self):
        """The weights of the ends are the given length, and a polynomial of second order is exact."""
        for order in (1, 2, 5):
            mp, _ = self._run("ForceBasedBeamElement3D2N", {"name" : "TimoshenkoBeamElasticConstitutiveLaw3D"}, values=dict(variables, PLASTIC_HINGE_LENGTH=0.15, INTEGRATION_ORDER=order))
            weights = np.array(mp.GetElement(1).CalculateOnIntegrationPoints(KM.INTEGRATION_WEIGHT, mp.ProcessInfo))
            x = np.array([point[0] for point in mp.GetElement(1).CalculateOnIntegrationPoints(KM.INTEGRATION_COORDINATES, mp.ProcessInfo)])
            self.assertEqual(len(x), order + 4)
            self.assertAlmostEqual(weights[0], 0.15, 12)
            self.assertAlmostEqual(weights[-1], 0.15, 12)
            self.assertAlmostEqual(weights.sum(), self.length, 12)
            self.assertAlmostEqual(weights @ x, self.length**2 / 2.0, 10)
            if order > 1: self.assertAlmostEqual(weights @ x**2, self.length**3 / 3.0, 10)

    def test_heated_beam(self):
        """A linear temperature in the section bends the beam without forces, and a parabolic one also gives stresses in equilibrium."""
        def run(element, temperature, section=False):
            def prepare(model, mp):
                settings = KM.Parameters("""{"model_part_name" : "Beam", "reference_temperature" : 20.0}""")
                if section:
                    _, thermal = _create_section([(0.0, width, 0.0, height, 1)], 0.02, model)
                    for node in thermal.Nodes: node.SetSolutionStepValue(KM.TEMPERATURE, 20.0 + 1000.0 * (node.Y - 0.5 * height))
                    settings.AddString("section_model_part_name", "Section")
                    settings.AddVector("origin", KM.Vector([0.5 * width, 0.5 * height]))
                else:
                    settings.AddString("temperature", temperature)
                mp.ProcessInfo[KM.TIME] = 1.0
                FiberSectionTemperatureProcess(model, settings).ExecuteInitializeSolutionStep()
            mp, solution = self._run(element, _rectangle_law([6, 30]), prepare=prepare, number_of_elements=1 if "Force" in element else 10)
            return mp.GetElement(1).CalculateOnIntegrationPoints(KM.CONSTITUTIVE_LAW, mp.ProcessInfo)[0], solution

        curvature = 1.2e-5 * 1000.0
        for element in ("LinearTimoshenkoBeamElement3D2N", "ForceBasedBeamElement3D2N"):
            for section in (False, True):
                law, solution = run(element, "20.0 + 1000.0 * y * t", section)
                np.testing.assert_allclose(solution, [0.0, 0.0, -0.5 * curvature * self.length**2, 0.0, curvature * self.length, 0.0], atol=1.0e-9)
                self.assertLess(np.abs(np.array(law.GetValue(SMA.FIBER_STRESS))).max(), 1.0e-3)
        law, solution = run("ForceBasedBeamElement3D2N", "20.0 + 100.0 * (y / 0.15)^2")
        fibers, stress = np.array(law.GetValue(SMA.FIBER_GEOMETRY)), np.array(law.GetValue(SMA.FIBER_STRESS))
        self.assertAlmostEqual(solution[0] / (1.2e-5 * 100.0 / 3.0 * self.length), 1.0, delta=2.0e-3)
        self.assertAlmostEqual(stress @ fibers[:, 2], 0.0, delta=1.0e-3)
        # In the centre of the last fibres
        self.assertAlmostEqual(stress.min() / (-modulus * 1.2e-5 * 100.0 * ((29.0 / 30.0)**2 - (1.0 - 1.0 / 900.0) / 3.0)), 1.0, 6)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
