import json
import math
import os
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.kratos_utilities as kratos_utilities
from KratosMultiphysics.StructuralMechanicsApplication.periodic_cell_homogenization import PeriodicCellHomogenization
from KratosMultiphysics.StructuralMechanicsApplication.local_field_recovery_process import LocalFieldRecoveryProcess

CORNERS = {2 : [(0, 0), (2, 0), (2, 2), (0, 2)], 3 : [(0, 0, 0), (2, 0, 0), (2, 2, 0), (0, 2, 0), (0, 0, 2), (2, 0, 2), (2, 2, 2), (0, 2, 2)]}
MIDDLES = {2 : [(1, 0), (2, 1), (1, 2), (0, 1)], 3 : [(1, 0, 0), (2, 1, 0), (1, 2, 0), (0, 1, 0), (0, 0, 1), (2, 0, 1), (2, 2, 1), (0, 2, 1), (1, 0, 2), (2, 1, 2), (1, 2, 2), (0, 1, 2)]}


def _create_cell(coordinates, get_material, materials, quadratic=False, distort=None, model=None, name="Cell", law=None):
    """Structured mesh. get_material(centre) is the number of the properties, or 0 in the voids. distort(x) is the new position of the nodes"""
    model = model or KM.Model()
    model_part = model.CreateModelPart(name)
    for variable in (KM.DISPLACEMENT, KM.REACTION, KM.VOLUME_ACCELERATION, KM.TEMPERATURE): model_part.AddNodalSolutionStepVariable(variable)
    dimension = len(coordinates)
    model_part.ProcessInfo[KM.DOMAIN_SIZE] = dimension
    for index, values in enumerate(materials, 1):
        properties = model_part.CreateNewProperties(index)
        for key, value in values.items(): properties[KM.KratosGlobals.GetVariable(key)] = value
        properties[KM.CONSTITUTIVE_LAW] = law() if law else SMA.LinearElastic3DLaw() if dimension == 3 else SMA.LinearElasticPlaneStrain2DLaw()
    step = 1 if quadratic else 2
    shape = [2 * len(x) - 1 for x in coordinates]
    get_id = lambda index: int(np.ravel_multi_index(tuple(index), shape)) + 1
    get_coordinate = lambda k, i: float(coordinates[k][i // 2] if i % 2 == 0 else 0.5 * (coordinates[k][i // 2] + coordinates[k][i // 2 + 1]))
    names = "SmallDisplacementElement{}D{}N".format(dimension, {2 : 4, 3 : 8}[dimension] if not quadratic else {2 : 8, 3 : 20}[dimension])
    offsets = CORNERS[dimension] + (MIDDLES[dimension] if quadratic else [])
    elements, used = [], {}
    for index in np.ndindex(*[len(x) - 1 for x in coordinates]):
        centre = [0.5 * (coordinates[k][index[k]] + coordinates[k][index[k] + 1]) for k in range(dimension)]
        material = get_material(centre)
        if material == 0: continue
        nodes = [tuple(2 * np.array(index) + offset) for offset in offsets]
        for node in nodes: used[get_id(node)] = node
        elements.append(([get_id(node) for node in nodes], material))
    for identifier, node in sorted(used.items()):
        x = np.array([get_coordinate(k, node[k]) for k in range(dimension)] + [0.0] * (3 - dimension))
        model_part.CreateNewNode(identifier, *map(float, distort(x) if distort else x))
    for number, (nodes, material) in enumerate(elements, 1): model_part.CreateNewElement(names, number, nodes, model_part.GetProperties(material))
    return model, model_part


def _isotropic(E, nu, dimension=3):
    l, mu = E * nu / (1.0 + nu) / (1.0 - 2.0 * nu), 0.5 * E / (1.0 + nu)
    return np.diag([2.0 * mu] * dimension + [mu] * (3 if dimension == 3 else 1)) + l * np.pad(np.ones((dimension, dimension)), (0, 3 if dimension == 3 else 1))


def _run(model_part, settings="{}"):
    homogenization = PeriodicCellHomogenization(model_part, KM.Parameters(settings))
    return homogenization, homogenization.Run()[0]


def _add_dofs(model_part):
    for variable, reaction in ((KM.DISPLACEMENT_X, KM.REACTION_X), (KM.DISPLACEMENT_Y, KM.REACTION_Y), (KM.DISPLACEMENT_Z, KM.REACTION_Z)): KM.VariableUtils().AddDof(variable, reaction, model_part)


def _solve(model_part):
    strategy = KM.ResidualBasedLinearStrategy(model_part, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.ResidualBasedBlockBuilderAndSolver(KM.python_linear_solver_factory.CreateFastestAvailableDirectLinearSolver()), True, False, False, False)
    strategy.Initialize()
    strategy.Check()
    strategy.Solve()


wave = lambda x: x + 0.06 * np.array([np.sin(2.0 * np.pi * x[0]) * np.sin(2.0 * np.pi * x[1]), np.sin(2.0 * np.pi * x[0]) * np.sin(np.pi * x[1]), 0.0])


class TestPeriodicCellHomogenization(KratosUnittest.TestCase):

    def test_uniform_material(self):
        """A distorted mesh of quadratic elements gives the material"""
        material = {"YOUNG_MODULUS" : 200.0, "POISSON_RATIO" : 0.3, "DENSITY" : 2.0, "SPECIFIC_HEAT" : 3.0, "CONDUCTIVITY" : 7.0, "THERMAL_EXPANSION_COEFFICIENT" : 1.0e-5}
        for dimension, quadratic in ((2, False), (2, True), (3, False), (3, True)):
            with self.subTest(dimension=dimension, quadratic=quadratic):
                _, model_part = _create_cell([np.linspace(0.0, 1.0, 4)] * dimension, lambda x: 1, [material], quadratic, wave)
                homogenization, result = _run(model_part)
                np.testing.assert_allclose(result["stiffness"], _isotropic(200.0, 0.3, dimension), atol=1.0e-9)
                np.testing.assert_allclose(result["averaged_stresses"], result["stiffness"], atol=1.0e-9)
                np.testing.assert_allclose(result["conductivity"], 7.0 * np.eye(dimension), atol=1.0e-10)
                # In plane strain the expansion has the one of the restrained direction
                np.testing.assert_allclose(result["thermal_expansion"], [1.0e-5 * (1.3 if dimension == 2 else 1.0)] * dimension + [0.0] * (len(result["stiffness"]) - dimension), atol=1.0e-16)
                self.assertAlmostEqual(result["density"], 2.0, 10)
                self.assertAlmostEqual(result["heat_capacity"], 6.0, 10)
                self.assertAlmostEqual(result["volume_fraction"], 1.0, 10)
                if dimension == 3:
                    constants = homogenization.GetEngineeringConstants(result["stiffness"])
                    for name, value in constants.items(): self.assertAlmostEqual(value / {"E" : 200.0, "N" : 0.3, "G" : 200.0 / 2.6}[name[0]], 1.0, 9)

    def test_weights_of_rve_analysis(self):
        """RVEAnalysis in a distorted mesh, where the weights of the integration points are different"""
        from KratosMultiphysics.StructuralMechanicsApplication.rve_analysis import RVEAnalysis
        _, model_part = _create_cell([np.linspace(0.0, 1.0, 7)] * 2, lambda x: 2 if 0.3 < x[0] < 0.7 and x[1] > 0.6 else 1, [{"YOUNG_MODULUS" : 200.0, "POISSON_RATIO" : 0.3}, {"YOUNG_MODULUS" : 5000.0, "POISSON_RATIO" : 0.2}], False, wave)
        exact = _run(model_part)[1]["stiffness"]
        faces = [[] for _ in range(4)]
        for element in model_part.Elements:
            nodes = element.GetNodes()
            for i, j in ((0, 1), (1, 2), (2, 3), (3, 0)):
                for face, (axis, value) in enumerate(((1, 0.0), (0, 1.0), (1, 1.0), (0, 0.0))):
                    if all(abs([nodes[n].X0, nodes[n].Y0][axis] - value) < 1.0e-9 for n in (i, j)): faces[face].append([nodes[n].Id for n in (i, j)])
        lines = [line for face in faces for line in face]
        blocks = [("Properties 0", []), ("Nodes", ["{} {!r} {!r} 0.0".format(node.Id, node.X0, node.Y0) for node in model_part.Nodes]),
            ("Elements SmallDisplacementElement2D4N", ["{} 0 {}".format(element.Id, " ".join(str(node.Id) for node in element.GetNodes())) for element in model_part.Elements]),
            ("Conditions LineLoadCondition2D2N", ["{} 0 {} {}".format(i, *line) for i, line in enumerate(lines, 1)])]
        text = "".join("Begin {}\n{}\nEnd {}\n\n".format(name, "\n".join(rows), name.split()[0]) for name, rows in blocks)
        for name, conditions in (("Part1", []), ("Part2", []), ("Boundaries", range(1, len(lines) + 1))):
            nodes = [node.Id for node in model_part.Nodes] if name.startswith("Part") else sorted({node for line in lines for node in line})
            elements = [element.Id for element in model_part.Elements if name == "Part{}".format(element.Properties.Id)]
            text += "Begin SubModelPart {}\n{}End SubModelPart\n\n".format(name, "".join("Begin SubModelPart{0}\n{1}\nEnd SubModelPart{0}\n".format(entity, "\n".join(map(str, ids))) for entity, ids in (("Nodes", nodes), ("Elements", elements), ("Conditions", conditions))))
        parameters = KM.Parameters("""{
            "problem_data" : {"problem_name" : "rve", "parallel_type" : "OpenMP", "echo_level" : 0, "start_time" : 0.0, "end_time" : 1.0},
            "rve_settings" : {"boundary_mp_name" : "Structure.Boundaries", "averaging_mp_name" : "Structure", "print_rve_post" : false, "perturbation" : 1.0e-6},
            "solver_settings" : {"solver_type" : "static", "model_part_name" : "Structure", "multi_point_constraints_used" : true, "domain_size" : 2, "echo_level" : 0, "analysis_type" : "linear",
                "model_import_settings" : {"input_type" : "mdpa", "input_filename" : "distorted_rve_test"}, "material_import_settings" : {"materials_filename" : "distorted_rve_test.json"}, "time_stepping" : {"time_step" : 1.1}}}""")
        materials = json.dumps({"properties" : [{"model_part_name" : "Structure.Part{}".format(i), "properties_id" : i, "Material" : {"constitutive_law" : {"name" : "LinearElasticPlaneStrain2DLaw"},
            "Variables" : {"YOUNG_MODULUS" : E, "POISSON_RATIO" : nu, "THICKNESS" : 0.5, "DENSITY" : 1.0}, "Tables" : {}}} for i, E, nu in ((1, 200.0, 0.3), (2, 5000.0, 0.2))]})
        with KratosUnittest.WorkFolderScope(".", __file__):
            try:
                with open("distorted_rve_test.mdpa", "w") as file: file.write(text)
                with open("distorted_rve_test.json", "w") as file: file.write(materials)
                model = KM.Model()
                RVEAnalysis(model, parameters).Run()
            finally:
                for name in ("distorted_rve_test.mdpa", "distorted_rve_test.json", "rve_elasticity_tensor_2D.txt"): kratos_utilities.DeleteFileIfExisting(name)
        np.testing.assert_allclose(np.array(model["Structure"].GetValue(SMA.ELASTICITY_TENSOR)), exact, atol=1.0e-5 * exact.max())

    def test_laminate(self):
        """Exact solution of a solid with layers normal to Z: the stresses ZZ, YZ and XZ and the strains XX, YY and XY are uniform"""
        materials = [{"YOUNG_MODULUS" : 100.0, "POISSON_RATIO" : 0.2, "THERMAL_EXPANSION_COEFFICIENT" : 1.0e-5, "CONDUCTIVITY" : 1.0}, {"YOUNG_MODULUS" : 5.0, "POISSON_RATIO" : 0.4, "THERMAL_EXPANSION_COEFFICIENT" : 6.0e-5, "CONDUCTIVITY" : 9.0}]
        fractions = (0.25, 0.75)
        _, model_part = _create_cell([[0.0, 1.0, 2.0], [0.0, 1.0], [0.0, 0.5, 1.0, 2.0]], lambda x: 1 if x[2] < 0.5 else 2, materials)
        _, result = _run(model_part)
        out, plane = [2, 4, 5], [0, 1, 3]
        average = {name : 0.0 for name in ("inverse", "coupling", "plane", "stress", "strain")}
        for fraction, material in zip(fractions, materials):
            C = _isotropic(material["YOUNG_MODULUS"], material["POISSON_RATIO"])
            inverse = np.linalg.inv(C[np.ix_(out, out)])
            thermal = C @ (material["THERMAL_EXPANSION_COEFFICIENT"] * np.array([1.0, 1.0, 1.0, 0.0, 0.0, 0.0]))
            average["inverse"] += fraction * inverse
            average["coupling"] += fraction * inverse @ C[np.ix_(out, plane)]
            average["plane"] += fraction * (C[np.ix_(plane, plane)] - C[np.ix_(plane, out)] @ inverse @ C[np.ix_(out, plane)])
            average["strain"] += fraction * inverse @ thermal[out]
            average["stress"] += fraction * (thermal[plane] - C[np.ix_(plane, out)] @ inverse @ thermal[out])
        exact = np.zeros((6, 6))
        normal = np.linalg.inv(average["inverse"])
        exact[np.ix_(out, out)] = normal
        exact[np.ix_(out, plane)] = normal @ average["coupling"]
        exact[np.ix_(plane, out)] = exact[np.ix_(out, plane)].T
        exact[np.ix_(plane, plane)] = average["plane"] + average["coupling"].T @ normal @ average["coupling"]
        np.testing.assert_allclose(result["stiffness"], exact, atol=1.0e-10)
        stress = np.zeros(6)
        stress[out] = normal @ average["strain"]
        stress[plane] = average["stress"] + average["coupling"].T @ stress[out]
        np.testing.assert_allclose(result["thermal_expansion"], np.linalg.solve(exact, stress), atol=1.0e-15)
        np.testing.assert_allclose(result["conductivity"], np.diag([7.0, 7.0, 1.0 / (0.25 + 0.75 / 9.0)]), atol=1.0e-10)

    def test_inclusion_and_void(self):
        """Symmetry, bounds and a single coefficient of expansion, and the pressure in the void"""
        materials = [{"YOUNG_MODULUS" : 10.0, "POISSON_RATIO" : 0.3, "THERMAL_EXPANSION_COEFFICIENT" : 2.0e-5}, {"YOUNG_MODULUS" : 300.0, "POISSON_RATIO" : 0.15, "THERMAL_EXPANSION_COEFFICIENT" : 2.0e-5}]
        def get_material(x):
            x = np.array(x)
            if np.all(np.abs(x - [0.4, 0.6, 0.5]) < 0.11): return 0
            return 2 if x[0] > 0.6 and x[1] < 0.4 else 1
        model, model_part = _create_cell([np.linspace(0.0, 1.0, 6)] * 3, get_material, materials)
        void = model_part.CreateSubModelPart("Void")
        faces = {}
        for element in model_part.Elements:
            nodes = [node.Id for node in element.GetNodes()]
            for face in ((0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)): faces.setdefault(tuple(sorted(nodes[i] for i in face)), []).append([nodes[i] for i in face])
        for key, items in faces.items():
            points = np.array([[model_part.Nodes[i].X0, model_part.Nodes[i].Y0, model_part.Nodes[i].Z0] for i in key])
            if len(items) == 1 and points.min() > 1.0e-9 and points.max() < 1.0 - 1.0e-9:
                void.AddNodes(list(key))
                void.CreateNewCondition("SurfaceCondition3D4N", void.NumberOfConditions() + 1, items[0], model_part.GetProperties(1))
        self.assertEqual(void.NumberOfConditions(), 16)
        homogenization, result = _run(model_part, """{"void_model_part_name" : "Cell.Void"}""")
        C = result["stiffness"]
        np.testing.assert_allclose(result["averaged_stresses"], C, atol=1.0e-9 * C.max())
        np.testing.assert_allclose(result["thermal_expansion"], [2.0e-5] * 3 + [0.0] * 3, atol=1.0e-16)
        # Voigt. The bound of Reuss is zero with voids
        fractions = np.array([0.0, 0.0])
        for element in model_part.Elements: fractions[element.Properties.Id - 1] += element.GetGeometry().Volume()
        self.assertAlmostEqual(result["volume_fraction"], fractions.sum(), 10)
        bound = sum(fraction * _isotropic(material["YOUNG_MODULUS"], material["POISSON_RATIO"]) for fraction, material in zip(fractions, materials))
        self.assertGreater(np.linalg.eigvalsh(bound - C).min(), 0.0)
        self.assertGreater(np.linalg.eigvalsh(C).min(), 0.0)
        # The average of the recovered stress is the one of the coarse model, with the part of the pressure in the void
        stress, pressure = np.array([1.0, -2.0, 0.5, 0.3, 0.7, -0.4]), 3.0
        local = homogenization.Recover(stress, 50.0, pressure)
        weights = np.array(homogenization.utility.GetIntegrationPoints())[:, 3]
        average = weights @ local - (1.0 - fractions.sum()) * pressure * np.array([1.0, 1.0, 1.0, 0.0, 0.0, 0.0])
        np.testing.assert_allclose(average, stress, atol=1.0e-10)
        # The recovered displacements give the same stresses, without the ones of the restrained expansion
        alpha = 2.0e-5 * 50.0
        element = model_part.Elements[17]
        expected = np.array([np.array(value) for value in element.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, model_part.ProcessInfo)])
        material = materials[element.Properties.Id - 1]
        expected -= _isotropic(material["YOUNG_MODULUS"], material["POISSON_RATIO"]) @ [alpha, alpha, alpha, 0.0, 0.0, 0.0]
        np.testing.assert_allclose(local[16 * 8:17 * 8], expected, atol=1.0e-10)
        np.testing.assert_allclose(np.array(element.GetValue(KM.CAUCHY_STRESS_VECTOR)), expected.mean(axis=0), atol=1.0e-10)

        # With one material, the coefficient of Biot is b = 1 - C : S_s : 1
        for properties in model_part.Properties:
            properties[KM.YOUNG_MODULUS] = 10.0
            properties[KM.POISSON_RATIO] = 0.3
        _, result = _run(model_part, """{"void_model_part_name" : "Cell.Void"}""")
        unit = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 0.0])
        np.testing.assert_allclose(result["pressure_coefficients"], unit - result["stiffness"] @ np.linalg.solve(_isotropic(10.0, 0.3), unit), atol=1.0e-10)

    def test_symmetry_planes(self):
        """One eighth of a cell with a hole with the shape of a cross, against the full cell"""
        materials = [{"YOUNG_MODULUS" : 10.0, "POISSON_RATIO" : 0.3, "THERMAL_EXPANSION_COEFFICIENT" : 2.0e-5, "CONDUCTIVITY" : 2.0}, {"YOUNG_MODULUS" : 40.0, "POISSON_RATIO" : 0.1, "THERMAL_EXPANSION_COEFFICIENT" : 1.0e-5, "CONDUCTIVITY" : 20.0}]
        def get_material(x):
            distance = np.abs(x)
            return 0 if distance[0] < 0.25 and distance[1] < 0.5 and distance[2] < 0.25 else 2 if distance[2] > 0.75 and distance[0] < 0.5 else 1
        results = []
        for symmetry, n in ((False, 9), (True, 5)):
            _, model_part = _create_cell([np.linspace(0.0 if symmetry else -1.0, 1.0, n)] * 3, get_material, materials)
            results.append(_run(model_part, """{"symmetry_planes" : %s}""" % str(symmetry).lower())[1])
        for name in ("stiffness", "averaged_stresses", "thermal_expansion", "conductivity"): np.testing.assert_allclose(results[1][name], results[0][name], atol=1.0e-9 * np.abs(results[0][name]).max())
        self.assertAlmostEqual(results[0]["volume_fraction"], results[1]["volume_fraction"], 10)

    def test_hexagonal_array(self):
        """A hexagonal array of fibres is isotropic in its plane"""
        height, n = math.sqrt(3.0), 48
        def get_material(x): return 2 if any(math.hypot(x[0] - a, x[1] - b) < 0.35 for a, b in ((0.0, 0.0), (1.0, 0.0), (0.0, height), (1.0, height), (0.5, 0.5 * height))) else 1
        _, model_part = _create_cell([np.linspace(0.0, 1.0, n + 1), np.linspace(0.0, height, 2 * int(round(n * height / 2.0)) + 1)], get_material, [{"YOUNG_MODULUS" : 1.0, "POISSON_RATIO" : 0.35}, {"YOUNG_MODULUS" : 20.0, "POISSON_RATIO" : 0.2}])
        C = _run(model_part)[1]["stiffness"]
        self.assertLess(abs(C[0, 0] / C[1, 1] - 1.0), 0.005)
        self.assertLess(abs(C[2, 2] / (0.5 * (C[0, 0] - C[0, 1])) - 1.0), 0.02)
        self.assertGreater(C[0, 0], 1.5)

    def test_plates(self):
        """Uniform plate, sandwich and a laminate without symmetry, against the theory of laminates. The shear stress is the integral of the stress of bending"""
        def theory(heights, materials):
            total = sum(heights)
            bottom, laminate = -0.5 * total, np.zeros((6, 6))
            plane = lambda m: m["YOUNG_MODULUS"] / (1.0 - m["POISSON_RATIO"]**2) * np.array([[1.0, m["POISSON_RATIO"], 0.0], [m["POISSON_RATIO"], 1.0, 0.0], [0.0, 0.0, 0.5 * (1.0 - m["POISSON_RATIO"])]])
            z, parts = bottom, []
            for height, material in zip(heights, materials):
                for i in range(2):
                    for j in range(2): laminate[3 * i:3 * i + 3, 3 * j:3 * j + 3] += plane(material) * ((z + height)**(i + j + 1) - z**(i + j + 1)) / (i + j + 1)
                parts.append((z, height, material))
                z += height
            return laminate, parts, plane
        aluminium, core = {"YOUNG_MODULUS" : 70000.0, "POISSON_RATIO" : 0.3, "DENSITY" : 2.7e-9}, {"YOUNG_MODULUS" : 1000.0, "POISSON_RATIO" : 0.3, "DENSITY" : 1.0e-10}
        for name, heights, materials in (("uniform", [6.0], [aluminium]), ("sandwich", [1.0, 8.0, 1.0], [aluminium, core, aluminium]), ("unsymmetric", [3.0, 5.0], [aluminium, core])):
            with self.subTest(plate=name):
                limits = np.cumsum([0.0] + heights)
                z = np.unique(np.concatenate([np.linspace(limits[i], limits[i + 1], 7) for i in range(len(heights))]))
                _, model_part = _create_cell([[0.0, 2.0, 4.0], [0.0, 3.0], z], lambda x: int(np.searchsorted(limits, x[2])), materials, True)
                homogenization, result = _run(model_part, """{"cell_type" : "plate"}""")
                laminate, parts, plane = theory(heights, materials)
                D = result["stiffness"]
                np.testing.assert_allclose(D[:6, :6], laminate, atol=1.0e-8 * laminate.max())
                np.testing.assert_allclose(result["averaged_stresses"], laminate, atol=1.0e-8 * laminate.max())
                if name == "sandwich": self.assertLess(abs(D[3, 3] / 3.1751e6 - 1.0), 1.0e-4)
                self.assertAlmostEqual(result["density"] / sum(height * material["DENSITY"] for height, material in zip(heights, materials)), 1.0, 10)
                # Energy of the shear stresses in equilibrium with the ones of bending of a unit shear force
                strains = np.linalg.inv(laminate)[:, 3] # M11 = 1. The stress depends on the coordinate because of the coupling
                shear, energy = 0.0, 0.0
                for start, height, material in parts:
                    points = start + height * (np.arange(2000) + 0.5) / 2000
                    Q = plane(material)[0]
                    increments = -(Q @ strains[:3] + Q @ strains[3:] * points) * height / 2000
                    values = shear + np.cumsum(increments) - 0.5 * increments
                    energy += np.sum(values**2) * height / 2000 * 2.6 / material["YOUNG_MODULUS"]
                    shear += increments.sum()
                self.assertLess(abs(shear), 1.0e-6)
                self.assertLess(abs(D[7, 7] * energy - 1.0), 1.0e-3)
                self.assertLess(abs(D[6, 6] / D[7, 7] - 1.0), 1.0e-9)
                if name == "uniform": self.assertLess(abs(D[7, 7] / (5.0 / 6.0 * 70000.0 / 2.6 * 6.0) - 1.0), 1.0e-3)

                # Recovery with the 8 forces
                stress = np.array([10.0, -5.0, 3.0, 40.0, 20.0, -15.0, 7.0, 12.0])
                local = homogenization.Recover(stress)
                points = np.array(homogenization.utility.GetIntegrationPoints())
                arm = points[:, 2] - 0.5 * limits[-1]
                weights = points[:, 3] / 12.0
                average = [weights @ local[:, i] for i in (0, 1, 3)] + [weights @ (arm * local[:, i]) for i in (0, 1, 3)]
                np.testing.assert_allclose(average, stress[:6], atol=1.0e-7)
                np.testing.assert_allclose([weights @ local[:, i] for i in (4, 5)], stress[6:], atol=0.02)

    def test_thermal_plate_and_shell_law(self):
        """The materials in the coarse model: a cantilever of shells, equal to the one of the isotropic law, and its free expansion"""
        E, nu, thickness, alpha = 70000.0, 0.3, 2.0, 2.0e-5
        _, cell = _create_cell([[0.0, 1.0], [0.0, 1.0], np.linspace(0.0, thickness, 9)], lambda x: 1, [{"YOUNG_MODULUS" : E, "POISSON_RATIO" : nu, "DENSITY" : 1.0, "THERMAL_EXPANSION_COEFFICIENT" : alpha}], True)
        homogenization = PeriodicCellHomogenization(cell, KM.Parameters("""{"cell_type" : "plate", "reference_temperature" : 20.0}"""))
        homogenization.Run()
        tips = []
        for law in ("homogenized", "isotropic"):
            model = KM.Model()
            shell = model.CreateModelPart("Shell")
            for variable in (KM.DISPLACEMENT, KM.ROTATION, KM.REACTION, KM.REACTION_MOMENT, KM.VOLUME_ACCELERATION, KM.TEMPERATURE, SMA.POINT_LOAD): shell.AddNodalSolutionStepVariable(variable)
            n = 10
            for i in range(n + 1):
                for j in range(2): shell.CreateNewNode(2 * i + j + 1, 4.0 * i, 5.0 * j, 0.0)
            properties = shell.CreateNewProperties(1)
            if law == "homogenized":
                with KratosUnittest.WorkFolderScope(".", __file__):
                    try:
                        homogenization.WriteMaterials("homogenized_shell_test.json", "Shell")
                        for i in range(n): shell.CreateNewElement("MITCThickShellElement3D4N", i + 1, [2 * i + 1, 2 * i + 3, 2 * i + 4, 2 * i + 2], properties)
                        KM.ReadMaterialsUtility(KM.Parameters("""{"Parameters" : {"materials_filename" : "homogenized_shell_test.json"}}"""), model)
                    finally: kratos_utilities.DeleteFileIfExisting("homogenized_shell_test.json")
            else:
                for variable, value in ((KM.YOUNG_MODULUS, E), (KM.POISSON_RATIO, nu), (KM.THICKNESS, thickness), (KM.DENSITY, 1.0)): properties[variable] = value
                properties[KM.CONSTITUTIVE_LAW] = SMA.ReissnerMindlinShellElasticConstitutiveLaw()
                for i in range(n): shell.CreateNewElement("MITCThickShellElement3D4N", i + 1, [2 * i + 1, 2 * i + 3, 2 * i + 4, 2 * i + 2], properties)
            _add_dofs(shell)
            for variable, reaction in ((KM.ROTATION_X, KM.REACTION_MOMENT_X), (KM.ROTATION_Y, KM.REACTION_MOMENT_Y), (KM.ROTATION_Z, KM.REACTION_MOMENT_Z)): KM.VariableUtils().AddDof(variable, reaction, shell)
            for i in (1, 2):
                for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Z, KM.ROTATION_X, KM.ROTATION_Y, KM.ROTATION_Z): shell.Nodes[i].Fix(variable)
            shell.Nodes[1].Fix(KM.DISPLACEMENT_Y)
            KM.VariableUtils().SetVariable(KM.TEMPERATURE, 120.0, shell.Nodes)
            for i in (2 * n + 1, 2 * n + 2):
                shell.Nodes[i].SetSolutionStepValue(SMA.POINT_LOAD, [0.0, 0.0, 50.0])
                shell.CreateNewCondition("PointLoadCondition3D1N", i, [i], properties)
            _solve(shell)
            tips.append(np.array(list(shell.Nodes[2 * n + 2].GetSolutionStepValue(KM.DISPLACEMENT))))
        self.assertAlmostEqual(tips[0][2] / tips[1][2], 1.0, 4)
        np.testing.assert_allclose(tips[0][:2], [alpha * 100.0 * 40.0, alpha * 100.0 * 5.0], rtol=1.0e-9)

    @KratosUnittest.skipIfApplicationsNotAvailable("ConstitutiveLawsApplication")
    def test_temperatures(self):
        """Tables of the properties with the temperature"""
        model, cell = _create_cell([[0.0, 1.0]] * 3, lambda x: 1, [{}])
        materials = {"properties" : [{"model_part_name" : "Cell", "properties_id" : 1, "Material" : {"constitutive_law" : {"name" : "ThermalElasticIsotropic3D"}, "Variables" : {"YOUNG_MODULUS" : 100.0, "POISSON_RATIO" : 0.25, "DENSITY" : 1.0, "THERMAL_EXPANSION_COEFFICIENT" : 1.0e-5, "REFERENCE_TEMPERATURE" : 10.0},
            "Tables" : {"Young" : {"input_variable" : "TEMPERATURE", "output_variable" : "YOUNG_MODULUS", "data" : [[0.0, 100.0], [100.0, 60.0]]}},
            "accessors" : {"young" : {"accessor_type" : "table_accessor", "properties" : {"table_input_variable" : "TEMPERATURE", "table_output_variable" : "YOUNG_MODULUS", "table_input_variable_type" : "node_historical"}}}}}]}
        KM.ReadMaterialsUtility(model).ReadMaterials(KM.Parameters(json.dumps(materials)))
        homogenization = PeriodicCellHomogenization(cell, KM.Parameters("""{"temperatures" : [0.0, 50.0, 100.0], "reference_temperature" : 10.0}"""))
        results = homogenization.Run()
        for result, E in zip(results, (100.0, 80.0, 60.0)): np.testing.assert_allclose(result["stiffness"], _isotropic(E, 0.25), atol=1.0e-9)
        # One element with the equivalent material, restrained, in a temperature between the ones of the tables
        _, coarse = _create_cell([[0.0, 1.0]] * 3, lambda x: 1, [{}])
        homogenization.AssignToProperties(coarse.GetProperties(1))
        KM.EntitiesUtilities.InitializeAllEntities(coarse)
        for temperature, E in ((-50.0, 100.0), (25.0, 90.0), (100.0, 60.0), (150.0, 60.0)):
            KM.VariableUtils().SetVariable(KM.TEMPERATURE, temperature, coarse.Nodes)
            stress = np.array(coarse.Elements[1].CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, coarse.ProcessInfo)[3])
            np.testing.assert_allclose(stress[:3], [-E / 0.5 * 1.0e-5 * (temperature - 10.0)] * 3, rtol=1.0e-9)
        # The cell of the recovery has the properties of the current temperature
        homogenization.Recover([1.0, 0.0, 0.0, 0.0, 0.0, 0.0], 50.0)
        displacements = [node.GetSolutionStepValue(KM.DISPLACEMENT_X) for node in cell.Nodes]
        self.assertAlmostEqual(max(displacements) - min(displacements), 1.0 / 80.0 + 4.0e-4, 10)

    def test_recovery_in_a_panel(self):
        """Panel of 10 x 6 cells solved in full, against the recovery from the homogeneous model"""
        materials = [{"YOUNG_MODULUS" : 10.0, "POISSON_RATIO" : 0.3}, {"YOUNG_MODULUS" : 100.0, "POISSON_RATIO" : 0.2}]
        def get_material(x):
            a, b = x[0] % 1.0, x[1] % 1.0
            return 0 if 0.25 < a < 0.75 and 0.375 < b < 0.625 else 2 if a < 0.125 and b > 0.75 else 1
        pull = 0.01
        def solve(model_part):
            _add_dofs(model_part)
            for node in model_part.Nodes:
                node.Fix(KM.DISPLACEMENT_Z)
                if node.X0 in (0.0, 10.0):
                    for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y): node.Fix(variable)
                    node.SetSolutionStepValue(KM.DISPLACEMENT_X, pull * node.X0)
            _solve(model_part)
        n = 8
        _, full = _create_cell([np.linspace(0.0, 10.0, 10 * n + 1), np.linspace(0.0, 6.0, 6 * n + 1)], get_material, materials)
        solve(full)

        model, _ = _create_cell([np.linspace(0.0, 1.0, n + 1)] * 2, get_material, materials)
        homogenization, _ = _run(model["Cell"])
        _, coarse = _create_cell([np.linspace(0.0, 10.0, 21), np.linspace(0.0, 6.0, 13)], lambda x: 1, [{}], True, model=model, name="Coarse")
        homogenization.AssignToProperties(coarse.GetProperties(1))
        process = LocalFieldRecoveryProcess(model, KM.Parameters("""{"model_part_name" : "Coarse", "cell_model_part_name" : "Cell", "point" : [5.5, 2.5, 0.0]}"""))
        process.ExecuteInitialize()
        process.ExecuteBeforeSolutionLoop()
        solve(coarse)
        process.ExecuteFinalizeSolutionStep()
        # Elements of the cell [5, 6] x [2, 3] of the panel
        elements = [element for element in full.Elements if 5.0 < element.GetGeometry().Center().X < 6.0 and 2.0 < element.GetGeometry().Center().Y < 3.0]
        exact = np.array([np.array(value) for element in elements for value in element.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, full.ProcessInfo)])
        error = np.abs(process.local_stresses - exact).max() / np.abs(exact).max()
        mean = np.abs(process.local_stresses - exact).mean() / np.abs(exact).mean()
        self.assertLess(error, 0.005)
        self.assertLess(mean, 0.005)

    def test_errors(self):
        material = {"YOUNG_MODULUS" : 10.0, "POISSON_RATIO" : 0.3}
        _, model_part = _create_cell([np.linspace(0.0, 1.0, 3)] * 2, lambda x: 1, [material], distort=lambda x: x + np.array([0.0, 0.1 if x[0] == 0.0 and x[1] == 0.5 else 0.0, 0.0]))
        with self.assertRaisesRegex(Exception, "must have the same mesh"): PeriodicCellHomogenization(model_part)
        with self.assertRaisesRegex(Exception, "must be 3D"): PeriodicCellHomogenization(model_part, KM.Parameters("""{"cell_type" : "plate"}"""))
        with self.assertRaisesRegex(Exception, "must be \"solid\" or \"plate\""): PeriodicCellHomogenization(model_part, KM.Parameters("""{"cell_type" : "beam"}"""))
        properties = model_part.GetProperties(1)
        properties[SMA.ELASTICITY_TENSOR] = KM.Matrix(3, 3, 1.0)
        law = SMA.HomogenizedElastic3DLaw()
        with self.assertRaisesRegex(Exception, "ELASTICITY_TENSOR must have 6 rows"): law.Check(properties, model_part.Elements[1].GetGeometry(), model_part.ProcessInfo)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
