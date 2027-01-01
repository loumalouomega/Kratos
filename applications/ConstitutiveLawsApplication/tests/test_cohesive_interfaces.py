import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.ConstitutiveLawsApplication.cohesive_fatigue_process import CohesiveFatigueProcess
from KratosMultiphysics.StructuralMechanicsApplication.insert_interface_elements_process import InsertInterfaceElementsProcess

from test_cohesive_laws import SetProperties, bilinear, ppr

VARIABLES = (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z)
REACTIONS = (KM.REACTION_X, KM.REACTION_Y, KM.REACTION_Z)
ELEMENTS = ("2D4N", "2D6N", "3D6N", "3D8N", "3D12N", "3D16N")
MODELS = {} # The model must exist while its model part is used
LINEAR = {"COHESIVE_NORMAL_STIFFNESS" : 30.0, "COHESIVE_SHEAR_STIFFNESS" : 12.0}


def CreateModelPart(dimension, variables=()):
    model = KM.Model()
    model_part = model.CreateModelPart("main")
    MODELS["last"] = model
    model_part.ProcessInfo[KM.DOMAIN_SIZE] = dimension
    for variable in (KM.DISPLACEMENT, KM.REACTION, KM.VOLUME_ACCELERATION) + variables: model_part.AddNodalSolutionStepVariable(variable)
    model_part.SetBufferSize(2)
    return model_part


def AddDofs(model_part):
    for variable, reaction in zip(VARIABLES, REACTIONS): KM.VariableUtils().AddDof(variable, reaction, model_part)


def Law(name): return KM.KratosGlobals.GetConstitutiveLaw(name).Clone()


def CreateStrategy(model_part, tolerance=1.0e-8, iterations=30, move_mesh=False):
    strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.ResidualCriteria(tolerance, 1.0e-9), KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver()), iterations, True, False, move_mesh)
    strategy.Initialize()
    return strategy


def Solve(strategy, model_part, time):
    model_part.CloneTimeStep(time)
    strategy.InitializeSolutionStep()
    strategy.Predict()
    converged = strategy.SolveSolutionStep()
    strategy.FinalizeSolutionStep()
    return converged


def _SidePoints(kind):
    """Coordinates of the nodes of one side in its plane"""
    corners = {"2D4N" : [(0, 0), (1, 0)], "2D6N" : [(0, 0), (1, 0)], "3D6N" : [(0, 0), (1, 0), (0, 1)], "3D12N" : [(0, 0), (1, 0), (0, 1)], "3D8N" : [(0, 0), (1, 0), (1, 1), (0, 1)], "3D16N" : [(0, 0), (1, 0), (1, 1), (0, 1)]}[kind]
    points = [np.array(point, dtype=float) for point in corners]
    if kind == "2D6N": points.append(0.5 * (points[0] + points[1]))
    if kind in ("3D12N", "3D16N"): points += [0.5 * (points[i] + points[(i + 1) % len(points)]) for i in range(len(points))]
    return points


def CreateElement(name, kind, law="LinearCohesive", parameters=LINEAR, thickness=0.0, variables=()):
    """One element in an inclined surface. Returns the model part, the element, the axes (the last one is the normal) and the area"""
    dimension = int(kind[0])
    model_part = CreateModelPart(dimension, variables)
    if dimension == 2:
        axes = np.array([[0.8, 0.6, 0.0], [-0.6, 0.8, 0.0]])
        lower = [2.0 * point[0] * axes[0] for point in _SidePoints(kind)]
        area = 2.0
    else:
        normal = np.array([2.0, -1.0, 2.0]) / 3.0
        first = np.array([1.0, 2.0, 0.0]) / math.sqrt(5.0)
        axes = np.array([first, np.cross(normal, first), normal])
        lower = [(2.0 * point[0] + 0.5 * point[1]) * axes[0] + 1.5 * point[1] * axes[1] for point in _SidePoints(kind)]
        area = 1.5 if kind in ("3D6N", "3D12N") else 3.0
    upper = [point + thickness * axes[-1] for point in lower]
    if kind == "2D4N": upper = upper[::-1]
    for i, point in enumerate(lower + upper): model_part.CreateNewNode(i + 1, *point)
    properties = model_part.CreateNewProperties(1)
    SetProperties(properties, parameters)
    properties[KM.CONSTITUTIVE_LAW] = Law(law + str(dimension) + "DLaw")
    element = model_part.CreateNewElement(name + kind, 1, list(range(1, len(lower + upper) + 1)), properties)
    AddDofs(model_part)
    element.Initialize(model_part.ProcessInfo)
    return model_part, element, axes, area


def _LocalSystem(model_part, element):
    matrix, vector = KM.Matrix(), KM.Vector()
    element.CalculateLocalSystem(matrix, vector, model_part.ProcessInfo)
    return np.array(matrix), np.array(vector)


def _SetDisplacements(model_part, element, values):
    dimension = model_part.ProcessInfo[KM.DOMAIN_SIZE]
    for node, value in zip(element.GetGeometry(), np.reshape(values, (-1, dimension))): node.SetSolutionStepValue(KM.DISPLACEMENT, list(value) + [0.0] * (3 - dimension))


def _GetDisplacements(model_part, element):
    dimension = model_part.ProcessInfo[KM.DOMAIN_SIZE]
    return np.array([list(node.GetSolutionStepValue(KM.DISPLACEMENT))[:dimension] for node in element.GetGeometry()]).flatten()


def _SetStates(model_part, element, states):
    for law, state in zip(element.CalculateOnIntegrationPoints(KM.CONSTITUTIVE_LAW, model_part.ProcessInfo), states): law.SetValue(KM.KratosGlobals.GetVariable("INTERNAL_VARIABLES"), state, model_part.ProcessInfo)


def _UpperNodes(kind, element):
    nodes = list(element.GetGeometry())
    return nodes[len(nodes) // 2:]


def CreateBeam(length, height, width, elements, layers, material, quadratic=True, parts=("lower", "upper"), law="LinearElasticPlaneStress2DLaw"):
    """Beam with two arms, in the sub model parts lower and upper"""
    model_part = CreateModelPart(2)
    properties = model_part.CreateNewProperties(1)
    SetProperties(properties, material)
    properties[KM.THICKNESS] = width
    properties[KM.CONSTITUTIVE_LAW] = Law(law)
    sub_model_parts = [model_part.CreateSubModelPart(name) for name in parts]
    nodes, number = {}, 0
    def node(i, j):
        nonlocal number
        if (i, j) not in nodes:
            number += 1
            model_part.CreateNewNode(number, 0.5 * length * i / elements, 0.5 * height * j / layers, 0.0)
            nodes[i, j] = number
        return nodes[i, j]
    for j in range(2 * layers):
        for i in range(elements):
            a, b = 2 * i, 2 * j
            ids = [node(a, b), node(a + 2, b), node(a + 2, b + 2), node(a, b + 2)]
            if quadratic: ids += [node(a + 1, b), node(a + 2, b + 1), node(a + 1, b + 2), node(a, b + 1)]
            part = sub_model_parts[0 if j < layers else 1]
            part.AddNodes(ids)
            part.CreateNewElement("SmallDisplacementElement2D8N" if quadratic else "SmallDisplacementElement2D4N", 1 + i + elements * j, ids, properties)
    AddDofs(model_part)
    for node in model_part.Nodes: node.Fix(KM.DISPLACEMENT_Z)
    return model_part


def Insert(model_part, lower, upper, law, parameters, width=None, element="SmallDisplacementCohesiveElement"):
    settings = KM.Parameters("""{"lower_model_part_name" : "main.%s", "upper_model_part_name" : "main.%s", "interface_model_part_name" : "interface", "element_name" : "%s",
        "material" : {"constitutive_law" : {"name" : "%s%dDLaw"}, "Variables" : {}}}""" % (lower, upper, element, law, model_part.ProcessInfo[KM.DOMAIN_SIZE]))
    for name, value in parameters.items(): settings["material"]["Variables"].AddDouble(name, value)
    if width is not None: settings["material"]["Variables"].AddDouble("THICKNESS", width)
    process = InsertInterfaceElementsProcess(model_part.GetModel(), settings)
    process.ExecuteInitialize()
    return process


class TestCohesiveInterfaces(KratosUnittest.TestCase):

    def test_uniform_opening(self):
        """The tractions and the forces of a uniform opening, with and without initial thickness"""
        for kind in ELEMENTS:
            for name in ("SmallDisplacementCohesiveElement", "LargeRotationCohesiveElement"):
                for thickness in (0.0, 0.1):
                    with self.subTest(kind=kind, name=name, thickness=thickness):
                        model_part, element, axes, area = CreateElement(name, kind, thickness=thickness)
                        opening = np.array([0.03, 0.02]) if kind[0] == "2" else np.array([0.03, -0.01, 0.02])
                        jump = axes.T @ opening
                        for node in _UpperNodes(kind, element): node.SetSolutionStepValue(KM.DISPLACEMENT, KM.Array3(jump))
                        traction = np.array([12.0] * (len(opening) - 1) + [30.0]) * opening
                        for strain, stress in zip(element.CalculateOnIntegrationPoints(KM.STRAIN, model_part.ProcessInfo), element.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, model_part.ProcessInfo)):
                            np.testing.assert_allclose(np.array(strain), opening, atol=1.0e-14)
                            np.testing.assert_allclose(np.array(stress), traction, atol=1.0e-12)
                        self.assertAlmostEqual(sum(element.CalculateOnIntegrationPoints(KM.INTEGRATION_WEIGHT, model_part.ProcessInfo)), area)
                        normal = element.CalculateOnIntegrationPoints([KM.LOCAL_AXIS_2, KM.LOCAL_AXIS_3][len(opening) - 2], model_part.ProcessInfo)[0]
                        np.testing.assert_allclose(np.array(normal), axes[-1], atol=1.0e-14)
                        matrix, vector = _LocalSystem(model_part, element)
                        forces = -np.reshape(vector, (-1, len(opening)))
                        half = len(forces) // 2
                        np.testing.assert_allclose(forces[half:].sum(axis=0), area * (axes.T @ traction)[:len(opening)], atol=1.0e-12)
                        np.testing.assert_allclose(forces.sum(axis=0), 0.0, atol=1.0e-12)
                        # The translations do not have energy, and the other movements do
                        rigid = np.tile(np.eye(len(opening)), len(forces))
                        np.testing.assert_allclose(matrix @ rigid.T, 0.0, atol=1.0e-11)
                        if name.startswith("Small"): self.assertEqual(np.sum(np.linalg.eigvalsh(matrix) > 1.0e-6), half * len(opening))

    def test_large_rotations(self):
        """With a large rotation the opening is the same, the sum of forces and moments is zero, the forces are the derivative of the energy, and the tangent is exact"""
        generator = np.random.default_rng(3)
        for kind in ELEMENTS:
            dimension = int(kind[0])
            for law, parameters in (("LinearCohesive", LINEAR), ("ParkPaulinoRoeslerCohesive", dict(ppr, FRACTURE_ENERGY_MODE_I=1.0))):
                with self.subTest(kind=kind, law=law):
                    model_part, element, axes, _ = CreateElement("LargeRotationCohesiveElement", kind, law, parameters)
                    nodes = list(element.GetGeometry())
                    initial = np.array([[node.X0, node.Y0, node.Z0][:dimension] for node in nodes])
                    # The opening of every node, and then a rotation
                    local = np.zeros_like(initial)
                    opening = np.array([0.004, 0.006])[:dimension] if dimension == 2 else np.array([0.004, -0.002, 0.006])
                    local[len(nodes) // 2:] = (axes.T @ opening)[:dimension]
                    angle = 1.9
                    rotation = np.array([[math.cos(angle), -math.sin(angle)], [math.sin(angle), math.cos(angle)]])
                    if dimension == 3: rotation = np.linalg.qr(generator.normal(size=(3, 3)))[0]; rotation *= np.linalg.det(rotation)
                    displacements = (initial + local) @ rotation.T - initial
                    _SetDisplacements(model_part, element, displacements)
                    for strain in element.CalculateOnIntegrationPoints(KM.STRAIN, model_part.ProcessInfo): np.testing.assert_allclose(np.array(strain), opening, atol=1.0e-12)

                    displacements = displacements + 0.002 * generator.normal(size=displacements.shape)
                    # The tractions are not in compression
                    _SetDisplacements(model_part, element, displacements)
                    matrix, vector = _LocalSystem(model_part, element)
                    forces, positions = -np.reshape(vector, (-1, dimension)), initial + displacements
                    scale = np.abs(forces).max()
                    np.testing.assert_allclose(forces.sum(axis=0), 0.0, atol=1.0e-11 * scale)
                    moments = np.cross(np.pad(positions, ((0, 0), (0, 3 - dimension))), np.pad(forces, ((0, 0), (0, 3 - dimension)))).sum(axis=0)
                    np.testing.assert_allclose(moments, 0.0, atol=1.0e-11 * scale)
                    np.testing.assert_allclose(matrix, matrix.T, atol=1.0e-9 * np.abs(matrix).max())
                    numerical, energy_derivative, h = np.zeros_like(matrix), np.zeros(len(vector)), 1.0e-7
                    for j in range(len(vector)):
                        vectors, energies = [], []
                        for sign in (1.0, -1.0):
                            value = displacements.flatten()
                            value[j] += sign * h
                            _SetDisplacements(model_part, element, value)
                            vectors.append(_LocalSystem(model_part, element)[1])
                            weights = element.CalculateOnIntegrationPoints(KM.INTEGRATION_WEIGHT, model_part.ProcessInfo)
                            energies.append(np.dot(weights, element.CalculateOnIntegrationPoints(KM.KratosGlobals.GetVariable("STRAIN_ENERGY"), model_part.ProcessInfo)))
                        numerical[:, j] = -(vectors[0] - vectors[1]) / (2.0 * h)
                        energy_derivative[j] = -(energies[0] - energies[1]) / (2.0 * h)
                    np.testing.assert_allclose(matrix, numerical, atol=2.0e-5 * np.abs(matrix).max())
                    if law == "LinearCohesive": np.testing.assert_allclose(energy_derivative, vector, atol=1.0e-6 * scale)

    def test_axisymmetric(self):
        """The forces are integrated along the whole circle"""
        for kind in ("2D4N", "2D6N"):
            model_part, element, axes, area = CreateElement("AxisymSmallDisplacementCohesiveElement", kind)
            for node in _UpperNodes(kind, element): node.SetSolutionStepValue(KM.DISPLACEMENT, KM.Array3(0.1 * axes[1]))
            _, vector = _LocalSystem(model_part, element)
            forces = -np.reshape(vector, (-1, 2))[len(vector) // 4:]
            np.testing.assert_allclose(forces.sum(axis=0), 3.0 * axes[1][:2] * area * 2.0 * math.pi * 0.8, atol=1.0e-12)

    def test_serialization(self):
        """The elements of a restart continue with their damage"""
        for kind in ELEMENTS:
            model_part, element, axes, _ = CreateElement("LargeRotationCohesiveElement", kind, "MixedModeBilinearCohesive", bilinear)
            state = KM.Vector(11, 0.0)
            state[0] = state[1] = 0.7
            _SetStates(model_part, element, [state] * 10)
            for node in _UpperNodes(kind, element): node.SetSolutionStepValue(KM.DISPLACEMENT, KM.Array3(1.0e-3 * axes[-1]))
            _, reference = _LocalSystem(model_part, element)
            serializer = KM.StreamSerializer()
            serializer.Save("model_part", model_part)
            model = KM.Model()
            loaded = model.CreateModelPart("main")
            serializer.Load("model_part", loaded)
            _, vector = _LocalSystem(loaded, loaded.Elements[1])
            self.assertGreater(np.abs(reference).max(), 0.0)
            np.testing.assert_allclose(vector, reference)

    @KratosUnittest.skipIfApplicationsNotAvailable("PoromechanicsApplication")
    def test_poromechanics_laws(self):
        """The interface laws of the PoromechanicsApplication have the same components"""
        import KratosMultiphysics.PoromechanicsApplication
        for kind in ("2D6N", "3D8N"):
            model_part, element, axes, area = CreateElement("SmallDisplacementCohesiveElement", kind, "ElasticCohesive", {"NORMAL_STIFFNESS" : 30.0, "SHEAR_STIFFNESS" : 12.0, "PENALTY_STIFFNESS" : 1.0}, variables=(KM.KratosGlobals.GetVariable("INITIAL_STRESS_TENSOR"),))
            for node in model_part.Nodes: node.SetSolutionStepValue(KM.KratosGlobals.GetVariable("INITIAL_STRESS_TENSOR"), KM.Matrix(3, 3, 0.0))
            opening = np.array([0.03, 0.02]) if kind[0] == "2" else np.array([0.03, -0.01, 0.02])
            for node in _UpperNodes(kind, element): node.SetSolutionStepValue(KM.DISPLACEMENT, KM.Array3(axes.T @ opening))
            np.testing.assert_allclose(np.array(element.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, model_part.ProcessInfo)[0]), np.array([12.0] * (len(opening) - 1) + [30.0]) * opening, atol=1.0e-12)

    def test_insertion_with_crack_front(self):
        """An interface that ends inside of the body: the node of the front is not duplicated. The conditions and the sub model parts follow the elements"""
        model_part = CreateBeam(4.0, 1.0, 1.0, 4, 1, {"YOUNG_MODULUS" : 1000.0, "POISSON_RATIO" : 0.0}, quadratic=False, parts=("a", "b"))
        # Only the first two elements of each side
        for name, ids in (("lower", [1, 2]), ("upper", [5, 6])):
            part = model_part.CreateSubModelPart(name)
            part.AddElements(ids)
            part.AddNodes(sorted({node.Id for i in ids for node in model_part.Elements[i].GetGeometry()}))
        front = next(node for node in model_part.Nodes if node.X0 == 2.0 and node.Y0 == 1.0)
        left = {node.Y0 : node.Id for node in model_part.Nodes if node.X0 == 0.0}
        border = model_part.CreateSubModelPart("border")
        border.AddNodes([left[1.0]])
        pressure = model_part.CreateSubModelPart("pressure")
        pressure.AddNodes([left[1.0], left[2.0]])
        pressure.CreateNewCondition("LineLoadCondition2D2N", 1, [left[2.0], left[1.0]], model_part.Properties[1])
        model_part.Nodes[left[1.0]].Fix(KM.DISPLACEMENT_X)
        number_of_nodes = model_part.NumberOfNodes()
        process = Insert(model_part, "lower", "upper", "LinearCohesive", LINEAR)
        self.assertEqual(process.interface.NumberOfElements(), 2)
        self.assertEqual(model_part.NumberOfNodes(), number_of_nodes + 2)
        new = [node for node in model_part.Nodes if node.Id > number_of_nodes]
        for node in new: self.assertEqual(node.Y0, 1.0)
        duplicated = next(node for node in new if node.X0 == 0.0)
        self.assertTrue(duplicated.IsFixed(KM.DISPLACEMENT_X))
        self.assertTrue(duplicated.HasDofFor(KM.DISPLACEMENT_Y))
        self.assertEqual({node.Id for node in border.Nodes}, {left[1.0], duplicated.Id})
        self.assertEqual({node.Id for node in pressure.Nodes}, {left[2.0], duplicated.Id})
        self.assertEqual([node.Id for node in pressure.Conditions[1].GetGeometry()], [left[2.0], duplicated.Id])
        self.assertFalse(model_part.GetSubModelPart("upper").HasNode(left[1.0]))
        self.assertTrue(model_part.GetSubModelPart("upper").HasNode(front.Id))
        self.assertFalse(model_part.GetSubModelPart("lower").HasNode(duplicated.Id))
        self.assertTrue(all(front.Id not in [node.Id for node in element.GetGeometry()] or element.Id in (2, 3, 6, 7, 9, 10) for element in model_part.Elements))
        for element in process.interface.Elements:
            nodes = list(element.GetGeometry())
            self.assertGreater(nodes[1].X0, nodes[0].X0)
            self.assertEqual((nodes[0].X0, nodes[1].X0), (nodes[3].X0, nodes[2].X0))
            self.assertTrue(all(node.Id <= number_of_nodes for node in nodes[:2]))

    def test_elastic_solution(self):
        """Cubes of two materials: with a larger stiffness of the interface, the displacements converge to the ones without interface"""
        def solve(element_name, stiffness):
            model_part = CreateModelPart(3)
            for i, young in enumerate((1000.0, 3000.0)):
                properties = model_part.CreateNewProperties(i + 1)
                SetProperties(properties, {"YOUNG_MODULUS" : young, "POISSON_RATIO" : 0.3})
                properties[KM.CONSTITUTIVE_LAW] = Law("LinearElastic3DLaw")
            parts = [model_part.CreateSubModelPart(name) for name in ("lower", "upper")]
            n = 2
            ids, number = {}, 0
            quadratic = element_name.endswith("10N") or element_name.endswith("20N")
            def node(*position):
                nonlocal number
                if position not in ids:
                    number += 1
                    model_part.CreateNewNode(number, *(0.25 * p for p in position))
                    ids[position] = number
                return ids[position]
            corners = [(0, 0, 0), (2, 0, 0), (2, 2, 0), (0, 2, 0), (0, 0, 2), (2, 0, 2), (2, 2, 2), (0, 2, 2)]
            edges = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 5), (2, 6), (3, 7), (4, 5), (5, 6), (6, 7), (7, 4)]
            tetrahedra = [(0, 1, 2, 6), (0, 2, 3, 6), (0, 3, 7, 6), (0, 7, 4, 6), (0, 4, 5, 6), (0, 5, 1, 6)]
            element_id = 0
            for k in range(2 * n):
                for j in range(n):
                    for i in range(n):
                        points = [(2 * i + a, 2 * j + b, 2 * k + c) for a, b, c in corners]
                        middle = lambda a, b: tuple((p + q) // 2 for p, q in zip(a, b))
                        if "8N" in element_name or "20N" in element_name: connectivities = [points + ([middle(points[a], points[b]) for a, b in edges] if quadratic else [])]
                        else:
                            connectivities = []
                            for tetrahedron in tetrahedra:
                                c = [points[a] for a in tetrahedron]
                                connectivities.append(c + ([middle(c[a], c[b]) for a, b in ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))] if quadratic else []))
                        for connectivity in connectivities:
                            element_id += 1
                            nodes = [node(*point) for point in connectivity]
                            side = 0 if k < n else 1
                            parts[side].AddNodes(nodes)
                            parts[side].CreateNewElement("SmallDisplacementElement" + element_name, element_id, nodes, model_part.Properties[side + 1])
            AddDofs(model_part)
            for node in model_part.Nodes:
                if node.Z0 == 0.0:
                    for variable in VARIABLES: node.Fix(variable)
                if node.Z0 == 2.0:
                    for variable, value in zip(VARIABLES, (0.02, 0.0, 0.01)):
                        node.Fix(variable)
                        node.SetSolutionStepValue(variable, value)
            kind = None
            if stiffness is not None:
                process = Insert(model_part, "lower", "upper", "LinearCohesive", {"COHESIVE_NORMAL_STIFFNESS" : stiffness, "COHESIVE_SHEAR_STIFFNESS" : stiffness})
                kind = len(next(iter(process.interface.Elements)).GetGeometry())
            self.assertTrue(Solve(CreateStrategy(model_part), model_part, 1.0))
            return kind, np.array([list(model_part.Nodes[i + 1].GetSolutionStepValue(KM.DISPLACEMENT)) for i in range(number)])

        for element_name, kind in (("3D4N", 6), ("3D10N", 12), ("3D8N", 8), ("3D20N", 16)):
            with self.subTest(element_name=element_name):
                _, reference = solve(element_name, None)
                errors = []
                for stiffness in (1.0e6, 1.0e7, 1.0e9):
                    size, displacements = solve(element_name, stiffness)
                    self.assertEqual(size, kind)
                    errors.append(np.abs(displacements - reference).max() / np.abs(reference).max())
                self.assertAlmostEqual(errors[0] / errors[1], 10.0, 0)
                self.assertLess(errors[2], 1.0e-5)

    def _create_beam(self, elements, parameters, crack, length=100.0, law="MixedModeBilinearCohesive", iterations=60):
        """Two arms of 3 mm joined by an interface, with an initial crack where the interface only transmits compression"""
        height, width = 3.0, 25.0
        model_part = CreateBeam(length, height, width, elements, 2, {"YOUNG_MODULUS" : 70.0e3, "POISSON_RATIO" : 0.0})
        process = Insert(model_part, "lower", "upper", law, parameters, width)
        nodes = {(round(node.X0, 6), round(node.Y0, 6)) : node for node in model_part.Nodes if abs(node.Y0 - height) > 1.0e-6}
        strategy = CreateStrategy(model_part, 1.0e-6, iterations)
        for element in process.interface.Elements:
            points = element.CalculateOnIntegrationPoints(KM.INTEGRATION_COORDINATES, model_part.ProcessInfo)
            if sum(point[0] for point in points) / len(points) < crack:
                _SetStates(model_part, element, [KM.Vector([1.0, 1.0] + [0.0] * 9 if law.startswith("Mixed") else [100.0, 100.0])] * 3)
        for variable in VARIABLES[:2]: nodes[length, 0.0].Fix(variable)
        return model_part, process, nodes, strategy

    def _crack_length(self, model_part, process):
        damage = KM.KratosGlobals.GetVariable("DAMAGE")
        total = 0.0
        for element in process.interface.Elements:
            weights = element.CalculateOnIntegrationPoints(KM.INTEGRATION_WEIGHT, model_part.ProcessInfo)
            total += sum(w / 25.0 for w, d in zip(weights, element.CalculateOnIntegrationPoints(damage, model_part.ProcessInfo)) if d > 0.999)
        return total

    def test_double_cantilever_beam(self):
        """Peak and propagation, with the theory of beams. The length of the crack is not needed to compare the propagation"""
        energy, strength, inertia = 0.5, 15.0, 25.0 * 27.0 / 12.0
        common = {"COHESIVE_NORMAL_STRENGTH" : strength, "COHESIVE_SHEAR_STRENGTH" : 30.0, "FRACTURE_ENERGY_MODE_I" : energy, "FRACTURE_ENERGY_MODE_II" : 1.5}
        for law, parameters in (("MixedModeBilinearCohesive", dict(common, COHESIVE_NORMAL_STIFFNESS=1.0e5)), ("ParkPaulinoRoeslerCohesive", common)):
            model_part, process, nodes, strategy = self._create_beam(100, parameters, 50.0, law=law)
            self.assertGreater(process.cohesive_zone_length, 4.0 * process.element_size)
            upper, lower = nodes[0.0, 6.0], nodes[0.0, 0.0]
            for node in (upper, lower): node.Fix(KM.DISPLACEMENT_Y)
            nodes[100.0, 6.0].Fix(KM.DISPLACEMENT_X)
            openings, forces = np.append(np.arange(0.5, 3.0, 0.5), np.arange(3.0, 6.01, 0.2)), []
            for step, opening in enumerate(openings):
                upper.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0.5 * opening)
                lower.SetSolutionStepValue(KM.DISPLACEMENT_Y, -0.5 * opening)
                self.assertTrue(Solve(strategy, model_part, step + 1.0))
                forces.append(upper.GetSolutionStepValue(KM.REACTION_Y))
            forces = np.array(forces)
            propagation = (25.0 * energy * 70.0e3 * inertia)**0.75 * np.sqrt(2.0 / (3.0 * 70.0e3 * inertia * openings))
            with self.subTest(law=law):
                np.testing.assert_allclose(forces[openings > 4.1], propagation[openings > 4.1], rtol=0.015)
                # Without the rotation of the arms at the front it would be 140.3 N
                self.assertLess(forces.max(), 140.3)
                self.assertGreater(forces.max(), 0.85 * 140.3)
                # Before the propagation the arms are longer because of this rotation
                self.assertAlmostEqual(forces[0] * 2.0 * 50.0**3 / (3.0 * 70.0e3 * inertia * 0.5), 1.0, delta=0.15)

    def test_uneven_bending_moments(self):
        """Mixed mode with moments in both arms. The energy does not depend on the length of the crack, so the crack does not grow below the critical moments, and above them there is no equilibrium"""
        young, inertia = 70.0e3, 25.0 * 27.0 / 12.0
        parameters = {"COHESIVE_NORMAL_STIFFNESS" : 1.0e5, "COHESIVE_NORMAL_STRENGTH" : 15.0, "COHESIVE_SHEAR_STRENGTH" : 30.0, "FRACTURE_ENERGY_MODE_I" : 0.5, "FRACTURE_ENERGY_MODE_II" : 1.5, "BENZEGGAGH_KENANE_EXPONENT" : 2.0}
        for mode in (0.0, 0.3, 0.5, 0.7, 1.0):
            energy = 0.5 + mode**2
            moment_I = math.sqrt((1.0 - mode) * energy * 25.0 * young * inertia)
            moment_II = math.sqrt(mode * energy * 25.0 * young * inertia / 0.75)
            model_part, process, nodes, strategy = self._create_beam(80, parameters, 30.0, 80.0)
            nodes[80.0, 6.0].Fix(KM.DISPLACEMENT_X)
            condition = 0
            conditions = []
            for y, moment in ((0.0, moment_II + moment_I), (3.0, moment_II - moment_I)):
                for k, sign in ((0.0, 1.0), (3.0, -1.0)):
                    node = self._arm_node(model_part, process, y, y + k)
                    condition += 1
                    conditions.append((model_part.CreateNewCondition("PointLoadCondition2D1N", condition, [node.Id], model_part.Properties[1]), sign * moment / 3.0))
            def solve(factor, time):
                for c, force in conditions: c.SetValue(SMA.POINT_LOAD, [factor * force, 0.0, 0.0])
                return Solve(strategy, model_part, time)
            with self.subTest(mode=mode):
                for step in range(1, 10): self.assertTrue(solve(0.1 * step, float(step)))
                self.assertTrue(solve(0.94, 10.0))
                self.assertLess(self._crack_length(model_part, process), 30.5)
                converged = solve(1.07, 11.0)
                self.assertTrue(not converged or self._crack_length(model_part, process) > 60.0)

    def _arm_node(self, model_part, process, arm, y):
        """A node of the end x = 0, in the lower (0) or upper (3) arm. In the interface there are two nodes"""
        name = "lower" if arm == 0.0 else "upper"
        return next(node for node in model_part.GetSubModelPart(name).Nodes if abs(node.X0) < 1.0e-9 and abs(node.Y0 - y) < 1.0e-9)

    def _fatigue_rate(self, ratio, length, exponent=3.0):
        """Crack growth with a constant moment, divided by the one of Paris"""
        young, inertia, energy, coefficient = 70.0e3, 25.0 * 27.0 / 12.0, 0.5, 0.1
        parameters = {"COHESIVE_NORMAL_STIFFNESS" : 1.0e5, "COHESIVE_NORMAL_STRENGTH" : 15.0, "COHESIVE_SHEAR_STRENGTH" : 30.0, "FRACTURE_ENERGY_MODE_I" : energy, "FRACTURE_ENERGY_MODE_II" : 1.5,
            "PARIS_COEFFICIENT" : coefficient, "PARIS_EXPONENT" : exponent, "FATIGUE_PROCESS_ZONE_LENGTH" : length, "FATIGUE_START_TIME" : 1.0}
        moment = math.sqrt(ratio * energy * 25.0 * young * inertia)
        model_part, process, nodes, strategy = self._create_beam(60, parameters, 30.0, 60.0)
        nodes[60.0, 6.0].Fix(KM.DISPLACEMENT_X)
        for y, sign_arm in ((0.0, 1.0), (3.0, -1.0)):
            for k, sign in ((0.0, 1.0), (3.0, -1.0)):
                node = self._arm_node(model_part, process, y, y + k)
                condition = model_part.CreateNewCondition("PointLoadCondition2D1N", model_part.NumberOfConditions() + 1, [node.Id], model_part.Properties[1])
                condition.SetValue(SMA.POINT_LOAD, [sign * sign_arm * moment / 3.0, 0.0, 0.0])
        rate = coefficient * ratio**exponent
        lengths = []
        fatigue = CohesiveFatigueProcess(model_part.GetModel(), KM.Parameters('{"model_part_name" : "main.interface", "front_length" : 25.0, "initial_length" : %f}' % length))
        fatigue.ExecuteInitialize()
        for step in range(101):
            self.assertTrue(Solve(strategy, model_part, 1.0 + step * 0.25 / rate))
            fatigue.ExecuteFinalizeSolutionStep()
            lengths.append(self._crack_length(model_part, process))
            if lengths[-1] > 43.0: break
        # The last part, when the process zone is developed
        half = next(i for i, x in enumerate(lengths) if x > 0.5 * (30.0 + lengths[-1]))
        return np.polyfit(0.25 * np.arange(half, len(lengths)), lengths[half:], 1)[0]

    def test_fatigue_crack_growth(self):
        """With a constant moment the crack grows with the law of Paris, whatever the load and the exponent"""
        for ratio, exponent in ((0.3, 3.0), (0.6, 3.0), (0.3, 2.0)):
            with self.subTest(ratio=ratio, exponent=exponent): self.assertAlmostEqual(self._fatigue_rate(ratio, 2.0, exponent), 1.0, delta=0.15)


if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
