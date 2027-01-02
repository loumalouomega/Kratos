import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.RBE3_process import ApplyRbe3Process
from KratosMultiphysics.StructuralMechanicsApplication.structural_junction_process import StructuralJunctionProcess

E, NU = 200.0e9, 0.3
CORNERS = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
# The intermediate nodes of the hexahedron of 20 nodes
MIDDLES = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 5), (2, 6), (3, 7), (4, 5), (5, 6), (6, 7), (7, 4)]


def _create_model_part():
    model = KM.Model()
    model_part = model.CreateModelPart("Structure")
    model_part.SetBufferSize(2)
    model_part.ProcessInfo[KM.DOMAIN_SIZE] = 3
    for variable in (KM.DISPLACEMENT, KM.ROTATION, KM.REACTION, KM.REACTION_MOMENT, KM.VOLUME_ACCELERATION, SMA.POINT_LOAD, SMA.POINT_MOMENT): model_part.AddNodalSolutionStepVariable(variable)
    return model, model_part


def _properties(model_part, number, law, nu=NU, **values):
    properties = model_part.CreateNewProperties(number)
    properties[KM.YOUNG_MODULUS], properties[KM.POISSON_RATIO], properties[KM.DENSITY] = E, nu, 7850.0
    if law: properties[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw(law).Clone()
    for name, value in values.items(): properties[KM.KratosGlobals.GetVariable(name)] = value
    return properties


def _create_solid(model_part, grids, quadratic=False, element=None, name="Solid", nu=NU):
    """Hexahedra between the planes of each direction"""
    solid = model_part.CreateSubModelPart(name)
    properties = _properties(model_part, 100 + len(model_part.Properties), "LinearElastic3DLaw" if element is None else "KirchhoffSaintVenant3DLaw", nu)
    nodes, next_id = {}, 1 + max([0] + [node.Id for node in model_part.Nodes])
    next_element = 1 + max([0] + [item.Id for item in model_part.Elements])

    def get_node(point):
        key = tuple(np.round(point, 9))
        if key not in nodes:
            nodes[key] = next_id + len(nodes)
            solid.CreateNewNode(nodes[key], *map(float, point))
        return nodes[key]
    for index in np.ndindex(*(len(grid) - 1 for grid in grids)):
        points = [np.array([grids[k][index[k] + corner[k]] for k in range(3)]) for corner in CORNERS]
        if quadratic: points += [0.5 * (points[i] + points[j]) for i, j in MIDDLES]
        solid.CreateNewElement(element or "SmallDisplacementElement3D{}N".format(len(points)), next_element, [get_node(point) for point in points], properties)
        next_element += 1
    return solid


def _create_plate(model_part, origin, first, second, thickness, name, nodes, nu=NU, element="ShellThickElement3D4N"):
    """Rectangle of shells with the vectors of the positions of the lines in two directions. "nodes" are shared by several plates"""
    plate = model_part.CreateSubModelPart(name)
    properties = _properties(model_part, 100 + len(model_part.Properties), "ReissnerMindlinShellElasticConstitutiveLaw", nu, THICKNESS=thickness)
    first_id = 1 + max([0] + [node.Id for node in model_part.Nodes])
    table = {}
    for i, a in enumerate(first):
        for j, b in enumerate(second):
            point = np.asarray(origin) + a + b
            key = tuple(np.round(point, 9))
            if key not in nodes:
                nodes[key] = first_id
                plate.CreateNewNode(first_id, *map(float, point))
                first_id += 1
            else: plate.AddNodes([nodes[key]])
            table[i, j] = nodes[key]
    next_element = 1 + max([0] + [item.Id for item in model_part.Elements])
    for i in range(len(first) - 1):
        for j in range(len(second) - 1):
            plate.CreateNewElement(element, next_element, [table[i, j], table[i + 1, j], table[i + 1, j + 1], table[i, j + 1]], properties)
            next_element += 1
    return plate


def _vectors(direction, positions):
    return [value * np.eye(3)[direction] for value in positions]


def _create_end(model_part, point, name="Beam", loads=True):
    """The node of the beam with its load"""
    part = model_part.CreateSubModelPart(name)
    node = part.CreateNewNode(1 + max(node.Id for node in model_part.Nodes), *map(float, point))
    if loads:
        number = 1 + max([0] + [condition.Id for condition in model_part.Conditions])
        properties = model_part.Properties[100] if model_part.HasProperties(100) else model_part.CreateNewProperties(99)
        part.CreateNewCondition("PointLoadCondition3D1N", number, [node.Id], properties)
        part.CreateNewCondition("PointMomentCondition3D1N", number + 1, [node.Id], properties)
    return node


def _select(model_part, name, function):
    part = model_part.CreateSubModelPart(name)
    part.AddNodes([node.Id for node in model_part.Nodes if function(node.X0, node.Y0, node.Z0)])
    return part


def _add_dofs(model_part):
    for axis in "XYZ":
        for variable, reaction in (("DISPLACEMENT_", "REACTION_"), ("ROTATION_", "REACTION_MOMENT_")):
            KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable(variable + axis), KM.KratosGlobals.GetVariable(reaction + axis), model_part)


def _fix_unused_rotations(model_part, used):
    """The nodes of the solids have rotations without stiffness"""
    for node in model_part.Nodes:
        if node.Id not in used:
            for axis in "XYZ": node.Fix(KM.KratosGlobals.GetVariable("ROTATION_" + axis))


def _fix(nodes, names):
    for node in nodes:
        for name in names: node.Fix(KM.KratosGlobals.GetVariable(name))


def _create_strategy(model_part, nonlinear=False):
    builder = KM.ResidualBasedBlockBuilderAndSolver(KM.LinearSolverFactory().Create(KM.Parameters("""{"solver_type" : "skyline_lu_factorization"}""")))
    scheme = KM.ResidualBasedIncrementalUpdateStaticScheme()
    if nonlinear: strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, scheme, KM.DisplacementCriteria(1.0e-9, 1.0e-12), builder, 30, False, True, True)
    else: strategy = KM.ResidualBasedLinearStrategy(model_part, scheme, builder, True, True, False, False)
    strategy.Initialize()
    return strategy


def _join(model, **values):
    parameters = KM.Parameters("""{"slave_model_part_name" : "Structure.Beam", "section_model_part_name" : "Structure.Section", "host_model_part_name" : "Structure.Solid"}""")
    for name, value in values.items():
        if isinstance(value, str): parameters.AddString(name, value)
        elif isinstance(value, bool): parameters.AddBool(name, value)
        elif isinstance(value, int): parameters.AddInt(name, value)
        else: parameters.AddDouble(name, value)
    process = StructuralJunctionProcess(model, parameters)
    process.ExecuteInitialize()
    return process


def _stresses(model_part, name="Solid"):
    """Positions and stresses of all the integration points"""
    points, values = [], []
    for element in model_part.GetSubModelPart(name).Elements:
        points += [list(point) for point in element.GetIntegrationPoints()]
        values += [list(stress) for stress in element.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, model_part.ProcessInfo)]
    return np.array(points), np.array(values)


class TestStructuralJunctions(KratosUnittest.TestCase):
    width, height, length = 0.2, 0.3, 0.6

    def _solid_cantilever(self, beam_point=None, free_contraction=True, divisions=(3, 2, 3), nu=NU):
        """The fixed section only has the axial supports, and the ones of the rigid motions"""
        model, model_part = _create_model_part()
        # The divisions are not regular
        grids = [np.linspace(0.0, self.length, divisions[0] + 1), self.width * np.linspace(0.0, 1.0, divisions[1] + 1)**1.3, self.height * np.linspace(0.0, 1.0, divisions[2] + 1)**1.2]
        _create_solid(model_part, grids, quadratic=True, nu=nu)
        node = _create_end(model_part, beam_point or (self.length, 0.5 * self.width, 0.5 * self.height))
        _add_dofs(model_part)
        _select(model_part, "Section", lambda x, y, z: x > self.length - 1.0e-9).RemoveNode(node.Id)
        support = [item for item in model_part.Nodes if item.X0 == 0.0]
        if free_contraction:
            _fix(support, ["DISPLACEMENT_X"])
            _fix([item for item in support if item.Y0 == 0.0 and item.Z0 == 0.0], ["DISPLACEMENT_Y", "DISPLACEMENT_Z"])
            _fix([item for item in support if item.Y0 > self.width - 1.0e-9 and item.Z0 == 0.0], ["DISPLACEMENT_Z"])
        else: _fix(support, ["DISPLACEMENT_X", "DISPLACEMENT_Y", "DISPLACEMENT_Z"])
        _fix_unused_rotations(model_part, [node.Id])
        return model, model_part, node

    def test_patch(self):
        """Tension and bending moments in two directions: the exact stresses in all the solid, with the contraction of Poisson. The beam is out of the centroid"""
        a, b, L = self.width, self.height, self.length
        offset = np.array([0.0, 0.03, -0.05])
        model, model_part, node = self._solid_cantilever((L, 0.5 * a + offset[1], 0.5 * b + offset[2]))
        _join(model)
        N, My, Mz = 4.0e5, 3.0e4, -2.0e4
        node.SetSolutionStepValue(SMA.POINT_LOAD, [N, 0.0, 0.0])
        # The moments in the centroid
        node.SetSolutionStepValue(SMA.POINT_MOMENT, [0.0, My - offset[2] * N, Mz + offset[1] * N])
        _create_strategy(model_part).Solve()
        points, stresses = _stresses(model_part)
        y, z = points[:, 1] - 0.5 * a, points[:, 2] - 0.5 * b
        Iy, Iz = a * b**3 / 12.0, b * a**3 / 12.0
        expected = np.zeros(stresses.shape)
        expected[:, 0] = N / (a * b) + My / Iy * z - Mz / Iz * y
        np.testing.assert_allclose(stresses, expected, atol=1.0e-6 * np.abs(expected).max())
        rotation = node.GetSolutionStepValue(KM.ROTATION)
        # The supports have a small rotation around X because of the contraction
        self.assertVectorAlmostEqual(list(rotation)[1:], [My * L / (E * Iy), Mz * L / (E * Iz)], 10)

    def test_comparison_with_rbe3(self):
        """With weights in the nodes the bending has local stresses"""
        errors = []
        for junction in ("consistent", "rbe3"):
            model, model_part, node = self._solid_cantilever()
            if junction == "consistent": _join(model)
            else:
                parameters = KM.Parameters("""{"main_model_part_name" : "Structure", "target_sub_model_part_name" : "Structure.Beam", "source_groups" : [{"source_sub_model_part_name" : "Section"}]}""")
                ApplyRbe3Process(model, parameters).ExecuteInitialize()
            node.SetSolutionStepValue(SMA.POINT_MOMENT, [0.0, 3.0e4, 0.0])
            _create_strategy(model_part).Solve()
            points, stresses = _stresses(model_part)
            expected = 3.0e4 / (self.width * self.height**3 / 12.0) * (points[:, 2] - 0.5 * self.height)
            errors.append(np.abs(stresses[:, 0] - expected).max() / np.abs(expected).max())
        self.assertLess(errors[0], 1.0e-6)
        self.assertGreater(errors[1], 0.1)

    def test_torsion_and_shear(self):
        """Half solid and half beam: displacement of the end and twist of the theory of beams"""
        for case in ("torsion", "shear"):
            self._check_solid_and_beam(case)

    def _check_solid_and_beam(self, case):
        model, model_part, node = self._solid_cantilever(free_contraction=False, divisions=(4, 3, 4))
        beam = model_part.GetSubModelPart("Beam")
        a, b, L = self.width, self.height, self.length
        end = _create_end(model_part, (2.0 * L, 0.5 * a, 0.5 * b), "End")
        beam_part = model_part.CreateSubModelPart("BeamElements")
        torsion = a**3 * b * (1.0 / 3.0 - 0.21 * a / b * (1.0 - a**4 / (12.0 * b**4)))
        properties = _properties(model_part, 50, "TimoshenkoBeamElasticConstitutiveLaw3D", CROSS_AREA=a * b, I22=a * b**3 / 12.0, I33=b * a**3 / 12.0, IT=torsion, AREA_EFFECTIVE_Y=5.0 / 6.0 * a * b, AREA_EFFECTIVE_Z=5.0 / 6.0 * a * b)
        beam_part.AddNodes([node.Id, end.Id])
        beam_part.CreateNewElement("LinearTimoshenkoBeamElement3D2N", 1000, [node.Id, end.Id], properties)
        _add_dofs(model_part)
        for axis in "XYZ": end.Free(KM.KratosGlobals.GetVariable("ROTATION_" + axis))
        _join(model)
        P, T, G = 1.0e5, 2.0e4, 0.5 * E / (1.0 + NU)
        if case == "torsion":
            # The warping of the support is free
            for item in model_part.Nodes:
                if item.X0 == 0.0 and item.Z0 != 0.0: item.Free(KM.DISPLACEMENT_X)
            end.SetSolutionStepValue(SMA.POINT_MOMENT, [T, 0.0, 0.0])
        else: end.SetSolutionStepValue(SMA.POINT_LOAD, [0.0, 0.0, P])
        _create_strategy(model_part).Solve()
        if case == "torsion":
            self.assertAlmostEqual(end.GetSolutionStepValue(KM.ROTATION_X) / (T * 2.0 * L / (G * torsion)), 1.0, delta=0.03)
            return
        deflection = P * (2.0 * L)**3 / (3.0 * E * a * b**3 / 12.0) + P * 2.0 * L / (G * 5.0 / 6.0 * a * b)
        self.assertAlmostEqual(end.GetSolutionStepValue(KM.DISPLACEMENT_Z) / deflection, 1.0, delta=0.02)
        # Without peak in the junction: the largest axial stress is in the support
        points, stresses = _stresses(model_part)
        last = points[:, 0] > 0.8 * L
        expected = P * (2.0 * L - points[:, 0]) / (a * b**3 / 12.0) * -(points[:, 2] - 0.5 * b)
        self.assertLess(np.abs(stresses[last, 0] - expected[last]).max(), 0.08 * np.abs(expected[last]).max())

    def test_profile(self):
        """I section of shells, with its edges. Pure bending in both directions and tension, without the coefficient of Poisson"""
        L, h, b, tw, tf = 1.0, 0.3, 0.2, 0.01, 0.016
        area, strong, weak = h * tw + 2.0 * b * tf, tw * h**3 / 12.0 + 2.0 * (b * tf * h**2 / 4.0 + b * tf**3 / 12.0), 2.0 * tf * b**3 / 12.0 + h * tw**3 / 12.0
        model, model_part = _create_model_part()
        nodes, x = {}, _vectors(0, np.linspace(0.0, L, 7))
        web = _vectors(2, np.linspace(-0.5 * h, 0.5 * h, 5))
        _create_plate(model_part, (0.0, 0.0, 0.0), x, web, tw, "Web", nodes, 0.0)
        for name, sign in (("Bottom", -0.5), ("Top", 0.5)): _create_plate(model_part, (0.0, 0.0, sign * h), x, _vectors(1, np.linspace(-0.5 * b, 0.5 * b, 5)), tf, name, nodes, 0.0)
        shells = model_part.CreateSubModelPart("Shells")
        shells.AddNodes([node.Id for node in model_part.Nodes])
        shells.AddElements([element.Id for element in model_part.Elements])
        _select(model_part, "Section", lambda x, y, z: x > L - 1.0e-9)
        node = _create_end(model_part, (L, 0.0, 0.0))
        _add_dofs(model_part)
        _fix([item for item in model_part.Nodes if item.X0 == 0.0], ["DISPLACEMENT_X", "ROTATION_Y", "ROTATION_Z"])
        _fix([item for item in model_part.Nodes if item.X0 == 0.0 and item.Y0 == 0.0], ["DISPLACEMENT_Y"])
        _fix([item for item in model_part.Nodes if item.X0 == 0.0 and item.Y0 == 0.0 and item.Z0 == 0.0], ["DISPLACEMENT_Z"])
        utility = SMA.JunctionUtility(model_part)
        result = utility.JoinBeam(node, model_part.GetSubModelPart("Section"), shells)
        self.assertVectorAlmostEqual(list(result), [area, L, 0.0, 0.0])
        strategy = _create_strategy(model_part)
        N, My, Mz = 1.0e5, 1.0e4, 2.0e3
        node.SetSolutionStepValue(SMA.POINT_LOAD, [N, 0.0, 0.0])
        node.SetSolutionStepValue(SMA.POINT_MOMENT, [0.0, My, Mz])
        strategy.Solve()
        self.assertAlmostEqual(node.GetSolutionStepValue(KM.DISPLACEMENT_X) / (N * L / (E * area)), 1.0, delta=1.0e-3)
        self.assertAlmostEqual(node.GetSolutionStepValue(KM.ROTATION_Y) / (My * L / (E * strong)), 1.0, delta=0.01)
        self.assertAlmostEqual(node.GetSolutionStepValue(KM.ROTATION_Z) / (Mz * L / (E * weak)), 1.0, delta=0.01)
        for item in model_part.GetSubModelPart("Section").Nodes:
            expected = L / E * (N / area + My / strong * item.Z0 - Mz / weak * item.Y0)
            self.assertAlmostEqual(item.GetSolutionStepValue(KM.DISPLACEMENT_X), expected, delta=0.01 * L / E * (N / area + My / strong * 0.5 * h))

    def test_slab(self):
        """A column over an area of a slab: the resultants, and the mean motion of the area"""
        model, model_part = _create_model_part()
        positions = np.linspace(0.0, 2.0, 11)
        slab = _create_plate(model_part, (0.0, 0.0, 0.0), _vectors(0, positions), _vectors(1, positions), 0.2, "Slab", {})
        _select(model_part, "Section", lambda x, y, z: 0.7 < x < 1.3 and 0.5 < y < 1.1)
        node = _create_end(model_part, (1.0, 0.8, 0.5))
        _add_dofs(model_part)
        edges = [item for item in slab.Nodes if item.X0 in (0.0, 2.0) or item.Y0 in (0.0, 2.0)]
        _fix(edges, ["DISPLACEMENT_X", "DISPLACEMENT_Y", "DISPLACEMENT_Z"])
        area = SMA.JunctionUtility(model_part).JoinBeam(node, model_part.GetSubModelPart("Section"), slab)
        self.assertVectorAlmostEqual(list(area), [0.4 * 0.4 * 0.2, 1.0, 0.8, 0.0])
        node.SetSolutionStepValue(SMA.POINT_LOAD, [0.0, 0.0, -1.0e5])
        _create_strategy(model_part).Solve()
        self.assertAlmostEqual(sum(item.GetSolutionStepValue(KM.REACTION_Z) for item in edges), 1.0e5, delta=1.0)
        self.assertAlmostEqual(sum(item.GetSolutionStepValue(KM.REACTION_Z) * item.Y0 for item in edges), 0.8e5, delta=1.0)
        values = [item.GetSolutionStepValue(KM.DISPLACEMENT_Z) for item in model_part.GetSubModelPart("Section").Nodes]
        self.assertTrue(min(values) < node.GetSolutionStepValue(KM.DISPLACEMENT_Z) < max(values) < 0.0)

    def _shell_and_solid(self, load, nu, divisions=(3, 2), parts=4):
        """A plate with a solid first part and shells in the second one, whose meshes do not match. The normal is Z"""
        L, width, t = 0.5, 0.6, 0.1
        model, model_part = _create_model_part()
        solid = _create_solid(model_part, [np.linspace(0.0, L, 5), np.linspace(0.0, width, divisions[0] + 1), np.linspace(-0.5 * t, 0.5 * t, divisions[1] + 1)], quadratic=True, nu=nu)
        shell = _create_plate(model_part, (L, 0.0, 0.0), _vectors(0, np.linspace(0.0, L, 5)), _vectors(1, np.linspace(0.0, width, 6)), t, "Shell", {}, nu)
        _add_dofs(model_part)
        edge = model_part.CreateSubModelPart("Edge")
        edge.AddNodes([node.Id for node in shell.Nodes if node.X0 == L])
        ends = [node for node in shell.Nodes if node.X0 == 2.0 * L]
        properties = model_part.CreateNewProperties(98)
        for i, node in enumerate(sorted(ends, key=lambda node: node.Y0)):
            factor = width / 5.0 * (0.5 if i in (0, 5) else 1.0)
            shell.CreateNewCondition("PointLoadCondition3D1N", 2 * i + 1, [node.Id], properties)
            shell.CreateNewCondition("PointMomentCondition3D1N", 2 * i + 2, [node.Id], properties)
            node.SetSolutionStepValue(SMA.POINT_LOAD, [factor * load[0], 0.0, factor * load[1]])
            node.SetSolutionStepValue(SMA.POINT_MOMENT, [0.0, factor * load[2], 0.0])
        support = [node for node in solid.Nodes if node.X0 == 0.0]
        _fix(support, ["DISPLACEMENT_X"])
        _fix([node for node in support if node.Z0 == 0.0], ["DISPLACEMENT_Z"])
        _fix([node for node in support if node.Z0 == 0.0 and node.Y0 == 0.0], ["DISPLACEMENT_Y"])
        _fix_unused_rotations(model_part, {node.Id for node in shell.Nodes})
        _join(model, type="shell_to_solid", slave_model_part_name="Structure.Edge", shell_model_part_name="Structure.Shell", number_of_divisions=parts)
        _create_strategy(model_part).Solve()
        points, stresses = _stresses(model_part)
        return ends, points, stresses, (L, width, t), support

    def test_shell_to_solid(self):
        """The plate of two parts has the stresses of only one"""
        # Tension with Poisson's ratio, which the junction does not restrain in the thickness nor in the edge
        # With meshes that do not match the integrals are not exact, and the error decreases with the divisions
        errors = []
        for divisions, parts in (((5, 2), 2), ((3, 2), 2), ((3, 2), 4), ((3, 2), 12)):
            ends, _, stresses, (L, _, t), _ = self._shell_and_solid((1.0e6, 0.0, 0.0), NU, divisions, parts)
            expected = np.zeros(stresses.shape)
            expected[:, 0] = 1.0e6 / t
            errors.append(np.abs(stresses - expected).max() * t / 1.0e6)
        self.assertLess(errors[0], 1.0e-7)
        self.assertLess(errors[2], 3.0e-3)
        self.assertLess(errors[3], 0.3 * errors[1])
        for node in ends: self.assertAlmostEqual(node.GetSolutionStepValue(KM.DISPLACEMENT_X) * E * t / (1.0e6 * 2.0 * L), 1.0, 4)
        # Bending
        ends, points, stresses, _, _ = self._shell_and_solid((0.0, 0.0, 1.0e4), 0.0)
        expected = np.zeros(stresses.shape)
        expected[:, 0] = 1.0e4 * 12.0 / t**3 * points[:, 2]
        np.testing.assert_allclose(stresses, expected, atol=2.0e-3 * 6.0e6)
        for node in ends:
            self.assertAlmostEqual(node.GetSolutionStepValue(KM.ROTATION_Y) * E * t**3 / 12.0 / (1.0e4 * 2.0 * L), 1.0, 3)
            self.assertAlmostEqual(node.GetSolutionStepValue(KM.DISPLACEMENT_Z) * E * t**3 / 12.0 / (-0.5e4 * (2.0 * L)**2), 1.0, 2)
        # Shear force: its resultant in the supports, and the deflection
        ends, _, _, (L, width, _), support = self._shell_and_solid((0.0, 1.0e4, 0.0), 0.0)
        self.assertAlmostEqual(sum(node.GetSolutionStepValue(KM.REACTION_Z) for node in support) / (-1.0e4 * width), 1.0, 6)
        deflection = 1.0e4 * (2.0 * L)**3 / (3.0 * E * t**3 / 12.0) + 1.0e4 * 2.0 * L / (0.5 * E * 5.0 / 6.0 * t)
        for node in ends: self.assertAlmostEqual(node.GetSolutionStepValue(KM.DISPLACEMENT_Z) / deflection, 1.0, delta=0.01)

    def test_large_rotation(self):
        """A solid whose end rotates 90 degrees with the beam that it has: without stresses, and with a load in the rotated system the same answer"""
        results = []
        for angle, steps in ((0.0, 1), (0.5 * math.pi, 30)):
            model, model_part = _create_model_part()
            solid = _create_solid(model_part, [np.linspace(0.0, 0.5, 4), np.linspace(-0.05, 0.05, 2), np.linspace(-0.05, 0.05, 2)], element="TotalLagrangianElement3D8N", nu=0.0)
            node = _create_end(model_part, (0.5, 0.0, 0.0), loads=False)
            end = _create_end(model_part, (1.5, 0.0, 0.0), "End")
            beam = model_part.CreateSubModelPart("BeamElements")
            properties = _properties(model_part, 50, "BeamConstitutiveLaw", CROSS_AREA=0.01, I22=1.0e-4 / 12.0, I33=1.0e-4 / 12.0, TORSIONAL_INERTIA=1.4e-5)
            beam.AddNodes([node.Id, end.Id])
            beam.CreateNewElement("CrBeamElement3D2N", 1000, [node.Id, end.Id], properties)
            _add_dofs(model_part)
            _select(model_part, "Section", lambda x, y, z: x == 0.5).RemoveNode(node.Id)
            support = [item for item in solid.Nodes if item.X0 == 0.0]
            _fix(support, ["DISPLACEMENT_X", "DISPLACEMENT_Y", "DISPLACEMENT_Z"])
            _fix_unused_rotations(model_part, [node.Id, end.Id])
            process = _join(model, large_rotations=True)
            strategy = _create_strategy(model_part, True)

            def solve(number, value, factor):
                model_part.CloneTimeStep(float(number))
                process.ExecuteInitializeSolutionStep()
                c, s = math.cos(value), math.sin(value)
                # Around Z
                for item in support:
                    item.SetSolutionStepValue(KM.DISPLACEMENT_X, -s * item.Y0)
                    item.SetSolutionStepValue(KM.DISPLACEMENT_Y, (c - 1.0) * item.Y0)
                end.SetSolutionStepValue(SMA.POINT_LOAD, [-factor * s * 1.0e5, factor * c * 1.0e5, factor * 0.3e5])
                strategy.Solve()
            for step in range(1, steps + 1): solve(step, angle * step / steps, 0.0)
            _, stresses = _stresses(model_part)
            # The error of the rotation in each step is its cube divided by six
            self.assertLess(np.abs(stresses).max(), 1.0e-3 * E * (angle / steps) + 1.0)
            self.assertAlmostEqual(node.GetSolutionStepValue(KM.ROTATION_Z), angle, delta=1.0e-3)
            c, s = math.cos(angle), math.sin(angle)
            self.assertVectorAlmostEqual([node.X, node.Y, node.Z], [0.5 * c, 0.5 * s, 0.0], 4)
            start = np.array([end.X, end.Y, end.Z])
            self.assertVectorAlmostEqual(list(start), [1.5 * c, 1.5 * s, 0.0], 2)
            for step in range(4): solve(steps + 1 + step, angle, 0.25 * (step + 1))
            change = np.array([end.X, end.Y, end.Z]) - start
            results.append([c * change[0] + s * change[1], -s * change[0] + c * change[1], change[2]])
        self.assertGreater(results[0][1], 0.02)
        np.testing.assert_allclose(results[1], results[0], atol=0.01 * results[0][1])

    def test_errors(self):
        model, model_part, node = self._solid_cantilever()
        with self.assertRaisesRegex(Exception, "must have only the node"): _join(model, slave_model_part_name="Structure.Section")
        with self.assertRaisesRegex(Exception, "\"shell_to_solid\", not \"other\""): _join(model, type="other")
        node.Fix(KM.DISPLACEMENT_X)
        with self.assertRaisesRegex(Exception, "is fixed"): _join(model)
        node.Free(KM.DISPLACEMENT_X)
        _join(model)
        with self.assertRaisesRegex(Exception, "already depends on other nodes"): _join(model)
        model_part.CreateSubModelPart("Empty")
        with self.assertRaisesRegex(Exception, "has a face or an edge in"): _join(model, section_model_part_name="Structure.Empty")


if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
