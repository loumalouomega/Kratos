import json
from math import pi, sqrt

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
from frictional_blocks_utilities import CreateParameters, FrictionalBlocksAnalysis, FixDisplacement, TotalReaction
from KratosMultiphysics.ContactStructuralMechanicsApplication.nitsche_contact_process import NitscheContactProcess

VARIABLES = (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z)
REACTIONS = (KM.REACTION_X, KM.REACTION_Y, KM.REACTION_Z)
# Nodes of each element in the unit cell, with the local positions, and the corresponding order of the mesh
CELLS = {
    "2D3N" : (1, [(0, 0), (1, 0), (1, 1)], [(0, 0), (1, 1), (0, 1)]),
    "2D4N" : (1, [(0, 0), (1, 0), (1, 1), (0, 1)]),
    "2D6N" : (2, [(0, 0), (2, 0), (2, 2), (1, 0), (2, 1), (1, 1)], [(0, 0), (2, 2), (0, 2), (1, 1), (1, 2), (0, 1)]),
    "2D8N" : (2, [(0, 0), (2, 0), (2, 2), (0, 2), (1, 0), (2, 1), (1, 2), (0, 1)]),
    "2D9N" : (2, [(0, 0), (2, 0), (2, 2), (0, 2), (1, 0), (2, 1), (1, 2), (0, 1), (1, 1)]),
    "3D8N" : (1, [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]),
    "3D4N" : (1, *([[(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)][i] for i in t] for t in ((0, 1, 2, 6), (0, 2, 3, 6), (0, 3, 7, 6), (0, 7, 4, 6), (0, 4, 5, 6), (0, 5, 1, 6))))}


class _Problem:
    """ Blocks with regular meshes, and the contact of Nitsche between them

    blocks -- Dictionary name : (element, divisions of each direction, mapping of the unit cube[, Young modulus])
    law, values -- The constitutive law and the properties of all the blocks
    """
    def __init__(self, blocks, law=None, values=None, slave="upper_bottom", master="lower_top", poisson_ratio=0.3, **settings):
        self.model = KM.Model()
        self.part = self.model.CreateModelPart("Structure", 2)
        for variable in (KM.DISPLACEMENT, KM.REACTION, KM.VOLUME_ACCELERATION, KM.NORMAL): self.part.AddNodalSolutionStepVariable(variable)
        dimension = len(next(iter(blocks.values()))[1])
        self.dimension = dimension
        self.part.ProcessInfo[KM.DOMAIN_SIZE] = dimension
        element_id = 0
        self.ids = {}
        for number, (name, (element, divisions, mapping, *modulus)) in enumerate(blocks.items()):
            properties = self.part.CreateNewProperties(number + 1)
            for variable, value in {KM.YOUNG_MODULUS : modulus[0] if modulus else 1000.0, KM.POISSON_RATIO : poisson_ratio, KM.DENSITY : 1.0, KM.THICKNESS : 1.0, **(values or {})}.items(): properties[variable] = value
            law_name = law or ("LinearElasticPlaneStrain2DLaw" if dimension == 2 else "LinearElastic3DLaw")
            properties[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw(law_name).Clone()
            order, *cells = CELLS[element[-4:]]
            part = self.part.CreateSubModelPart(name)
            points, ids = {}, []
            for cell in np.ndindex(*divisions):
                for nodes in cells:
                    connectivity = []
                    for node in nodes:
                        index = tuple(order * c + n for c, n in zip(cell, node))
                        if index not in points:
                            points[index] = self.part.NumberOfNodes() + 1
                            position = list(mapping(*(i / (order * n) for i, n in zip(index, divisions))))
                            self.part.CreateNewNode(points[index], *(position + [0.0] * (3 - dimension)))
                        connectivity.append(points[index])
                    element_id += 1
                    self.part.CreateNewElement(element, element_id, connectivity, properties)
                    ids.append(element_id)
            part.AddNodes(list(points.values()))
            part.AddElements(ids)
            for side, value in (("bottom", 0), ("top", order * divisions[-1])):
                self.part.CreateSubModelPart(name + "_" + side).AddNodes([i for index, i in points.items() if index[-1] == value])
            self.ids[name] = points
        for variable, reaction in zip(VARIABLES[:dimension], REACTIONS): KM.VariableUtils().AddDof(variable, reaction, self.part)
        parameters = {"model_part_name" : "Structure", "slave_model_part_name" : "Structure." + slave, "master_model_part_name" : "Structure." + master, **settings}
        self.process = NitscheContactProcess(self.model, KM.Parameters(json.dumps(parameters)))
        self.process.ExecuteInitialize()
        self.strategy, self.iterations = None, []
        KM.EntitiesUtilities.InitializeAllEntities(self.part)

    def Nodes(self, name): return self.part.GetSubModelPart(name).Nodes

    def Positions(self, name): return np.array([[node.X0, node.Y0, node.Z0] for node in self.Nodes(name)])

    def Get(self, name, variable): return np.array([node.GetSolutionStepValue(variable) for node in self.Nodes(name)])

    def Impose(self, name, **values):
        for key, value in values.items():
            variable = VARIABLES["xyz".index(key)]
            for node in self.Nodes(name):
                node.Fix(variable)
                node.SetSolutionStepValue(variable, value(node) if callable(value) else value)

    def Solve(self, time=1.0, maximum=30, tolerance=1.0e-10):
        """ One step. The conditions have to be imposed by the function before """
        if self.strategy is None:
            from KratosMultiphysics import python_linear_solver_factory
            solver = python_linear_solver_factory.ConstructSolver(KM.Parameters('{"solver_type" : "LinearSolversApplication.sparse_lu"}'))
            criterion = KM.DisplacementCriteria(tolerance, 1.0e-14)
            self.strategy = KM.ResidualBasedNewtonRaphsonStrategy(self.part, KM.ResidualBasedIncrementalUpdateStaticScheme(), criterion, KM.ResidualBasedBlockBuilderAndSolver(solver), maximum, True, True, True)
            self.strategy.SetEchoLevel(0)
            criterion.SetEchoLevel(0)
            self.strategy.Initialize()
        self.process.ExecuteInitializeSolutionStep()
        self.strategy.InitializeSolutionStep()
        self.strategy.Predict()
        converged = self.strategy.SolveSolutionStep()
        self.iterations.append(self.part.ProcessInfo[KM.NL_ITERATION_NUMBER])
        self.strategy.FinalizeSolutionStep()
        self.process.ExecuteFinalizeSolutionStep()
        return converged

    def Advance(self, time, conditions):
        """ Next step, with the values of conditions(problem, time) """
        self.part.CloneTimeStep(time)
        conditions(self, time)
        return self.Solve(time)


def _box(x, y): return lambda a, b : (x[0] + (x[1] - x[0]) * a, y[0] + (y[1] - y[0]) * b)

def _box_3d(x, y, z): return lambda a, b, c : (x[0] + (x[1] - x[0]) * a, y[0] + (y[1] - y[0]) * b, z[0] + (z[1] - z[0]) * c)


class TestNitscheContact(KratosUnittest.TestCase):
    """ Contact with the method of Nitsche """

    def setUp(self):
        severity = KM.Logger.GetDefaultOutput().GetSeverity()
        KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
        self.addCleanup(KM.Logger.GetDefaultOutput().SetSeverity, severity)

    def test_tangent(self):
        """ Derivatives by finite differences, with closed and open points, stick and slip, curved faces and large displacements """
        random = np.random.default_rng(3)
        flat = {"lower" : _box((-0.3, 1.2), (0.0, 1.0)), "upper" : _box((0.0, 1.0), (1.0, 1.6))}
        flat_3d = {"lower" : _box_3d((-0.3, 1.2), (-0.2, 1.1), (0.0, 1.0)), "upper" : _box_3d((0.0, 1.0), (0.0, 1.0), (1.0, 1.6))}
        cases = [(prefix + kind, symmetry, friction) for prefix in ("SmallDisplacementElement", "TotalLagrangianElement") for kind in ("2D3N", "2D4N", "2D6N", "2D8N", "3D4N", "3D8N")
            for symmetry in ((1.0, 0.0, -1.0) if prefix.startswith("Small") else (0.0,)) for friction in ({}, {"friction_coefficient" : 0.3, "friction_threshold" : 2.0}, {"friction_threshold" : 1.0e6})]
        for element, symmetry, friction in cases:
            with self.subTest(element=element, symmetry=symmetry, friction=friction):
                is_3d = "3D" in element
                shapes = flat_3d if is_3d else flat
                divisions = ((2, 1, 1), (1, 1, 1)) if is_3d else ((3, 1), (2, 1))
                problem = _Problem({name : (element, n, shapes[name]) for name, n in zip(("lower", "upper"), divisions)}, symmetry_factor=symmetry, stabilization_factor=0.3, **friction)
                problem.process.ExecuteInitializeSolutionStep()
                for node in problem.part.Nodes:
                    values = 0.02 * random.uniform(-1.0, 1.0, 3)
                    if node.Id in problem.part.GetSubModelPart("upper").Nodes: values[problem.dimension - 1] -= 0.025
                    for variable, value in zip(VARIABLES[:problem.dimension], values): node.SetSolutionStepValue(variable, value)
                def Move():
                    # The total Lagrangian elements use the coordinates
                    for node in problem.part.Nodes: node.X, node.Y, node.Z = (initial + value for initial, value in zip((node.X0, node.Y0, node.Z0), node.GetSolutionStepValue(KM.DISPLACEMENT)))

                Move()
                largest = 0.0
                for condition in problem.process.conditions.Conditions:
                    dofs = condition.GetDofList(problem.part.ProcessInfo)
                    matrix, vector = KM.Matrix(), KM.Vector()
                    condition.CalculateLocalSystem(matrix, vector, problem.part.ProcessInfo)
                    matrix, numerical, step = np.array(matrix), np.zeros((len(dofs),) * 2), 1.0e-6
                    for j, dof in enumerate(dofs):
                        value = dof.GetSolutionStepValue()
                        for sign in (1.0, -1.0):
                            dof.SetSolutionStepValue(value + sign * step)
                            Move()
                            condition.CalculateRightHandSide(vector, problem.part.ProcessInfo)
                            numerical[:, j] -= sign * np.array(vector) / (2.0 * step)
                        dof.SetSolutionStepValue(value)
                        Move()
                    if np.abs(matrix).max() > 0.0: self.assertLess(np.abs(matrix - numerical).max() / np.abs(matrix).max(), 1.0e-5)
                    largest = max(largest, np.abs(matrix).max())
                self.assertGreater(largest, 1.0)

    def test_patch(self):
        """ Uniform pressure with meshes that do not match, for all the elements, the three variants, and the stress of one body or of the other one """
        flat = {"lower" : _box((0.0, 1.0), (0.0, 1.0)), "upper" : _box((0.0, 1.0), (1.0, 1.5))}
        flat_3d = {"lower" : _box_3d((0.0, 1.0), (0.0, 1.0), (0.0, 1.0)), "upper" : _box_3d((0.0, 1.0), (0.0, 1.0), (1.0, 1.5))}
        surfaces = ("upper_bottom", "lower_top")
        for kind in ("2D3N", "2D4N", "2D6N", "2D8N", "2D9N", "3D4N", "3D8N"):
            for slave, master in (surfaces, surfaces[::-1]):
                for symmetry in (1.0, 0.0, -1.0):
                    with self.subTest(kind=kind, slave=slave, symmetry=symmetry):
                        is_3d = kind.startswith("3D")
                        shapes, divisions = (flat_3d, ((3, 3, 1), (2, 2, 1))) if is_3d else (flat, ((3, 2), (2, 1)))
                        problem = _Problem({name : ("SmallDisplacementElement" + kind, n, shapes[name]) for name, n in zip(("lower", "upper"), divisions)}, slave=slave, master=master, symmetry_factor=symmetry)
                        direction = "xyz"[problem.dimension - 1]
                        problem.Impose("lower_bottom", **{direction : 0.0})
                        problem.Impose("upper_top", **{direction : -0.01})
                        for node in problem.part.Nodes:
                            for variable, position in zip(VARIABLES[:problem.dimension - 1], (node.X0, node.Y0)):
                                if position == 0.0: node.Fix(variable)
                        self.assertTrue(problem.Solve())
                        pressure = 1000.0 / (1.0 if is_3d else 1.0 - 0.3**2) * 0.01 / 1.5
                        for node in problem.Nodes(slave):
                            self.assertAlmostEqual(node.GetValue(KM.CONTACT_PRESSURE) / pressure, 1.0, 9)
                            self.assertTrue(node.Is(KM.ACTIVE))
                        force = [0.0] * 3
                        force[problem.dimension - 1] = pressure * (1.0 if slave == "upper_bottom" else -1.0)
                        np.testing.assert_allclose(problem.process.force, force, atol=1.0e-9)
                        self.assertAlmostEqual(problem.Get("upper_top", REACTIONS[problem.dimension - 1]).sum(), -pressure, 9)

    def test_opening_and_offset(self):
        """ The contact opens without tension and closes again, and an offset of the surface is part of the penetration """
        problem = _Problem({"lower" : ("SmallDisplacementElement2D4N", (3, 2), _box((0.0, 1.0), (0.0, 1.0))), "upper" : ("SmallDisplacementElement2D4N", (2, 1), _box((0.0, 1.0), (1.0, 1.5)))}, poisson_ratio=0.0, search_distance=0.1)
        for time, (movement, offset, expected) in enumerate(((-0.015, 0.0, 10.0), (0.01, 0.0, 0.0), (-0.03, 0.0, 20.0), (0.01, 0.025, 10.0)), 1):
            for node in problem.Nodes("upper_bottom"): node.SetValue(CSMA.CONTACT_OFFSET, offset)

            def Conditions(problem, time):
                problem.Impose("lower_bottom", x=0.0, y=0.0)
                # All the block moves, or it would be free without contact
                problem.Impose("upper_top", x=0.0, y=movement)

            self.assertTrue(problem.Advance(float(time), Conditions))
            self.assertAlmostEqual(-problem.Get("upper_top", KM.REACTION_Y).sum(), expected, 8)

    def _Cylinder(self, divisions, normal_steps, shear_steps, element="SmallDisplacementElement2D4N", **settings):
        """ Cylinder of unit radius over a block of the same material, pressed and then sheared. The half width is meshed with the given divisions """
        points, size = list(np.linspace(0.0, 0.15, int(1.5 * divisions) + 1)), 0.1 / divisions
        first = len(points) - 1
        while points[-1] < 1.0:
            size *= 1.35
            points.append(points[-1] + size)
        line = np.array(points)
        line[first:] = line[first] + (line[first:] - line[first]) * (1.0 - line[first]) / (line[-1] - line[first])
        xs, n = np.concatenate([-line[:0:-1], line]), len(line) - 1
        horizontal, vertical = lambda a : np.interp(2 * n * a, range(2 * n + 1), xs), lambda b : np.interp(n * b, range(n + 1), line)
        upper = lambda a, b : (horizontal(a), vertical(b) + (1.0 - vertical(b)) * min(0.5 * horizontal(a)**2, 0.2))
        problem = _Problem({"lower" : (element, (2 * n, n), lambda a, b : (horizontal(a), -vertical(1.0 - b))), "upper" : (element, (2 * n, n), upper)}, **settings)

        def Conditions(problem, time):
            problem.Impose("lower_bottom", x=0.0, y=0.0)
            problem.Impose("upper_top", x=6.0e-3 * max(time - normal_steps, 0.0) / max(shear_steps, 1), y=-0.02 * min(time / normal_steps, 1.0))

        for step in range(1, normal_steps + shear_steps + 1):
            if not problem.Advance(float(step), Conditions): return problem, None
        shear, normal = (-problem.Get("upper_top", variable).sum() for variable in REACTIONS[:2])
        nodes = np.array(sorted((node.X0, node.GetValue(KM.CONTACT_PRESSURE), abs(node.GetValue(CSMA.AUGMENTED_TANGENT_CONTACT_PRESSURE)[0])) for node in problem.Nodes("upper_bottom")))
        half_width = sqrt(4.0 * normal / (pi * 1.0e3 / (2.0 * (1.0 - 0.3**2))))
        return problem, (shear, normal, half_width, nodes)

    def test_hertz(self):
        """ Pressure of Hertz, and the range of the stabilization of each variant """
        ranges = {1.0 : (0.1, 0.3), 0.0 : (0.1, 0.3, 1.0), -1.0 : (0.3, 1.0, 10.0, 100.0)}
        for symmetry, factors in ranges.items():
            for factor in factors:
                with self.subTest(symmetry=symmetry, factor=factor):
                    problem, results = self._Cylinder(10, 2, 0, symmetry_factor=symmetry, stabilization_factor=factor)
                    self.assertIsNotNone(results)
                    self.assertLess(max(problem.iterations), 15)
                    _, normal, half_width, nodes = results
                    inner = np.abs(nodes[:, 0]) < 0.9 * half_width
                    np.testing.assert_allclose(nodes[inner, 1] * pi * half_width / (2.0 * normal), np.sqrt(1.0 - (nodes[inner, 0] / half_width)**2), atol=0.01)
        # The symmetric variant is not stable over its limit
        with self.assertRaises((AssertionError, RuntimeError)): self.assertIsNotNone(self._Cylinder(10, 2, 0, symmetry_factor=1.0, stabilization_factor=10.0)[1])

    def test_partial_slip(self):
        """ R.D. Mindlin, Compliance of elastic bodies in contact, J. Appl. Mech. 16 (1949): the center of the contact sticks, in the half width c = a sqrt(1 - Q / (mu P)) """
        for kind, divisions in (("2D4N", 10), ("2D3N", 10), ("2D8N", 6)):
            with self.subTest(kind=kind):
                problem, results = self._Cylinder(divisions, 4, 4, "SmallDisplacementElement" + kind, friction_coefficient=0.3)
                self.assertIsNotNone(results)
                self.assertLess(max(problem.iterations), 15)
                shear, normal, half_width, nodes = results
                stick_width = half_width * sqrt(1.0 - abs(shear) / (0.3 * normal))
                maximum, size = 0.6 * normal / (pi * half_width), 0.1 / divisions
                distance = np.abs(nodes[:, 0])
                slip = (distance > stick_width + 1.5 * size) & (distance < 0.95 * half_width)
                self.assertGreater(np.count_nonzero(slip), 1)
                np.testing.assert_allclose(nodes[slip, 2], maximum * np.sqrt(1.0 - (distance[slip] / half_width)**2), atol=0.05 * maximum)
                np.testing.assert_allclose(nodes[slip, 2], 0.3 * nodes[slip, 1], rtol=1.0e-2)
                stick = distance < stick_width - 1.5 * size
                self.assertTrue(np.all(nodes[stick, 2] < 0.9 * 0.3 * nodes[stick, 1]))

    def _Punch(self, element, law, values, movement, steps, **settings):
        """ Rigid punch in a block, pressed and then moved. The stress is the one of the block """
        problem = _Problem({"lower" : (element, (12, 4), _box((-1.5, 1.5), (-1.0, 0.0))), "upper" : (element, (5, 1), _box((-0.5, 0.5), (0.0, 0.2)))}, law=law, values=values, slave="lower_top", master="upper_bottom", **settings)

        def Conditions(problem, time):
            problem.Impose("lower_bottom", x=0.0, y=0.0)
            problem.Impose("upper", x=movement[0] * max(0.0, 2.0 * time / steps - 1.0), y=movement[1] * min(1.0, 2.0 * time / steps))

        forces = []
        for step in range(1, steps + 1):
            self.assertTrue(problem.Advance(float(step), Conditions))
            forces.append([-problem.Get("upper", variable).sum() for variable in REACTIONS[:2]])
            np.testing.assert_allclose(problem.process.force[:2], np.negative(forces[-1]), atol=1.0e-6)
        return problem, np.array(forces)

    def test_large_displacements(self):
        """ Hyperelastic block with a penetration of 20 % and sliding, with few iterations """
        for kind in ("2D4N", "2D8N"):
            for friction in (0.0, 0.3):
                with self.subTest(kind=kind, friction=friction):
                    problem, forces = self._Punch("TotalLagrangianElement" + kind, "HyperElasticPlaneStrain2DLaw", {}, (0.4, -0.2), 20, friction_coefficient=friction)
                    self.assertLess(max(problem.iterations), 9)
                    self.assertTrue(np.all(np.diff(forces[:10, 1]) > 0.0))
                    # The border of the punch is not horizontal in the deformed surface, so the ratio is not exact
                    self.assertAlmostEqual(abs(forces[-1, 0]) / forces[-1, 1], friction, delta=0.03)

    def test_plasticity(self):
        """ The stress of the contact is the one of the law, with the same iterations as the elements """
        law, hardening = "SmallStrainImplicitVonMisesPlaneStrain2DLaw", KM.KratosGlobals.GetVariable("ISOTROPIC_HARDENING_MODULUS")
        for kind in ("2D4N", "2D6N", "2D8N"):
            for friction in (0.0, 0.3):
                with self.subTest(kind=kind, friction=friction):
                    problem, forces = self._Punch("SmallDisplacementElement" + kind, law, {KM.YIELD_STRESS : 10.0, hardening : 20.0}, (0.0, -0.06), 12, friction_coefficient=friction)
                    self.assertLess(max(problem.iterations), 9)
                    # Limit load of Prandtl for a strip, (2 + pi) k, with some hardening. The linear elements are too stiff without volume change
                    limit = (2.0 + pi) * 10.0 / sqrt(3.0)
                    self.assertAlmostEqual(forces[5, 1] / limit, 1.0, delta=0.2 if kind == "2D4N" else 0.15)
                    self.assertLess(forces[5, 1] - forces[4, 1], 0.1 * forces[0, 1])

    @KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
    def test_analysis(self):
        """ Block over another one with the usual analysis: it is pressed, and then it slides """
        line, forces = np.linspace(0.0, 1.0, 5), []
        blocks = {"lower" : (np.linspace(-1.0, 2.0, 11), np.linspace(-1.0, 0.0, 4)), "upper" : (line, line)}

        def Conditions(model_part, time):
            FixDisplacement(model_part.GetSubModelPart("lower_bottom").Nodes, 0.0, 0.0)
            FixDisplacement(model_part.GetSubModelPart("upper_top").Nodes, 0.01 * max(time - 2.0, 0.0), -0.005 * min(time, 2.0))

        def Output(model_part, time): forces.append(TotalReaction(model_part.GetSubModelPart("upper_top").Nodes))

        with KratosUnittest.WorkFolderScope(".", __file__):
            self.addCleanup(lambda : [KM.kratos_utilities.DeleteFileIfExisting(name) for name in ("nitsche_blocks.mdpa", "nitsche_blocks_materials.json", "nitsche_blocks.time")])
            parameters = CreateParameters("nitsche_blocks", blocks, [("upper_bottom", "lower_top")], "Nitsche", [0.2], 6.0, 1.0, solver_settings={"linear_solver_settings" : {"solver_type" : "LinearSolversApplication.sparse_lu"}})
            analysis = FrictionalBlocksAnalysis(KM.Model(), parameters, Conditions, Output)
            analysis.Run()
        self.assertTrue(analysis.all_converged)
        self.assertLess(max(analysis.iterations), 12)
        forces = np.array(forces)
        self.assertTrue(np.all(forces[:, 1] < 0.0))
        # The normal is the one of the deformed surface, with a small slope
        self.assertAlmostEqual(forces[-1, 0] / -forces[-1, 1], 0.2, 3)


if __name__ == "__main__":
    KratosUnittest.main()
