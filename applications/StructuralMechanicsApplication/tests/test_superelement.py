import math
import os
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.kratos_utilities as kratos_utilities

from KratosMultiphysics.StructuralMechanicsApplication.superelement import CreateRotation, CyclicSymmetry, ReducedPart, ReduceInterface, SubstructureReduction, TieInterfaces, CalculateModes, CalculateLoad
from KratosMultiphysics.StructuralMechanicsApplication.superelement_process import Factory

E, NU, RHO = 2.0e11, 0.3, 7800.0
has_eigen = KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")


def _create_model_part(model, name, dynamic=False, law=None, **values):
    model_part = model.CreateModelPart(name)
    model_part.ProcessInfo[KM.DOMAIN_SIZE] = 2
    for variable in (KM.DISPLACEMENT, KM.REACTION, KM.VOLUME_ACCELERATION) + ((KM.VELOCITY, KM.ACCELERATION) if dynamic else ()): model_part.AddNodalSolutionStepVariable(variable)
    model_part.SetBufferSize(2)
    properties = model_part.CreateNewProperties(1)
    for variable, value in ((KM.YOUNG_MODULUS, E), (KM.POISSON_RATIO, NU), (KM.DENSITY, RHO), (KM.THICKNESS, 1.0)): properties.SetValue(variable, value)
    for variable, value in values.items(): properties.SetValue(KM.KratosGlobals.GetVariable(variable), value)
    properties.SetValue(KM.CONSTITUTIVE_LAW, law if law is not None else SMA.LinearElasticPlaneStrain2DLaw())
    return model_part


def _add_grid(model_part, xs, ys, mapping=lambda x, y: (x, y), skip=lambda x, y: False):
    """Grid of quadrilaterals that uses the nodes that exist. "skip" has the elements that are not created, by their center. Returns the nodes (i, j)"""
    existing = {(round(node.X0, 9), round(node.Y0, 9)) : node.Id for node in model_part.Nodes}
    next_id, ids = max(existing.values(), default=0) + 1, {}
    used = {(i + a, j + b) for i in range(len(xs) - 1) for j in range(len(ys) - 1) if not skip(0.5 * (xs[i] + xs[i + 1]), 0.5 * (ys[j] + ys[j + 1])) for a in (0, 1) for b in (0, 1)}
    for i, j in sorted(used):
        x, y = mapping(xs[i], ys[j])
        key = (round(x, 9), round(y, 9))
        if key not in existing:
            model_part.CreateNewNode(next_id, x, y, 0.0)
            existing[key] = next_id
            next_id += 1
        ids[i, j] = existing[key]
    element_id = max((element.Id for element in model_part.Elements), default=0) + 1
    for i in range(len(xs) - 1):
        for j in range(len(ys) - 1):
            if all((i + a, j + b) in ids for a in (0, 1) for b in (0, 1)) and not skip(0.5 * (xs[i] + xs[i + 1]), 0.5 * (ys[j] + ys[j + 1])):
                model_part.CreateNewElement("SmallDisplacementElement2D4N", element_id, [ids[i, j], ids[i + 1, j], ids[i + 1, j + 1], ids[i, j + 1]], model_part.GetProperties(1))
                element_id += 1
    for axis in "XYZ": KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + axis), KM.KratosGlobals.GetVariable("REACTION_" + axis), model_part)
    KM.VariableUtils().ApplyFixity(KM.DISPLACEMENT_Z, True, model_part.Nodes)
    for element in model_part.Elements: element.Initialize(model_part.ProcessInfo)
    return ids


def _find(model_part, condition):
    return [node.Id for node in model_part.Nodes if condition(node.X0, node.Y0)]


def _fix(model_part, node_ids):
    for node_id in node_ids:
        for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y): model_part.GetNode(node_id).Fix(variable)


def _add_force(model_part, node_id, force):
    condition = model_part.CreateNewCondition("PointLoadCondition2D1N", max((item.Id for item in model_part.Conditions), default=0) + 1, [node_id], model_part.GetProperties(1))
    condition.SetValue(SMA.POINT_LOAD, KM.Array3(list(force) + [0.0]))
    return condition


def _solve(model_part, scheme=None, steps=((1.0, None), ), iterations=20):
    builder = KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver())
    strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, scheme or KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.DisplacementCriteria(1.0e-9, 1.0e-16), builder, iterations, True, False, False)
    strategy.SetEchoLevel(0)
    strategy.Initialize()
    strategy.Check()
    time = 0.0
    for new_time, update in steps:
        model_part.CloneTimeStep(new_time)
        model_part.ProcessInfo[KM.DELTA_TIME], time = new_time - time, new_time
        if update: update()
        strategy.InitializeSolutionStep()
        strategy.Predict()
        if not strategy.SolveSolutionStep(): raise Exception("No convergence")
        strategy.FinalizeSolutionStep()
        yield strategy


def _displacement(model_part, node_id):
    return np.array(model_part.GetNode(node_id).GetSolutionStepValue(KM.DISPLACEMENT))[:2]


def _ring(x, angle):
    return x * math.cos(angle), x * math.sin(angle)


class TestSuperelement(KratosUnittest.TestCase):
    """Cantilevers of 4 x 1, where the half of the free end is a superelement"""

    xs, ys = np.linspace(0.0, 4.0, 17), np.linspace(0.0, 1.0, 5)

    def _create_full(self, model, **kwargs):
        full = _create_model_part(model, "full", **kwargs)
        _add_grid(full, self.xs, self.ys)
        _fix(full, _find(full, lambda x, y: x < 1.0e-9))
        return full

    def _reduce(self, model, number_of_modes, interface=None, **kwargs):
        part = _create_model_part(model, "part", **kwargs)
        _add_grid(part, self.xs[8:], self.ys)
        nodes = _find(part, interface or (lambda x, y: x < 2.0 + 1.0e-9 or (x > 4.0 - 1.0e-9 and y > 1.0 - 1.0e-9)))
        return part, SubstructureReduction(part, nodes, number_of_modes)

    def _assemble(self, model, part, **kwargs):
        half = _create_model_part(model, "half", **kwargs)
        _add_grid(half, self.xs[:9], self.ys)
        _fix(half, _find(half, lambda x, y: x < 1.0e-9))
        return half, part.AddToModelPart(half, create_nodes=True)

    @staticmethod
    def _tip(x, y): return x > 4.0 - 1.0e-9 and y > 1.0 - 1.0e-9

    def test_static_condensation(self):
        """Force in a node of the interface, weight, and force inside of the part. The displacements and the stresses are the ones of the complete model"""
        model = KM.Model()
        full = self._create_full(model)
        part, reduction = self._reduce(model, 0)
        half, superelement = self._assemble(model, reduction.part)
        inside = _find(part, lambda x, y: abs(x - 3.0) + abs(y - 0.5) < 1.0e-9)[0]
        for model_part in (full, half): _add_force(model_part, _find(model_part, self._tip)[0], (1.0e5, -2.0e6))
        _add_force(full, _find(full, lambda x, y: abs(x - 3.0) + abs(y - 0.5) < 1.0e-9)[0], (3.0e6, 1.0e6))
        _add_force(part, inside, (3.0e6, 1.0e6))
        for model_part in (full, half): KM.VariableUtils().SetVectorVar(KM.VOLUME_ACCELERATION, KM.Array3([0.0, -9.81, 0.0]), model_part.Nodes)
        superelement.SetLoad(reduction.CalculateLoad())
        for model_part in (full, half): next(_solve(model_part))
        for node in half.Nodes:
            other = _find(full, lambda x, y: abs(x - node.X0) + abs(y - node.Y0) < 1.0e-9)[0]
            np.testing.assert_allclose(_displacement(half, node.Id), _displacement(full, other), rtol=1.0e-8)

        # Without modes the weight of the part is exact in the interface, and not inside. With the same forces in the nodes, the recovery needs the interior solution of the loads too
        for model_part in (full, half):
            KM.VariableUtils().SetVectorVar(KM.VOLUME_ACCELERATION, KM.Array3([0.0, 0.0, 0.0]), model_part.Nodes)
            for condition in model_part.Conditions: condition.SetValue(SMA.POINT_LOAD, KM.Array3([0.0, 1.0e6, 0.0]) if condition.Id == 1 else KM.Array3([0.0, 0.0, 0.0]))
            if model_part is half: superelement.SetLoad(np.zeros(reduction.part.size))
            next(_solve(model_part))
        reduction.SetSolution(superelement.GetDisplacements())
        for element in part.Elements:
            center = element.GetGeometry().Center()
            other = [item for item in full.Elements if abs(item.GetGeometry().Center().X - center.X) + abs(item.GetGeometry().Center().Y - center.Y) < 1.0e-9][0]
            stresses = [np.array([list(values) for values in item.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, full.ProcessInfo)]) for item in (element, other)]
            np.testing.assert_allclose(stresses[0], stresses[1], atol=1.0e-6 * 1.0e7)

    @has_eigen
    def test_frequencies(self):
        """They converge from above"""
        model = KM.Model()
        exact = CalculateModes(self._create_full(model), 6).frequencies
        previous = None
        for number_of_modes in (0, 2, 4, 10):
            model = KM.Model()
            _, reduction = self._reduce(model, number_of_modes)
            half, _ = self._assemble(model, reduction.part)
            errors = CalculateModes(half, 6).frequencies / exact - 1.0
            self.assertTrue(np.all(errors > -1.0e-7))
            if previous is not None: self.assertTrue(np.all(errors < previous + 1.0e-7))
            previous = errors
        self.assertLess(previous.max(), 1.0e-3)
        self.assertLess(previous[0], 1.0e-6)

    @has_eigen
    def test_dynamics(self):
        """Free end with a sudden force, with Rayleigh damping"""
        histories = []
        for is_full in (True, False):
            model, damping = KM.Model(), {"RAYLEIGH_ALPHA" : 20.0, "RAYLEIGH_BETA" : 1.0e-5}
            if is_full:
                model_part = self._create_full(model, dynamic=True, **damping)
            else:
                _, reduction = self._reduce(model, 12, dynamic=True, **damping)
                model_part, superelement = self._assemble(model, reduction.part, dynamic=True, **damping)
            tip = _find(model_part, self._tip)[0]
            _add_force(model_part, tip, (0.0, -1.0e6))
            histories.append([_displacement(model_part, tip)[1] for _ in _solve(model_part, KM.ResidualBasedBossakDisplacementScheme(0.0), [(2.0e-4 * (i + 1), None) for i in range(100)])])
        histories = np.array(histories)
        np.testing.assert_allclose(histories[1], histories[0], atol=2.0e-3 * np.abs(histories[0]).max())
        self.assertLess(histories[0].min(), 1.5 * histories[0][-1] if histories[0][-1] < 0.0 else 0.0)

    @has_eigen
    def test_copies(self):
        """A ring of four copies that is read from a file, against the complete mesh"""
        radii, quarter = np.linspace(1.0, 2.0, 5), np.linspace(0.0, 0.5 * math.pi, 13)
        model = KM.Model()
        full = _create_model_part(model, "full")
        for k in range(4): _add_grid(full, radii, quarter + 0.5 * math.pi * k, _ring)
        part = _create_model_part(model, "part")
        _add_grid(part, radii, quarter, _ring)
        interface = _find(part, lambda x, y: min(abs(x), abs(y)) < 1.0e-9)
        with KratosUnittest.WorkFolderScope(".", __file__):
            try:
                SubstructureReduction(part, interface, 24).part.Save("superelement_test.npz")
                copies = _create_model_part(model, "copies")
                for k in range(4):
                    for radius in radii: copies.CreateNewNode(copies.NumberOfNodes() + 1, *_ring(radius, 0.5 * math.pi * k), 0.0)
                for axis in "XYZ": KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + axis), KM.KratosGlobals.GetVariable("REACTION_" + axis), copies)
                KM.VariableUtils().ApplyFixity(KM.DISPLACEMENT_Z, True, copies.Nodes)
                process = Factory(KM.Parameters("""{"Parameters" : {"model_part_name" : "copies", "file_name" : "superelement_test.npz", "copies" : [{}, {"rotation_angle" : 90.0}, {"rotation_angle" : 180.0}, {"rotation_angle" : 270.0}]}}"""), model)
            finally:
                kratos_utilities.DeleteFileIfExisting("superelement_test.npz")
        for model_part in (full, copies):
            _fix(model_part, _find(model_part, lambda x, y: abs(y) < 1.0e-9 and x > 0.0))
            _add_force(model_part, _find(model_part, lambda x, y: abs(x) + abs(y - 2.0) < 1.0e-9)[0], (2.0e6, 1.0e6))
            next(_solve(model_part))
        for node in copies.Nodes:
            if abs(node.X0) + abs(node.Y0) < 0.5 or node.Id > 20: continue
            other = _find(full, lambda x, y: abs(x - node.X0) + abs(y - node.Y0) < 1.0e-8)[0]
            np.testing.assert_allclose(_displacement(copies, node.Id), _displacement(full, other), atol=1.0e-12)
        # Displacement inside of the third copy
        values = process.superelements[2].GetDisplacements()
        node_id = _find(part, lambda x, y: abs(x - 2.0 * math.cos(math.pi / 4.0)) + abs(y - 2.0 * math.sin(math.pi / 4.0)) < 1.0e-9)[0]
        local = [values[i] for i in range(len(values)) if process.part.dof_node_ids[i] == node_id]
        other = _find(full, lambda x, y: abs(x + 2.0 * math.cos(math.pi / 4.0)) + abs(y + 2.0 * math.sin(math.pi / 4.0)) < 1.0e-9)[0]
        np.testing.assert_allclose(-np.array(local), _displacement(full, other), atol=1.0e-12)
        # Dynamics
        np.testing.assert_allclose(CalculateModes(copies, 6).frequencies, CalculateModes(full, 6).frequencies, rtol=1.0e-4)

    @has_eigen
    def test_interface_reduction(self):
        """The error decreases with the number of modes of the interface"""
        model = KM.Model()
        exact = CalculateModes(self._create_full(model), 3).frequencies
        errors = []
        for number_of_modes in (3, 6, 10):
            model = KM.Model()
            parts = []
            for name, xs in (("left", self.xs[:9]), ("right", self.xs[8:])):
                part = _create_model_part(model, name)
                _add_grid(part, xs, self.ys)
                _fix(part, _find(part, lambda x, y: x < 1.0e-9))
                parts.append(SubstructureReduction(part, _find(part, lambda x, y: abs(x - 2.0) < 1.0e-9), 25).part)
            assembly = _create_model_part(model, "assembly")
            _add_grid(assembly, self.xs[8:9], self.ys)
            for part in parts: part.AddToModelPart(assembly, create_nodes=True)
            for node in assembly.Nodes: node.Fix(KM.DISPLACEMENT_Z) if node.Id <= 5 else None
            interface = _find(assembly, lambda x, y: abs(x - 2.0) < 1.0e-9)[:5]
            ReduceInterface(assembly, interface, number_of_modes)
            errors.append(np.abs(CalculateModes(assembly, 3).frequencies / exact - 1.0).max())
        self.assertLess(errors[1], errors[0])
        self.assertLess(errors[2], 1.0e-4)

    def test_non_matching_interface(self):
        """Patch test: two blocks with different meshes, the second one is a superelement. The stress is constant"""
        for slave_is_part in (False, True):
            model = KM.Model()
            block, part = _create_model_part(model, "block"), _create_model_part(model, "part")
            _add_grid(block, np.linspace(0.0, 1.0, 4), np.linspace(0.0, 1.0, 5 if slave_is_part else 8))
            _add_grid(part, np.linspace(1.0, 2.0, 4), np.linspace(0.0, 1.0, 8 if slave_is_part else 5))
            reduction = SubstructureReduction(part, _find(part, lambda x, y: x < 1.0 + 1.0e-9 or x > 2.0 - 1.0e-9), 0)
            # The nodes of both sides are in the same positions, so the ones of the superelement are given
            ids = {int(node_id) : 1000 + int(node_id) for node_id in reduction.part.node_ids}
            for position, node_id in zip(reduction.part.coordinates, ids.values()): block.CreateNewNode(node_id, *map(float, position))
            block_nodes = [node for node in block.Nodes if node.Id < 1000]
            for axis in "XYZ": KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + axis), KM.KratosGlobals.GetVariable("REACTION_" + axis), block)
            KM.VariableUtils().ApplyFixity(KM.DISPLACEMENT_Z, True, block.Nodes)
            superelement = reduction.part.AddToModelPart(block, node_ids=ids.values())
            sides = {}
            for name, nodes in (("left", sorted((node for node in block_nodes if node.X0 > 1.0 - 1.0e-9), key=lambda node: node.Y0)), ("right", sorted((block.GetNode(i) for i in ids.values() if block.GetNode(i).X0 < 1.0 + 1.0e-9), key=lambda node: -node.Y0))):
                sides[name] = block.CreateSubModelPart(name)
                sides[name].AddNodes([node.Id for node in nodes])
                for first, second in zip(nodes[:-1], nodes[1:]): sides[name].CreateNewCondition("LineLoadCondition2D2N", block.NumberOfConditions() + 1, [first.Id, second.Id], block.GetProperties(1))
            operator = TieInterfaces(sides["right"], sides["left"]) if slave_is_part else TieInterfaces(sides["left"], sides["right"])
            np.testing.assert_allclose(operator.sum(axis=1), 1.0, atol=1.0e-9)
            for node in block.Nodes:
                if node.X0 < 1.0e-9: node.Fix(KM.DISPLACEMENT_X)
                if node.X0 < 1.0e-9 and node.Y0 < 1.0e-9: node.Fix(KM.DISPLACEMENT_Y)
                if node.X0 > 2.0 - 1.0e-9:
                    node.Fix(KM.DISPLACEMENT_X)
                    node.SetSolutionStepValue(KM.DISPLACEMENT_X, 2.0e-3)
            next(_solve(block))
            expected = E / (1.0 - NU**2) * 1.0e-3
            for element in block.Elements:
                if element.Id == superelement.element.Id: continue
                for stress in element.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, block.ProcessInfo):
                    np.testing.assert_allclose(list(stress)[:1] + list(stress)[1:3], (expected, 0.0, 0.0), atol=1.0e-6 * expected)

    def test_non_matching_interface_3d(self):
        """A linear displacement goes through the constraints without error, with faces of three and four nodes"""
        for number_of_nodes in (3, 4):
            model = KM.Model()
            model_part = model.CreateModelPart("main")
            model_part.ProcessInfo[KM.DOMAIN_SIZE] = 3
            for variable in (KM.DISPLACEMENT, KM.REACTION): model_part.AddNodalSolutionStepVariable(variable)
            properties, sides = model_part.CreateNewProperties(1), []
            for name, divisions in (("slave", 5), ("master", 3)):
                side, offset = model_part.CreateSubModelPart(name), model_part.NumberOfNodes()
                get = lambda i, j: offset + 1 + i * (divisions + 1) + j
                for i in range(divisions + 1):
                    for j in range(divisions + 1): side.CreateNewNode(get(i, j), i / divisions, j / divisions, 0.2 * i / divisions)
                for i in range(divisions):
                    for j in range(divisions):
                        face = [get(i, j), get(i + 1, j), get(i + 1, j + 1), get(i, j + 1)]
                        if name == "master": face.reverse()
                        for ids in ([face] if number_of_nodes == 4 else [face[:3], [face[0], face[2], face[3]]]): side.CreateNewCondition("SurfaceCondition3D{}N".format(number_of_nodes), model_part.NumberOfConditions() + 1, ids, properties)
                sides.append(side)
            for axis in "XYZ": KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + axis), KM.KratosGlobals.GetVariable("REACTION_" + axis), model_part)
            operator = TieInterfaces(*sides)
            values = [np.array([1.0 + 2.0 * node.X0 - 3.0 * node.Y0 for node in side.Nodes]) for side in sides]
            np.testing.assert_allclose(operator @ values[1], values[0], atol=1.0e-5)
            self.assertEqual(model_part.NumberOfMasterSlaveConstraints(), 3 * sides[0].NumberOfNodes())

    @has_eigen
    def test_cyclic_symmetry(self):
        """A wheel with six blades, from one sector, against the complete mesh. There are double frequencies"""
        sectors, angle = 6, math.pi / 3.0
        radii, angles = np.linspace(1.0, 2.0, 7), np.linspace(0.0, angle, 9)
        without_gap = lambda radius, value: radius > 1.5 and not 2.0 < 8.0 * (value % angle) / angle < 6.0
        model = KM.Model()
        full, part = _create_model_part(model, "full"), _create_model_part(model, "part")
        for k in range(sectors): _add_grid(full, radii, angles + k * angle, _ring, without_gap)
        _add_grid(part, radii, angles, _ring, without_gap)
        for model_part in (full, part): _fix(model_part, _find(model_part, lambda x, y: math.hypot(x, y) < 1.0 + 1.0e-9))
        interface = _find(part, lambda x, y: math.hypot(x, y) > 1.0 + 1.0e-9 and (abs(y) < 1.0e-9 or abs(math.atan2(y, x) - angle) < 1.0e-9))
        reduction = SubstructureReduction(part, interface, 25)
        symmetry = CyclicSymmetry(reduction.part, sectors)
        exact = CalculateModes(full, 12).frequencies
        computed = symmetry.GetAllFrequencies(12)
        np.testing.assert_allclose([row[0] for row in computed], exact, rtol=2.0e-4)
        self.assertEqual(sorted(row[1] for row in computed[:6]), [0, 1, 1, 2, 2, 3]) # First family of the blades
        # The motion fulfils the equation of the complete wheel: its right side is the left side of the next sector
        for harmonic in symmetry.harmonics:
            _, modes = symmetry.Solve(harmonic, 1)
            motions = [symmetry.GetSectorMotion(modes[:, 0], harmonic, k).copy() for k in range(sectors + 1)]
            np.testing.assert_allclose(motions[-1], motions[0], atol=1.0e-10 * np.abs(motions[0]).max())
            positions = {(int(node_id), str(name)) : i for i, (node_id, name) in enumerate(zip(reduction.part.dof_node_ids, reduction.part.dof_names))}
            for left, right in symmetry.pairs:
                left, right = (int(reduction.part.node_ids[i]) for i in (left, right))
                get = lambda motion, node_id: np.array([motion[positions[node_id, "DISPLACEMENT_" + axis]] for axis in "XY"])
                np.testing.assert_allclose(get(motions[0], right), symmetry.rotation[:2, :2] @ get(motions[1], left), atol=1.0e-10 * np.abs(motions[0]).max())

    def test_cyclic_symmetry_with_axis(self):
        """Square membrane divided in four, with the center in the axis, which only moves in the harmonic 1"""
        model = KM.Model()
        full, part = _create_model_part(model, "full"), _create_model_part(model, "part")
        _add_grid(full, np.linspace(-1.0, 1.0, 13), np.linspace(-1.0, 1.0, 13))
        _add_grid(part, np.linspace(0.0, 1.0, 7), np.linspace(0.0, 1.0, 7))
        for model_part in (full, part): _fix(model_part, _find(model_part, lambda x, y: max(abs(x), abs(y)) > 1.0 - 1.0e-9))
        # All the modes of the interior are used, so it is exact
        reduction = SubstructureReduction(part, _find(part, lambda x, y: min(x, y) < 1.0e-9 and max(x, y) < 1.0 - 1.0e-9), 50)
        rows = CyclicSymmetry(reduction.part, 4).GetAllFrequencies(20)
        np.testing.assert_allclose([row[0] for row in rows], CalculateModes(full, 20).frequencies, rtol=1.0e-8)

    @KratosUnittest.skipIfApplicationsNotAvailable("ConstitutiveLawsApplication")
    def test_nonlinear_analysis(self):
        """The part near the support is plastic, and the rest is a superelement"""
        import KratosMultiphysics.ConstitutiveLawsApplication
        law = KM.KratosGlobals.GetConstitutiveLaw("SmallStrainImplicitVonMisesPlaneStrain2DLaw")
        values = {"YIELD_STRESS" : 3.0e8, "ISOTROPIC_HARDENING_MODULUS" : 5.0e9}
        model = KM.Model()
        full = self._create_full(model, law=law.Clone(), **values)
        _, reduction = self._reduce(model, 0)
        half, _ = self._assemble(model, reduction.part, law=law.Clone(), **values)
        results = []
        for model_part in (full, half):
            tip = _find(model_part, self._tip)[0]
            condition = _add_force(model_part, tip, (0.0, 0.0))
            def update(factor, condition=condition): condition.SetValue(SMA.POINT_LOAD, KM.Array3([0.0, -3.0e7 * factor, 0.0]))
            results.append([_displacement(model_part, tip) for _ in _solve(model_part, steps=[(float(i), lambda i=i: update(i / 8.0)) for i in range(1, 9)])])
        np.testing.assert_allclose(results[0], results[1], rtol=1.0e-6)
        self.assertGreater(results[0][-1][1] / results[0][0][1], 8.5) # It has been plastic

    def test_errors(self):
        model = KM.Model()
        _, reduction = self._reduce(model, 0)
        half = _create_model_part(model, "half")
        _add_grid(half, self.xs[:9], self.ys)
        with self.assertRaisesRegex(Exception, "no node"): reduction.part.AddToModelPart(half)
        superelement = reduction.part.AddToModelPart(half, rotation=CreateRotation((1.0, 0.0, 0.0), 0.3), create_nodes=True)
        with self.assertRaises(Exception) as context: next(_solve(half)) # The part does not have the displacement Z that the rotation needs
        self.assertIn("Superelement", str(context.exception))


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
