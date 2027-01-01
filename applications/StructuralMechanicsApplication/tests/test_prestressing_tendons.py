import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.kratos_utilities as kratos_utilities

from KratosMultiphysics.StructuralMechanicsApplication import prestressing_tendon_process
from KratosMultiphysics.StructuralMechanicsApplication.prestressing_tendon import TendonGeometry, TendonForces, CalculateRelaxationLoss

# N, m
EC, NU, EP = 30.0e9, 0.0, 195.0e9
TENDON_VARIABLES = (SMA.TENDON_SLIP, SMA.TENDON_SLIP_REACTION)


def _create_block(lengths, divisions, order=1, law="LinearElastic3DLaw", young_modulus=EC):
    """Box of hexahedra, or rectangle of quadrilaterals with the thickness 1 and quadratic elements with order = 2"""
    dimension = len(lengths)
    model = KM.Model()
    model_part = model.CreateModelPart("Structure")
    model_part.ProcessInfo[KM.DOMAIN_SIZE] = dimension
    model_part.SetBufferSize(2)
    for variable in (KM.DISPLACEMENT, KM.REACTION, KM.VOLUME_ACCELERATION, KM.ROTATION, KM.REACTION_MOMENT, KM.POSITIVE_FACE_PRESSURE, KM.NEGATIVE_FACE_PRESSURE, SMA.POINT_LOAD, SMA.LINE_LOAD, SMA.SURFACE_LOAD) + TENDON_VARIABLES: model_part.AddNodalSolutionStepVariable(variable)
    concrete = model_part.CreateSubModelPart("Concrete")
    properties = model_part.CreateNewProperties(1)
    properties[KM.YOUNG_MODULUS], properties[KM.POISSON_RATIO], properties[KM.DENSITY], properties[KM.THICKNESS] = young_modulus, NU, 2500.0, 1.0
    if dimension == 2: law = "LinearElasticPlaneStress2DLaw"
    properties[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw(law).Clone()
    n = [order * division for division in divisions]
    ids, shape = {}, [i + 1 for i in n]
    for index in np.ndindex(*shape):
        if sum(i % order for i in index) == dimension and order == 2: continue # Without the node of the centre
        ids[index] = len(ids) + 1
        x = [index[k] * lengths[k] / n[k] for k in range(dimension)] + [0.0] * (3 - dimension)
        concrete.CreateNewNode(ids[index], *x)
    for number, index in enumerate(np.ndindex(*divisions)):
        i = [order * value for value in index]
        if dimension == 2:
            corners = [(0, 0), (1, 0), (1, 1), (0, 1)]
            nodes = [ids[i[0] + order * a, i[1] + order * b] for a, b in corners]
            if order == 2: nodes += [ids[i[0] + a, i[1] + b] for a, b in ((1, 0), (2, 1), (1, 2), (0, 1))]
            concrete.CreateNewElement("SmallDisplacementElement2D{}N".format(len(nodes)), number + 1, nodes, properties)
        else:
            corners = [(0, 0), (1, 0), (1, 1), (0, 1)]
            nodes = [ids[i[0] + a, i[1] + b, i[2] + c] for c in (0, 1) for a, b in corners]
            concrete.CreateNewElement("SmallDisplacementElement3D8N", number + 1, nodes, properties)
    _add_dofs(model_part)
    return model, model_part


def _add_dofs(model_part):
    for displacement, reaction in zip((KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z), (KM.REACTION_X, KM.REACTION_Y, KM.REACTION_Z)): KM.VariableUtils().AddDof(displacement, reaction, model_part)


def _process(model, points, **values):
    settings = KM.Parameters("""{"Parameters" : {"host_model_part_name" : "Structure.Concrete"}}""")
    parameters = settings["Parameters"]
    values.setdefault("tendon_model_part_name", "Structure.Tendon")
    parameters.AddValue("points", KM.Parameters("""{"points" : %s}""" % [[float(x) for x in point] for point in points])["points"])
    for name, value in values.items():
        if isinstance(value, bool): parameters.AddBool(name, value)
        elif isinstance(value, int): parameters.AddInt(name, value)
        elif isinstance(value, str): parameters.AddString(name, value)
        elif isinstance(value, (list, tuple)): parameters.AddVector(name, KM.Vector(list(value)))
        elif isinstance(value, KM.Parameters): parameters.AddValue(name, value)
        else: parameters.AddDouble(name, value)
    process = prestressing_tendon_process.Factory(settings, model)
    process.ExecuteInitialize()
    return process


def _strategy(model_part, line_search=False):
    builder = KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver())
    scheme, criterion = KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.ResidualCriteria(1.0e-8, 1.0e-4)
    if line_search: strategy = KM.LineSearchStrategy(model_part, scheme, criterion, builder, KM.Parameters("""{"max_iteration" : 40, "compute_reactions" : true, "reform_dofs_at_each_step" : true, "move_mesh_flag" : false,
        "max_line_search_iterations" : 20, "min_alpha" : 1.0e-5, "line_search_tolerance" : 0.1}"""))
    else: strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, scheme, criterion, builder, 40, True, True, False)
    strategy.SetEchoLevel(0)
    strategy.Initialize()
    strategy.Check()
    return strategy


def _solve(model_part, strategy, processes, time):
    model_part.CloneTimeStep(time)
    for process in processes: process.ExecuteInitializeSolutionStep()
    strategy.InitializeSolutionStep()
    strategy.Predict()
    converged = strategy.SolveSolutionStep()
    strategy.FinalizeSolutionStep()
    for process in processes: process.ExecuteFinalizeSolutionStep()
    return converged


def _reactions(model_part):
    """With the forces of the tied nodes, which are the reactions of these nodes"""
    reactions = {node.Id : np.array(node.GetSolutionStepValue(KM.REACTION)) for node in model_part.Nodes}
    components = {variable.Name() : i for i, variable in enumerate((KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z))}
    for constraint in model_part.MasterSlaveConstraints:
        relation, constant = KM.Matrix(), KM.Vector()
        constraint.CalculateLocalSystem(relation, constant, model_part.ProcessInfo)
        slave = constraint.GetSlaveDofsVector()[0]
        force = reactions[slave.Id()][components[slave.GetVariable().Name()]]
        for j, master in enumerate(constraint.GetMasterDofsVector()): reactions[master.Id()][components[master.GetVariable().Name()]] += relation[0, j] * force
    return reactions


def _displacements(model_part): return np.array([list(node.GetSolutionStepValue(KM.DISPLACEMENT)) for node in model_part.Nodes])


def _arc(radius, angle, number):
    return [[radius * math.sin(a), radius * (1.0 - math.cos(a))] for a in np.linspace(0.0, angle, number)]


class TestPrestressingLosses(KratosUnittest.TestCase):

    def test_geometry(self):
        arc = TendonGeometry(_arc(10.0, 0.8, 9))
        self.assertAlmostEqual(arc.angles[-1], 0.8, 3)
        self.assertAlmostEqual(arc.length, 8.0, 4)
        self.assertAlmostEqual(np.interp(4.0, arc.positions, arc.angles), 0.4, 3)
        np.testing.assert_allclose(arc.GetPoints([4.0])[0], [10.0 * math.sin(0.4), 10.0 * (1.0 - math.cos(0.4)), 0.0], atol=1.0e-4)
        # A parabola, with the interpolation that is exact for it, and a spline with three points
        for interpolation in ("parabolas", "spline"):
            parabola = TendonGeometry([[0.0, 0.0], [10.0, -1.0], [20.0, 0.0]], interpolation)
            self.assertAlmostEqual(parabola.angles[-1], 2.0 * math.atan(0.2), 4)
            self.assertAlmostEqual(parabola.GetPoints([0.5 * parabola.length])[0, 1], -1.0, 8)
        # A corner, and two lines with an arc of parabola between them in the space
        line = TendonGeometry([[0.0, 0.0], [3.0, 0.0], [3.0, 4.0]], "polyline")
        self.assertAlmostEqual(line.length, 7.0)
        self.assertAlmostEqual(line.angles[-1], 0.5 * math.pi)
        np.testing.assert_allclose(line.GetCorners(), [3.0])
        self.assertEqual(len(arc.GetCorners()), 0)
        with self.assertRaisesRegex(Exception, "same"): TendonGeometry([[0.0, 0.0], [0.0, 0.0], [1.0, 0.0]])

    def test_friction(self):
        # 20 m and 0.5 rad
        forces = TendonForces(TendonGeometry(_arc(40.0, 0.5, 11)), [1.0, 0.0], 0.2, 0.01)
        self.assertAlmostEqual(forces.forces[-1], 0.8694, 4)
        # The other end, and both
        other = TendonForces(TendonGeometry(_arc(40.0, 0.5, 11)), [0.0, 1.0], 0.2, 0.01)
        np.testing.assert_allclose(other.GetForces([5.0]), forces.GetForces([15.0]), rtol=1.0e-5)
        both = TendonForces(TendonGeometry(_arc(40.0, 0.5, 11)), [1.0, 1.0], 0.2, 0.01)
        self.assertAlmostEqual(both.GetForces(10.0) / math.exp(-0.2 * 0.35), 1.0, 5)
        np.testing.assert_allclose(both.GetForces([0.0, both.positions[-1]]), 1.0, rtol=1.0e-9)

    def test_anchorage_slip(self):
        geometry = TendonGeometry(_arc(40.0, 0.5, 11))
        x = np.linspace(0.0, geometry.length, 4001)
        def slip(forces, until=None):
            difference = forces.GetForces(x, True) - forces.GetForces(x)
            if until: difference = np.where(x <= until, difference, 0.0)
            return np.sum(0.5 * (difference[1:] + difference[:-1]) * np.diff(x)) / 1000.0
        # Local slip, with the product of the mirror rule
        local = TendonForces(geometry, [1.0, 0.0], 0.2, 0.01, 1000.0, (2.0e-4, 0.0))
        w = local.slip_lengths[0]
        self.assertTrue(0.0 < w < geometry.length)
        self.assertAlmostEqual(slip(local) / 2.0e-4, 1.0, 4)
        inside = x < w
        product = local.GetForces(x, True)[inside] * local.GetForces(x)[inside]
        np.testing.assert_allclose(product, local.GetForces(w)**2, rtol=1.0e-4)
        np.testing.assert_allclose(local.GetForces(x)[~inside], local.GetForces(x, True)[~inside], rtol=1.0e-6)
        # In the whole tendon
        whole = TendonForces(geometry, [1.0, 0.0], 0.2, 0.01, 1000.0, (4.0e-3, 0.0))
        self.assertAlmostEqual(slip(whole) / 4.0e-3, 1.0, 5)
        product = whole.GetForces(x, True) * whole.GetForces(x)
        np.testing.assert_allclose(product, product[0], rtol=1.0e-6)
        self.assertAlmostEqual(whole.slip_lengths[0], geometry.length)
        # Both ends. The slip of each one is the integral until the maximum force
        for slips in ((1.0e-4, 2.0e-4), (2.0e-3, 2.0e-3), (2.0e-3, 1.0e-3), (1.0e-3, 0.0)):
            both = TendonForces(geometry, [1.0, 1.0], 0.2, 0.01, 1000.0, slips)
            self.assertAlmostEqual(slip(both) / sum(slips), 1.0, 3)
            limit = both.slip_lengths[0]
            if slips[0] == slips[1]: self.assertAlmostEqual(limit / geometry.length, 0.5, 3)
            self.assertAlmostEqual(slip(both, limit) / slips[0], 1.0, 2)
            # The friction does not exceed its limit
            change = np.abs(np.diff(np.log(both.GetForces(x))))
            self.assertLess(np.max(change / np.diff(x)), 1.01 * 0.2 * (0.5 / 20.0 + 0.01))
        with self.assertRaisesRegex(Exception, "removes all"): TendonForces(geometry, [1.0, 0.0], 0.2, 0.01, 1000.0, (1.0, 0.0))

    def test_relaxation(self):
        # mu = 0.7, low relaxation: 2.5 % in 1000 h gives 0.66 * 2.5 * exp(6.37) * 1e-5 = 0.9643 % and, in 500000 h, the factor 500^0.225
        self.assertAlmostEqual(CalculateRelaxationLoss(1302.0, 1860.0, 2.5, 1000.0) / 1302.0, 1.65e-5 * math.exp(6.37), 12)
        self.assertAlmostEqual(CalculateRelaxationLoss(1302.0, 1860.0, 2.5, 5.0e5) / CalculateRelaxationLoss(1302.0, 1860.0, 2.5, 1000.0), 500.0**0.225, 10)


class TestPrestressingTendons(KratosUnittest.TestCase):

    def _support(self, model_part, length):
        """Simply supported in the middle of the height of the ends"""
        nodes = [node for node in model_part.Nodes if abs(node.Y0 - 0.5) < 1.0e-9]
        for node in nodes:
            if node.X0 < 1.0e-9:
                node.Fix(KM.DISPLACEMENT_X)
                node.Fix(KM.DISPLACEMENT_Y)
            elif node.X0 > length - 1.0e-9: node.Fix(KM.DISPLACEMENT_Y)
        return min(nodes, key=lambda node: abs(node.X0 - 0.5 * length))

    def test_parabolic_tendon(self):
        # The equivalent load is 8 P e / L^2
        length, eccentricity, force, area = 10.0, 0.3, 1.0e6, 1.0e-3
        model, model_part = _create_block([length, 1.0], [20, 2], 2)
        middle = self._support(model_part, length)
        x = np.linspace(0.0, length, 11)
        points = np.column_stack([x, 0.5 - eccentricity * 4.0 * x * (length - x) / length**2])
        process = _process(model, points, cross_area=area, jacking_force=force, friction_coefficient=0.0, number_of_elements=37, jacking_interval=[0.0, 2.0])
        for node in process.tendon.Nodes: node.Fix(KM.DISPLACEMENT_Z)
        strategy = _strategy(model_part)
        self.assertTrue(_solve(model_part, strategy, [process], 1.0))
        half = middle.GetSolutionStepValue(KM.DISPLACEMENT_Y)
        np.testing.assert_allclose(process.GetForces(), 0.5 * force, rtol=1.0e-9)
        _solve(model_part, strategy, [process], 2.0)
        deflection = middle.GetSolutionStepValue(KM.DISPLACEMENT_Y)
        self.assertAlmostEqual(deflection / half, 2.0, 8)
        load, inertia = 8.0 * force * eccentricity / length**2, 1.0 / 12.0
        expected = 5.0 * load * length**4 / (384.0 * EC * inertia) + load * length**2 / (8.0 * EC / 2.0 * 5.0 / 6.0)
        self.assertAlmostEqual(deflection / expected, 1.0, 1)
        # Closed system: there are no reactions
        strategy.CalculateOutputData()
        reactions = _reactions(model_part)
        for node in model_part.GetSubModelPart("Concrete").Nodes: self.assertLess(np.max(np.abs(reactions[node.Id])), 1.0e-6 * force)
        # The change to the trusses does not move anything
        before = _displacements(model_part)
        _solve(model_part, strategy, [process], 3.0)
        self.assertEqual(model_part.NumberOfConditions(), 0)
        np.testing.assert_allclose(_displacements(model_part), before, atol=1.0e-9 * abs(deflection))
        np.testing.assert_allclose(process.GetForces(), process.target_forces, rtol=1.0e-9)

    def test_losses_in_the_model(self):
        # With friction, slip and an output file
        model, model_part = _create_block([10.0, 1.0], [10, 2], 2)
        self._support(model_part, 10.0)
        name = "test_prestressing_tendons_output.dat"
        process = _process(model, [[0.0, 0.7], [5.0, 0.2], [10.0, 0.7]], interpolation="parabolas", cross_area=1.0e-3, jacking_force=1.2e6, jacked_ends="both", anchorage_slip=1.0e-3, number_of_elements=20, output_file_name=name)
        for node in process.tendon.Nodes: node.Fix(KM.DISPLACEMENT_Z)
        strategy = _strategy(model_part)
        for time in (0.5, 1.0, 2.0): _solve(model_part, strategy, [process], time)
        expected = TendonForces(TendonGeometry([[0.0, 0.7], [5.0, 0.2], [10.0, 0.7]], "parabolas"), [1.2e6, 1.2e6], 0.19, 0.01, EP * 1.0e-3, (1.0e-3, 1.0e-3)).GetForces(process.GetPositions())
        np.testing.assert_allclose(process.GetForces(), expected, rtol=1.0e-3)
        self.assertLess(np.min(expected), 1.19e6)
        results = np.loadtxt(name)
        kratos_utilities.DeleteFileIfExisting(name)
        np.testing.assert_allclose(results[:, 0], [0.5, 1.0, 2.0])
        np.testing.assert_allclose(results[-1, 1:], process.GetForces(), rtol=1.0e-8)

    def test_sequence(self):
        # Two straight tendons in the axis of a bar: the first one loses P2 Ep Ap / (Ec Ac + Ep Ap)
        model, model_part = _create_block([4.0, 1.0, 1.0], [4, 1, 1])
        for node in model_part.Nodes:
            if node.X0 == 0.0:
                node.Fix(KM.DISPLACEMENT_X)
                node.Fix(KM.DISPLACEMENT_Y)
                node.Fix(KM.DISPLACEMENT_Z)
        area, force = 2.0e-3, 2.0e6
        processes = [_process(model, [[0.0, 0.5, 0.5], [4.0, 0.5, 0.5]], tendon_model_part_name="Tendon" + str(i), cross_area=area, jacking_force=force, friction_coefficient=0.0, number_of_elements=7, jacking_interval=[2.0 * i, 2.0 * i + 1.0])
            for i in range(2)]
        strategy = _strategy(model_part)
        for time in (1.0, 2.0): _solve(model_part, strategy, processes, time)
        np.testing.assert_allclose(processes[0].GetForces(), force, rtol=1.0e-6)
        for time in (3.0, 4.0): _solve(model_part, strategy, processes, time)
        self.assertAlmostEqual((force - np.mean(processes[0].GetForces())) / (force * EP * area / (EC + EP * area)), 1.0, 4)
        np.testing.assert_allclose(processes[1].GetForces(), force, rtol=1.0e-6)

    def test_shell(self):
        # Eccentric straight tendon in a cantilever: the deflection is P e L^2 / (2 E I)
        length, width, thickness, eccentricity, force = 2.0, 0.5, 0.1, 0.03, 1.0e5
        model = KM.Model()
        model_part = model.CreateModelPart("Structure")
        model_part.ProcessInfo[KM.DOMAIN_SIZE] = 3
        model_part.SetBufferSize(2)
        for variable in (KM.DISPLACEMENT, KM.REACTION, KM.ROTATION, KM.REACTION_MOMENT, KM.VOLUME_ACCELERATION, SMA.POINT_LOAD): model_part.AddNodalSolutionStepVariable(variable)
        concrete, properties = model_part.CreateSubModelPart("Concrete"), model_part.CreateNewProperties(1)
        properties[KM.YOUNG_MODULUS], properties[KM.POISSON_RATIO], properties[KM.DENSITY], properties[KM.THICKNESS] = EC, 0.0, 2500.0, thickness
        properties[KM.CONSTITUTIVE_LAW] = SMA.ReissnerMindlinShellElasticConstitutiveLaw()
        nx, ny = 8, 2
        for i in range(nx + 1):
            for j in range(ny + 1): concrete.CreateNewNode(i * (ny + 1) + j + 1, i * length / nx, j * width / ny, 0.0)
        for i in range(nx):
            for j in range(ny):
                n = i * (ny + 1) + j + 1
                concrete.CreateNewElement("ShellThickElement3D4N", i * ny + j + 1, [n, n + ny + 1, n + ny + 2, n + 1], properties)
        _add_dofs(model_part)
        for rotation, reaction in zip((KM.ROTATION_X, KM.ROTATION_Y, KM.ROTATION_Z), (KM.REACTION_MOMENT_X, KM.REACTION_MOMENT_Y, KM.REACTION_MOMENT_Z)): KM.VariableUtils().AddDof(rotation, reaction, model_part)
        for node in model_part.Nodes:
            if node.X0 == 0.0:
                for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z, KM.ROTATION_X, KM.ROTATION_Y, KM.ROTATION_Z): node.Fix(variable)
        process = _process(model, [[0.0, 0.5 * width, -eccentricity], [length, 0.5 * width, -eccentricity]], cross_area=1.0e-4, jacking_force=force, friction_coefficient=0.0, number_of_elements=11)
        strategy = _strategy(model_part)
        for time in (1.0, 2.0): _solve(model_part, strategy, [process], time)
        tip = model_part.GetNode(nx * (ny + 1) + 2).GetSolutionStepValue(KM.DISPLACEMENT)
        expected = -force * eccentricity * length**2 / (2.0 * EC * width * thickness**3 / 12.0)
        self.assertAlmostEqual(tip[2] / expected, 1.0, 1)
        np.testing.assert_allclose(process.GetForces(), force, rtol=1.0e-5)

    def _unbonded(self, friction, slip, number=20, is_rigid=True, ends="first", **values):
        model, model_part = _create_block([20.0, 6.0], [10, 3], 2)
        if is_rigid:
            for node in model_part.Nodes:
                node.Fix(KM.DISPLACEMENT_X)
                node.Fix(KM.DISPLACEMENT_Y)
        else:
            for node in model_part.Nodes:
                if node.X0 == 0.0 and node.Y0 == 2.0: node.Fix(KM.DISPLACEMENT_X)
                if node.X0 in (0.0, 20.0) and node.Y0 == 2.0: node.Fix(KM.DISPLACEMENT_Y)
        for node in model_part.Nodes: node.Fix(KM.DISPLACEMENT_Z)
        points = [[x + 0.1, y + 0.5] for x, y in _arc(40.0, 0.5, 11)]
        process = _process(model, points, bonded=False, cross_area=1.0e-3, jacking_force=1.0e6, friction_coefficient=friction, wobble_coefficient=0.01, anchorage_slip=slip, number_of_elements=number, jacked_ends=ends,
            anchorage_interval=[1.0, 2.0], **values)
        strategy = _strategy(model_part, True)
        after_jacking = None
        for time in np.linspace(0.0, 2.0, 21)[1:]:
            self.assertTrue(_solve(model_part, strategy, [process], float(time)))
            if abs(time - 1.0) < 1.0e-9: after_jacking = process.GetForces()
        return process, after_jacking, model_part

    def test_unbonded_tendon(self):
        for ends, slip in (("first", 1.0e-2), ("last", 1.0e-2), ("both", 3.0e-2)):
            process, after_jacking, _ = self._unbonded(0.2, slip, ends=ends)
            x = process.GetPositions()
            jacking_error = np.max(np.abs(after_jacking / process.losses.GetForces(x, True) - 1.0))
            error = np.max(np.abs(process.GetForces() / process.losses.GetForces(x) - 1.0))
            self.assertLess(jacking_error, 2.0e-3)
            self.assertLess(error, 5.0e-3)

    def test_unbonded_tendon_without_friction(self):
        process, after_jacking, model_part = self._unbonded(0.0, 0.0, 10, False)
        np.testing.assert_allclose(after_jacking, 1.0e6, rtol=1.0e-5)
        np.testing.assert_allclose(process.GetForces(), 1.0e6, rtol=1.0e-5)
        # The forces on the concrete have no resultant, and the tendon bends it
        reactions = _reactions(model_part)
        for node in model_part.GetSubModelPart("Concrete").Nodes: self.assertLess(np.max(np.abs(reactions[node.Id])), 1.0)
        self.assertGreater(np.max(np.abs(_displacements(model_part))), 1.0e-5)

    def test_analysis(self):
        # The whole analysis with the settings of the documentation
        from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis
        parameters = KM.Parameters("""{
            "problem_data"    : {"problem_name" : "tendon", "parallel_type" : "OpenMP", "echo_level" : 0, "start_time" : 0.0, "end_time" : 2.0},
            "solver_settings" : {
                "solver_type"               : "static",
                "model_part_name"           : "Structure",
                "domain_size"               : 2,
                "echo_level"                : 0,
                "analysis_type"             : "non_linear",
                "model_import_settings"     : {"input_type" : "use_input_model_part"},
                "material_import_settings"  : {"materials_filename" : ""},
                "time_stepping"             : {"time_step" : 0.1},
                "auxiliary_variables_list"  : ["TENDON_SLIP", "TENDON_SLIP_REACTION"],
                "solving_strategy_settings" : {"type" : "line_search", "advanced_settings" : {"max_line_search_iterations" : 20, "min_alpha" : 1.0e-5, "line_search_tolerance" : 0.1}},
                "convergence_criterion"     : "residual_criterion",
                "residual_relative_tolerance" : 1.0e-7,
                "residual_absolute_tolerance" : 1.0e-3,
                "max_iteration"             : 40,
                "linear_solver_settings"    : {"solver_type" : "skyline_lu_factorization"}
            },
            "processes"       : {"tendons" : [{
                "kratos_module" : "KratosMultiphysics.StructuralMechanicsApplication",
                "python_module" : "prestressing_tendon_process",
                "Parameters"    : {
                    "host_model_part_name"   : "Structure.Concrete",
                    "tendon_model_part_name" : "Structure.Tendon",
                    "points"                 : [[0.0, 0.7], [5.0, 0.2], [10.0, 0.7]],
                    "interpolation"          : "parabolas",
                    "bonded"                 : false,
                    "cross_area"             : 1.0e-3,
                    "jacking_force"          : 1.0e6,
                    "jacked_ends"            : "both",
                    "anchorage_slip"         : 1.0e-3,
                    "jacking_interval"       : [0.0, 1.0],
                    "anchorage_interval"     : [1.0, 2.0]
                }
            }]}
        }""")
        model, model_part = _create_block([10.0, 1.0], [10, 2], 2)
        self._support(model_part, 10.0)
        for node in model_part.Nodes: node.Fix(KM.DISPLACEMENT_Z)
        analysis = StructuralMechanicsAnalysis(model, parameters)
        analysis.Run()
        process = analysis._GetListOfProcesses()[0]
        # The concrete is not rigid, so there is a small elastic loss with the slip of the anchorage
        np.testing.assert_allclose(process.GetForces(), process.losses.GetForces(process.GetPositions()), rtol=5.0e-3)

    def test_wrong_settings(self):
        line = [[0.0, 0.5], [4.0, 0.5]]
        def run(message, points=line, **values):
            model, _ = _create_block([4.0, 1.0], [4, 2], 1)
            values = dict({"cross_area" : 1.0e-3, "jacking_force" : 1.0e6}, **values)
            with self.assertRaisesRegex(Exception, message): _process(model, points, **values)
        run("has the point", [[0.0, 0.5], [4.5, 0.5]])
        run("must be positive", jacking_force=0.0)
        run("jacked_ends", jacked_ends="left")
        run("anchorage_interval", bonded=False)
        run("increasing", jacking_interval=[1.0, 1.0])
        run("corners", [[0.0, 0.5], [2.0, 0.2], [4.0, 0.5]], interpolation="polyline", bonded=False, anchorage_interval=[1.0, 2.0])
        # The step at the end of the jacking is necessary
        model, model_part = _create_block([4.0, 1.0], [4, 2], 1)
        process = _process(model, line, cross_area=1.0e-3, jacking_force=1.0e6)
        model_part.CloneTimeStep(0.7)
        process.ExecuteInitializeSolutionStep()
        model_part.CloneTimeStep(1.2)
        with self.assertRaisesRegex(Exception, "end of the jacking"): process.ExecuteInitializeSolutionStep()


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
