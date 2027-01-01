import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.kratos_utilities as kratos_utilities

from KratosMultiphysics.StructuralMechanicsApplication import embedded_beam_process

has_laws = kratos_utilities.CheckIfApplicationsAvailable("ConstitutiveLawsApplication")
if has_laws: import KratosMultiphysics.ConstitutiveLawsApplication as CLA

# N, m. Concrete pile with a diameter of 0.8 m
RADIUS = 0.4
EP, AREA, INERTIA = 30.0e9, math.pi * RADIUS**2, 0.25 * math.pi * RADIUS**4


def _symmetric(values): return np.concatenate([-np.array(values)[::-1], [0.0], np.array(values)])


def _create_ground(coordinates, young_modulus=50.0e6, poisson_ratio=0.3, element="SmallDisplacementElement{}D{}N", is_fixed=False, tetrahedra=False, variables=()):
    """Box of hexahedra or rectangle of quadrilaterals with the given coordinates in each direction. The last direction is the vertical one. The base and the sides are fixed, or all the nodes"""
    dimension = len(coordinates)
    model = KM.Model()
    model_part = model.CreateModelPart("Structure")
    model_part.ProcessInfo[KM.DOMAIN_SIZE] = dimension
    model_part.SetBufferSize(2)
    for variable in (KM.DISPLACEMENT, KM.REACTION, KM.VOLUME_ACCELERATION, KM.ROTATION, KM.REACTION_MOMENT, SMA.POINT_LOAD, SMA.POINT_MOMENT) + variables: model_part.AddNodalSolutionStepVariable(variable)
    ground = model_part.CreateSubModelPart("Ground")
    properties = model_part.CreateNewProperties(1)
    for variable, value in ((KM.YOUNG_MODULUS, young_modulus), (KM.POISSON_RATIO, poisson_ratio), (KM.DENSITY, 2000.0), (KM.THICKNESS, 1.0)): properties[variable] = value
    properties[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw("LinearElastic3DLaw" if dimension == 3 else "LinearElasticPlaneStrain2DLaw").Clone()
    shape = [len(x) for x in coordinates]
    get_id = lambda index: int(np.ravel_multi_index(index, shape)) + 1
    for index in np.ndindex(*shape): ground.CreateNewNode(get_id(index), *([float(coordinates[k][index[k]]) for k in range(dimension)] + [0.0] * (3 - dimension)))
    corners = [(0, 0), (1, 0), (1, 1), (0, 1)]
    corners = corners if dimension == 2 else [(a, b, c) for c in (0, 1) for a, b in corners]
    for number, index in enumerate(np.ndindex(*[n - 1 for n in shape])):
        ground.CreateNewElement(element.format(dimension, len(corners)), number + 1, [get_id(tuple(np.add(index, corner))) for corner in corners], properties)
    for displacement, reaction in zip((KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z), (KM.REACTION_X, KM.REACTION_Y, KM.REACTION_Z)): KM.VariableUtils().AddDof(displacement, reaction, model_part)
    variables = (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z)
    for node in model_part.Nodes:
        x = (node.X0, node.Y0, node.Z0)
        if dimension == 2: node.Fix(KM.DISPLACEMENT_Z)
        for k in range(dimension):
            on_side = k < dimension - 1 and (x[k] == coordinates[k][0] or x[k] == coordinates[k][-1])
            if is_fixed or x[dimension - 1] == coordinates[-1][0] or on_side: node.Fix(variables[k])
    return model, model_part


def _material(law, **variables):
    material = KM.Parameters("""{"constitutive_law" : {}, "Variables" : {}}""")
    material["constitutive_law"].AddString("name", law)
    for name, value in variables.items(): material["Variables"].AddDouble(name, value)
    return material


def _beam(dimension=3, young_modulus=EP):
    if dimension == 2: return _material("TimoshenkoBeamElasticConstitutiveLaw", YOUNG_MODULUS=young_modulus, POISSON_RATIO=0.0, DENSITY=0.0, CROSS_AREA=AREA, I33=INERTIA, AREA_EFFECTIVE_Y=0.9 * AREA)
    return _material("TimoshenkoBeamElasticConstitutiveLaw3D", YOUNG_MODULUS=young_modulus, POISSON_RATIO=0.0, DENSITY=0.0, CROSS_AREA=AREA, I22=INERTIA, I33=INERTIA, IT=2.0 * INERTIA, AREA_EFFECTIVE_Y=0.9 * AREA, AREA_EFFECTIVE_Z=0.9 * AREA)


def _shaft(dimension=3, axial_stiffness=2.0e8, lateral_stiffness=1.0e8, **values):
    names = {"axial_strength" : "PILE_SHAFT_AXIAL_STRENGTH", "lateral_strength" : "PILE_SHAFT_LATERAL_STRENGTH", "hardening" : "PILE_SHAFT_HARDENING_MODULUS"}
    return _material("PileShaftInterface{}DLaw".format(dimension), PILE_SHAFT_AXIAL_STIFFNESS=axial_stiffness, PILE_SHAFT_LATERAL_STIFFNESS=lateral_stiffness, **{names[name] : value for name, value in values.items()})


def _process(model, points, **values):
    settings = KM.Parameters("""{"Parameters" : {"host_model_part_name" : "Structure.Ground"}}""")
    parameters = settings["Parameters"]
    values.setdefault("beam_model_part_name", "Structure.Pile")
    if points is not None: parameters.AddValue("points", KM.Parameters("""{"points" : %s}""" % [[float(x) for x in point] for point in points])["points"])
    for name, value in values.items():
        if isinstance(value, bool): parameters.AddBool(name, value)
        elif isinstance(value, int): parameters.AddInt(name, value)
        elif isinstance(value, str): parameters.AddString(name, value)
        elif isinstance(value, KM.Parameters): parameters.AddValue(name, value)
        else: parameters.AddDouble(name, value)
    process = embedded_beam_process.Factory(settings, model)
    process.ExecuteInitialize()
    return process


def _strategy(model_part, tolerance=1.0e-9):
    builder = KM.ResidualBasedBlockBuilderAndSolver(KM.AMGCLSolver(KM.Parameters("""{"solver_type" : "amgcl", "tolerance" : 1.0e-12, "max_iteration" : 2000, "krylov_type" : "cg", "smoother_type" : "ilu0", "verbosity" : 0}"""))
        if model_part.NumberOfNodes() > 3000 else KM.SkylineLUFactorizationSolver())
    strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.ResidualCriteria(tolerance, 1.0e-5), builder, 30, True, True, False)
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


def _add_load(model_part, node, load, dimension=3):
    condition_id = model_part.NumberOfConditions() + 1
    condition = model_part.CreateNewCondition("PointLoadCondition{}D1N".format(dimension), condition_id, [node.Id], model_part.GetProperties(1))
    condition.SetValue(SMA.POINT_LOAD, KM.Array3([float(x) for x in load]))
    return condition


def _head(process): return process.beam_elements[0].GetNodes()[0]


@KratosUnittest.skipUnless(has_laws, "Missing required application: ConstitutiveLawsApplication")
class TestEmbeddedBeams(KratosUnittest.TestCase):

    def test_axial_stiffness(self):
        # The exact solution of a bar with springs, with EA = 5e8, in rigid ground. The error is the one of the mesh, O(h^2), and the meshes do not match
        model, model_part = _create_ground([[-3.0, 1.0, 3.0], [-3.0, 0.5, 3.0], np.linspace(-25.0, 0.0, 6)], is_fixed=True)
        bar = _material("TrussConstitutiveLaw", YOUNG_MODULUS=5.0e8, CROSS_AREA=1.0, DENSITY=0.0)
        process = _process(model, [[0.1, 0.2, 0.0], [0.1, 0.2, -20.0]], number_of_elements=200, beam_element="LinearTrussElement3D2N", material=bar, shaft=_shaft())
        for node in process.beam.Nodes:
            node.Fix(KM.DISPLACEMENT_X)
            node.Fix(KM.DISPLACEMENT_Y)
        _add_load(model_part, _head(process), [0.0, 0.0, -1.0e6])
        self.assertTrue(_solve(model_part, _strategy(model_part), [process], 1.0))
        m = math.sqrt(2.0e8 / 5.0e8)
        self.assertAlmostEqual(1.0e6 / -_head(process).GetSolutionStepValue(KM.DISPLACEMENT_Z) / (5.0e8 * m * math.tanh(20.0 * m)), 1.0, 3)
        forces = process.GetShaftForces()
        exact = -1.0e6 * m * np.cosh(m * (20.0 - process.GetPositions())) / math.sinh(20.0 * m)
        np.testing.assert_allclose(forces[:, 0], exact, atol=1.0e-3 * np.abs(exact).max())
        self.assertAlmostEqual(forces[:, 0].sum() * 0.1 / -1.0e6, 1.0, 9)
        # The reactions of the ground are in equilibrium too
        self.assertAlmostEqual(sum(node.GetSolutionStepValue(KM.REACTION_Z) for node in model_part.GetSubModelPart("Ground").Nodes) / 1.0e6, 1.0, 9)

    def test_lateral_stiffness(self):
        # Long beam in an elastic foundation: u = 2 H b / k, for a pile with any direction
        k, H = 1.0e8, 1.0e5
        b = (k / (4.0 * EP * INERTIA))**0.25
        for axis, load in (([0.0, 0.0, -1.0], [1.0, 0.0, 0.0]), ([0.6, 0.0, -0.8], [0.0, 1.0, 0.0]), ([0.0, 0.6, -0.8], [0.0, 0.8, 0.6])):
            model, model_part = _create_ground([[-3.0, 1.0, 20.0], [-3.0, 0.5, 20.0], np.linspace(-25.0, 0.0, 6)], is_fixed=True)
            process = _process(model, [[0.0, 0.0, 0.0], 20.0 * np.array(axis)], number_of_elements=80, material=_beam(), shaft=_shaft())
            _add_load(model_part, _head(process), H * np.array(load))
            self.assertTrue(_solve(model_part, _strategy(model_part), [process], 1.0))
            displacement = np.dot(np.array(_head(process).GetSolutionStepValue(KM.DISPLACEMENT)), load)
            # The shear of the beam adds H / (k_s) terms that are small, 1 %
            self.assertLess(abs(displacement / (2.0 * H * b / k) - 1.0), 0.015)

    def test_rigid_movement(self):
        # If the solid moves as a rigid body, or with a uniform strain that the beam follows, there is not any force
        for dimension in (2, 3):
            coordinates = [[-2.0, -0.7, 0.8, 2.0]] * (dimension - 1) + [[-4.0, -2.5, -1.0, 0.0]]
            model, model_part = _create_ground(coordinates, is_fixed=True)
            base = [1.0, -3.0] if dimension == 2 else [1.0, 0.5, -3.0]
            process = _process(model, [[0.0] * dimension, base], number_of_elements=5, material=_beam(dimension), shaft=_shaft(dimension), radius=0.4, tip=_material("PileTipInterface{}DLaw".format(dimension), PILE_TIP_STIFFNESS=1.0e8))
            gradient = np.array([[1.0e-3, 2.0e-3, 3.0e-3], [-1.0e-3, 0.5e-3, 1.0e-3], [0.0, 2.0e-3, -1.0e-3]])[:dimension, :dimension]
            process_info = model_part.ProcessInfo
            for element in process.interface.Elements: element.Initialize(process_info)
            for node in model_part.Nodes: node.SetSolutionStepValue(KM.DISPLACEMENT, KM.Array3(list(0.01 + gradient @ [node.X0, node.Y0, node.Z0][:dimension]) + [0.0] * (3 - dimension)))
            self.assertLess(np.abs(process.GetShaftForces()).max(), 1.0e-6)
            self.assertLess(abs(process.GetTipForce()), 1.0e-6)
            # The matrix is the derivative of the residual, and the forces are in equilibrium
            for node in process.beam.Nodes: node.SetSolutionStepValue(KM.DISPLACEMENT, KM.Array3([0.0] * 3))
            for element in process.interface.Elements:
                lhs, rhs = KM.Matrix(), KM.Vector()
                element.CalculateLocalSystem(lhs, rhs, process_info)
                forces = np.array(rhs).reshape(-1, dimension)
                np.testing.assert_allclose(forces.sum(axis=0), 0.0, atol=1.0e-9 * np.abs(forces).max() + 1.0e-12)
                values = np.array([dof.GetSolutionStepValue() for dof in element.GetDofList(process_info)])
                if element.Id != process.tip_element.Id: np.testing.assert_allclose(-np.array(lhs) @ values, np.array(rhs), rtol=1.0e-9, atol=1.0e-3)

    def test_pull_out(self):
        model, model_part = _create_ground([[-3.0, 3.0], [-3.0, 3.0], [-15.0, -7.0, 0.0]], is_fixed=True)
        strength = 1.0e5
        process = _process(model, [[0.0, 0.0, 0.0], [0.0, 0.0, -10.0]], number_of_elements=20, material=_beam(), shaft=_shaft(axial_strength=strength), tip=_material("PileTipInterface3DLaw", PILE_TIP_STIFFNESS=1.0e9))
        head = _head(process)
        head.Fix(KM.DISPLACEMENT_Z)
        strategy = _strategy(model_part)
        forces = []
        for step, displacement in enumerate((1.0e-5, 5.0e-4, 5.0e-3)):
            head.SetSolutionStepValue(KM.DISPLACEMENT_Z, displacement)
            model_part.CloneTimeStep(step + 1.0)
            head.SetSolutionStepValue(KM.DISPLACEMENT_Z, displacement)
            strategy.Solve()
            forces.append(head.GetSolutionStepValue(KM.REACTION_Z))
        m = math.sqrt(2.0e8 / (EP * AREA))
        self.assertAlmostEqual(forces[0] / 1.0e-5 / (EP * AREA * m * math.tanh(10.0 * m)), 1.0, 2)
        self.assertLess(forces[1], strength * 10.0)
        self.assertAlmostEqual(forces[2] / (strength * 10.0), 1.0, 6) # The base does not have tension
        self.assertEqual(process.GetTipForce(), 0.0)

    def test_p_y(self):
        # Lateral load with an elastoplastic reaction of the ground, against a calculation of finite differences of the beam: E I v'''' + p(v) = 0
        k, limit, length, n, H = 2.0e7, 1.0e5, 12.0, 240, 4.0e5
        h = length / n
        size = n + 5 # Two more points in each end
        stiffness = np.zeros((size, size))
        bending = EP * INERTIA
        for i in range(2, size - 2): stiffness[i, i - 2:i + 3] = bending / h**4 * np.array([1.0, -4.0, 6.0, -4.0, 1.0])
        for row, i in ((0, 2), (size - 1, size - 3)): stiffness[row, i - 1:i + 2] = bending / h**2 * np.array([1.0, -2.0, 1.0]) # Moments
        for row, i in ((1, 2), (size - 2, size - 3)): stiffness[row, i - 2:i + 3] = bending / (2.0 * h**3) * np.array([-1.0, 2.0, 0.0, -2.0, 1.0]) # Shear
        v, load = np.zeros(size), np.zeros(size)
        load[1] = H # E I v''' = H in the head
        for _ in range(60):
            p, tangent = np.zeros(size), np.zeros(size)
            p[2:-2], tangent[2:-2] = np.clip(k * v[2:-2], -limit, limit), np.where(np.abs(k * v[2:-2]) < limit, k, 0.0)
            v += np.linalg.solve(stiffness + np.diag(tangent), load - stiffness @ v - p)
        reference = v[2:-2]
        self.assertGreater(reference[0], 2.0 * limit / k) # Plastic

        model, model_part = _create_ground([[-3.0, 3.0], [-3.0, 3.0], [-15.0, -7.0, 0.0]], is_fixed=True)
        beam = _beam()
        for name in ("AREA_EFFECTIVE_Y", "AREA_EFFECTIVE_Z"): beam["Variables"][name].SetDouble(1.0e3) # Without shear strain
        process = _process(model, [[0.0, 0.0, 0.0], [0.0, 0.0, -length]], number_of_elements=60, material=beam, shaft=_shaft(axial_stiffness=k, lateral_stiffness=k, lateral_strength=limit))
        condition = _add_load(model_part, _head(process), [0.0, 0.0, 0.0])
        strategy = _strategy(model_part, 1.0e-7)
        for step in range(1, 9):
            condition.SetValue(SMA.POINT_LOAD, KM.Array3([H * step / 8.0, 0.0, 0.0]))
            self.assertTrue(_solve(model_part, strategy, [process], float(step)))
        displacements = np.array([node.GetSolutionStepValue(KM.DISPLACEMENT_X) for node in process.beam.Nodes])
        np.testing.assert_allclose(displacements, reference[::n // 60], atol=5.0e-3 * reference[0])

    def test_installation(self):
        # The pile starts without forces in the deformed ground, also with a cap
        coordinates = [np.linspace(-2.0, 2.0, 5)] * 2 + [np.linspace(-6.0, 1.0, 8)]
        model, model_part = _create_ground(coordinates, young_modulus=1.0e6)
        cap = model_part.CreateSubModelPart("Cap")
        cap_elements = [element for element in model_part.Elements if element.GetGeometry().Center().Z > 0.0]
        cap.AddElements([element.Id for element in cap_elements])
        cap.AddNodes(sorted({node.Id for element in cap_elements for node in element.GetNodes()}))
        process = _process(model, [[0.1, 0.2, 0.5], [0.1, 0.2, -4.0]], number_of_elements=18, material=_beam(), shaft=_shaft(lateral_strength=1.0e5), cap_model_part_name="Structure.Cap", installation_time=1.0, radius=0.4)
        self.assertEqual(len(process.shaft_elements), 16)
        top = [node for node in model_part.Nodes if node.Z0 == 1.0 and abs(node.X0) < 1.5 and abs(node.Y0) < 1.5]
        conditions = [_add_load(model_part, node, [0.0, 0.0, -1.0e4]) for node in top]
        strategy = _strategy(model_part)
        get_displacements = lambda: np.array([list(node.GetSolutionStepValue(KM.DISPLACEMENT)) for node in model_part.GetSubModelPart("Ground").Nodes])
        self.assertTrue(_solve(model_part, strategy, [process], 1.0))
        before = get_displacements()
        self.assertTrue(_solve(model_part, strategy, [process], 2.0))
        after = get_displacements()
        np.testing.assert_allclose(after, before, atol=1.0e-8 * np.abs(before).max())
        self.assertLess(np.abs(process.GetShaftForces()).max(), 1.0)
        self.assertLess(max(abs(node.GetSolutionStepValue(KM.DISPLACEMENT_Z)) for node in process.beam.Nodes), 1.0e-9)
        for condition in conditions: condition.SetValue(SMA.POINT_LOAD, KM.Array3([0.0, 0.0, -2.0e4]))
        self.assertTrue(_solve(model_part, strategy, [process], 3.0))
        centre = np.argmin([abs(node.X0) + abs(node.Y0) + abs(node.Z0) for node in model_part.GetSubModelPart("Ground").Nodes])
        # Now the pile takes a part of the load, so the increment is smaller than the one without it
        self.assertLess((get_displacements() - after)[centre, 2] / before[centre, 2], 0.8)
        self.assertLess(process.GetShaftForces()[-1, 0], -100.0)

    def test_settlement_of_a_pile(self):
        # Floating pile in an elastic half-space against the solution of Randolph and Wroth (Analysis of deformation of vertically loaded piles, Journal of the Geotechnical Engineering Division 104, 1978),
        # and the interaction of two piles with their logarithmic profile. A quarter of the model, whose planes of symmetry have the axis of the pile
        G, nu, length = 2.0e7, 0.3, 10.0
        side = np.concatenate([[0.0, 0.2, 0.4, 0.7, 1.2], np.geomspace(2.0, 40.0, 8)])
        depth = -np.concatenate([np.linspace(0.0, length, 11), length + np.geomspace(1.0, 40.0, 7)])[::-1]
        model, model_part = _create_ground([side, side, depth], young_modulus=2.0 * G * (1.0 + nu), poisson_ratio=nu)
        quarter = 0.25
        beam = _beam(young_modulus=EP * quarter)
        process = _process(model, [[0.0, 0.0, 0.0], [0.0, 0.0, -length]], number_of_elements=20, material=beam, radius=RADIUS, number_of_perimeter_points=16, shaft=_shaft(axial_stiffness=1.0e11, lateral_stiffness=1.0e11),
            tip=_material("PileTipInterface3DLaw", PILE_TIP_STIFFNESS=1.0e11))
        for node in process.beam.Nodes:
            for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.ROTATION_X, KM.ROTATION_Y): node.Fix(variable)
        load = 1.0e6
        _add_load(model_part, _head(process), [0.0, 0.0, -load * quarter])
        self.assertTrue(_solve(model_part, _strategy(model_part, 1.0e-7), [process], 1.0))
        settlement = -_head(process).GetSolutionStepValue(KM.DISPLACEMENT_Z)
        zeta = math.log(2.5 * length * (1.0 - nu) / RADIUS)
        ratio = EP / G
        mu = math.sqrt(2.0 / (zeta * ratio)) * length / RADIUS
        base = 4.0 / (1.0 - nu)
        stiffness = G * RADIUS * (base + 2.0 * math.pi / zeta * math.tanh(mu) / mu * length / RADIUS) / (1.0 + base / (math.pi * ratio) * math.tanh(mu) / mu * length / RADIUS)
        self.assertLess(abs(settlement / (load / stiffness) - 1.0), 0.06)
        # Settlement of the surface in the distance s, which is the one that the pile adds to a neighbour
        get_settlement = lambda x, y: -min(model_part.Nodes, key=lambda node: abs(node.X0 - x) + abs(node.Y0 - y) + abs(node.Z0)).GetSolutionStepValue(KM.DISPLACEMENT_Z) / settlement
        for s in side[5:8]: self.assertLess(abs(get_settlement(s, 0.0) - math.log(2.5 * length * (1.0 - nu) / s) / zeta), 0.05)
        single, factors = settlement, [get_settlement(side[6], 0.0), get_settlement(side[6], side[6])]

        # Group of four piles with a stiff cap over the ground, with a distance side[6], against the superposition. One quarter of the model has one pile
        half = 0.5 * side[6]
        side = np.concatenate([half + np.array([-half, -1.0, -0.6, -0.25, 0.25, 0.6, 1.0, 1.5]), np.geomspace(4.5, 40.0, 7)])
        model, model_part = _create_ground([side, side, depth], young_modulus=2.0 * G * (1.0 + nu), poisson_ratio=nu)
        process = _process(model, [[half, half, 0.0], [half, half, -length]], number_of_elements=20, material=_beam(), radius=RADIUS, shaft=_shaft(axial_stiffness=1.0e11, lateral_stiffness=1.0e11), tip=_material("PileTipInterface3DLaw", PILE_TIP_STIFFNESS=1.0e11))
        head = _head(process)
        for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.ROTATION_X, KM.ROTATION_Y): head.Fix(variable)
        _add_load(model_part, head, [0.0, 0.0, -load])
        self.assertTrue(_solve(model_part, _strategy(model_part, 1.0e-7), [process], 1.0))
        # The superposition ignores that the other piles reinforce the ground, so it gives a few percent more
        ratio = -head.GetSolutionStepValue(KM.DISPLACEMENT_Z) / single / (1.0 + 2.0 * factors[0] + factors[1])
        self.assertLess(ratio, 1.0)
        self.assertGreater(ratio, 0.9)

    def test_mesh_size(self):
        # Displacement of the ground with a force along a line: with the perimeter it converges, and with the axis it increases with the refinement
        G, nu, half = 2.0e7, 0.0, 6.4
        exact = lambda radius: 1.0 / (2.0 * math.pi * G) * math.log(half * 1.0787 / radius) # Unit force by length, fixed in a square with the conformal radius 1.0787 half
        results = {}
        for size in (0.2, 0.4, 0.8, 1.6, 3.2):
            x = np.linspace(-half, half, int(round(2.0 * half / size)) + 1)
            model, model_part = _create_ground([x, x, [-1.0, 0.0]], young_modulus=2.0 * G * (1.0 + nu), poisson_ratio=nu)
            for node in model_part.Nodes:
                node.Fix(KM.DISPLACEMENT_X)
                node.Fix(KM.DISPLACEMENT_Y)
                if max(abs(node.X0), abs(node.Y0)) < half - 1.0e-9: node.Free(KM.DISPLACEMENT_Z)
                else: node.Fix(KM.DISPLACEMENT_Z)
            for name, radius in (("Axis", 0.0), ("Perimeter", RADIUS)):
                # Centre of the pile in the one of an element
                centre = 0.5 * size
                process = _process(model, [[centre, centre, 0.0], [centre, centre, -1.0]], beam_model_part_name=name, number_of_elements=1, material=_beam(), radius=radius, shaft=_shaft(axial_stiffness=1.0e12))
                if name == "Perimeter": KM.VariableUtils().SetFlag(KM.ACTIVE, False, previous.interface.Elements)
                for other in ([previous, process] if name == "Perimeter" else [process]):
                    for node in other.beam.Nodes:
                        for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z, KM.ROTATION_X, KM.ROTATION_Y): node.Fix(variable)
                for node in process.beam.Nodes: node.SetSolutionStepValue(KM.DISPLACEMENT_Z, 1.0)
                self.assertTrue(_solve(model_part, _strategy(model_part), [], 1.0))
                results[name, size] = 1.0 / abs(process.GetShaftForces()[0, 0]) / exact(RADIUS)
                for node in process.beam.Nodes: node.SetSolutionStepValue(KM.DISPLACEMENT_Z, 0.0)
                previous = process
        # Line: the displacement grows with the refinement, and it is right for elements of around 0.75 diameters
        axis = [results["Axis", size] for size in (3.2, 1.6, 0.8, 0.4, 0.2)]
        self.assertTrue(all(np.diff(axis) > 0.2))
        self.assertLess(axis[1], 0.7)
        self.assertGreater(axis[4], 1.3)
        # Perimeter: it converges. Both are equal if the pile is inside of one element
        perimeter = [results["Perimeter", size] for size in (3.2, 1.6, 0.8, 0.4, 0.2)]
        np.testing.assert_allclose(perimeter[:3], axis[:3], rtol=1.0e-9)
        self.assertTrue(perimeter[2] < perimeter[3] < perimeter[4])
        self.assertLess(abs(perimeter[4] - 1.0), 0.03)

    def test_analysis(self):
        # Analysis in 2D with the settings of the documentation, with a pile installed in the second stage
        from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis
        parameters = KM.Parameters("""{
            "problem_data"    : {"problem_name" : "pile", "parallel_type" : "OpenMP", "echo_level" : 0, "start_time" : 0.0, "end_time" : 3.0},
            "solver_settings" : {
                "solver_type"               : "static",
                "model_part_name"           : "Structure",
                "domain_size"               : 2,
                "echo_level"                : 0,
                "analysis_type"             : "non_linear",
                "model_import_settings"     : {"input_type" : "use_input_model_part"},
                "material_import_settings"  : {"materials_filename" : ""},
                "time_stepping"             : {"time_step" : 1.0},
                "rotation_dofs"             : true,
                "reform_dofs_at_each_step"  : true,
                "convergence_criterion"     : "residual_criterion",
                "residual_relative_tolerance" : 1.0e-9,
                "residual_absolute_tolerance" : 1.0e-5,
                "linear_solver_settings"    : {"solver_type" : "skyline_lu_factorization"}
            },
            "processes"       : {"piles" : [{
                "kratos_module" : "KratosMultiphysics.StructuralMechanicsApplication",
                "python_module" : "embedded_beam_process",
                "Parameters"    : {
                    "host_model_part_name" : "Structure.Ground",
                    "beam_model_part_name" : "Structure.Pile",
                    "points"               : [[0.1, 0.0], [0.1, -5.0]],
                    "number_of_elements"   : 10,
                    "radius"               : 0.4,
                    "installation_time"    : 1.0,
                    "output_file_name"     : "test_embedded_beam_output.dat"
                }
            }]}
        }""")
        process_parameters = parameters["processes"]["piles"][0]["Parameters"]
        process_parameters.AddValue("material", _beam(2))
        process_parameters.AddValue("shaft", _shaft(2, axial_strength=5.0e4))
        variables = tuple(KM.KratosGlobals.GetVariable(name) for name in ("POSITIVE_FACE_PRESSURE", "NEGATIVE_FACE_PRESSURE", "LINE_LOAD", "SURFACE_LOAD"))
        model, model_part = _create_ground([np.linspace(-10.0, 10.0, 21), np.linspace(-10.0, 0.0, 11)], variables=variables)
        for node in model_part.Nodes: node.SetSolutionStepValue(KM.VOLUME_ACCELERATION, KM.Array3([0.0, -10.0, 0.0]))
        kratos_utilities.DeleteFileIfExisting("test_embedded_beam_output.dat")

        class Analysis(StructuralMechanicsAnalysis):
            def ApplyBoundaryConditions(self):
                super().ApplyBoundaryConditions()
                pile = self._GetListOfProcesses()[0]
                for node in model_part.Nodes: node.SetSolutionStepValue(KM.VOLUME_ACCELERATION, KM.Array3([0.0, -10.0, 0.0]))
                if self.time == 1.0: self.condition = _add_load(model_part, _head(pile), [0.0, 0.0, 0.0], 2)
                if self.time == 3.0: self.condition.SetValue(SMA.POINT_LOAD, KM.Array3([0.0, -1.0e5, 0.0]))

        analysis = Analysis(model, parameters)
        analysis.Run()
        pile = analysis._GetListOfProcesses()[0]
        self.assertAlmostEqual(pile.GetShaftForces()[:, 0].sum() * 0.5 / -1.0e5, 1.0, 6)
        output = np.loadtxt("test_embedded_beam_output.dat")
        self.assertEqual(output.shape, (3, 22))
        self.assertLess(np.abs(output[:2, 1:]).max(), 1.0e-2) # Without forces before the load, although the ground has settled
        np.testing.assert_allclose(output[2, 2:], pile.GetShaftForces().ravel(), rtol=1.0e-7)
        kratos_utilities.DeleteFileIfExisting("test_embedded_beam_output.dat")

    def test_restart(self):
        model, model_part = _create_ground([[-3.0, 3.0], [-3.0, 3.0], [-15.0, -7.0, 0.0]], is_fixed=True)
        process = _process(model, [[0.0, 0.0, 0.0], [0.0, 0.0, -10.0]], number_of_elements=4, material=_beam(), shaft=_shaft(axial_strength=1.0e5))
        _add_load(model_part, _head(process), [0.0, 0.0, 9.0e5])
        self.assertTrue(_solve(model_part, _strategy(model_part), [process], 1.0))
        serializer = KM.StreamSerializer()
        serializer.Save("Structure", model_part)
        loaded_model = KM.Model()
        loaded = loaded_model.CreateModelPart("Structure")
        serializer.Load("Structure", loaded)
        for element in process.interface.Elements:
            other = loaded.Elements[element.Id]
            for variable in (KM.CAUCHY_STRESS_VECTOR, KM.STRAIN):
                np.testing.assert_allclose(list(other.CalculateOnIntegrationPoints(variable, loaded.ProcessInfo)[0]), list(element.CalculateOnIntegrationPoints(variable, model_part.ProcessInfo)[0]), rtol=1.0e-12)
            lhs, rhs, other_lhs, other_rhs = KM.Matrix(), KM.Vector(), KM.Matrix(), KM.Vector()
            element.CalculateLocalSystem(lhs, rhs, model_part.ProcessInfo)
            other.CalculateLocalSystem(other_lhs, other_rhs, loaded.ProcessInfo)
            np.testing.assert_allclose(np.array(other_lhs), np.array(lhs), rtol=1.0e-12)
            np.testing.assert_allclose(np.array(other_rhs), np.array(rhs), rtol=1.0e-12)

    def test_wrong_settings(self):
        for message, points, values in (
                ("No element of Structure.Ground has the point", [[0.0, 0.0, 0.0], [0.0, 0.0, -30.0]], {}),
                ("PILE_SHAFT_AXIAL_STIFFNESS must be positive", [[0.0, 0.0, 0.0], [0.0, 0.0, -3.0]], {"shaft" : _shaft(axial_stiffness=-1.0)}),
                ("needs an interface law with 3 components", [[0.0, 0.0, 0.0], [0.0, 0.0, -3.0]], {"shaft" : _shaft(2)}),
                ("needs \"shaft\" or \"tip\"", [[0.0, 0.0, 0.0], [0.0, 0.0, -3.0]], {"shaft" : KM.Parameters("{}")}),
                ("No node of the beam is in the cap", [[0.0, 0.0, 0.0], [0.0, 0.0, -3.0]], {"cap_model_part_name" : "Structure.Empty"})):
            with self.subTest(message=message):
                model, model_part = _create_ground([[-3.0, 3.0], [-3.0, 3.0], [-15.0, -7.0, 0.0]], is_fixed=True)
                empty = model_part.CreateSubModelPart("Empty")
                empty.AddNodes([node.Id for node in model_part.Elements[1].GetNodes()])
                empty.AddElements([1])
                with self.assertRaisesRegex(Exception, message):
                    _process(model, points, **{"material" : _beam(), "shaft" : _shaft(), **values})
                    _strategy(model_part)


if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
