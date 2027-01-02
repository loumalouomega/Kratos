import json
import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.section_properties_solver import SectionPropertiesSolver
from KratosMultiphysics.StructuralMechanicsApplication.warping_joint_process import WarpingJointProcess, _get_dofs
from beam_test_utilities import SolveStep
from test_fiber_sections import _create_section

E, v = 210.0e9, 0.3
G = 0.5 * E / (1.0 + v)
# Double T of 0.3 x 0.15, with thin walls
h, b, tf, tw = 0.29, 0.15, 0.0107, 0.0071
double_t = {"CROSS_AREA" : 2.0 * b * tf + h * tw, "I22" : 2.0 * b * tf * 0.25 * h**2 + tw * h**3 / 12.0, "I33" : 2.0 * tf * b**3 / 12.0, "IT" : (2.0 * b * tf**3 + h * tw**3) / 3.0, "WARPING_CONSTANT" : tf * b**3 * h**2 / 24.0}


def _create_model(points, connectivities, element, section, law="WarpingBeamElasticConstitutiveLaw", sub_properties=(), axis=None):
    model = KM.Model()
    mp = model.CreateModelPart("Beam", 2)
    for variable in (KM.DISPLACEMENT, KM.REACTION, KM.ROTATION, KM.REACTION_MOMENT, KM.VOLUME_ACCELERATION, SMA.POINT_LOAD, SMA.POINT_MOMENT, SMA.WARPING, SMA.WARPING_MOMENT): mp.AddNodalSolutionStepVariable(variable)
    mp.ProcessInfo[KM.DOMAIN_SIZE] = 3
    for i, point in enumerate(points): mp.CreateNewNode(i + 1, *map(float, point))
    law = {"name" : law} if isinstance(law, str) else law
    material = {"properties" : [{"model_part_name" : "Beam", "properties_id" : 1, "Material" : {"constitutive_law" : law, "Variables" : {"YOUNG_MODULUS" : E, "POISSON_RATIO" : v, "DENSITY" : 7850.0, **section}, "Tables" : {}},
        "sub_properties" : [{"properties_id" : i, "Material" : {"constitutive_law" : {"name" : name}, "Variables" : values, "Tables" : {}}} for i, name, values in sub_properties]}]}
    KM.ReadMaterialsUtility(model).ReadMaterials(KM.Parameters(json.dumps(material)))
    for i, ids in enumerate(connectivities):
        new = mp.CreateNewElement(element, i + 1, list(ids), mp.GetProperties()[1])
        if axis is not None: new.SetValue(KM.LOCAL_AXIS_2, KM.Array3(list(axis)))
    for variable, reaction in _get_dofs(): KM.VariableUtils().AddDof(variable, reaction, mp)
    for i, name in enumerate(("PointLoadCondition3D1N", "PointMomentCondition3D1N")):
        for node in mp.Nodes: mp.CreateNewCondition(name, 2 * node.Id + i, [node.Id], mp.GetProperties()[1])
    return model, mp


def _create_line(length, number, element, section, **values):
    return _create_model([(length * i / number, 0.0, 0.0) for i in range(number + 1)], [(i + 1, i + 2) for i in range(number)], element, section, **values)


def CreateBeamStrategy(mp):
    """The size of the displacements, of the rotations and of the warping is not very different"""
    strategy = KM.ResidualBasedNewtonRaphsonStrategy(mp, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.DisplacementCriteria(1.0e-8, 1.0e-14), KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver()), 30, True, False, True)
    strategy.SetEchoLevel(0)
    strategy.Initialize()
    strategy.Check()
    return strategy


def _fix(node, names):
    for name in names: node.Fix(KM.KratosGlobals.GetVariable(name))


CLAMPED = [f"{variable}_{axis}" for variable in ("DISPLACEMENT", "ROTATION") for axis in "XYZ"] + ["WARPING"]
FORK = ["DISPLACEMENT_Y", "DISPLACEMENT_Z", "ROTATION_X"]


def _calculate_tangent(mp):
    """Of the free dofs"""
    positions = {}
    for node in mp.Nodes:
        for variable, _ in _get_dofs():
            if not node.IsFixed(variable): positions[node.Id, variable.Name()] = len(positions)
    result = np.zeros((len(positions), len(positions)))
    for element in mp.Elements:
        matrix, vector = KM.Matrix(), KM.Vector()
        element.CalculateLocalSystem(matrix, vector, mp.ProcessInfo)
        indices = [(i, positions[node.Id, variable.Name()]) for i, (node, variable) in enumerate((node, variable) for node in element.GetNodes() for variable, _ in _get_dofs()) if (node.Id, variable.Name()) in positions]
        local, free = zip(*indices)
        result[np.ix_(free, free)] += np.array(matrix)[np.ix_(local, local)]
    return result


def _calculate_critical_load(mp, apply, lower, upper):
    """Load where the tangent of the deformed structure is singular, by bisection"""
    strategy = CreateBeamStrategy(mp)
    scale = np.diag(1.0 / np.sqrt(np.diag(_calculate_tangent(mp))))

    def IsStable(load):
        apply(load)
        assert SolveStep(strategy, mp)
        return np.linalg.eigvalsh(scale @ _calculate_tangent(mp) @ scale)[0] > 0.0

    assert IsStable(lower) and not IsStable(upper)
    while abs(upper - lower) > 1.0e-4 * abs(upper):
        middle = 0.5 * (lower + upper)
        if IsStable(middle): lower = middle
        else: upper = middle
    return 0.5 * (lower + upper)


class TestWarpingBeams(KratosUnittest.TestCase):
    def test_restrained_torsion(self):
        """Cantilever with the warping blocked in the support and a torque in the end"""
        k = math.sqrt(G * double_t["IT"] / E / double_t["WARPING_CONSTANT"])
        length, torque = 2.0 / k, 100.0
        reference = torque / (G * double_t["IT"]) * (length - math.tanh(2.0) / k)
        self.assertAlmostEqual(reference / (torque * length / (G * double_t["IT"])), 0.518, 3)
        for element in ("WarpingBeamElement3D2N", "LargeRotationWarpingBeamElement3D2N"):
            errors = []
            for number in (2, 4):
                _, mp = _create_line(length, number, element, double_t)
                _fix(mp.GetNode(1), CLAMPED)
                mp.GetNode(number + 1).SetSolutionStepValue(SMA.POINT_MOMENT_X, torque * 1.0e-3)
                self.assertTrue(SolveStep(CreateBeamStrategy(mp), mp))
                errors.append(abs(1.0e3 * mp.GetNode(number + 1).GetSolutionStepValue(KM.ROTATION_X) / reference - 1.0))
                torques = mp.GetElement(1).CalculateOnIntegrationPoints(SMA.BENDING_MOMENT_X, mp.ProcessInfo)
                np.testing.assert_allclose(torques, 1.0e-3 * torque, rtol=1.0e-6)
            self.assertLess(errors[1], 1.0e-4)
            self.assertGreater(errors[0] / errors[1], 10.0)
            self.assertAlmostEqual(abs(mp.GetNode(1).GetSolutionStepValue(SMA.WARPING_MOMENT)) / (1.0e-3 * torque * math.tanh(2.0) / k), 1.0, 3)

    def test_shear_center(self):
        """A force in the shear centre of a channel does not twist it, and in the centroid it does. Any direction of the beam"""
        depth, width, t = 0.2, 0.1, 0.01
        e = 0.5 * t
        channel = [(-e, e, -0.5 * depth + e, 0.5 * depth - e, 2)] + [limits + (2,) for s in (-1, 1) for limits in ((-e, e, s * 0.5 * depth - e, s * 0.5 * depth + e), (e, width, s * 0.5 * depth - e, s * 0.5 * depth + e))]
        section_model, section_part = _create_section(channel, 0.005, moduli=(1.0, 1.0))
        solver = SectionPropertiesSolver(section_part)
        properties = KM.Properties(1)
        solver.AssignWarpingToProperties(properties)
        names = ("CROSS_AREA", "I22", "I33", "IT", "WARPING_CONSTANT", "SHEAR_CENTER_Y", "SHEAR_CENTER_Z", "WAGNER_COEFFICIENT_Y", "WAGNER_COEFFICIENT_Z")
        section = {name : properties[KM.KratosGlobals.GetVariable(name)] for name in names}
        y_s, force, length = section["SHEAR_CENTER_Y"], 1.0, 2.0
        self.assertLess(y_s, -0.05)
        axes = np.linalg.qr(np.random.default_rng(1).standard_normal((3, 3)))[0]
        axes[2] = np.cross(axes[0], axes[1])
        # The same section with fibres
        settings = json.loads(solver.CreateFiberSectionSettings(2, True).WriteJsonString())
        for law, sub_properties in (("WarpingBeamElasticConstitutiveLaw", ()), (settings, ((2, "TrussConstitutiveLaw", {"YOUNG_MODULUS" : E, "DENSITY" : 7850.0}),))):
            for element in ("WarpingBeamElement3D2N", "LargeRotationWarpingBeamElement3D2N"):
                for torque in (force * y_s, 0.0): # z force in y_s
                    _, mp = _create_model([length * i / 4 * axes[0] for i in range(5)], [(i + 1, i + 2) for i in range(4)], element, section, law, sub_properties, axes[1])
                    _fix(mp.GetNode(1), CLAMPED)
                    end = mp.GetNode(5)
                    end.SetSolutionStepValue(SMA.POINT_LOAD, KM.Array3((force * axes[2]).tolist()))
                    end.SetSolutionStepValue(SMA.POINT_MOMENT, KM.Array3((torque * axes[0]).tolist()))
                    self.assertTrue(SolveStep(CreateBeamStrategy(mp), mp))
                    rotation = axes @ np.array(end.GetSolutionStepValue(KM.ROTATION))
                    if torque:
                        self.assertAlmostEqual(rotation[0] / rotation[1], 0.0, 4)
                        self.assertAlmostEqual(axes[2] @ np.array(end.GetSolutionStepValue(KM.DISPLACEMENT)) / (force * length**3 / (3.0 * E * section["I22"])), 1.0, 4)
                        moments = mp.GetElement(1).CalculateOnIntegrationPoints(SMA.BENDING_MOMENT_Y, mp.ProcessInfo)
                        x = 0.25 * length * (0.5 - math.sqrt(0.15))
                        self.assertAlmostEqual(moments[0], -force * (length - x), 5)
                        np.testing.assert_allclose(mp.GetElement(1).CalculateOnIntegrationPoints(SMA.SHEAR_FORCE_Z, mp.ProcessInfo), force, rtol=1.0e-5)
                    else:
                        k = math.sqrt(G * section["IT"] / E / section["WARPING_CONSTANT"])
                        self.assertAlmostEqual(rotation[0] / (-force * y_s / (G * section["IT"]) * (length - math.tanh(k * length) / k)), 1.0, 3)

    def test_large_rotations(self):
        """Without forces in rigid motions, and the tangent is the derivative of the forces"""
        generator = np.random.default_rng(2)
        section = dict(double_t, SHEAR_CENTER_Y=0.03, SHEAR_CENTER_Z=-0.05, WAGNER_COEFFICIENT_Y=0.1, WAGNER_COEFFICIENT_Z=-0.04)
        _, mp = _create_model([(0.0, 0.0, 0.0), (0.5, 0.3, -0.4)], [(1, 2)], "LargeRotationWarpingBeamElement3D2N", section, axis=(0.2, 1.0, 0.1))
        element = mp.GetElement(1)
        for other in mp.Elements: other.Initialize(mp.ProcessInfo)
        scheme = KM.ResidualBasedIncrementalUpdateStaticScheme()

        def Finish(): scheme.FinalizeSolutionStep(mp, KM.CompressedMatrix(), KM.Vector(), KM.Vector())

        def Calculate():
            matrix, vector = KM.Matrix(), KM.Vector()
            element.CalculateLocalSystem(matrix, vector, mp.ProcessInfo)
            return np.array(matrix), np.array(vector)

        # Several large turns
        position = np.array([0.5, 0.3, -0.4])
        scale = np.abs(Calculate()[0]).max()
        for _ in range(3):
            turn = generator.standard_normal(3)
            angle = np.linalg.norm(turn)
            n = turn / angle
            position = position * math.cos(angle) + np.cross(n, position) * math.sin(angle) + n * (n @ position) * (1.0 - math.cos(angle))
            for node in mp.Nodes: node.SetSolutionStepValue(KM.ROTATION, KM.Array3((np.array(node.GetSolutionStepValue(KM.ROTATION)) + turn).tolist()))
            mp.GetNode(2).SetSolutionStepValue(KM.DISPLACEMENT, KM.Array3((position - [0.5, 0.3, -0.4]).tolist()))
            self.assertLess(np.abs(Calculate()[1]).max(), 1.0e-12 * scale)
            Finish()

        # A deformed state
        variables = [(node, variable) for node in mp.Nodes for variable, _ in _get_dofs()]
        for node, variable in variables: node.SetSolutionStepValue(variable, node.GetSolutionStepValue(variable) + 0.03 * generator.standard_normal())
        Finish()
        matrix, _ = Calculate()
        np.testing.assert_allclose(matrix, matrix.T, atol=1.0e-9 * np.abs(matrix).max())
        numerical = np.zeros_like(matrix)
        for i, (node, variable) in enumerate(variables):
            value, results = node.GetSolutionStepValue(variable), []
            for sign in (-1.0, 1.0):
                node.SetSolutionStepValue(variable, value + 1.0e-5 * sign)
                results.append(Calculate()[1])
            node.SetSolutionStepValue(variable, value)
            numerical[:, i] = (results[0] - results[1]) / 2.0e-5
        # The moments around the global axes are not the derivatives of an energy, so their derivative has a part that is not symmetric
        np.testing.assert_allclose(matrix, 0.5 * (numerical + numerical.T), atol=1.0e-6 * np.abs(matrix).max())

    def test_bend(self):
        """Cantilever of 45 degrees of a circle, with a large displacement in three dimensions. See K.J. Bathe, S. Bolourchi, 1979"""
        number, radius = 16, 100.0
        angles = [0.25 * math.pi * i / number for i in range(number + 1)]
        points = [(radius * math.sin(a), radius * (1.0 - math.cos(a)), 0.0) for a in angles]
        section = {"YOUNG_MODULUS" : 1.0e7, "POISSON_RATIO" : 0.0, "CROSS_AREA" : 1.0, "I22" : 1.0 / 12.0, "I33" : 1.0 / 12.0, "IT" : 0.1406, "WARPING_CONSTANT" : 1.34e-4}
        _, mp = _create_model(points, [(i + 1, i + 2) for i in range(number)], "LargeRotationWarpingBeamElement3D2N", section, axis=(0.0, 0.0, 1.0))
        _fix(mp.GetNode(1), CLAMPED)
        end = mp.GetNode(number + 1)
        strategy = CreateBeamStrategy(mp)
        for i in range(6):
            end.SetSolutionStepValue(SMA.POINT_LOAD_Z, 100.0 * (i + 1))
            self.assertTrue(SolveStep(strategy, mp))
        # The result of J.C. Simo, L. Vu-Quoc, 1986, with 8 elements. The published ones differ by 0.5
        np.testing.assert_allclose([end.X, end.Y, end.Z], [47.23, 15.79, 53.37], atol=0.3)

    def test_lateral_buckling(self):
        """Beam with forks in the ends and a constant moment"""
        length = 5.0
        for beta in (0.0, 0.08, -0.08):
            section = dict(double_t, WAGNER_COEFFICIENT_Y=beta, I22=1.0e3 * double_t["I22"]) # Without deflection before the buckling, as in the formula
            errors = []
            for number in (8, 16):
                _, mp = _create_line(length, number, "LargeRotationWarpingBeamElement3D2N", section)
                for node in (mp.GetNode(1), mp.GetNode(number + 1)): _fix(node, FORK)
                _fix(mp.GetNode(1), ["DISPLACEMENT_X"])
                def Apply(moment):
                    mp.GetNode(1).SetSolutionStepValue(SMA.POINT_MOMENT_Y, -moment)
                    mp.GetNode(number + 1).SetSolutionStepValue(SMA.POINT_MOMENT_Y, moment)
                P = math.pi**2 * E * section["I33"] / length**2
                # The bending moment My is positive: tension in the side +z
                reference = P * (0.5 * beta + math.sqrt(0.25 * beta**2 + section["WARPING_CONSTANT"] / section["I33"] + G * section["IT"] / P))
                critical = _calculate_critical_load(mp, Apply, 0.5 * reference, 1.5 * reference)
                errors.append(critical / reference - 1.0)
            self.assertLess(abs(errors[1]), 0.006)
            self.assertGreater(errors[0] / errors[1], 3.5)

    def test_column_buckling(self):
        """Column with shear centre out of the centroid: the modes of flexure and torsion are coupled"""
        length, y_s, z_s = 3.0, -0.06, 0.03
        section = dict(double_t, SHEAR_CENTER_Y=y_s, SHEAR_CENTER_Z=z_s)
        # Without other asymmetry the integrals of y (y^2 + z^2) and z (y^2 + z^2) do not take part
        number = 16
        _, mp = _create_line(length, number, "LargeRotationWarpingBeamElement3D2N", section)
        for node in (mp.GetNode(1), mp.GetNode(number + 1)): _fix(node, FORK)
        _fix(mp.GetNode(1), ["DISPLACEMENT_X"])
        critical = _calculate_critical_load(mp, lambda load: mp.GetNode(number + 1).SetSolutionStepValue(SMA.POINT_LOAD_X, -load), 1.0e6, 1.5e6)
        P_y, P_z = (math.pi**2 * E * section[name] / length**2 for name in ("I22", "I33"))
        r2 = (section["I22"] + section["I33"]) / section["CROSS_AREA"] + y_s**2 + z_s**2
        P_t = (G * section["IT"] + math.pi**2 * E * section["WARPING_CONSTANT"] / length**2) / r2
        polynomial = np.poly1d([-1.0, P_z]) * np.poly1d([-1.0, P_y]) * np.poly1d([-1.0, P_t]) * r2
        polynomial -= np.poly1d([1.0, 0.0, 0.0]) * (np.poly1d([-1.0, P_z]) * y_s**2 + np.poly1d([-1.0, P_y]) * z_s**2)
        self.assertAlmostEqual(critical / min(polynomial.roots.real), 1.0, delta=0.003)
        self.assertLess(critical, 0.95 * min(P_y, P_z, P_t))

    def test_frame(self):
        """Right angle frame with a force in its plane, which leaves the plane. See J.H. Argyris et al., CMAME 20, 1979"""
        section = {"YOUNG_MODULUS" : 71240.0, "POISSON_RATIO" : 0.31, "CROSS_AREA" : 18.0, "I22" : 0.6 * 30.0**3 / 12.0, "I33" : 30.0 * 0.6**3 / 12.0, "IT" : 30.0 * 0.6**3 / 3.0 * (1.0 - 0.63 * 0.02), "WARPING_CONSTANT" : 30.0**3 * 0.6**3 / 144.0}
        number = 10
        points = [(0.0, 240.0 * i / number, 0.0) for i in range(number + 1)] + [(240.0 * i / number, 240.0, 0.0) for i in range(1, number + 1)]
        _, mp = _create_model(points, [(i + 1, i + 2) for i in range(2 * number)], "LargeRotationWarpingBeamElement3D2N", section, axis=(0.0, 0.0, 1.0))
        _fix(mp.GetNode(1), CLAMPED)
        end = mp.GetNode(2 * number + 1)
        # Different values for both directions, because the corner has to be in equilibrium with the turns
        for sign, reference in ((1.0, 1.088), (-1.0, 0.680)):
            critical = _calculate_critical_load(mp, lambda value: end.SetSolutionStepValue(SMA.POINT_LOAD_Y, sign * value), 0.5, 1.5)
            self.assertAlmostEqual(critical / reference, 1.0, delta=0.015)

    @KratosUnittest.skipIfApplicationsNotAvailable("ConstitutiveLawsApplication")
    def test_plastic_bimoment(self):
        """Double T of almost perfect plasticity with the warping imposed in both ends. Each flange takes the plastic moment in its plane"""
        number, yield_stress, length = 20, 250.0e6, 1.0
        fibers = [[y, z, b * tf / number, 2, -y * z] for z in (-0.5 * h, 0.5 * h) for y in b * ((np.arange(number) + 0.5) / number - 0.5)]
        law = {"name" : "FiberSectionWithWarpingConstitutiveLaw", "section" : {"fibers" : fibers}}
        _, mp = _create_line(length, 4, "WarpingBeamElement3D2N", dict(double_t, IT=1.0e-5 * double_t["IT"]), law=law, sub_properties=((2, "TrussPlasticityConstitutiveLaw", {"YOUNG_MODULUS" : E, "DENSITY" : 7850.0, "YIELD_STRESS" : yield_stress, "HARDENING_MODULUS_1D" : 1.0e-4 * E}),))
        for node in mp.Nodes: _fix(node, CLAMPED[:6])
        for i in (1, 5): _fix(mp.GetNode(i), ["WARPING"])
        for i in (2, 3, 4): mp.GetNode(i).Free(KM.ROTATION_X)
        strategy = CreateBeamStrategy(mp)
        elastic_limit = yield_stress * tf * b**2 / 6.0 * h
        for factor in (0.5, 2.0, 20.0):
            rate = factor * yield_stress / (E * 0.25 * b * h)
            # The first iteration starts near the solution
            for node in mp.Nodes:
                node.SetSolutionStepValue(SMA.WARPING, rate * (node.X0 - 0.5 * length))
                node.SetSolutionStepValue(KM.ROTATION_X, 0.5 * rate * node.X0 * (node.X0 - length))
            self.assertTrue(SolveStep(strategy, mp))
            # Moment of a rectangular section with a curvature that is "factor" multiplied by the elastic one
            reference = elastic_limit * (factor if factor < 1.0 else 1.5 - 0.5 / factor**2)
            for element in mp.Elements: np.testing.assert_allclose(np.abs(element.CalculateOnIntegrationPoints(SMA.WARPING_MOMENT, mp.ProcessInfo)), reference, rtol=0.01)

    def test_mass(self):
        """Mass, and frequencies of a beam with forks: bending in both planes and torsion with warping"""
        length, number, density = 4.0, 16, 7850.0
        for element in ("WarpingBeamElement3D2N", "LargeRotationWarpingBeamElement3D2N"):
            _, mp = _create_line(length, number, element, double_t)
            for node in (mp.GetNode(1), mp.GetNode(number + 1)): _fix(node, FORK)
            _fix(mp.GetNode(1), ["DISPLACEMENT_X"])
            for item in mp.Elements: item.Initialize(mp.ProcessInfo)
            utility = SMA.ModalBasisUtility(mp)
            matrices = []
            for name in ("stiffness", "mass"):
                sparse = utility.Condense(utility.AssembleMatrix(mp, name))
                matrices.append(np.array([[sparse[i, j] for j in range(sparse.Size2())] for i in range(sparse.Size1())]))
            stiffness, mass = matrices
            values = np.linalg.eigvals(np.linalg.solve(stiffness, mass)).real
            frequencies = np.sort(1.0 / np.sqrt(values[values > 1.0e-12 * values.max()]))
            A, n = double_t["CROSS_AREA"], math.pi / length
            polar = double_t["I22"] + double_t["I33"]
            references = [n**2 * math.sqrt(E * double_t[name] / (density * (A + double_t[name] * n**2))) for name in ("I33", "I22")]
            references.append(n * math.sqrt((G * double_t["IT"] + E * double_t["WARPING_CONSTANT"] * n**2) / (density * polar)))
            for reference in references: self.assertLess(np.abs(frequencies / reference - 1.0).min(), 0.008)
            unit = np.zeros(7 * (number + 1))
            unit[[utility.GetDofIndex(node.Id, KM.DISPLACEMENT_Z) for node in mp.Nodes]] = 1.0
            self.assertAlmostEqual(unit @ np.array(utility.MultiplyMass(KM.Vector(unit))) / (density * A * length), 1.0, 8)

            # Its own weight
            for node in mp.Nodes: node.SetSolutionStepValue(KM.VOLUME_ACCELERATION_Z, -1.0)
            self.assertTrue(SolveStep(CreateBeamStrategy(mp), mp))
            self.assertAlmostEqual(mp.GetNode(number // 2 + 1).GetSolutionStepValue(KM.DISPLACEMENT_Z) / (-5.0 * density * A * length**4 / (384.0 * E * double_t["I22"])), 1.0, 4)
            self.assertAlmostEqual(mp.GetNode(1).GetSolutionStepValue(KM.REACTION_Z) / (0.5 * density * A * length), 1.0, 6)

    def test_joints(self):
        """Two members in a line, with the warping blocked in the support and a torque in the end, and the three joints between them"""
        stiffness = G * double_t["IT"]
        k = math.sqrt(stiffness / E / double_t["WARPING_CONSTANT"])
        half, torque, number = 1.5 / k, 1.0, 8
        cantilever = lambda length: torque / stiffness * (length - math.tanh(k * length) / k)
        references = {"block" : torque / stiffness * (half - 2.0 * math.tanh(0.5 * k * half) / k) + cantilever(half), "free" : cantilever(half) + torque / stiffness * half, "transmit" : cantilever(2.0 * half)}
        for kind, reference in references.items():
            for element in ("WarpingBeamElement3D2N", "LargeRotationWarpingBeamElement3D2N"):
                model, mp = _create_line(2.0 * half, 2 * number, element, double_t, axis=(0.0, 0.0, 1.0))
                joint, second = mp.CreateSubModelPart("Joint"), mp.CreateSubModelPart("Second")
                joint.AddNodes([number + 1])
                second.AddElements([number + 1])
                process = WarpingJointProcess(model, KM.Parameters(json.dumps({"model_part_name" : "Beam.Joint", "type" : kind})))
                process.ExecuteInitialize()
                self.assertEqual(mp.NumberOfNodes(), 2 * number + (1 if kind == "block" else 2))
                self.assertEqual(mp.NumberOfElements(), 2 * number)
                self.assertEqual(second.NumberOfElements(), 1)
                self.assertVectorAlmostEqual(second.GetElement(number + 1).GetValue(KM.LOCAL_AXIS_2), [0.0, 0.0, 1.0])
                _fix(mp.GetNode(1), CLAMPED)
                mp.GetNode(2 * number + 1).SetSolutionStepValue(SMA.POINT_MOMENT_X, torque)
                self.assertTrue(SolveStep(CreateBeamStrategy(mp), mp))
                self.assertAlmostEqual(mp.GetNode(2 * number + 1).GetSolutionStepValue(KM.ROTATION_X) / reference, 1.0, 3)
        self.assertRaisesRegex(Exception, "The type of the joint", WarpingJointProcess, model, KM.Parameters("""{"model_part_name" : "Beam", "type" : "other"}"""))


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
