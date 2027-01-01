import math
import os

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as kratos_utils
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.modal_basis import ModalBasis
from KratosMultiphysics.StructuralMechanicsApplication.section_forces_process import SectionForcesProcess

from test_rotating_body_and_energy import _run, _settings
from test_modal_basis import _create_beam, _solve_eigenvalue_problem

LENGTH = 4.0


def _get_process(analysis):
    return [process for process in analysis._GetListOfProcesses() if isinstance(process, SectionForcesProcess)][0]


def _fill_properties(values, law):
    values[KM.YOUNG_MODULUS] = 2.0e7
    values[KM.POISSON_RATIO] = 0.25
    values[KM.DENSITY] = 200.0
    values[KM.THICKNESS] = 0.2
    values[KM.CONSTITUTIVE_LAW] = law
    values[SMA.CROSS_AREA] = 0.04
    values[SMA.I22] = values[SMA.I33] = 1.0e-3
    values[SMA.TORSIONAL_INERTIA] = 2.0e-3
    values[SMA.AREA_EFFECTIVE_Y] = values[SMA.AREA_EFFECTIVE_Z] = 0.03
    return values


def _create_strip(model_part, element, number, shear=0.15):
    """Cantilever in X with a surface of Y, or a volume, with sides that are not normal to the axis. The nodes of the tip are in Tip."""
    solid, beam = "Displacement" in element or "Lagrangian" in element, "Beam" in element
    law = KM.KratosGlobals.GetConstitutiveLaw("TimoshenkoBeamElasticConstitutiveLaw3D").Clone() if "Timoshenko" in element else SMA.ReissnerMindlinShellElasticConstitutiveLaw() if "MITC" in element else SMA.LinearElastic3DLaw() if "3D" in element and solid or beam else SMA.LinearElasticPlaneStress2DLaw()
    properties = _fill_properties(model_part.CreateNewProperties(1), law)
    layers = 2 if "3D" in element and solid else 1
    width = 1 if beam else 3
    def node(i, j, k):
        return k * (number + 1) * width + j * (number + 1) + i + 1
    for k in range(layers):
        for j in range(width):
            for i in range(number + 1):
                x = LENGTH * i / number
                y = 0.5 * j
                if width > 1 and 0 < i < number:
                    x += shear * (j - 1) * (-1)**i
                    y += 0.05 * (i % 3) * (j == 1)
                model_part.CreateNewNode(node(i, j, k), x, y, 0.3 * k)
    count = 0
    for i in range(number):
        if beam:
            model_part.CreateNewElement(element, i + 1, [i + 1, i + 2], properties)
            continue
        for j in range(width - 1):
            quad = [node(i, j, 0), node(i + 1, j, 0), node(i + 1, j + 1, 0), node(i, j + 1, 0)]
            if element.endswith("3N"):
                lists = [[quad[0], quad[1], quad[2]], [quad[0], quad[2], quad[3]]]
            elif element.endswith("8N"):
                lists = [quad + [n + (number + 1) * width for n in quad]]
            else:
                lists = [quad]
            for ids in lists:
                count += 1
                model_part.CreateNewElement(element, count, ids, properties)
    for n in model_part.Nodes:
        if n.X == 0.0:
            for name in "XYZ":
                n.Fix(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + name))
                if model_part.HasNodalSolutionStepVariable(KM.ROTATION):
                    n.Fix(KM.KratosGlobals.GetVariable("ROTATION_" + name))
    tip = [n.Id for n in model_part.Nodes if n.X > LENGTH - 1.0e-9]
    for i, n in enumerate(tip):
        model_part.CreateNewCondition("PointLoadCondition%dD1N" % (2 if "2D" in element else 3), i + 1, [n], properties)
    model_part.CreateSubModelPart("Tip").AddNodes(tip)
    return tip


def _section(name, x, side="Structure", **others):
    section = KM.Parameters("""{"name" : "%s", "side_model_part_name" : "%s"}""" % (name, side))
    if x is not None:
        section.AddVector("point", KM.Vector([x, 0.0, 0.0]))
    for key, value in others.items():
        section.AddVector(key, KM.Vector(value)) if isinstance(value, list) else section.AddString(key, value)
    return section


def _process(sections, folder=""):
    settings = KM.Parameters("""{"sections" : []}""")
    settings.AddString("output_folder", folder)
    for section in sections:
        settings["sections"].Append(section)
    return ("section_forces_process", settings.PrettyPrintJsonString())


class TestSectionForces(KratosUnittest.TestCase):
    def test_cantilever(self):
        # Exact in any cut, mesh and element
        elements = {
            2: ["SmallDisplacementElement2D4N", "SmallDisplacementElement2D3N"],
            3: ["SmallDisplacementElement3D8N", "MITCThickShellElement3D4N", "ShellThinElement3D3N", "LegacyThickShellElement3D4N", "CrLinearBeamElement3D2N", "LinearTimoshenkoBeamElement3D2N"]}
        load = np.array([300.0, -200.0, 50.0])
        cuts = (1.1, 1.7, 2.6, 3.5)
        for dimension, names in elements.items():
            for element in names:
                with self.subTest(element=element):
                    def build(model_part):
                        _create_strip(model_part, element, 7)
                    def apply(model_part, time):
                        tip = model_part.GetSubModelPart("Tip")
                        for node in tip.Nodes:
                            node.SetSolutionStepValue(SMA.POINT_LOAD, KM.Array3((load / tip.NumberOfNodes()).tolist()))
                    rotations = "Shell" in element or "Beam" in element
                    settings = _settings(1.0, 1.0, dimension=dimension, nonlinear=True, processes=[_process([_section("s%d" % i, x) for i, x in enumerate(cuts)])])
                    settings["solver_settings"]["rotation_dofs"].SetBool(rotations)
                    analysis, model_part = _run(settings, build, apply)
                    force = load * [1.0, 1.0, dimension - 2.0]
                    center = np.mean([[n.X0, n.Y0, n.Z0] for n in model_part.GetSubModelPart("Tip").Nodes], axis=0)
                    for i, x in enumerate(cuts):
                        values = _get_process(analysis).history["s%d" % i][-1]
                        expected = np.concatenate([[1.0], force, np.cross(center - [x, 0.0, 0.0], force)])
                        np.testing.assert_allclose(values, expected, atol=2.0e-6 * 800.0)

    def _build_parts(self, model_part):
        _create_strip(model_part, "SmallDisplacementElement2D4N", 8)
        # A face with pressure crosses the cut
        ids = [n.Id for n in model_part.Nodes if n.Y == 1.0]
        last = max(c.Id for c in model_part.Conditions)
        for i in range(len(ids) - 1):
            model_part.CreateNewCondition("LineLoadCondition2D2N", last + i + 1, [ids[i + 1], ids[i]], model_part.GetProperties(1))
        center = lambda entity: entity.GetGeometry().Center().X
        for name, selected in (("Left", lambda e: center(e) < 2.0), ("Right", lambda e: center(e) > 2.0)):
            part = model_part.CreateSubModelPart(name)
            part.AddElements([e.Id for e in model_part.Elements if selected(e)])
            part.AddConditions([c.Id for c in model_part.Conditions if selected(c)])
        nodes = {name: {n.Id for e in model_part.GetSubModelPart(name).Elements for n in e.GetGeometry()} for name in ("Left", "Right")}
        model_part.CreateSubModelPart("Cut").AddNodes(sorted(nodes["Left"] & nodes["Right"]))
        model_part.CreateSubModelPart("Support").AddNodes([n.Id for n in model_part.Nodes if n.X == 0.0])

    @staticmethod
    def _apply_loads(model_part, time):
        for node in model_part.Nodes:
            node.SetSolutionStepValue(KM.VOLUME_ACCELERATION, KM.Array3([1.0, -10.0 * time, 0.0]))
            node.SetSolutionStepValue(KM.POSITIVE_FACE_PRESSURE, 50.0 * node.X0 * time)
        for node in model_part.GetSubModelPart("Tip").Nodes:
            node.SetSolutionStepValue(SMA.POINT_LOAD, KM.Array3([10.0, 30.0 * time, 0.0]))

    def test_loads_and_sides(self):
        sections = [_section("left", 2.0, "Structure.Left", nodes_model_part_name="Structure.Cut"),
                    _section("right", 2.0, "Structure.Right", nodes_model_part_name="Structure.Cut"),
                    _section("plane", 2.0),
                    _section("axes", 2.0, normal=[0.0, 2.0, 0.0], second_axis=[-1.0, 1.0, 0.0], side="Structure.Left", nodes_model_part_name="Structure.Cut"),
                    _section("base", 0.0, "Structure", nodes_model_part_name="Structure.Support")]
        settings = _settings(1.0, 1.0, nonlinear=True, processes=[_process(sections, "section_forces_test")])
        settings["solver_settings"].AddBool("move_mesh_flag", False) # To compare with the pressure of the initial position
        analysis, model_part = _run(settings, self._build_parts, self._apply_loads)
        history = _get_process(analysis).history
        left, right, plane, axes, base = (history[name][-1][1:] for name in ("left", "right", "plane", "axes", "base"))
        # The same force with the opposite sign
        self.assertGreater(np.abs(left).max(), 100.0)
        np.testing.assert_allclose(left, -right, atol=1.0e-6)
        np.testing.assert_allclose(left, plane, atol=1.0e-9)
        np.testing.assert_allclose(axes, [left[1], -left[0], 0.0, 0.0, 0.0, left[5]], atol=1.0e-9)
        # Equilibrium of the loads, integrated by hand
        force, moment, total_force, total_moment = np.zeros(2), 0.0, np.zeros(2), 0.0
        for element in model_part.Elements:
            geometry = element.GetGeometry()
            xyz = np.array([[n.X0, n.Y0] for n in geometry])
            for a, b in ((-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)):
                a, b = a / math.sqrt(3.0), b / math.sqrt(3.0)
                x = 0.25 * np.array([(1 - a) * (1 - b), (1 + a) * (1 - b), (1 + a) * (1 + b), (1 - a) * (1 + b)]) @ xyz
                jacobian = 0.25 * np.array([[b - 1, 1 - b, 1 + b, -1 - b], [a - 1, -1 - a, 1 + a, 1 - a]]) @ xyz
                f = np.array([1.0, -10.0]) * 200.0 * 0.2 * np.linalg.det(jacobian)
                total_force += f
                total_moment += x[0] * f[1] - x[1] * f[0]
                if geometry.Center().X > 2.0:
                    force += f
                    moment += (x[0] - 2.0) * f[1] - x[1] * f[0]
        for condition in model_part.Conditions:
            a = condition.GetGeometry()[0]
            if len(condition.GetGeometry()) == 1:
                f, points = None, [(a.X0, a.Y0, np.array([10.0, 30.0]))]
            else:
                b = condition.GetGeometry()[1]
                points = []
                for s in (-1.0 / math.sqrt(3.0), 1.0 / math.sqrt(3.0)):
                    x = 0.5 * (a.X0 + b.X0) + 0.5 * s * (b.X0 - a.X0)
                    points.append((x, 1.0, np.array([0.0, 50.0 * x * 0.5 * abs(b.X0 - a.X0)])))
            for x, y, f in points:
                total_force += f
                total_moment += x * f[1] - y * f[0]
                if condition.GetGeometry().Center().X > 2.0:
                    force += f
                    moment += (x - 2.0) * f[1] - y * f[0]
        np.testing.assert_allclose(left[[0, 1, 5]], [force[0], force[1], moment], rtol=1.0e-7)
        # The support has the opposite of all the loads
        np.testing.assert_allclose(base[[0, 1, 5]], [-total_force[0], -total_force[1], -total_moment], rtol=1.0e-7)
        reactions = np.sum([np.array(n.GetSolutionStepValue(KM.REACTION)) for n in model_part.GetSubModelPart("Support").Nodes], axis=0)
        self.assertEqual(np.loadtxt("section_forces_test/left.txt").shape, (7,))
        np.testing.assert_allclose(np.abs(base[:2]), np.abs(reactions[:2]), rtol=1.0e-6)
        kratos_utils.DeleteDirectoryIfExisting("section_forces_test")

    def test_dynamics(self):
        for damping in (0.0, 2.0):
            sections = [_section("base", 0.0, "Structure", nodes_model_part_name="Structure.Support"), _section("left", 2.0, "Structure.Left", nodes_model_part_name="Structure.Cut"),
                        _section("right", 2.0, "Structure.Right", nodes_model_part_name="Structure.Cut")]
            settings = _settings(0.1, 0.01, dynamic=True, nonlinear=True, alpha=damping, processes=[_process(sections)])
            analysis, model_part = _run(settings, self._build_parts, lambda model_part, time: [node.SetSolutionStepValue(SMA.POINT_LOAD, KM.Array3([0.0, 1000.0, 0.0])) for node in model_part.GetSubModelPart("Tip").Nodes])
            inertia = np.zeros(2)
            for element in model_part.Elements:
                mass = KM.Matrix()
                element.CalculateMassMatrix(mass, model_part.ProcessInfo)
                values = np.array([v for n in element.GetGeometry() for v in (np.array(n.GetSolutionStepValue(KM.ACCELERATION)) + damping * np.array(n.GetSolutionStepValue(KM.VELOCITY)))[:2]])
                inertia += (np.array(mass) @ values).reshape(-1, 2).sum(axis=0)
            history = _get_process(analysis).history
            np.testing.assert_allclose(history["base"][-1][1:3] + [0.0, 3000.0], inertia, atol=1.0e-5)
            self.assertGreater(abs(inertia[1]), 100.0)
            np.testing.assert_allclose(history["left"][-1][1:], -history["right"][-1][1:], atol=1.0e-5)

    def test_modes(self):
        model = KM.Model()
        model_part = _create_beam(model, 10, inertia_ratio=1.3)
        _solve_eigenvalue_problem(model_part)
        basis = ModalBasis(model_part)
        model_part.CreateSubModelPart("Base").AddNodes([1])
        middle = model_part.CreateSubModelPart("Middle")
        middle.AddNodes([6])
        upper = model_part.CreateSubModelPart("Upper")
        upper.AddElements([6, 7, 8, 9, 10])
        base_section = SMA.SectionForcesUtility(model_part, model_part.GetSubModelPart("Base"), KM.Parameters("{}"))
        upper_section = SMA.SectionForcesUtility(upper, middle, KM.Parameters("{}"))
        factors = basis.GetParticipationFactors("Y")
        base = np.array(base_section.CalculateModes(KM.Vector(basis.eigenvalues)))
        # The base shear of each mode for a unit pseudo-acceleration is its effective mass
        shear = base[:, 1] * factors / basis.eigenvalues
        np.testing.assert_allclose(-shear, basis.GetEffectiveMasses("Y"), atol=1.0e-7 * basis.GetTotalMass("Y"))
        # With all the modes, any quadratic combination is the one of the shears of the modes, and the sum is the mass that is not in the support
        self.assertLess(abs(-shear.sum() / basis.GetModalMass("Y") - 1.0), 1.0e-7)
        # With a few modes and the static correction, the exact static force for a uniform acceleration in any section
        number = 3
        motion = basis.GetUnitMotion("Y")
        residual = -(motion - factors[:number] @ basis.modes[:number])
        static = basis.GetResidualStaticMode("Y", number)
        for section, mass, arm in ((base_section, basis.GetTotalMass("Y"), 5.0), (upper_section, 0.5 * basis.GetTotalMass("Y"), 2.5)):
            modes = np.array(section.CalculateModes(KM.Vector(basis.eigenvalues[:number])))
            correction = np.array(section.CalculateFields(basis.utility, KM.Matrix(np.array([static]).tolist()), KM.Matrix(np.array([residual]).tolist())))[0]
            total = (factors[:number] / basis.eigenvalues[:number]) @ modes + math.copysign(1.0, static @ motion) * correction
            np.testing.assert_allclose(total[[1, 5]], [-mass, -mass * arm], rtol=1.0e-6)

    def test_errors(self):
        model = KM.Model()
        model_part = _create_beam(model, 4)
        cut = model_part.CreateSubModelPart("Cut")
        with self.assertRaisesRegex(Exception, "has no nodes"):
            SMA.SectionForcesUtility(model_part, cut, KM.Parameters("{}"))
        with self.assertRaisesRegex(Exception, "does not separate"):
            SMA.SectionForcesUtility(model_part, KM.Parameters("""{"point" : [20.0, 0.0, 0.0]}"""))
        cut.AddNodes([5])
        self.assertEqual(SMA.SectionForcesUtility(model_part, cut, KM.Parameters("{}")).GetFreeNodeIds(), [5])
        self.assertEqual(SMA.SectionForcesUtility(model_part, KM.Parameters("""{"point" : [4.0, 0.0, 0.0]}""")).GetSharedSupportNodeIds(), [])
        model_part.GetNode(3).Fix(KM.DISPLACEMENT_Y)
        self.assertEqual(SMA.SectionForcesUtility(model_part, KM.Parameters("""{"point" : [4.0, 0.0, 0.0]}""")).GetSharedSupportNodeIds(), [3])
        side = model_part.CreateSubModelPart("Side")
        side.AddElements([1])
        with self.assertRaisesRegex(Exception, "is not in the elements of its side"):
            SMA.SectionForcesUtility(side, cut, KM.Parameters("{}"))


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
