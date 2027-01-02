import math
import os

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.GeoMechanicsApplication as Geo
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.GeoMechanicsApplication.progressive_excavation_process import ProgressiveExcavationProcess, CalculatePanetRelease

import test_solid_law_adapter
from test_solid_law_adapter import has_laws

ROTATIONS = (KM.ROTATION, KM.REACTION_MOMENT, KM.ANGULAR_VELOCITY, KM.ANGULAR_ACCELERATION)
ELASTIC = {"YOUNG_MODULUS" : 1.0e5, "POISSON_RATIO" : 0.3}


def _fix(nodes, *variables):
    for node in nodes:
        for variable in variables: node.Fix(variable)


def _create_process(model, **values):
    parameters = KM.Parameters('{"excavated_model_part_name" : "soil.excavated"}')
    for name, value in values.items():
        if isinstance(value, KM.Parameters): parameters.AddValue(name, value)
        elif isinstance(value, bool): parameters.AddBool(name, value)
        elif isinstance(value, str): parameters.AddString(name, value)
        else: parameters.AddDouble(name, value)
    process = ProgressiveExcavationProcess(model, parameters)
    process.ExecuteInitialize()
    return process


def _run(test, model_part, process, steps, strategy=None):
    """A new strategy initialises the laws again, as a new stage"""
    strategy = strategy or test_solid_law_adapter._create_strategy(model_part)
    strategy.SetReformDofSetAtEachStepFlag(True)
    for time in steps:
        test.assertTrue(test_solid_law_adapter._solve(model_part, strategy, time, process.ExecuteInitializeSolutionStep))
        process.ExecuteFinalizeSolutionStep()
    return strategy


def _create_tunnel(model, parameters, law, pressure, water_pressure=0.0, outer_radius=30.0, sectors=6, rings=14):
    """Quarter of a circular tunnel of radius 1, without displacements in the outer boundary. The stress is isotropic"""
    model_part, _ = test_solid_law_adapter._create_model(model, [0.0, 1.0], [0.0, 1.0], parameters, law, "{}", [0.0] * 4, 1.0e-3, variables=ROTATIONS)
    properties = model_part.Properties[1]
    KM.VariableUtils().SetFlag(KM.TO_ERASE, True, model_part.Elements)
    KM.VariableUtils().SetFlag(KM.TO_ERASE, True, model_part.Nodes)
    model_part.RemoveElementsFromAllLevels(KM.TO_ERASE)
    model_part.RemoveNodesFromAllLevels(KM.TO_ERASE)
    excavated = model_part.CreateSubModelPart("excavated")
    radii = np.concatenate(([0.0, 0.4, 0.7], np.geomspace(1.0, outer_radius, rings + 1)))
    nodes, angles = {}, np.linspace(0.0, 0.5 * math.pi, 2 * sectors + 1)

    def get_node(i, j):
        if i == 0: j = 0
        if (i, j) not in nodes:
            r = radii[i // 2] if i % 2 == 0 else 0.5 * (radii[i // 2] + radii[i // 2 + 1])
            nodes[i, j] = model_part.CreateNewNode(len(nodes) + 1, r * math.cos(angles[j]), r * math.sin(angles[j]), 0.0)
        return nodes[i, j].Id
    stress = [-(pressure - water_pressure)] * 3 + [0.0]
    for i in range(0, 2 * len(radii) - 2, 2):
        for j in range(0, 2 * sectors, 2):
            part = excavated if i < 6 else model_part
            pairs = ((0, 0), (2, 0), (2, 2), (1, 0), (2, 1), (1, 2)) if i == 0 else ((0, 0), (2, 0), (2, 2), (0, 2), (1, 0), (2, 1), (1, 2), (0, 1))
            ids = [get_node(i + a, j + b) for a, b in pairs]
            if part is excavated: excavated.AddNodes(ids)
            element = part.CreateNewElement("SmallStrainUPwDiffOrderElement2D{}N".format(len(ids)), model_part.NumberOfElements() + 1, ids, properties)
            element.SetValuesOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, [KM.Vector(stress)] * len(element.GetIntegrationPoints()), 4, model_part.ProcessInfo)
    for variable, reaction in ((KM.DISPLACEMENT_X, KM.REACTION_X), (KM.DISPLACEMENT_Y, KM.REACTION_Y), (KM.DISPLACEMENT_Z, KM.REACTION_Z), (KM.WATER_PRESSURE, KM.REACTION_WATER_PRESSURE), (KM.ROTATION_Z, KM.REACTION_MOMENT_Z)):
        KM.VariableUtils().AddDof(variable, reaction, model_part)
    _fix([node for (i, j), node in nodes.items() if j == 0], KM.DISPLACEMENT_Y)
    _fix([node for (i, j), node in nodes.items() if j == 2 * sectors or i == 0], KM.DISPLACEMENT_X)
    last = 2 * len(radii) - 2
    _fix([node for (i, j), node in nodes.items() if i == last], KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.WATER_PRESSURE)
    for node in nodes.values():
        # Negative in compression
        for step in range(2): node.SetSolutionStepValue(KM.WATER_PRESSURE, step, -water_pressure)
    return model_part, nodes


def _flexibility(outer_radius, young_modulus, poisson_ratio):
    """Convergence of the wall of radius 1 by the unit of released pressure. Lame, with the outer boundary fixed: u = a r + b / r"""
    shear_modulus = 0.5 * young_modulus / (1.0 + poisson_ratio)
    matrix = [[2.0 * shear_modulus / (1.0 - 2.0 * poisson_ratio), -2.0 * shear_modulus], [outer_radius, 1.0 / outer_radius]]
    return -np.linalg.solve(matrix, [1.0, 0.0]).sum()


@KratosUnittest.skipUnless(has_laws, "Missing ConstitutiveLawsApplication or LinearSolversApplication")
class TestProgressiveExcavation(KratosUnittest.TestCase):

    def test_panet(self):
        self.assertAlmostEqual(CalculatePanetRelease(0.0, 3.0), 0.25)
        self.assertAlmostEqual(CalculatePanetRelease(3.0, 3.0), 0.862, 3)
        with self.assertRaisesRegex(Exception, "negative"): CalculatePanetRelease(-1.0, 3.0)

    def test_elastic_tunnel(self):
        """Without release the ground does not move, and then the convergence is proportional to the release"""
        model = KM.Model()
        model_part, nodes = _create_tunnel(model, ELASTIC, "LinearElastic3DLaw", 500.0)
        self.addCleanup(lambda: os.path.exists("reaction_curve.txt") and os.remove("reaction_curve.txt"))
        process = _create_process(model, excavation_time=1.0, output_file_name="reaction_curve.txt",
            tunnel_face=KM.Parameters('{"radius" : 1.0, "distance_table" : [[2.5, 0.0], [3.0, 0.0], [4.0, 1.0], [5.0, 1.0e6]]}'))
        _run(self, model_part, process, [1.0, 2.0, 3.0, 4.0, 5.0])
        times, ratios, pressures, convergences = process.GetReactionCurve()
        np.testing.assert_allclose(times, [2.0, 3.0, 4.0, 5.0])
        np.testing.assert_allclose(ratios, [0.0, 0.25, 1.0 - 0.75 * (0.75 / 1.75)**2, 1.0], atol=1.0e-9)
        np.testing.assert_allclose(pressures, 500.0 * (1.0 - ratios), rtol=1.0e-3, atol=1.0e-3)
        flexibility = _flexibility(30.0, 1.0e5, 0.3)
        self.assertAlmostEqual(flexibility * 2.0 * 1.0e5 / 2.6, 1.0, 2) # R / (2 G) without the boundary
        np.testing.assert_allclose(convergences, 500.0 * flexibility * ratios, rtol=2.0e-3, atol=1.0e-9)
        np.testing.assert_allclose(np.loadtxt("reaction_curve.txt"), np.transpose(process.GetReactionCurve()), rtol=1.0e-6, atol=1.0e-12)

    def test_plastic_tunnel(self):
        """Undrained clay. The ground reaction curve of a material without changes of volume: u = s_u R / (2 G) exp((s0 - p) / s_u - 1)"""
        model = KM.Model()
        strength, pressure = 100.0, 300.0
        soil = {"YOUNG_MODULUS" : 1.0e5, "POISSON_RATIO" : 0.495, "YIELD_STRESS" : strength * math.sqrt(3.0), "COHESION" : strength, "FRICTION_ANGLE" : 0.0, "DILATANCY_ANGLE" : 0.0}
        model_part, nodes = _create_tunnel(model, soil, "SmallStrainImplicitMohrCoulomb3DLaw", pressure, outer_radius=500.0, rings=26)
        process = _create_process(model, release_table=KM.Parameters("[[1.0, 0.0], [21.0, 1.0]]"))
        _run(self, model_part, process, [float(i) for i in range(1, 22)])
        _, ratios, _, convergences = process.GetReactionCurve()
        shear_modulus = 1.0e5 / 2.99
        released = pressure * ratios
        expected = np.where(released < strength, released, strength * np.exp(released / strength - 1.0)) / (2.0 * shear_modulus)
        np.testing.assert_allclose(convergences, expected, rtol=0.03, atol=1.0e-6)

    def _create_lined_tunnel(self, model):
        model_part, nodes = _create_tunnel(model, ELASTIC, "LinearElastic3DLaw", 500.0)
        lining = model_part.CreateSubModelPart("lining")
        properties = model_part.CreateNewProperties(2)
        area, young_modulus = 0.05, 2.0e7
        for name, value in {"YOUNG_MODULUS" : young_modulus, "POISSON_RATIO" : 0.2, "DENSITY" : 0.0, "CROSS_AREA" : area, "I33" : area**3 / 12.0, "AREA_EFFECTIVE_Y" : area * 5.0 / 6.0}.items(): properties[KM.KratosGlobals.GetVariable(name)] = value
        properties[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw("TimoshenkoBeamElasticConstitutiveLaw").Clone()
        # The mesh of the lining does not match the one of the ground
        number, first_id = 16, max(node.Id for node in model_part.Nodes) + 1
        angles = np.linspace(0.0, 0.5 * math.pi, number + 1)
        for i, angle in enumerate(angles): lining.CreateNewNode(first_id + i, math.cos(angle), math.sin(angle), 0.0)
        for i in range(number): lining.CreateNewElement("LinearTimoshenkoBeamElement2D2N", 1000 + i, [first_id + i, first_id + i + 1], properties)
        for variable, reaction in ((KM.DISPLACEMENT_X, KM.REACTION_X), (KM.DISPLACEMENT_Y, KM.REACTION_Y), (KM.ROTATION_Z, KM.REACTION_MOMENT_Z)): KM.VariableUtils().AddDof(variable, reaction, model_part)
        _fix([lining.Nodes[first_id], lining.Nodes[first_id + number]], KM.ROTATION_Z)
        return model_part, lining, 1.0 / (young_modulus * area)

    def test_lining(self):
        """The lining has its own nodes, and it starts without stresses in the displaced wall"""
        model = KM.Model()
        model_part, lining, lining_flexibility = self._create_lined_tunnel(model)
        process = _create_process(model, release_table=KM.Parameters("[[1.0, 0.0], [3.0, 0.4], [6.0, 1.0]]"), lining_model_part_name="soil.lining", lining_release=0.4)

        def get_forces(): return np.array([element.CalculateOnIntegrationPoints(KM.KratosGlobals.GetVariable("AXIAL_FORCE"), model_part.ProcessInfo) for element in lining.Elements])
        strategy = _run(self, model_part, process, [1.0, 2.0, 3.0])
        self.assertFalse(any(element.IsActive() for element in lining.Elements))
        self.assertEqual(model_part.NumberOfMasterSlaveConstraints(), 0)
        before = process.GetReactionCurve()[3][-1]
        _run(self, model_part, process, [4.0, 5.0, 6.0], strategy)
        self.assertTrue(all(element.IsActive() for element in lining.Elements))
        flexibility = _flexibility(30.0, 1.0e5, 0.3)
        pressure = flexibility * 500.0 * 0.6 / (flexibility + lining_flexibility)
        np.testing.assert_allclose(get_forces(), -pressure, rtol=0.02)
        self.assertAlmostEqual((process.GetReactionCurve()[3][-1] - before) / (pressure * lining_flexibility), 1.0, 1)

    def test_stages(self):
        """Each stage has its process, and its displacements start at zero"""
        model = KM.Model()
        model_part, lining, lining_flexibility = self._create_lined_tunnel(model)
        flexibility = _flexibility(30.0, 1.0e5, 0.3)
        both = flexibility * lining_flexibility / (flexibility + lining_flexibility)
        for stage, (times, expected) in enumerate((([1.0, 2.0], 0.4 * 500.0 * flexibility), ([3.0, 4.0], 0.3 * 500.0 * both), ([5.0, 6.0], 0.3 * 500.0 * both))):
            process = _create_process(model, release_table=KM.Parameters("[[1.0, 0.0], [2.0, 0.4], [6.0, 1.0]]"), lining_model_part_name="soil.lining", lining_release=0.4)
            transfer = Geo.ApplyFinalStressesOfPreviousStageToInitialState(model, KM.Parameters('{"model_part_name" : "soil.lining"}'))
            if stage == 2: transfer.ExecuteInitialize()
            strategy = test_solid_law_adapter._create_strategy(model_part)
            for node in model_part.Nodes:
                for step in range(2):
                    for variable in (KM.DISPLACEMENT, KM.ROTATION): node.SetSolutionStepValue(variable, step, [0.0, 0.0, 0.0])
            if stage == 2: transfer.ExecuteBeforeSolutionLoop()
            _run(self, model_part, process, times, strategy)
            ratios, convergences = process.GetReactionCurve()[1:4:2]
            self.assertAlmostEqual(ratios[-1], (0.4, 0.7, 1.0)[stage])
            self.assertAlmostEqual(convergences[-1] / expected, 1.0, delta=0.02)

    def test_water(self):
        """Drainage of the wall: seepage force in an elastic ground, after the consolidation"""
        results = []
        for release in (False, True):
            model = KM.Model()
            model_part, nodes = _create_tunnel(model, ELASTIC, "LinearElastic3DLaw", 500.0, 200.0)
            process = _create_process(model, release_table=KM.Parameters("[[1.0, 0.0], [2.0, 1.0]]"), release_water_pressure=release)
            _run(self, model_part, process, [1.0, 2.0, 1.0e6, 2.0e6])
            wall = [node for (i, j), node in nodes.items() if i == 6 and j % 2 == 0]
            expected = 0.0 if release else -200.0
            for node in wall: self.assertAlmostEqual(node.GetSolutionStepValue(KM.WATER_PRESSURE), expected, 2)
            results.append(process.GetReactionCurve()[3])
            self.assertAlmostEqual(results[-1][0], 0.0, 10)
        # Impermeable: all the change of the total stress is in the skeleton
        outer = 30.0
        self.assertAlmostEqual(results[0][-1] / (500.0 * _flexibility(outer, 1.0e5, 0.3)), 1.0, 2)
        # Drained: with the final pressure 200 ln(r) / ln(b), the equilibrium is u'' + u' / r - u / r^2 = g / r. Its solution is u = g / 2 r ln(r) + A r + B / r
        modulus, lame = 1.0e5 * 0.7 / (1.3 * 0.4), 1.0e5 * 0.3 / (1.3 * 0.4)
        g = 200.0 / math.log(outer) / modulus
        # The effective stress of the wall changes from -300 to zero, and the outer boundary is fixed
        solution = np.linalg.solve([[modulus + lame, lame - modulus], [outer, 1.0 / outer]], [300.0 - 0.5 * modulus * g, -0.5 * g * outer * math.log(outer)])
        self.assertAlmostEqual(results[1][-1] / -solution.sum(), 1.0, 2)

    def test_cut(self):
        """Rectangular cut with weight: complete release is the same as removing the elements at once"""
        results = []
        for kind in ("release", "direct"):
            model = KM.Model()
            soil = dict(ELASTIC, DENSITY_SOLID=2.0, POROSITY=0.0)
            model_part, nodes = test_solid_law_adapter._create_model(model, [0.0, 1.0, 2.0, 3.0, 5.0], [-5.0, -3.0, -2.0, -1.0, 0.0], soil, "LinearElastic3DLaw", "{}", [0.0] * 4, 1.0)
            excavated = model_part.CreateSubModelPart("excavated")
            for element in model_part.Elements:
                points = np.array([list(point) for point in element.GetIntegrationPoints()])
                stresses = [KM.Vector([0.5 * 20.0 * point[1], 20.0 * point[1], 0.5 * 20.0 * point[1], 0.0]) for point in points]
                element.SetValuesOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, stresses, 4, model_part.ProcessInfo)
                if points[:, 0].max() < 2.0 and points[:, 1].min() > -2.0:
                    excavated.AddNodes([node.Id for node in element.GetNodes()])
                    excavated.AddElements([element.Id])
            for node in model_part.Nodes:
                node.Fix(KM.WATER_PRESSURE)
                for step in range(2): node.SetSolutionStepValue(KM.VOLUME_ACCELERATION_Y, step, -10.0)
                if node.X0 in (0.0, 5.0): node.Fix(KM.DISPLACEMENT_X)
                if node.Y0 == -5.0: _fix([node], KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y)
            if kind == "release":
                process = _create_process(model, excavation_time=1.0, release_table=KM.Parameters("[[2.0, 0.0], [4.0, 1.0]]"))
                strategy = _run(self, model_part, process, [1.0, 2.0])
                self.assertLess(max(abs(value) for node in model_part.Nodes for value in node.GetSolutionStepValue(KM.DISPLACEMENT)), 1.0e-10)
                _run(self, model_part, process, [3.0, 4.0], strategy)
            else:
                process = Geo.ApplyExcavationProcess(model, KM.Parameters('{"model_part_name" : "soil.excavated", "deactivate_soil_part" : true}'))
                process.ExecuteInitialize()
                strategy = test_solid_law_adapter._create_strategy(model_part)
                self.assertTrue(test_solid_law_adapter._solve(model_part, strategy, 1.0, lambda: None))
            results.append([list(node.GetSolutionStepValue(KM.DISPLACEMENT)) for node in model_part.Nodes if not (node.X0 < 2.0 and node.Y0 > -2.0)])
        self.assertGreater(np.max(results[1]), 1.0e-4)
        np.testing.assert_allclose(results[0], results[1], atol=1.0e-7 * np.max(results[1]))

    def test_errors(self):
        model = KM.Model()
        model_part, _ = _create_tunnel(model, ELASTIC, "LinearElastic3DLaw", 500.0, rings=2)
        with self.assertRaisesRegex(Exception, "needs either"): _create_process(model)
        with self.assertRaisesRegex(Exception, "between 0 and 1"): _create_process(model, release_table=KM.Parameters("[[0.0, 0.0], [1.0, 1.1]]"))
        with self.assertRaisesRegex(Exception, "increasing time"): _create_process(model, release_table=KM.Parameters("[[1.0, 0.0], [1.0, 1.0]]"))
        with self.assertRaisesRegex(Exception, "radius"): _create_process(model, tunnel_face=KM.Parameters('{"distance_table" : [[1.0, 0.0]]}'))


if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
