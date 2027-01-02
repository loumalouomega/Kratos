import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.kratos_utilities import CheckIfApplicationsAvailable
from KratosMultiphysics.StructuralMechanicsApplication.limit_analysis import LimitAnalysis

from test_mixed_u_p_theta import _create_mesh, _create_solver, _get_law

has_laws = CheckIfApplicationsAvailable("ConstitutiveLawsApplication", "LinearSolversApplication")
if has_laws: import KratosMultiphysics.ConstitutiveLawsApplication

LIMIT = 2.0 / math.sqrt(3.0) * math.log(2.0) # Cylinder with b / a = 2, by unit of yield stress


def _add_pressure(model_part, name, ids, pressure, condition):
    """On the edges of a list of corner and intermediate nodes"""
    part = model_part.CreateSubModelPart(name)
    for i in range(0, len(ids) - 1, 2):
        nodes = [ids[i], ids[i + 2], ids[i + 1]]
        part.AddNodes(nodes)
        part.CreateNewCondition(condition, model_part.NumberOfConditions() + 1, nodes, model_part.GetProperties(1)).SetValue(KM.POSITIVE_FACE_PRESSURE, pressure)
    return part


def _create_cylinder(law, geometry="2D9N", divisions=(6, 6), is_axisymmetric=False, outer_pressure=0.0, **values):
    """Radii 1 and 2, with a pressure of 1 inside. A quarter of the section or, in the axisymmetric case, the wall"""
    if is_axisymmetric: mapping = lambda x, y: (1.0 + x, 0.25 * y)
    else: mapping = lambda x, y: ((1.0 + x) * math.cos(0.5 * math.pi * y), (1.0 + x) * math.sin(0.5 * math.pi * y))
    model = KM.Model()
    model_part, ids, _ = _create_mesh(model, geometry, divisions, mapping, law=_get_law(law), YIELD_STRESS=1.0, THICKNESS=1.0, **values)
    for node in model_part.Nodes:
        node.Fix(KM.DISPLACEMENT_Z)
        if is_axisymmetric or abs(node.Y0) < 1.0e-9: node.Fix(KM.DISPLACEMENT_Y)
        if abs(node.X0) < 1.0e-9: node.Fix(KM.DISPLACEMENT_X)
    condition, rows = ("Axisym" if is_axisymmetric else "") + "LineLoadCondition2D3N", range(2 * divisions[1] + 1)
    _add_pressure(model_part, "inside", [ids[0, j] for j in rows], 1.0, condition)
    if outer_pressure != 0.0: _add_pressure(model_part, "outside", [ids[2 * divisions[0], j] for j in rows], -outer_pressure, condition)
    return model, model_part


def _create_punch(law, divisions=(12, 7), **values):
    """Half of a strip load of width 2 on a plane, with a finer mesh in its edge"""
    left = divisions[0] // 3

    def mapping(x, y):
        i = x * divisions[0]
        x = 1.0 - (1.0 - i / left)**1.7 if i <= left else 1.0 + 5.0 * ((i - left) / (divisions[0] - left))**1.7
        return x, -3.0 * (1.0 - y)**1.5
    model = KM.Model()
    model_part, ids, _ = _create_mesh(model, "2D9N", divisions, mapping, law=_get_law(law), YIELD_STRESS=1.0, THICKNESS=1.0, **values)
    for node in model_part.Nodes:
        node.Fix(KM.DISPLACEMENT_Z)
        if node.X0 < 1.0e-9 or node.X0 > 6.0 - 1.0e-9: node.Fix(KM.DISPLACEMENT_X)
        if node.Y0 < -3.0 + 1.0e-9:
            node.Fix(KM.DISPLACEMENT_X)
            node.Fix(KM.DISPLACEMENT_Y)
    _add_pressure(model_part, "load", [ids[i, 2 * divisions[1]] for i in range(2 * left + 1)], 1.0, "LineLoadCondition2D3N")
    return model, model_part


@KratosUnittest.skipUnless(has_laws, "Missing ConstitutiveLawsApplication or LinearSolversApplication")
class TestLimitAnalysis(KratosUnittest.TestCase):

    def _check_sequence(self, results):
        """The upper bound decreases, the lower estimate increases, and the gap tends to zero"""
        upper, lower = ([getattr(result, name) for result in results] for name in ("upper_bound", "lower_estimate"))
        self.assertTrue(all(b <= a * (1.0 + 1.0e-6) for a, b in zip(upper, upper[1:])))
        self.assertTrue(all(b >= a * (1.0 - 1.0e-6) for a, b in zip(lower, lower[1:])))
        self.assertTrue(all(a > b for a, b in zip(upper, lower)))

    def test_cylinder(self):
        for law, geometry, divisions, is_axisymmetric in (("PlaneStrain2D", "2D9N", (6, 6), False), ("PlaneStrain2D", "2D6N", (6, 6), False), ("Axisymmetric2D", "2D9N", (8, 1), True)):
            model, model_part = _create_cylinder("SmallStrainNortonHoff%sLaw" % law, geometry, divisions, is_axisymmetric)
            results = LimitAnalysis(model_part).Run()
            self._check_sequence(results)
            self.assertAlmostEqual(results[-1].upper_bound / LIMIT, 1.0, delta=2.0e-3)
            self.assertAlmostEqual(results[-1].lower_estimate / LIMIT, 1.0, delta=0.02)
            # Power of 1, and the velocity of an incompressible cylinder. With exponents near 1 other velocities have almost the same dissipation
            LimitAnalysis(model_part, KM.Parameters('{"exponents" : [2.0, 1.5]}')).Run()
            velocities = [math.hypot(*list(node.GetSolutionStepValue(KM.DISPLACEMENT))[:2]) * math.hypot(node.X0, 0.0 if is_axisymmetric else node.Y0) for node in model_part.Nodes]
            expected = 1.0 / (2.0 * math.pi * 0.25 if is_axisymmetric else 0.5 * math.pi)
            self.assertLess(np.abs(np.array(velocities) / expected - 1.0).max(), 5.0e-3)

    def test_permanent_loads(self):
        """An outer pressure that does not change, added to the limit one. There is no lower estimate"""
        model, model_part = _create_cylinder("SmallStrainNortonHoffPlaneStrain2DLaw", outer_pressure=0.5)
        results = LimitAnalysis(model_part, KM.Parameters('{"loads_sub_model_part_list" : ["inside"]}')).Run()
        self.assertAlmostEqual(results[-1].upper_bound / (LIMIT + 0.5), 1.0, delta=2.0e-3)
        self.assertIsNone(results[-1].lower_estimate)

    def test_punch(self):
        """(2 + pi) k, with Von Mises in plane strain"""
        model, model_part = _create_punch("SmallStrainNortonHoffPlaneStrain2DLaw")
        results = LimitAnalysis(model_part).Run()
        self._check_sequence(results)
        self.assertAlmostEqual(results[-1].upper_bound / ((2.0 + math.pi) / math.sqrt(3.0)), 1.0, delta=0.02)

    def test_drucker_prager(self):
        """In plane strain it is the criterion of Mohr-Coulomb (D.C. Drucker, W. Prager, 1952)"""
        friction, cohesion = math.radians(20.0), 1.0
        factor = math.sqrt(3.0) / math.sqrt(9.0 + 12.0 * math.tan(friction)**2)
        values = {"DRUCKER_PRAGER_COEFFICIENT" : factor * math.tan(friction)}
        sine = math.sin(friction)
        cylinder = cohesion / math.tan(friction) * (2.0**(2.0 * sine / (1.0 + sine)) - 1.0)
        bearing = (math.exp(math.pi * math.tan(friction)) * math.tan(0.25 * math.pi + 0.5 * friction)**2 - 1.0) / math.tan(friction)
        for create, expected, tolerance in ((_create_cylinder, cylinder, 2.0e-3), (_create_punch, bearing, 0.03)):
            model, model_part = create("SmallStrainNortonHoffPlaneStrain2DLaw", **values)
            model_part.GetProperties(1).SetValue(KM.YIELD_STRESS, 3.0 * cohesion * factor)
            results = LimitAnalysis(model_part).Run()
            self.assertAlmostEqual(results[-1].upper_bound / expected, 1.0, delta=tolerance)

    def test_path_following(self):
        """Second route: plasticity with a very small hardening, because the matrix of a collapse mechanism is singular"""
        model, model_part = _create_cylinder("SmallStrainImplicitVonMisesPlaneStrain2DLaw", YOUNG_MODULUS=1000.0, POISSON_RATIO=0.3, ISOTROPIC_HARDENING_MODULUS=0.1)
        node = next(node for node in model_part.Nodes if abs(node.X0 - 1.0) < 1.0e-9 and abs(node.Y0) < 1.0e-9)
        model_part.CreateSubModelPart("control").AddNodes([node.Id])
        parameters = KM.Parameters("""{"loads_sub_model_part_list" : ["inside"], "loads_variable_list" : ["POSITIVE_FACE_PRESSURE"], "max_iteration" : 30, "initial_step" : 2.0e-4, "desired_iterations" : 8, "maximum_step_growth" : 1.5, "maximum_step_factor" : 20.0,
            "constraint" : {"type" : "dof", "terms" : [{"model_part_name" : "control", "variable" : "DISPLACEMENT_X"}]}}""")
        strategy = KM.PathFollowingStrategy(model_part, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.DisplacementCriteria(1.0e-7, 1.0e-12), KM.ResidualBasedBlockBuilderAndSolver(_create_solver()), parameters)
        strategy.Initialize()
        factors = []
        while node.GetSolutionStepValue(KM.DISPLACEMENT_X) < 0.005 and len(factors) < 20:
            model_part.CloneTimeStep(model_part.ProcessInfo[KM.TIME] + 1.0)
            for condition in model_part.Conditions: condition.SetValue(KM.POSITIVE_FACE_PRESSURE, 1.0)
            strategy.InitializeSolutionStep()
            strategy.Predict()
            self.assertTrue(strategy.SolveSolutionStep())
            strategy.FinalizeSolutionStep()
            factors.append(model_part.ProcessInfo[KM.KratosGlobals.GetVariable("PATH_LOAD_FACTOR")])
        self.assertAlmostEqual(factors[-1] / LIMIT, 1.0, delta=2.0e-3)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
