import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.kratos_utilities as kratos_utilities

try:
    import sympy as sp
    from KratosMultiphysics import manufactured_solutions as ms
    x, y, z = ms.coordinates
    t = ms.time
    sympy_available = True
except ImportError:
    sympy_available = False

pi = math.pi


def _create_model_part(dimension, law, young_modulus, poisson_ratio, density=1.0, mixed=False, dynamic=False):
    model = KM.Model()
    model_part = model.CreateModelPart("Main")
    variables = [KM.DISPLACEMENT, KM.REACTION, KM.VOLUME_ACCELERATION, SMA.LINE_LOAD, SMA.SURFACE_LOAD]
    # The mixed elements use the dynamic formulation if the nodes have the acceleration
    if dynamic: variables += [KM.VELOCITY, KM.ACCELERATION]
    if mixed: variables += [KM.VOLUMETRIC_STRAIN, SMA.REACTION_STRAIN]
    for variable in variables: model_part.AddNodalSolutionStepVariable(variable)
    model_part.SetBufferSize(3)
    model_part.ProcessInfo[KM.DOMAIN_SIZE] = dimension
    properties = model_part.CreateNewProperties(1)
    properties[KM.YOUNG_MODULUS], properties[KM.POISSON_RATIO], properties[KM.DENSITY], properties[KM.THICKNESS] = young_modulus, poisson_ratio, density, 1.0
    properties[KM.CONSTITUTIVE_LAW] = law
    # Only for the laws with plasticity, which here are always elastic
    properties[KM.YIELD_STRESS] = 1.0e10
    return model, model_part, properties


def _add_dofs(model_part, mixed=False):
    # The elements also check the Z component in the plane problems
    for component in ("X", "Y", "Z"):
        KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + component), KM.KratosGlobals.GetVariable("REACTION_" + component), model_part)
    if mixed: KM.VariableUtils().AddDof(KM.VOLUMETRIC_STRAIN, SMA.REACTION_STRAIN, model_part)


def _set_values(model_part, variable, values):
    for node, value in zip(model_part.Nodes, values): node.SetSolutionStepValue(variable, KM.Array3([float(v) for v in value]))


def _get_coordinates(model_part):
    return np.array([[node.X0, node.Y0, node.Z0] for node in model_part.Nodes])


def _solve_solid(problem, element_name, number_of_nodes, divisions, law, young_modulus, poisson_ratio, distortion=0.0, condition=None, linear=True):
    """Solution with the exact displacement in the boundary, except in the face x = 1 if there are conditions, where the load is the exact one. Returns the errors L2 and H1."""
    dimension = problem.dimension
    mixed = "MixedVolumetric" in element_name
    model, model_part, properties = _create_model_part(dimension, law, young_modulus, poisson_ratio, 1.0, mixed)
    condition_name, condition_nodes = condition if condition else (None, None)
    boundary = ms.CreateUnitMesh(model_part, element_name, number_of_nodes, divisions, properties, dimension, distortion, condition_name, condition_nodes)
    _add_dofs(model_part, mixed)
    points = _get_coordinates(model_part)
    # The Newton iterations begin near the solution, because a change of only the boundary inverts elements
    if not linear:
        _set_values(model_part, KM.DISPLACEMENT, problem.value(points))
        KM.VariableUtils().UpdateCurrentPosition(model_part.Nodes, KM.DISPLACEMENT)
    _set_values(model_part, KM.VOLUME_ACCELERATION, problem.body_force(points))
    if condition: _set_values(model_part, SMA.LINE_LOAD if dimension == 2 else SMA.SURFACE_LOAD, problem.stress(points)[:, :, 0])
    for node in boundary:
        for component in ("X", "Y", "Z")[:dimension]: node.Fix(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + component))
        node.SetSolutionStepValue(KM.DISPLACEMENT, KM.Array3([float(v) for v in problem.value([node.X0, node.Y0, node.Z0])[0]]))

    solver = KM.SkylineLUFactorizationSolver()
    if kratos_utilities.CheckIfApplicationsAvailable("LinearSolversApplication"):
        import KratosMultiphysics.LinearSolversApplication as LSA
        solver = LSA.SparseLUSolver()
    builder_and_solver = KM.ResidualBasedBlockBuilderAndSolver(solver)
    scheme = KM.ResidualBasedIncrementalUpdateStaticScheme()
    if linear:
        strategy = KM.ResidualBasedLinearStrategy(model_part, scheme, builder_and_solver, False, False, False, False)
        strategy.SetEchoLevel(0)
        strategy.Check()
        strategy.Solve()
    else:
        strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, scheme, KM.DisplacementCriteria(1.0e-9, 1.0e-12), builder_and_solver, 30, False, False, True)
        strategy.SetEchoLevel(0)
        strategy.Initialize()
        strategy.InitializeSolutionStep()
        strategy.Predict()
        converged = strategy.SolveSolutionStep()
        if not converged: raise Exception("No convergence")
        strategy.FinalizeSolutionStep()
    return ms.CalculateErrors(model_part, KM.DISPLACEMENT, problem)


@KratosUnittest.skipUnless(sympy_available, "SymPy is not available")
class TestManufacturedSolid(KratosUnittest.TestCase):

    def _check_orders(self, problem, element_name, number_of_nodes, divisions, degree, *arguments, tolerance=0.25, **keywords):
        errors = np.array([_solve_solid(problem, element_name, number_of_nodes, n, *arguments, **keywords) for n in divisions])
        sizes = [1.0 / n for n in divisions]
        order_L2, order_H1 = (ms.CalculateOrders(sizes, errors[:, i])[-1] for i in range(2))
        with self.subTest(element=element_name, **{k : str(v) for k, v in keywords.items()}):
            self.assertGreater(order_L2, degree + 1 - tolerance)
            self.assertGreater(order_H1, degree - tolerance)
        return errors

    def test_field_in_the_space(self):
        """A linear field is exact in all the elements, with any distortion, and a quadratic one in the quadratic elements with straight edges"""
        E, nu = 100.0, 0.3
        for dimension, nodes in ((2, (3, 4, 6, 8, 9)), (3, (4, 6, 8, 10, 15, 20, 27))):
            law = SMA.LinearElasticPlaneStrain2DLaw() if dimension == 2 else SMA.LinearElastic3DLaw()
            linear = [0.01 + 0.02 * x - 0.03 * y + 0.01 * z * (dimension - 2), 0.015 * x + 0.01 * y - 0.02 * z * (dimension - 2), 0.01 * x + 0.02 * y - 0.01 * z][:dimension]
            quadratic = [u + 0.05 * x * y + 0.02 * x**2 - 0.03 * y**2 for u in linear]
            for n in nodes:
                fields = [(linear, 0.05)]
                if n in (6, 8, 9, 10, 15, 20, 27) and not (dimension == 3 and n in (6, 8)): fields += [(quadratic, 0.0)]
                for field, distortion in fields:
                    problem = ms.ManufacturedSolid(field, E, nu)
                    errors = _solve_solid(problem, "SmallDisplacementElement{}D{}N".format(dimension, n), n, 2, law, E, nu, distortion)
                    with self.subTest(dimension=dimension, nodes=n, distortion=distortion):
                        # The points of the quadrature of the tetrahedron have 8 digits
                        self.assertLess(max(errors), 1.0e-8 if n == 10 else 1.0e-10)

    def test_orders_2d(self):
        E, nu = 100.0, 0.3
        problem = ms.ManufacturedSolid([0.1 * sp.sin(2 * x + y) * sp.cos(y), 0.1 * sp.cos(x) * sp.exp(x * y)], E, nu)
        law = SMA.LinearElasticPlaneStrain2DLaw()
        for nodes, degree in ((3, 1), (4, 1), (6, 2), (8, 2), (9, 2)):
            condition = ("LineLoadCondition2D{}N".format(degree + 1), degree + 1)
            for distortion in (0.0, 0.03):
                self._check_orders(problem, "SmallDisplacementElement2D{}N".format(nodes), nodes, (6, 12) if degree == 2 else (10, 20), degree, law, E, nu, distortion=distortion, condition=condition)

    def test_serendipity(self):
        """With elements that are always trapezia, the order of the element of 8 nodes decreases, and the one of 9 nodes does not (Arnold, Boffi, Falk, Math. Comp. 71 (2002) 909-922)"""
        E, nu = 100.0, 0.3
        problem = ms.ManufacturedSolid([0.1 * sp.sin(2 * x + y) * sp.cos(y), 0.1 * sp.cos(x) * sp.exp(x * y)], E, nu)
        law = SMA.LinearElasticPlaneStrain2DLaw()
        self._check_orders(problem, "SmallDisplacementElement2D9N", 9, (8, 16), 2, law, E, nu, distortion=-0.25)
        errors = [_solve_solid(problem, "SmallDisplacementElement2D8N", 8, n, law, E, nu, distortion=-0.25)[1] for n in (16, 32)]
        self.assertLess(ms.CalculateOrders([2.0, 1.0], errors)[0], 1.7)

    def test_orders_3d(self):
        E, nu = 100.0, 0.3
        problem = ms.ManufacturedSolid([0.1 * sp.sin(x + y) * sp.cos(z), 0.1 * sp.cos(x) * sp.exp(y * z), 0.1 * sp.sin(z - x) * y], E, nu)
        law = SMA.LinearElastic3DLaw()
        for nodes, degree, condition in ((4, 1, 3), (6, 1, 4), (8, 1, 4), (10, 2, 6), (15, 2, 8), (20, 2, 8), (27, 2, 9)):
            self._check_orders(problem, "SmallDisplacementElement3D{}N".format(nodes), nodes, (3, 6) if degree == 2 else (4, 8), degree, law, E, nu, distortion=0.01,
                condition=("SurfaceLoadCondition3D{}N".format(condition), condition), tolerance=0.35)

    @KratosUnittest.skipUnless(kratos_utilities.CheckIfApplicationsAvailable("ConstitutiveLawsApplication"), "Missing required application: ConstitutiveLawsApplication")
    def test_incompressible(self):
        """Displacement without divergence. The error of the standard element grows when nu goes to 0.5, and the one of the elements for incompressible materials does not."""
        E = 100.0
        potential = 0.01 * sp.sin(pi * x)**2 * sp.sin(pi * y)**2
        field = [sp.diff(potential, y), -sp.diff(potential, x)]
        errors = {}
        for nu in (0.3, 0.49999):
            problem = ms.ManufacturedSolid(field, E, nu)
            errors["standard", nu] = _solve_solid(problem, "SmallDisplacementElement2D4N", 4, 16, SMA.LinearElasticPlaneStrain2DLaw(), E, nu)[0]
            for name, nodes in (("SmallDisplacementBbarElement2D4N", 4), ("SmallDisplacementMixedVolumetricStrainElement2D3N", 3), ("SmallDisplacementMixedVolumetricStrainElement2D4N", 4)):
                law = SMA.LinearElasticPlaneStrain2DLaw()
                if "Bbar" in name:
                    # It needs a law with the stress in the normal direction
                    import KratosMultiphysics.ConstitutiveLawsApplication
                    law = KM.KratosGlobals.GetConstitutiveLaw("SmallStrainImplicitVonMisesAxisymmetric2DLaw").Clone()
                errors[name, nu] = self._check_orders(problem, name, nodes, (16, 32), 1, law, E, nu, tolerance=0.3)[-1, 0]
        self.assertGreater(errors["standard", 0.49999], 10.0 * errors["standard", 0.3])
        for name in {name for name, _ in errors if name != "standard"}: self.assertLess(errors[name, 0.49999], 3.0 * errors[name, 0.3])


@KratosUnittest.skipUnless(sympy_available, "SymPy is not available")
class TestManufacturedDynamics(KratosUnittest.TestCase):

    def _solve(self, scheme, number_of_steps):
        """Square with a displacement linear in the space, so that only the time integrator has an error. The face x = 0 has the exact displacement and the rest the exact loads."""
        E, nu, density = 100.0, 0.3, 2.0
        factor = 0.01 * sp.sin(6 * t + 0.5)
        problem = ms.ManufacturedSolid([factor * (x + 2 * y), factor * (x - y)], E, nu, density=density)
        _, model_part, properties = _create_model_part(2, SMA.LinearElasticPlaneStrain2DLaw(), E, nu, density, dynamic=True)
        ms.CreateUnitMesh(model_part, "SmallDisplacementElement2D4N", 4, 2, properties)
        _add_dofs(model_part)
        points = _get_coordinates(model_part)
        loads = []
        for direction, position, normal in ((0, 1.0, (1.0, 0.0, 0.0)), (1, 0.0, (0.0, -1.0, 0.0)), (1, 1.0, (0.0, 1.0, 0.0))):
            line = sorted((node for node in model_part.Nodes if (node.X0, node.Y0)[direction] == position), key=lambda node: node.X0 + node.Y0)
            for a, b in zip(line[:-1], line[1:]): loads.append((model_part.CreateNewCondition("LineLoadCondition2D2N", len(loads) + 1, [a.Id, b.Id], properties), np.array(normal)))
        fixed = [node for node in model_part.Nodes if node.X0 == 0.0]
        for node in fixed:
            node.Fix(KM.DISPLACEMENT_X)
            node.Fix(KM.DISPLACEMENT_Y)
        strategy = KM.ResidualBasedLinearStrategy(model_part, scheme, KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver()), False, False, False, False)
        strategy.SetEchoLevel(0)
        h = 1.0 / number_of_steps
        for step in range(-2, number_of_steps + 1):
            current = step * h
            model_part.CloneTimeStep(current)
            model_part.ProcessInfo[KM.DELTA_TIME] = h
            model_part.ProcessInfo[KM.STEP] = step + 3
            exact = problem.value(points, current)
            if step <= 0:
                for variable, field in ((KM.DISPLACEMENT, problem.value), (KM.VELOCITY, problem.velocity), (KM.ACCELERATION, problem.acceleration)):
                    _set_values(model_part, variable, field(points, current))
                continue
            _set_values(model_part, KM.VOLUME_ACCELERATION, problem.body_force(points, current) / density)
            stress = problem.stress([[0.0, 0.0, 0.0]], current)[0]
            for condition, normal in loads: condition.SetValue(SMA.LINE_LOAD, KM.Array3([float(v) for v in stress @ normal]))
            for node in fixed: node.SetSolutionStepValue(KM.DISPLACEMENT, KM.Array3([float(v) for v in exact[node.Id - 1]]))
            strategy.Solve()
        return ms.CalculateErrors(model_part, KM.DISPLACEMENT, problem, current)[0]

    def test_time_integrators(self):
        schemes = {
            "Newmark"   : lambda: KM.ResidualBasedBossakDisplacementScheme(0.0),
            "Bossak"    : lambda: KM.ResidualBasedBossakDisplacementScheme(-0.3),
            "SMA"       : lambda: SMA.StructuralMechanicsBossakScheme(KM.Parameters("""{"damp_factor_m" : -0.1}""")),
            "BDF2"      : lambda: KM.ResidualBasedBDFDisplacementScheme(2)
        }
        for name, create in schemes.items():
            errors = [self._solve(create(), n) for n in (100, 200)]
            with self.subTest(scheme=name):
                self.assertLess(errors[1], 0.01)
                self.assertGreater(ms.CalculateOrders([2.0, 1.0], errors)[0], 1.8)


@KratosUnittest.skipUnless(sympy_available and kratos_utilities.CheckIfApplicationsAvailable("ConstitutiveLawsApplication"), "SymPy or the ConstitutiveLawsApplication are not available")
class TestManufacturedFiniteStrain(TestManufacturedSolid):
    """Gradients of the displacement of about 0.2, and volume changes of more than 10 %"""

    # Only the tests of this class
    test_field_in_the_space = test_orders_2d = test_serendipity = test_orders_3d = test_incompressible = None

    def _check_laws(self, field, cases, divisions):
        import KratosMultiphysics.ConstitutiveLawsApplication as CLA
        E, nu, dimension = 100.0, 0.3, len(field)
        laws = {
            ("saint_venant_kirchhoff", 2) : "KirchhoffSaintVenantPlaneStrain2DLaw", ("saint_venant_kirchhoff", 3) : "KirchhoffSaintVenant3DLaw",
            ("neo_hookean", 2)            : "HyperElasticPlaneStrain2DLaw",         ("neo_hookean", 3)            : "HyperElastic3DLaw"}
        for name in ("saint_venant_kirchhoff", "neo_hookean"):
            problem = ms.ManufacturedSolid(field, E, nu, name)
            for element, nodes, degree in cases:
                law = getattr(CLA if hasattr(CLA, laws[name, dimension]) else SMA, laws[name, dimension])()
                self._check_orders(problem, "{}{}D{}N".format(element, dimension, nodes), nodes, divisions[degree], degree, law, E, nu, distortion=0.02, linear=False, tolerance=0.35)

    def test_finite_strain_2d(self):
        self._check_laws([0.08 * sp.sin(2 * x + y), 0.08 * sp.cos(x + y)], (("TotalLagrangianElement", 3, 1), ("TotalLagrangianElement", 4, 1), ("UpdatedLagrangianElement", 4, 1),
            ("TotalLagrangianElement", 6, 2), ("TotalLagrangianElement", 9, 2), ("UpdatedLagrangianElement", 8, 2)), {1 : (8, 16), 2 : (4, 8)})

    def test_finite_strain_3d(self):
        self._check_laws([0.12 * sp.sin(x + y), 0.12 * sp.cos(y + z), 0.1 * sp.sin(z - x)], (("TotalLagrangianElement", 8, 1), ("UpdatedLagrangianElement", 8, 1),
            ("TotalLagrangianElement", 10, 2)), {1 : (3, 6), 2 : (2, 4)})


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
