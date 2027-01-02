import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA

E = 200.0e3

# Nodes of the second order elements, in a grid of 3 points in each direction
_QUADRILATERAL = [(0, 0), (2, 0), (2, 2), (0, 2), (1, 0), (2, 1), (1, 2), (0, 1), (1, 1)]
_HEXAHEDRON = [(0, 0, 0), (2, 0, 0), (2, 2, 0), (0, 2, 0), (0, 0, 2), (2, 0, 2), (2, 2, 2), (0, 2, 2), (1, 0, 0), (2, 1, 0), (1, 2, 0), (0, 1, 0), (0, 0, 1), (2, 0, 1), (2, 2, 1), (0, 2, 1), (1, 0, 2), (2, 1, 2), (1, 2, 2), (0, 1, 2), (1, 1, 0), (1, 0, 1), (2, 1, 1), (1, 2, 1), (0, 1, 1), (1, 1, 2), (1, 1, 1)]
_TETRAHEDRA = [(0, 1, 3, 7), (0, 1, 7, 5), (0, 5, 7, 4), (0, 3, 2, 7), (0, 2, 6, 7), (0, 6, 4, 7)] # Corners x + 2 y + 4 z


def _create_mesh(model, geometry, divisions, mapping=lambda *x: x, element="{}MixedUPThetaElement{}", kind="SmallDisplacement", law=None, model_part=None, **values):
    """Mesh of a unit square or cube, with any transformation"""
    dimension, number = int(geometry[0]), int(geometry[2:-1])
    is_new = model_part is None # If not, a solver has created it
    if is_new: model_part = model.CreateModelPart("main")
    model_part.ProcessInfo[KM.DOMAIN_SIZE] = dimension
    for variable in (KM.DISPLACEMENT, KM.REACTION, KM.VOLUME_ACCELERATION, KM.PRESSURE, KM.VOLUMETRIC_STRAIN, KM.REACTION_WATER_PRESSURE, SMA.REACTION_STRAIN, KM.POSITIVE_FACE_PRESSURE, KM.NEGATIVE_FACE_PRESSURE) if is_new else (): model_part.AddNodalSolutionStepVariable(variable)
    if is_new: model_part.SetBufferSize(2)
    properties = model_part.CreateNewProperties(1)
    for variable, value in values.items(): properties.SetValue(KM.KratosGlobals.GetVariable(variable), value)
    properties.SetValue(KM.CONSTITUTIVE_LAW, law)
    order = 1 if (dimension, number) in ((2, 3), (2, 4), (3, 4), (3, 8)) else 2
    ids, name = {}, element.format(kind, geometry)

    def node(*position):
        if position not in ids:
            ids[position] = len(ids) + 1
            point = mapping(*(value / (order * count) for value, count in zip(position, divisions)))
            model_part.CreateNewNode(ids[position], *(float(value) for value in point), *([0.0] if dimension == 2 else []))
        return ids[position]

    def simplex(corners):
        nodes = [node(*corner) for corner in corners]
        if order == 2: nodes += [node(*((a + b) // 2 for a, b in zip(corners[i], corners[j]))) for i, j in (((0, 1), (1, 2), (2, 0)) if dimension == 2 else ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)))]
        return nodes

    for cell in np.ndindex(*divisions):
        base = [order * value for value in cell]
        if number in (3, 6, 10) or (dimension, number) == (3, 4):
            corner = lambda index: tuple(base[axis] + order * ((index >> axis) & 1) for axis in range(dimension))
            connectivities = [simplex([corner(index) for index in indices]) for indices in (((0, 1, 3), (0, 3, 2)) if dimension == 2 else _TETRAHEDRA)]
        elif order == 1:
            connectivities = [[node(*(b + p // 2 for b, p in zip(base, point))) for point in (_QUADRILATERAL if dimension == 2 else _HEXAHEDRON)[:number]]]
        else:
            connectivities = [[node(*(b + p for b, p in zip(base, point))) for point in (_QUADRILATERAL if dimension == 2 else _HEXAHEDRON)[:number]]]
        for nodes in connectivities: model_part.CreateNewElement(name, model_part.NumberOfElements() + 1, nodes, properties)
    if not is_new: return model_part, ids, order
    for axis in "XYZ": KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + axis), KM.KratosGlobals.GetVariable("REACTION_" + axis), model_part)
    KM.VariableUtils().AddDof(KM.PRESSURE, KM.REACTION_WATER_PRESSURE, model_part)
    KM.VariableUtils().AddDof(KM.VOLUMETRIC_STRAIN, SMA.REACTION_STRAIN, model_part)
    for element in model_part.Elements: element.Initialize(model_part.ProcessInfo)
    return model_part, ids, order


def _create_strategy(model_part, tolerance=1.0e-9, iterations=25, solver=None):
    builder = KM.ResidualBasedBlockBuilderAndSolver(solver if solver is not None else _create_solver())
    strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.DisplacementCriteria(tolerance, 1.0e-14), builder, iterations, True, False, True)
    strategy.SetEchoLevel(0)
    strategy.Initialize()
    strategy.Check()
    return strategy


def _create_solver():
    """With pivoting: the matrix is not positive"""
    import KratosMultiphysics.LinearSolversApplication
    from KratosMultiphysics.python_linear_solver_factory import ConstructSolver
    return ConstructSolver(KM.Parameters("""{"solver_type" : "LinearSolversApplication.sparse_lu"}"""))


def _step(model_part, strategy, time):
    model_part.CloneTimeStep(time)
    model_part.ProcessInfo[KM.STEP] += 1
    strategy.InitializeSolutionStep()
    strategy.Predict()
    converged = strategy.SolveSolutionStep()
    strategy.FinalizeSolutionStep()
    return converged


def _drive(model_part, strategy, impose, targets):
    """Imposed displacements that grow up to some values. The first guess is the extrapolation of the two previous steps, and the steps are halved if there is no convergence"""
    variables = (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.PRESSURE, KM.VOLUMETRIC_STRAIN)
    read = lambda: np.array([[node.GetSolutionStepValue(variable) for variable in variables] for node in model_part.Nodes])

    def write(values):
        for node, row in zip(model_part.Nodes, values):
            for variable, value in zip(variables, row.tolist()): node.SetSolutionStepValue(variable, value)
            node.X, node.Y = node.X0 + float(row[0]), node.Y0 + float(row[1])
    parameter, old, rate, count = 0.0, read(), 0.0, 0
    for target in targets:
        increment = target - parameter
        while target - parameter > 1.0e-12 * target:
            increment = min(increment, target - parameter)
            model_part.CloneTimeStep(parameter + increment)
            write(old + rate * increment)
            impose(parameter + increment)
            strategy.InitializeSolutionStep()
            try: converged = strategy.SolveSolutionStep()
            except RuntimeError: converged = False
            if not converged:
                increment *= 0.5
                count += 1
                if count > 60: raise RuntimeError("Too many steps without convergence")
                continue
            strategy.FinalizeSolutionStep()
            new = read()
            rate, old, parameter = (new - old) / increment, new, parameter + increment
        yield parameter


def _impose(node, values):
    for axis, value in values.items():
        variable = KM.KratosGlobals.GetVariable("DISPLACEMENT_" + axis)
        node.Fix(variable)
        node.SetSolutionStepValue(variable, float(value))


def _stresses(model_part, variable=KM.CAUCHY_STRESS_VECTOR):
    return np.array([list(stress) for element in model_part.Elements for stress in element.CalculateOnIntegrationPoints(variable, model_part.ProcessInfo)])


LINEAR, QUADRATIC = ("2D3N", "2D4N", "3D4N", "3D8N"), ("2D6N", "2D8N", "2D9N", "3D10N", "3D20N", "3D27N")
LAWS = {"SmallDisplacement" : {"2" : "LinearElasticPlaneStrain2DLaw", "3" : "LinearElastic3DLaw"}, "TotalLagrangian" : {"2" : "HyperElasticPlaneStrain2DLaw", "3" : "HyperElastic3DLaw"}}


def _get_law(name): return KM.KratosGlobals.GetConstitutiveLaw(name).Clone()


@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestMixedUPTheta(KratosUnittest.TestCase):
    def test_patch(self):
        """Linear displacements in the boundary of a distorted mesh: the strain and the pressure are constant"""
        for kind in LAWS:
            for geometry in LINEAR + QUADRATIC:
                with self.subTest(kind=kind, geometry=geometry):
                    dimension = int(geometry[0])
                    model = KM.Model()
                    bubble = lambda *x: np.prod([math.sin(math.pi * value) for value in x])
                    distortion = 0.0 if geometry in ("2D8N", "3D20N") else 0.15
                    # The second order geometries keep straight edges, and the corner moves only
                    mapping = (lambda *x: [value + distortion * (0.5 - abs(x[0] - 0.5)) * (0.5 - abs(x[1] - 0.5)) * (0.5 - abs(x[-1] - 0.5)) for value in x])
                    model_part, _, _ = _create_mesh(model, geometry, [2] * dimension, mapping, kind=kind, law=_get_law(LAWS[kind][geometry[0]]), YOUNG_MODULUS=E, POISSON_RATIO=0.3)
                    gradient = 0.02 * np.array([[1.0, 0.5, -0.2], [0.3, -0.4, 0.6], [0.1, 0.7, 0.5]])[:dimension, :dimension]
                    for node in model_part.Nodes:
                        position = np.array([node.X0, node.Y0, node.Z0])[:dimension]
                        if np.min(np.minimum(position, 1.0 - position)) < 1.0e-9: _impose(node, dict(zip("XYZ", gradient @ position)))
                        if dimension == 2: node.Fix(KM.DISPLACEMENT_Z)
                    self.assertTrue(_step(model_part, _create_strategy(model_part), 1.0))
                    for node in model_part.Nodes: np.testing.assert_allclose(np.array(node.GetSolutionStepValue(KM.DISPLACEMENT))[:dimension], gradient @ np.array([node.X0, node.Y0, node.Z0])[:dimension], atol=1.0e-10)
                    stresses = _stresses(model_part)
                    np.testing.assert_allclose(stresses, np.broadcast_to(stresses[0], stresses.shape), atol=1.0e-5)
                    if kind == "SmallDisplacement":
                        volume, mean = np.trace(gradient), np.trace(gradient) * E / 3.0 / 0.4
                        if dimension == 2: mean += E / 1.3 * volume / 6.0 # The mean of two stresses
                    else:
                        volume, mean = math.log(np.linalg.det(np.eye(dimension) + gradient)), None
                    corners = [model_part.GetNode(node.Id) for element in model_part.Elements for node in list(element.GetGeometry())[:{"2D3N" : 3, "2D6N" : 3, "3D4N" : 4, "3D10N" : 4}.get(geometry, 2**dimension)]]
                    for node in corners:
                        self.assertAlmostEqual(node.GetSolutionStepValue(KM.VOLUMETRIC_STRAIN), volume, 9)
                        if mean is not None: self.assertAlmostEqual(node.GetSolutionStepValue(KM.PRESSURE) / mean, 1.0, 7)

    def test_matrix(self):
        """Derivatives of the residual in a state far from equilibrium, and symmetry"""
        random = np.random.default_rng(3)
        for kind in LAWS:
            for geometry in ("2D3N", "2D6N", "3D10N", "3D8N"):
                model = KM.Model()
                model_part, _, _ = _create_mesh(model, geometry, [1] * int(geometry[0]), kind=kind, law=_get_law(LAWS[kind][geometry[0]]), YOUNG_MODULUS=10.0, POISSON_RATIO=0.3, PENALTY_COEFFICIENT=5.0)
                for node in model_part.Nodes:
                    node.SetSolutionStepValue(KM.DISPLACEMENT, KM.Array3((0.1 * random.random(3) * np.array([1.0, 1.0, 1.0 if geometry[0] == "3" else 0.0])).tolist()))
                    node.X, node.Y, node.Z = (initial + value for initial, value in zip((node.X0, node.Y0, node.Z0), node.GetSolutionStepValue(KM.DISPLACEMENT)))
                    node.SetSolutionStepValue(KM.PRESSURE, 1.0 + random.random())
                    node.SetSolutionStepValue(KM.VOLUMETRIC_STRAIN, 0.1 * random.random())
                element, matrix, vector = model_part.GetElement(1), KM.Matrix(), KM.Vector()
                element.CalculateLocalSystem(matrix, vector, model_part.ProcessInfo)
                matrix, numeric = np.array(matrix), np.zeros((matrix.Size1(), matrix.Size1()))
                np.testing.assert_allclose(matrix, matrix.T, atol=1.0e-9)
                for j, dof in enumerate(element.GetDofList(model_part.ProcessInfo)):
                    node, variable, vectors = model_part.GetNode(dof.Id()), dof.GetVariable(), []
                    old = node.GetSolutionStepValue(variable)
                    for sign in (1.0, -1.0):
                        node.SetSolutionStepValue(variable, old + sign * 1.0e-6)
                        residual = KM.Vector()
                        element.CalculateRightHandSide(residual, model_part.ProcessInfo)
                        vectors.append(np.array(residual))
                    node.SetSolutionStepValue(variable, old)
                    numeric[:, j] = (vectors[1] - vectors[0]) / 2.0e-6
                np.testing.assert_allclose(matrix, numeric, atol=1.0e-6, err_msg=kind + geometry)

    def _solve_cook(self, element, geometry, divisions, kind="SmallDisplacement", poisson_ratio=0.4999, law=None, load=6.25, steps=1, young_modulus=250.0, **values):
        """Membrane of Cook in plane strain. Returns the vertical displacement of the corner"""
        model = KM.Model()
        model_part, ids, order = _create_mesh(model, geometry, [divisions, divisions], lambda x, y: (48.0 * x, 44.0 * x + y * (44.0 - 28.0 * x)), element=element, kind=kind, law=law or _get_law(LAWS[kind]["2"]), YOUNG_MODULUS=young_modulus, POISSON_RATIO=poisson_ratio, **values)
        right = sorted((node for node in model_part.Nodes if node.X0 > 48.0 - 1.0e-6), key=lambda node: node.Y0)
        for node in model_part.Nodes:
            node.Fix(KM.DISPLACEMENT_Z)
            if node.X0 < 1.0e-6: _impose(node, {"X" : 0.0, "Y" : 0.0})
        for i in range(0, len(right) - 1, order):
            condition = model_part.CreateNewCondition("LineLoadCondition2D{}N".format(order + 1), i + 1, [right[i].Id, right[i + order].Id] + ([right[i + 1].Id] if order == 2 else []), model_part.GetProperties(1))
            condition.SetValue(SMA.LINE_LOAD, KM.Array3([0.0, 0.0, 0.0]))
        strategy = _create_strategy(model_part)
        for step in range(1, steps + 1):
            for condition in model_part.Conditions: condition.SetValue(SMA.LINE_LOAD, KM.Array3([0.0, load * step / steps, 0.0]))
            if not _step(model_part, strategy, float(step)): return float("nan"), model_part
        return right[-1].GetSolutionStepValue(KM.DISPLACEMENT_Y), model_part

    def test_cook_membrane(self):
        """Almost incompressible. The standard elements of first order lock, and the mixed ones do not"""
        reference = 8.43 # Between the meshes of 64 divisions of the quadratic triangles and 32 of the quadratic quadrilaterals, 8.39 and 8.47
        errors = {}
        for element, geometry, divisions in (("{}Element{}", "2D3N", 16), ("{}MixedUPThetaElement{}", "2D3N", 16), ("{}MixedUPThetaElement{}", "2D4N", 8), ("{}MixedUPThetaElement{}", "2D6N", 4), ("{}MixedUPThetaElement{}", "2D8N", 4)):
            errors[element, geometry] = self._solve_cook(element, geometry, divisions)[0] / reference - 1.0
        self.assertLess(errors["{}Element{}", "2D3N"], -0.3)
        for (element, geometry), error in errors.items():
            if "Mixed" in element: self.assertLess(abs(error), 0.1 if geometry == "2D3N" else 0.08 if geometry == "2D4N" else 0.06, (geometry, error))

    def test_inf_sup(self):
        """Smallest eigenvalue of B A^-1 B^T with respect to the mass matrix of the pressures. It does not go to zero when the mesh is refined"""
        for geometry in ("2D6N", "2D8N"):
            constants = []
            for divisions in (2, 4, 8):
                model = KM.Model()
                model_part, _, _ = _create_mesh(model, geometry, [divisions] * 2, law=_get_law("LinearElasticPlaneStrain2DLaw"), YOUNG_MODULUS=3.0, POISSON_RATIO=0.0)
                size = 2 * model_part.NumberOfNodes()
                laplacian, coupling, mass = np.zeros((size, size)), np.zeros((model_part.NumberOfNodes(), size)), np.zeros((model_part.NumberOfNodes(), model_part.NumberOfNodes()))
                for element in model_part.Elements:
                    matrix = KM.Matrix()
                    element.CalculateLeftHandSide(matrix, model_part.ProcessInfo)
                    matrix, number = np.array(matrix), 2 * len(list(element.GetGeometry()))
                    nodes = [node.Id - 1 for node in element.GetGeometry()]
                    dofs, corners = [2 * i + j for i in nodes for j in range(2)], nodes[:(matrix.shape[0] - number) // 2]
                    laplacian[np.ix_(dofs, dofs)] += matrix[:number, :number]
                    coupling[np.ix_(corners, dofs)] += matrix[number:number + len(corners), :number]
                    mass[np.ix_(corners, corners)] -= matrix[number:number + len(corners), number + len(corners):]
                free = [2 * (node.Id - 1) + j for node in model_part.Nodes for j in range(2) if 1.0e-9 < node.X0 < 1.0 - 1.0e-9 and 1.0e-9 < node.Y0 < 1.0 - 1.0e-9]
                pressures = np.flatnonzero(np.diag(mass) > 0.0)
                # The matrix of the deviators is singular for some fields, so the one of all the gradients is used for the norm
                block = laplacian[np.ix_(free, free)] + coupling[np.ix_(pressures, free)].T @ np.linalg.solve(mass[np.ix_(pressures, pressures)], coupling[np.ix_(pressures, free)])
                schur = coupling[np.ix_(pressures, free)] @ np.linalg.solve(block, coupling[np.ix_(pressures, free)].T)
                factor = np.linalg.inv(np.linalg.cholesky(mass[np.ix_(pressures, pressures)]))
                values = np.linalg.eigvalsh(factor @ schur @ factor.T)
                self.assertLess(abs(values[0]), 1.0e-10) # The constant pressure, because all the boundary is fixed
                constants.append(math.sqrt(values[1]))
            self.assertGreater(constants[-1], 0.15)
            self.assertGreater(constants[-1], 0.8 * constants[-2])

    @staticmethod
    def _create_sphere(geometry, divisions, law, **kwargs):
        """Half a quarter of the section of a hollow sphere with radii 1 and 2, around the axis Y. The plane X can slide"""
        model = KM.Model()
        model_part, ids, order = _create_mesh(model, geometry, divisions, lambda x, y: ((1.0 + x) * math.sin(0.5 * math.pi * (1.0 - y)), (1.0 + x) * math.cos(0.5 * math.pi * (1.0 - y))), law=law, **kwargs)
        for node in model_part.Nodes:
            node.Fix(KM.DISPLACEMENT_Z)
            if abs(node.Y0) < 1.0e-9: node.Fix(KM.DISPLACEMENT_Y)
            if abs(node.X0) < 1.0e-9: node.Fix(KM.DISPLACEMENT_X)
        inner = [model_part.GetNode(ids[0, j]) for j in range(order * divisions[1] + 1)]
        return model, model_part, inner, model_part.GetNode(ids[0, 0])

    @KratosUnittest.skipIfApplicationsNotAvailable("ConstitutiveLawsApplication")
    def test_pressurised_sphere(self):
        """Rubber with the law of Neo-Hooke and a pressure that follows the surface. Without changes of volume p = int 2 (s_t - s_r) / r dr"""
        import KratosMultiphysics.ConstitutiveLawsApplication
        modulus = 1.0
        for geometry, divisions in (("2D6N", [4, 6]), ("2D9N", [3, 4]), ("2D4N", [10, 16])):
            law = _get_law("HyperElasticMooneyRivlinAxisymmetric2DLaw")
            model, model_part, inner, node = self._create_sphere(geometry, divisions, law, kind="TotalLagrangian", HYPERELASTIC_C10=0.5 * modulus, HYPERELASTIC_C01=0.0, BULK_MODULUS=1.0e5, SHEAR_MODULUS=modulus, YOUNG_MODULUS=3.0 * modulus, POISSON_RATIO=0.4999)
            order = 1 if geometry == "2D4N" else 2
            for i in range(0, len(inner) - 1, order):
                nodes = [inner[i].Id, inner[i + order].Id] + ([inner[i + 1].Id] if order == 2 else [])
                model_part.CreateNewCondition("AxisymLineLoadCondition2D{}N".format(order + 1), i + 1, nodes, model_part.GetProperties(1))
            strategy = _create_strategy(model_part)
            for step in range(1, 9):
                pressure = 0.05 * step
                KM.VariableUtils().SetScalarVar(KM.POSITIVE_FACE_PRESSURE, pressure, model_part.Nodes)
                self.assertTrue(_step(model_part, strategy, float(step)))
            stretch = 1.0 + node.GetSolutionStepValue(KM.DISPLACEMENT_X)
            # Integral in the initial radius R, with r^3 = R^3 + a^3 - 1
            points, weights = np.polynomial.legendre.leggauss(30)
            initial = 1.5 + 0.5 * points
            current = np.cbrt(initial**3 + stretch**3 - 1.0)
            ratio = current / initial
            exact = 0.5 * weights @ (2.0 * modulus * (ratio**2 - ratio**-4) / current * (initial / current)**2)
            self.assertGreater(stretch, 1.14)
            self.assertAlmostEqual(exact / pressure, 1.0, delta=5.0e-3)

    @staticmethod
    def _get_plastic_law(dimension="Axisymmetric2D"):
        from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import CreateMaterial
        return CreateMaterial(KM.Parameters('{"name" : "LogarithmicStrain%sLaw", "base_law" : "SmallStrainImplicitVonMises3DLaw"}' % dimension), KM.Parameters("{}"))[0]

    @KratosUnittest.skipIfApplicationsNotAvailable("ConstitutiveLawsApplication")
    def test_plastic_sphere(self):
        """Limit pressure 2 s_y ln(b / a) with perfect plasticity, with the present radii"""
        import KratosMultiphysics.ConstitutiveLawsApplication
        model, model_part, inner, node = self._create_sphere("2D6N", [4, 6], self._get_plastic_law(), kind="TotalLagrangian", YOUNG_MODULUS=E, POISSON_RATIO=0.3, YIELD_STRESS=200.0, ISOTROPIC_HARDENING_MODULUS=0.0)
        strategy = _create_strategy(model_part)

        def impose(displacement):
            for item in inner:
                position = np.array([item.X0, item.Y0])
                _impose(item, dict(zip("XY", displacement * position / np.linalg.norm(position))))
        for _ in _drive(model_part, strategy, impose, (0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.15, 0.2)): pass
        # Work of a radial virtual displacement, in half a sphere
        force = sum(np.array(item.GetSolutionStepValue(KM.REACTION))[:2] @ np.array([item.X0, item.Y0]) for item in inner)
        pressure, outer = force / (2.0 * math.pi * 1.2**2), np.cbrt(8.0 + 1.2**3 - 1.0)
        self.assertAlmostEqual(pressure / (2.0 * 200.0 * math.log(outer / 1.2)), 1.0, delta=5.0e-3)

    def _upset(self, element, geometry="2D6N", divisions=(6, 6), friction=True, strain=0.5, steps=25, **values):
        """A quarter of a cylinder of radius and height 1 between two plates, compressed up to a height of exp(-strain)"""
        model = KM.Model()
        model_part, _, _ = _create_mesh(model, geometry, divisions, element=element, kind="TotalLagrangian", law=self._get_plastic_law(), YOUNG_MODULUS=E, POISSON_RATIO=0.3, YIELD_STRESS=200.0, ISOTROPIC_HARDENING_MODULUS=300.0, **values)
        for node in model_part.Nodes:
            node.Fix(KM.DISPLACEMENT_Z)
            if node.X0 < 1.0e-9 or (friction and node.Y0 > 1.0 - 1.0e-9): node.Fix(KM.DISPLACEMENT_X)
            if node.Y0 < 1.0e-9: node.Fix(KM.DISPLACEMENT_Y)
        strategy, forces = _create_strategy(model_part), []

        def impose(value):
            for node in model_part.Nodes:
                if node.Y0 > 1.0 - 1.0e-9: _impose(node, {"Y" : math.exp(-value) - 1.0})
        for _ in _drive(model_part, strategy, impose, [1.0e-3] + [strain * step / steps for step in range(1, steps + 1)]):
            forces.append(-sum(node.GetSolutionStepValue(KM.REACTION_Y) for node in model_part.Nodes if node.Y0 > 1.0 - 1.0e-9))
        return model_part, np.array(forces)

    @KratosUnittest.skipIfApplicationsNotAvailable("ConstitutiveLawsApplication")
    def test_upsetting(self):
        """Large plastic strains: the curve of the material without friction, and a pressure without oscillations with it"""
        import KratosMultiphysics.ConstitutiveLawsApplication
        for geometry in ("2D6N", "2D9N"):
            _, forces = self._upset("{}MixedUPThetaElement{}", geometry, (2, 2), False, 0.5, 20)
            strains = 0.5 * np.arange(1, 21) / 20
            stress = 200.0 + 300.0 * (strains - 200.0 / E) * E / (E + 300.0)
            volume = np.exp(-stress * (1.0 - 2.0 * 0.3) / E) # Of the elastic part
            area = math.pi * volume / np.exp(-strains)
            np.testing.assert_allclose(forces[1:] / (stress / volume * area), 1.0, atol=1.0e-4) # Kirchhoff stress to force

        def get_jumps(model_part):
            """Variation of the mean stress inside of each element, without the ones of the corner of the plate, where the stress is singular"""
            jumps = []
            for element in model_part.Elements:
                center = np.mean([[node.X0, node.Y0] for node in element.GetGeometry()], axis=0)
                if np.linalg.norm(center - 1.0) < 0.5: continue
                mean = [(stress[0] + stress[1] + stress[2]) / 3.0 for stress in element.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, model_part.ProcessInfo)]
                jumps.append(max(mean) - min(mean))
            return np.mean(jumps)
        mixed, _ = self._upset("{}MixedUPThetaElement{}")
        standard, _ = self._upset("Axisym{}Element{}")
        self.assertLess(get_jumps(mixed), 0.3 * get_jumps(standard))

    @KratosUnittest.skipIfApplicationsNotAvailable("ConstitutiveLawsApplication")
    def test_notched_bar(self):
        """Plane strain, a bar with deep cracks on both sides and perfect plasticity. The limit load of Prandtl is (2 + pi) k by the width of the ligament"""
        import KratosMultiphysics.ConstitutiveLawsApplication
        for element in ("{}MixedUPThetaElement{}", "{}Element{}"):
            model = KM.Model()
            model_part, _, _ = _create_mesh(model, "2D6N", (20, 10), lambda x, y: (x, y), element=element, law=_get_law("SmallStrainImplicitVonMisesPlaneStrain2DLaw"), YOUNG_MODULUS=E, POISSON_RATIO=0.3, YIELD_STRESS=150.0, ISOTROPIC_HARDENING_MODULUS=0.0)
            ligament = 0.1
            for node in model_part.Nodes:
                node.Fix(KM.DISPLACEMENT_Z)
                if node.X0 < 1.0e-9: node.Fix(KM.DISPLACEMENT_X)
                if node.Y0 < 1.0e-9 and node.X0 < ligament + 1.0e-9: node.Fix(KM.DISPLACEMENT_Y)
            strategy, top = _create_strategy(model_part, 1.0e-7), [node for node in model_part.Nodes if node.Y0 > 1.0 - 1.0e-9]

            def impose(value):
                for node in top: _impose(node, {"Y" : value})
            forces = [sum(node.GetSolutionStepValue(KM.REACTION_Y) for node in top) for _ in _drive(model_part, strategy, impose, (2.0e-4, 5.0e-4, 1.0e-3, 2.0e-3, 3.0e-3))]
            ratio = forces[-1] / ((2.0 + math.pi) * 150.0 / math.sqrt(3.0) * ligament)
            if "Mixed" in element:
                self.assertLess(ratio, 1.0)
                self.assertGreater(ratio, 0.96)
            else:
                self.assertGreater(ratio, 1.01)

    def test_solver(self):
        """The variables and the degrees of freedom of the solver, and the results with an iterative solver"""
        from KratosMultiphysics.StructuralMechanicsApplication import structural_mechanics_static_solver
        model, results = KM.Model(), []
        solver = structural_mechanics_static_solver.StaticMechanicalSolver(model, KM.Parameters("""{"solver_type" : "static", "model_part_name" : "main", "domain_size" : 2, "echo_level" : 0, "analysis_type" : "non_linear", "model_import_settings" : {"input_type" : "use_input_model_part"},
            "volumetric_strain_dofs" : true, "pressure_dofs" : true, "time_stepping" : {"time_step" : 1.0}, "move_mesh_flag" : false, "convergence_criterion" : "displacement_criterion", "displacement_relative_tolerance" : 1.0e-8, "displacement_absolute_tolerance" : 1.0e-12,
            "linear_solver_settings" : {"solver_type" : "LinearSolversApplication.sparse_lu"}}"""))
        solver.AddVariables()
        model_part, _, _ = _create_mesh(model, "2D6N", (3, 3), law=_get_law("LinearElasticPlaneStrain2DLaw"), model_part=model["main"], YOUNG_MODULUS=E, POISSON_RATIO=0.49999)
        solver.ImportModelPart()
        solver.PrepareModelPart()
        solver.AddDofs()
        solver.Initialize()
        solver.Check()
        for node in model_part.Nodes:
            if node.Y0 < 1.0e-9: _impose(node, {"X" : 0.0, "Y" : 0.0})
            if node.Y0 > 1.0 - 1.0e-9: _impose(node, {"X" : 0.01, "Y" : 0.0})
        solver.AdvanceInTime(0.0)
        solver.InitializeSolutionStep()
        solver.Predict()
        self.assertTrue(solver.SolveSolutionStep())
        solver.FinalizeSolutionStep()
        force = sum(node.GetSolutionStepValue(KM.REACTION_X) for node in model_part.Nodes if node.Y0 > 1.0 - 1.0e-9)
        self.assertGreater(force, 0.5 * 0.01 * E / 3.0)
        self.assertLess(force, 0.01 * E / 3.0)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
