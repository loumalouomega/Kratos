import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication import micro_dilation
from KratosMultiphysics.StructuralMechanicsApplication.micro_dilation_process import MicroDilationProcess
import KratosMultiphysics.kratos_utilities as kratos_utilities
from test_mixed_u_p_theta import _create_mesh, _create_solver, _get_law

has_claw = kratos_utilities.CheckIfApplicationsAvailable("ConstitutiveLawsApplication")
if has_claw:
    import KratosMultiphysics.ConstitutiveLawsApplication as CLA


def _create(model, geometry, divisions, mapping, law, coefficient, penalty=0.0, check=False, **values):
    """Mesh of solids with the elements of the process. Without them if the coefficient is None"""
    model_part = model.CreateModelPart("main")
    for variable in (KM.DISPLACEMENT, KM.REACTION, KM.VOLUME_ACCELERATION, SMA.NONLOCAL_VARIABLE, SMA.NONLOCAL_MULTIPLIER, SMA.REACTION_NONLOCAL_VARIABLE, SMA.REACTION_NONLOCAL_MULTIPLIER):
        model_part.AddNodalSolutionStepVariable(variable)
    model_part.SetBufferSize(2)
    _, ids, _ = _create_mesh(model, geometry, divisions, mapping, element="{}Element{}", law=law, model_part=model_part, **values)
    for axis in "XYZ": KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + axis), KM.KratosGlobals.GetVariable("REACTION_" + axis), model_part)
    process = None
    if coefficient is not None:
        settings = KM.Parameters("""{"model_part_name" : "main"}""")
        settings.AddDouble("gradient_coefficient", coefficient)
        settings.AddDouble("penalty", penalty)
        settings.AddBool("check_band_width", check)
        process = MicroDilationProcess(model, settings)
        process.ExecuteInitialize()
    return model_part, ids, process


def _create_strategy(model_part, tolerance=1.0e-9, iterations=30):
    strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.DisplacementCriteria(tolerance, 1.0e-14), KM.ResidualBasedBlockBuilderAndSolver(_create_solver()), iterations, True, False, False)
    strategy.SetEchoLevel(0)
    strategy.Initialize()
    strategy.Check()
    return strategy


@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestMicroDilation(KratosUnittest.TestCase):
    def test_matrix(self):
        """The residual is linear, minus the matrix by the dofs. With chi = tr(e) constant and no multiplier there are no forces"""
        mapping = lambda x, y, z=0.0: (x + 0.2 * x * y, y - 0.1 * x, z + 0.1 * x * z)
        for geometry in ("2D6N", "2D8N", "2D9N", "3D10N", "3D20N", "3D27N"):
            dimension = int(geometry[0])
            law = _get_law("LinearElasticPlaneStrain2DLaw" if dimension == 2 else "LinearElastic3DLaw")
            model = KM.Model()
            model_part, _, process = _create(model, geometry, (1,) * dimension, mapping if dimension == 3 else (lambda x, y: mapping(x, y)[:2]), law, 3.0, 2.0, YOUNG_MODULUS=1.0, POISSON_RATIO=0.3)
            random = np.random.default_rng(1)
            element = process._pairs[-1][1]
            matrix, vector = KM.Matrix(), KM.Vector()
            for node in element.GetGeometry():
                node.SetSolutionStepValue(KM.DISPLACEMENT, KM.Array3(random.random(3) * ([1.0, 1.0, float(dimension == 3)])))
                node.SetSolutionStepValue(SMA.NONLOCAL_VARIABLE, random.random())
                node.SetSolutionStepValue(SMA.NONLOCAL_MULTIPLIER, random.random())
            element.CalculateLocalSystem(matrix, vector, model_part.ProcessInfo)
            values = [dof for node in element.GetGeometry() for dof in list(node.GetSolutionStepValue(KM.DISPLACEMENT))[:dimension]]
            corners = [node for node in element.GetGeometry() if node.HasDofFor(SMA.NONLOCAL_VARIABLE)]
            values += [node.GetSolutionStepValue(variable) for variable in (SMA.NONLOCAL_VARIABLE, SMA.NONLOCAL_MULTIPLIER) for node in corners]
            matrix = np.array(matrix)
            np.testing.assert_allclose(matrix, matrix.T, atol=1.0e-13)
            np.testing.assert_allclose(np.array(vector), -matrix @ np.array(values), atol=1.0e-13)
            for node in element.GetGeometry():
                node.SetSolutionStepValue(KM.DISPLACEMENT, KM.Array3([0.1 * node.X + node.Y, 0.3 * node.Y + node.X, 0.2 * node.Z]))
                node.SetSolutionStepValue(SMA.NONLOCAL_VARIABLE, 0.4 if dimension == 2 else 0.6)
                node.SetSolutionStepValue(SMA.NONLOCAL_MULTIPLIER, 0.0)
            element.CalculateRightHandSide(vector, model_part.ProcessInfo)
            np.testing.assert_allclose(np.array(vector), 0.0, atol=1.0e-13)
            np.testing.assert_allclose(element.CalculateOnIntegrationPoints(KM.VOLUMETRIC_STRAIN, model_part.ProcessInfo), 0.4 if dimension == 2 else 0.6, rtol=1.0e-12)

    def test_layer(self):
        """Layer without lateral strain, in tension, and with the volumetric strain fixed in its faces: M chi - c chi'' = T"""
        young, poisson, length, traction, coefficient, edge = 100.0, 0.25, 2.0, 5.0, 4.0, 0.1
        modulus = young * (1.0 - poisson) / ((1.0 + poisson) * (1.0 - 2.0 * poisson))
        k = math.sqrt(modulus / coefficient)
        exact = lambda x: traction / modulus + (edge - traction / modulus) * math.cosh(k * (x - 0.5 * length)) / math.cosh(0.5 * k * length)
        for geometry, penalty, n in (("2D8N", 0.0, 20), ("2D8N", 0.0, 40), ("2D6N", 50.0, 40), ("3D20N", 50.0, 20)):
            dimension = int(geometry[0])
            model = KM.Model()
            law = _get_law("LinearElasticPlaneStrain2DLaw" if dimension == 2 else "LinearElastic3DLaw")
            model_part, ids, _ = _create(model, geometry, (n,) + (1,) * (dimension - 1), lambda x, *others: (length * x,) + tuple(0.1 * y for y in others), law, coefficient, penalty, YOUNG_MODULUS=young, POISSON_RATIO=poisson)
            for node in model_part.Nodes:
                node.Fix(KM.DISPLACEMENT_Y)
                node.Fix(KM.DISPLACEMENT_Z)
                if node.X == 0.0: node.Fix(KM.DISPLACEMENT_X)
                if node.X in (0.0, length) and node.HasDofFor(SMA.NONLOCAL_VARIABLE):
                    node.Fix(SMA.NONLOCAL_VARIABLE)
                    node.SetSolutionStepValue(SMA.NONLOCAL_VARIABLE, edge)
            # The displacement of the end is the integral, so the traction is a result
            end = traction / modulus * length + (edge - traction / modulus) * 2.0 / k * math.tanh(0.5 * k * length)
            for node in model_part.Nodes:
                if abs(node.X - length) < 1.0e-12:
                    node.Fix(KM.DISPLACEMENT_X)
                    node.SetSolutionStepValue(KM.DISPLACEMENT_X, end)
            strategy = _create_strategy(model_part)
            model_part.CloneTimeStep(1.0)
            strategy.Solve()
            reaction = sum(node.GetSolutionStepValue(KM.REACTION_X) for node in model_part.Nodes if abs(node.X - length) < 1.0e-12) / 0.1**(dimension - 1)
            self.assertLess(abs(abs(reaction) / traction - 1.0), 5.0e-3 if n == 20 else 1.3e-3)
            for node in model_part.Nodes:
                if node.HasDofFor(SMA.NONLOCAL_VARIABLE): self.assertLess(abs(node.GetSolutionStepValue(SMA.NONLOCAL_VARIABLE) - exact(node.X)), (5.0e-3 if n == 20 else 1.3e-3) * edge)

    @staticmethod
    def _compress(divisions, coefficient, steps, shortening, dilatancy=20.0):
        """Plane strain compression of a specimen of 1 x 2 with softening and a weak corner. The steps are halved without convergence, and start with an extrapolation"""
        model, parameters = KM.Model(), {"YOUNG_MODULUS": 1.0e5, "POISSON_RATIO": 0.3, "COHESION": 50.0, "RESIDUAL_COHESION": 25.0, "FRICTION_ANGLE": 30.0, "DILATANCY_ANGLE": dilatancy, "SOFTENING_PLASTIC_STRAIN": 0.05}
        model_part, _, process = _create(model, "2D8N", (divisions, 2 * divisions), lambda x, y: (x, 2.0 * y), _get_law("SmallStrainImplicitSmoothMohrCoulombPlaneStrain2DLaw"), coefficient, 0.0, True, **parameters)
        weak = model_part.CreateNewProperties(50)
        for name, value in parameters.items(): weak.SetValue(KM.KratosGlobals.GetVariable(name), 48.0 if name == "COHESION" else value)
        weak.SetValue(KM.CONSTITUTIVE_LAW, model_part.GetProperties(1)[KM.CONSTITUTIVE_LAW])
        solids = [pair[0] for pair in process._pairs] if process else list(model_part.Elements)
        centers = np.array([list(element.GetGeometry().Center())[:2] for element in solids])
        for element, center in zip(solids, centers):
            if center.max() < 0.25: element.Properties = weak
        nodes, variables = list(model_part.Nodes), (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, SMA.NONLOCAL_VARIABLE, SMA.NONLOCAL_MULTIPLIER)
        top, bottom = [node for node in nodes if node.Y == 2.0], [node for node in nodes if node.Y == 0.0]
        for node in nodes: node.Fix(KM.DISPLACEMENT_Z)
        for node in top + bottom: node.Fix(KM.DISPLACEMENT_Y)
        model_part.GetNode(bottom[0].Id).Fix(KM.DISPLACEMENT_X)
        strategy = _create_strategy(model_part, 1.0e-7, 25)
        read = lambda: np.array([[node.GetSolutionStepValue(variable) for variable in variables] for node in nodes])
        old, rate, time, maximum_step, failures, history = read(), 0.0, 0.0, shortening / steps, 0, []
        step = maximum_step
        while time < shortening * (1.0 - 1.0e-9):
            step = min(step, shortening - time)
            model_part.CloneTimeStep(time + step)
            for node, row in zip(nodes, (old + rate * step).tolist()):
                for variable, value in zip(variables, row): node.SetSolutionStepValue(variable, value)
            for node in top: node.SetSolutionStepValue(KM.DISPLACEMENT_Y, -time - step)
            for node in bottom: node.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0.0)
            strategy.InitializeSolutionStep()
            try: converged = strategy.SolveSolutionStep()
            except RuntimeError: converged = False
            if not converged:
                step, failures = 0.5 * step, failures + 1
                if failures > 30: raise RuntimeError("Too many steps without convergence")
                continue
            tangents = np.array([[np.array(matrix) for matrix in element.CalculateOnIntegrationPoints(KM.CONSTITUTIVE_MATRIX, model_part.ProcessInfo)] for element in solids])
            if process: process.ExecuteBeforeFinalizeSolutionStep()
            strategy.FinalizeSolutionStep()
            new = read()
            rate, old, time = (new - old) / step, new, time + step
            step = min(maximum_step, 1.5 * step)
            # The volumetric strain of the solid, from its nodes
            volumes = np.array([np.mean(element.CalculateOnIntegrationPoints(KM.VOLUMETRIC_STRAIN, model_part.ProcessInfo)) for _, element in process._pairs]) if process else None
            history.append((time, sum(node.GetSolutionStepValue(KM.REACTION_Y) for node in bottom), volumes, tangents))
        return history, centers, process

    @KratosUnittest.skipIfApplicationsNotAvailable("ConstitutiveLawsApplication")
    def test_biaxial_compression(self):
        """The load after the peak does not depend on the mesh, and it does without the regularisation"""
        loads = {}
        for coefficient in (None, 20.0):
            for divisions in (6, 12):
                history, _, _ = self._compress(divisions, coefficient, 20, 0.012)
                loads[coefficient, divisions] = np.interp([0.004, 0.006, 0.008, 0.01, 0.012], [row[0] for row in history], [row[1] for row in history])
        self.assertLess(np.abs(loads[20.0, 12] / loads[20.0, 6] - 1.0).max(), 0.01)
        self.assertGreater(np.abs(loads[None, 12] / loads[None, 6] - 1.0).max(), 0.1)
        self.assertLess(loads[20.0, 12][-1], 0.95 * 2.0 * 50.0 * math.sqrt(3.0)) # It softens

    @KratosUnittest.skipIfApplicationsNotAvailable("ConstitutiveLawsApplication")
    def test_band_width(self):
        """The wave length of the tangent of the material in the center of the band is the width of the band of the increment of strain"""
        n, coefficient = 16, 5.0
        history, centers, process = self._compress(n, coefficient, 20, 0.0095)
        increment = history[-1][2] - history[-2][2]
        # Row of elements at half height of a band of the lower half
        row = np.abs(centers[:, 1] - (0.5 + 0.5 / n)) < 1.0e-9
        order = np.argsort(centers[row, 0])
        values, x = increment[row][order], centers[row, 0][order]
        peak = np.argmax(values)
        tangents = history[-1][3][np.flatnonzero(row)[order][peak]]
        modulus, angle, is_shear = micro_dilation.CalculateBandModulus(tangents)
        predicted = micro_dilation.CalculateBandWidth(tangents[modulus.argmax()], coefficient)
        values = values - values.min()
        fine = np.linspace(x[0], x[-1], 2001)
        above = np.interp(fine, x, values) > 0.5 * values.max()
        # The increment is 1 + cos(2 pi s / L), so L is twice the width at half height. The horizontal line is not normal to the band
        measured = 2.0 * above.mean() * (x[-1] - x[0]) * abs(math.cos(angle[modulus.argmax()]))
        self.assertFalse(above[0] or above[-1])
        self.assertLess(max(measured / predicted, predicted / measured), 1.5)
        # The process gives the narrowest band of all the points, at the start of the softening
        self.assertLess(process.band_widths[-1][1], predicted)
        self.assertEqual(process.band_widths[0][1], np.inf)
        self.assertFalse(is_shear.any())

    @KratosUnittest.skipIfApplicationsNotAvailable("ConstitutiveLawsApplication")
    def test_without_dilatancy(self):
        """The shear strain localises without change of volume, and the process says that the method does not act"""
        _, _, process = self._compress(4, 20.0, 10, 0.0045, 0.0)
        self.assertIn("shear", process._warnings)

    def test_coefficient(self):
        """Inverse functions, and elastic materials do not have bands"""
        elastic = np.array([[4.0, 1.0, 0.0], [1.0, 4.0, 0.0], [0.0, 0.0, 1.5]])
        self.assertEqual(micro_dilation.CalculateGradientCoefficient(elastic, 1.0), 0.0)
        self.assertEqual(micro_dilation.CalculateBandWidth(elastic, 1.0), np.inf)
        flow, gradient = np.array([1.0, -0.4, 0.3]), np.array([0.9, -0.1, 0.35])
        softening = elastic - 1.3 * np.outer(elastic @ flow, gradient @ elastic) / (gradient @ elastic @ flow)
        coefficient = micro_dilation.CalculateGradientCoefficient(softening, 0.3)
        self.assertGreater(coefficient, 0.0)
        self.assertAlmostEqual(micro_dilation.CalculateBandWidth(softening, coefficient), 0.3, 12)


if __name__ == "__main__":
    KratosUnittest.main()
