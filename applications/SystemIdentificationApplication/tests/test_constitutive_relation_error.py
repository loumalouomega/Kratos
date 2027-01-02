import json
import os
import tempfile

import numpy

import KratosMultiphysics as Kratos
import KratosMultiphysics.KratosUnittest as UnitTest
from KratosMultiphysics.OptimizationApplication.optimization_analysis import OptimizationAnalysis
from KratosMultiphysics.SystemIdentificationApplication.utilities.constitutive_relation_error import CalculateObservationMatrix, ConstitutiveRelationError, ConstitutiveRelationErrorUpdating, ModalConstitutiveRelationError
from KratosMultiphysics.SystemIdentificationApplication.utilities.measured_modes import MeasuredModes
from KratosMultiphysics.SystemIdentificationApplication.utilities.modal_updating import PropertyFactors
from KratosMultiphysics.SystemIdentificationApplication.utilities.modal_utils import CalculateSensorModes

from test_modal_identification import POINTS, TestModalIdentification, _CreateModel, _CreateSensors, length

number_of_strips = 8


def _CreateStrips(model_part):
    strips = []
    for i in range(number_of_strips):
        strip = model_part.CreateSubModelPart(f"Strip{i}")
        strip.AddElements([element.Id for element in model_part.Elements if i <= element.GetGeometry().Center().X * number_of_strips / length < i + 1])
        strips.append((strip, Kratos.YOUNG_MODULUS))
    return strips

def _CreateMeasurement(factors, noise=0.0, generator=None, number_of_modes=3):
    """Frequencies and values of the sensors of a plate with a factor of the stiffness in each strip"""
    model, model_part, solve = _CreateModel()
    PropertyFactors(_CreateStrips(model_part)).Apply(factors)
    basis = solve()
    shapes = CalculateSensorModes(_CreateSensors(model, POINTS), basis)[:number_of_modes]
    frequencies = basis.frequencies[:number_of_modes]
    if generator is not None:
        shapes = shapes + noise * numpy.abs(shapes).max(axis=1)[:, None] * generator.standard_normal(shapes.shape)
        frequencies = frequencies * (1.0 + 0.1 * noise * generator.standard_normal(number_of_modes))
    return frequencies, shapes


class TestConstitutiveRelationError(UnitTest.TestCase):

    def test_ThreeMasses(self):
        """Three unit masses between four unit springs, with sensors in two of them"""
        stiffness, mass = numpy.array([[2.0, -1.0, 0.0], [-1.0, 2.0, -1.0], [0.0, -1.0, 2.0]]), numpy.eye(3)
        metric = numpy.array([[3.0, -1.0], [-1.0, 2.75]])
        problem = ConstitutiveRelationError(stiffness, mass, numpy.eye(2, 3))
        frequencies = numpy.sqrt(2.0 + numpy.array([-1.0, 0.0, 1.0]) * numpy.sqrt(2.0))

        exact = problem.Solve(frequencies[0], [1.0, numpy.sqrt(2.0)], metric)
        self.assertAlmostEqual(exact["total"], 0.0)
        numpy.testing.assert_allclose(exact["displacement"], [1.0, numpy.sqrt(2.0), 1.0])

        wrong = problem.Solve(1.25 * frequencies[1], [-1.0, 0.0], metric)
        self.assertAlmostEqual(wrong["total"], 0.0896433, 6)
        self.assertAlmostEqual(wrong["stiffness_error"] + wrong["mass_error"], 0.0834547, 6)
        numpy.testing.assert_allclose(wrong["displacement"], [-0.95742, 0.03811, 0.49458], atol=1e-5)

        # It is a minimum with K v = w^2 M z
        w2 = (1.25 * frequencies[1])**2
        numpy.testing.assert_allclose(stiffness @ wrong["stress_displacement"], w2 * wrong["inertia_displacement"])
        generator = numpy.random.default_rng(1)
        for _ in range(10):
            u, z = (wrong[name] + 1e-2 * generator.standard_normal(3) for name in ("displacement", "inertia_displacement"))
            v = numpy.linalg.solve(stiffness, w2 * z)
            residual = u[:2] - [-1.0, 0.0]
            self.assertGreater(0.25 * (u - v) @ stiffness @ (u - v) + 0.25 * w2 * (u - z) @ (u - z) + residual @ metric @ residual, wrong["total"])

        # Without G: the matrix K + w^2 M condensed
        complete = stiffness + 4.0 * mass
        numpy.testing.assert_allclose(problem.CalculateMetric(2.0), complete[:2, :2] - numpy.outer(complete[:2, 2], complete[2, :2]) / complete[2, 2])
        self.assertRaisesRegex(RuntimeError, "between 0 and 1", ConstitutiveRelationError, stiffness, mass, numpy.eye(3), 1.0)
        self.assertRaisesRegex(RuntimeError, "repeated", ConstitutiveRelationError(stiffness, mass, numpy.eye(3)[[0, 0]]).CalculateMetric, 1.0)

    def test_SpringsMap(self):
        """Ten springs, one of them 20 % softer in the structure. With sensors in all the masses its error is the largest one"""
        def Matrix(springs): return numpy.diag(springs + numpy.append(springs[1:], 0.0)) - numpy.diag(springs[1:], 1) - numpy.diag(springs[1:], -1)
        observation = numpy.eye(10)
        for damaged in range(10):
            springs = numpy.ones(10)
            springs[damaged] = 0.8
            eigenvalues, modes = numpy.linalg.eigh(Matrix(springs))
            errors = numpy.zeros(10)
            for i in range(3):
                solution = ConstitutiveRelationError(Matrix(numpy.ones(10)), numpy.eye(10), observation).Solve(numpy.sqrt(eigenvalues[i]), observation @ modes[:, i])
                errors += numpy.diff(solution["displacement"] - solution["stress_displacement"], prepend=0.0)**2
            self.assertEqual(numpy.argmax(errors), damaged)
            self.assertLess(numpy.sort(errors)[-2], 0.2 * errors.max())

    def test_Plate(self):
        """Sparse matrices against dense ones, the map of errors, and the gradient against differences"""
        factors = numpy.ones(number_of_strips)
        factors[5] = 0.8
        frequencies, shapes = _CreateMeasurement(factors)
        model, model_part, solve = _CreateModel()
        strips = _CreateStrips(model_part)
        solve()
        sensors = _CreateSensors(model, POINTS)
        for node in model_part.Nodes: node.SetSolutionStepValue(Kratos.DISPLACEMENT_X, 0.1 * node.Id)
        error = ModalConstitutiveRelationError(model_part, sensors, frequencies, shapes, model_factor=0.4, measurement_factor=0.6)
        value = error.CalculateValue()
        self.assertAlmostEqual(model_part.GetNode(7).GetSolutionStepValue(Kratos.DISPLACEMENT_X), 0.7)

        utility = error.utility
        free = numpy.nonzero(~numpy.array(utility.GetFixedDofs(), dtype=bool))[0]
        matrices = []
        for name in ("stiffness", "mass"):
            sparse = utility.Condense(utility.AssembleMatrix(model_part, name))
            matrices.append(numpy.array([[sparse[i, j] for j in range(sparse.Size2())] for i in range(sparse.Size1())]))
        observation = CalculateObservationMatrix(sensors, model_part, utility)[:, free]
        k, m = matrices
        g, r, w2 = 0.4, 0.4 / 0.6, (2.0 * numpy.pi * frequencies[1])**2
        metric = numpy.linalg.inv(observation @ numpy.linalg.solve(k + w2 * m, observation.T))
        system = numpy.block([[-g * (k + g / (1.0 - g) * w2 * m), g * (k - w2 * m)], [g * (k - w2 * m), 2.0 * r * observation.T @ metric @ observation]])
        solution = numpy.linalg.solve(system, numpy.concatenate([numpy.zeros(len(k)), 2.0 * r * observation.T @ metric @ shapes[1]]))
        u = solution[len(k):]
        numpy.testing.assert_allclose(error.solutions[1]["displacement"], u, atol=1e-7 * numpy.abs(u).max())

        # The sum of the elements is the one of the model
        stiffness_errors, mass_errors = error.CalculateElementErrors()
        self.assertAlmostEqual(numpy.sum(stiffness_errors) / sum(w * s["stiffness_error"] / e for w, s, e in zip(error.weights, error.solutions, error.references)), 1.0, 8)
        self.assertAlmostEqual(numpy.sum(mass_errors) / sum(w * s["mass_error"] / e for w, s, e in zip(error.weights, error.solutions, error.references)), 1.0, 8)
        totals = [sum(numpy.sum(values) for values in error.CalculateElementErrors(strip.Elements)) for strip, _ in strips]
        self.assertEqual(numpy.argmax(totals), 5)

        part = model_part.GetSubModelPart("Damaged")
        for variable in (Kratos.YOUNG_MODULUS, Kratos.DENSITY, Kratos.THICKNESS):
            original = part.GetElement(next(iter(part.Elements)).Id).Properties[variable]
            gradient = numpy.sum(error.CalculateGradient(part.Elements, variable)) * original
            factor, values = PropertyFactors([(part, variable)]), []
            for sign in (-1.0, 1.0):
                factor.Apply([1.0 + 1e-3 * sign])
                values.append(error.CalculateValue())
            factor.Apply([1.0])
            self.assertAlmostEqual(error.CalculateValue() / value, 1.0, 6)
            self.assertAlmostEqual(gradient / ((values[1] - values[0]) / 2e-3), 1.0, 3)

    def test_Updating(self):
        """A strip 20 % softer, without noise and with a noise of 2 % in the sensors and 0.2 % in the frequencies. The error finds the strip and corrects only it. The least squares with the same data change all of them"""
        exact = numpy.ones(number_of_strips)
        exact[5] = 0.8

        def Update(frequencies, shapes, **settings):
            model, model_part, solve = _CreateModel()
            strips = _CreateStrips(model_part)
            solve()
            updating = ConstitutiveRelationErrorUpdating(ModalConstitutiveRelationError(model_part, _CreateSensors(model, POINTS), frequencies, shapes, **settings), strips, selection_factor=1.0)
            return updating, updating.Run()

        updating, factors = Update(*_CreateMeasurement(exact))
        self.assertEqual(updating.selected, [5])
        numpy.testing.assert_allclose(factors, exact, atol=1e-3)

        def LeastSquares(frequencies, shapes):
            model, model_part, solve = _CreateModel()
            property_factors, factors = PropertyFactors(_CreateStrips(model_part)), numpy.ones(number_of_strips)
            sensors = _CreateSensors(model, POINTS)
            def Residual(factors):
                property_factors.Apply(factors)
                basis = solve()
                computed = CalculateSensorModes(sensors, basis)[:len(frequencies)]
                computed *= (numpy.einsum("ij,ij->i", computed, shapes) / numpy.einsum("ij,ij->i", computed, computed))[:, None]
                return numpy.concatenate([(basis.frequencies[:len(frequencies)] / frequencies - 1.0) / 2e-3, ((computed - shapes) / (0.02 * numpy.abs(shapes).max(axis=1)[:, None])).flatten()])
            for _ in range(6):
                residual = Residual(factors)
                jacobian = numpy.array([(Residual(factors + 1e-3 * row) - residual) / 1e-3 for row in numpy.eye(number_of_strips)]).T
                factors = numpy.clip(factors - numpy.linalg.lstsq(jacobian, residual, rcond=None)[0], 0.3, 3.0)
            return factors

        generator = numpy.random.default_rng(3)
        for _ in range(5):
            frequencies, shapes = _CreateMeasurement(exact, 0.02, generator)
            updating, factors = Update(frequencies, shapes, measurement_factor=0.999)
            self.assertEqual(updating.selected, [5])
            self.assertLess(numpy.abs(factors - exact).max(), 0.02)
            self.assertGreater(numpy.abs(LeastSquares(frequencies, shapes) - exact).max(), 0.1)

    def test_Response(self):
        """In the optimization process"""
        model, _, solve = _CreateModel(0.6)
        basis = solve()
        names = ["s_{}".format(i + 1) for i in range(len(POINTS))]
        measured = MeasuredModes(basis.frequencies[:3], CalculateSensorModes(_CreateSensors(model, POINTS), basis)[:3], names)
        with tempfile.TemporaryDirectory() as folder:
            project = TestModalIdentification._WriteProject(self, folder, measured)
            project["responses"][0] = {"name" : "error", "type" : "constitutive_relation_error_response", "module" : "KratosMultiphysics.SystemIdentificationApplication.responses",
                "settings" : {"primal_analysis_name" : "modes", "evaluated_model_part_names" : ["Structure"], "measured_modes_file_name" : os.path.join(folder, "measured.csv"), "sensor_group_name" : "sensors", "element_error_variable_name" : "TEMPERATURE"}}
            project["algorithm_settings"]["objective"]["response_name"] = "error"
            model = Kratos.Model()
            analysis = OptimizationAnalysis(model, Kratos.Parameters(json.dumps(project)))
            analysis.Run()
            response = analysis.optimization_problem.GetResponse("error")
            elements = model["Structure.Damaged"].Elements
            self.assertAlmostEqual(numpy.mean([element.Properties[Kratos.YOUNG_MODULUS] for element in elements]) / 210.0e9, 0.6, delta=0.05)
            value = response.CalculateValue()
            self.assertGreater(sum(element.GetValue(Kratos.TEMPERATURE) for element in model["Structure"].Elements), 0.0)
            gradient = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor([Kratos.TensorAdaptors.VariableTensorAdaptor(elements, Kratos.YOUNG_MODULUS)])
            response.CalculateGradient({Kratos.YOUNG_MODULUS : gradient})
            element = next(iter(elements))
            original, results = element.Properties[Kratos.YOUNG_MODULUS], []
            for sign in (-1.0, 1.0):
                element.Properties[Kratos.YOUNG_MODULUS] = original * (1.0 + 1e-2 * sign)
                results.append(response.CalculateValue())
            self.assertAlmostEqual(gradient.data[0] * original / value, (results[1] - results[0]) / (2e-2 * value), delta=5e-3 * abs(gradient.data[0] * original / value))


if __name__ == '__main__':
    Kratos.Logger.GetDefaultOutput().SetSeverity(Kratos.Logger.Severity.WARNING)
    UnitTest.main()
