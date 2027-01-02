import json
import math
import os
import tempfile

import numpy

import KratosMultiphysics as Kratos
import KratosMultiphysics.KratosUnittest as UnitTest
import KratosMultiphysics.LinearSolversApplication as KratosLS
import KratosMultiphysics.StructuralMechanicsApplication as KratosSM
from KratosMultiphysics import eigen_solver_factory
from KratosMultiphysics.OptimizationApplication.optimization_analysis import OptimizationAnalysis
from KratosMultiphysics.StructuralMechanicsApplication.modal_basis import ModalBasis
from KratosMultiphysics.StructuralMechanicsApplication.modal_correlation import CalculateMAC, ModalExpansion
from KratosMultiphysics.SystemIdentificationApplication.utilities.measured_modes import MeasuredModes
from KratosMultiphysics.SystemIdentificationApplication.utilities.modal_updating import FrequencyUpdating
from KratosMultiphysics.SystemIdentificationApplication.utilities.modal_utils import CalculateFrequencySensitivities, CalculateSensorModes, CheckEigenvalueGaps, FindModes
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import CreateSensors

length, width, number_x, number_y = 2.0, 0.2, 16, 2
properties = {"DENSITY" : 7850.0, "YOUNG_MODULUS" : 210.0e9, "POISSON_RATIO" : 0.3, "THICKNESS" : 0.01}

def _Mesh():
    nodes = {1 + i + (number_x + 1) * j : (length * i / number_x, width * j / number_y, 0.0) for j in range(number_y + 1) for i in range(number_x + 1)}
    elements = []
    for j in range(number_y):
        for i in range(number_x):
            a = 1 + i + (number_x + 1) * j
            elements += [(a, a + 1, a + number_x + 2), (a, a + number_x + 2, a + number_x + 1)]
    # The damaged part is the third quarter
    is_damaged = [0.5 * length < sum(nodes[n][0] for n in ids) / 3.0 < 0.75 * length for ids in elements]
    return nodes, elements, is_damaged

def _CreateModel(factor=1.0):
    """Cantilever plate of triangles, and the function that solves the eigenvalue problem"""
    model = Kratos.Model()
    model_part = model.CreateModelPart("Structure")
    for variable in (Kratos.DISPLACEMENT, Kratos.REACTION, Kratos.ROTATION, Kratos.REACTION_MOMENT, Kratos.VOLUME_ACCELERATION):
        model_part.AddNodalSolutionStepVariable(variable)
    model_part.ProcessInfo[Kratos.DOMAIN_SIZE] = 3
    nodes, elements, is_damaged = _Mesh()
    for node_id, point in nodes.items(): model_part.CreateNewNode(node_id, *point)
    for axis in "XYZ":
        for variable, reaction in (("DISPLACEMENT_", "REACTION_"), ("ROTATION_", "REACTION_MOMENT_")):
            Kratos.VariableUtils().AddDof(Kratos.KratosGlobals.GetVariable(variable + axis), Kratos.KratosGlobals.GetVariable(reaction + axis), model_part)
    for i, value in ((1, 1.0), (2, factor)):
        item = model_part.CreateNewProperties(i)
        for name, number in properties.items(): item[Kratos.KratosGlobals.GetVariable(name)] = number
        item[Kratos.YOUNG_MODULUS] *= value
        item[Kratos.CONSTITUTIVE_LAW] = KratosSM.LinearElasticPlaneStress2DLaw()
    damaged, sound = model_part.CreateSubModelPart("Damaged"), model_part.CreateSubModelPart("Sound")
    for part in (damaged, sound): part.AddNodes(list(nodes))
    for i, (ids, value) in enumerate(zip(elements, is_damaged)):
        (damaged if value else sound).CreateNewElement("ShellThinElement3D3N", i + 1, list(ids), model_part.GetProperties(2 if value else 1))
    for node in model_part.Nodes:
        if node.X == 0.0:
            for name in ("DISPLACEMENT_", "ROTATION_"):
                for axis in "XYZ": node.Fix(Kratos.KratosGlobals.GetVariable(name + axis))
    solver = eigen_solver_factory.ConstructSolver(Kratos.Parameters("""{"solver_type" : "spectra_sym_g_eigs_shift", "number_of_eigenvalues" : 7, "normalize_eigenvectors" : true, "max_iteration" : 2000, "echo_level" : 0}"""))
    strategy = KratosSM.EigensolverStrategy(model_part, KratosSM.EigensolverDynamicScheme(), Kratos.ResidualBasedEliminationBuilderAndSolver(solver), 0.0, 1.0, False, False)
    strategy.Initialize()

    def Solve():
        strategy.Solve()
        return ModalBasis(model_part)
    return model, model_part, Solve

def _CreateSensors(model, points, kind="displacement_sensor", domain="Structure"):
    parameters = []
    for i, point in enumerate(points):
        settings = {"type" : kind, "name" : "s_{}".format(i + 1), "location" : list(point), "direction" : [0.0, 0.0, 1.0], "weight" : 1.0, "variable_data" : {}}
        parameters.append(Kratos.Parameters(json.dumps(settings)))
    name = "Sensors_{}".format(len(list(model.GetModelPartNames())))
    return CreateSensors(model.CreateModelPart(name), model[domain], parameters)

POINTS = [(0.4, 0.03, 0.0), (0.83, 0.17, 0.0), (1.21, 0.05, 0.0), (1.62, 0.11, 0.0), (1.97, 0.02, 0.0), (1.9, 0.19, 0.0)]


class TestModalIdentification(UnitTest.TestCase):

    def test_SensorModes(self):
        """The value of a sensor is the interpolation of the mode, and the displacements do not change"""
        model, model_part, solve = _CreateModel()
        basis = solve()
        for node in model_part.Nodes: node.SetSolutionStepValue(Kratos.DISPLACEMENT_X, 0.1 * node.Id)
        sensors = _CreateSensors(model, [(length, 0.0, 0.0), (length - 0.5 * length / number_x, 0.0, 0.0)] + POINTS)
        values = CalculateSensorModes(sensors, basis)
        self.assertEqual(values.shape, (7, 8))
        last = basis.modes[:, basis.utility.GetDofIndex(number_x + 1, Kratos.DISPLACEMENT_Z)]
        before = basis.modes[:, basis.utility.GetDofIndex(number_x, Kratos.DISPLACEMENT_Z)]
        numpy.testing.assert_allclose(values[:, 0], last, rtol=1e-9, atol=1e-12)
        numpy.testing.assert_allclose(values[:, 1], 0.5 * (last + before), rtol=1e-9, atol=1e-12)
        self.assertAlmostEqual(model_part.GetNode(7).GetSolutionStepValue(Kratos.DISPLACEMENT_X), 0.7)

        # A complete mode from six sensors
        expansion = ModalExpansion(basis.modes[:4], values[:4, 2:])
        numpy.testing.assert_allclose(expansion.Expand(values[2, 2:]), basis.modes[2], atol=1e-8 * numpy.abs(basis.modes[2]).max())

    def test_MeasuredModes(self):
        """A file written with the library pyuff, and a table"""
        modes = MeasuredModes.ReadUNV("auxiliary_files/modal/modes.unv")
        self.assertEqual(modes.sensor_names, ["node_5_x", "node_5_y", "node_9_x", "node_9_y"])
        eigenvalue = complex(-3.0, 100.0)
        numpy.testing.assert_allclose(modes.frequencies, [12.5, abs(eigenvalue) / (2.0 * math.pi)], rtol=1e-6)
        numpy.testing.assert_allclose(modes.damping_ratios, [0.02, 3.0 / abs(eigenvalue)], rtol=1e-6)
        numpy.testing.assert_allclose(modes.shapes, [[0.5, -0.25, 1.0, -1.0], [0.5j, 1.0 + 1.0j, 1.0j, -1.0 - 2.0j]])
        self.assertVectorAlmostEqual(modes.list_of_sensor_parameters[1]["location"].GetVector(), [1.0, 0.25, 0.0])
        self.assertVectorAlmostEqual(modes.list_of_sensor_parameters[1]["direction"].GetVector(), [0.0, 1.0, 0.0])

        with tempfile.TemporaryDirectory() as folder:
            name = os.path.join(folder, "modes.csv")
            real = modes.GetRealModes()
            real.WriteCSV(name)
            read = MeasuredModes.ReadCSV(name)
            numpy.testing.assert_allclose(read.shapes, real.shapes)
            self.assertEqual(read.sensor_names, real.sensor_names)
            self.assertRaisesRegex(RuntimeError, "Complex modes", modes.WriteCSV, name)
            # Nodes of the dataset 2411, with the exponents of Fortran, and the displacements of a node in a local system
            with open("auxiliary_files/modal/modes.unv") as file: text = file.read().split("    -1\n")
            for system in (0, 3):
                nodes = "".join(f"{i:10d}{0:10d}{system:10d}{1:10d}\n{x:25.16E}{0.5:25.16E}{0.0:25.16E}\n".replace("E", "D") for i, x in ((1, 0.0), (5, 1.0), (9, 2.0)))
                with open(os.path.join(folder, "other.unv"), "w") as file: file.write("    -1\n".join(["", "  2411\n" + nodes] + text[2:]))
                if system == 0:
                    other = MeasuredModes.ReadUNV(os.path.join(folder, "other.unv"))
                    self.assertVectorAlmostEqual(other.list_of_sensor_parameters[3]["location"].GetVector(), [2.0, 0.5, 0.0])
                else:
                    self.assertRaisesRegex(RuntimeError, "local system 3", MeasuredModes.ReadUNV, os.path.join(folder, "other.unv"))

        # The phase of a real mode is removed
        shape = numpy.array([[1.0, -2.0, 0.5]])
        numpy.testing.assert_allclose(numpy.abs(MeasuredModes([1.0], shape * numpy.exp(0.7j), ["a", "b", "c"]).GetRealModes().shapes), numpy.abs(shape))
        self.assertRaisesRegex(RuntimeError, "do not have the sensors", modes.GetShapes, ["other"])

    def test_Sensitivities(self):
        """Against differences of the complete analysis, for a part of the plate"""
        _, model_part, solve = _CreateModel(0.8)
        basis = solve()
        part, modes = model_part.GetSubModelPart("Damaged"), [0, 1, 2, 3]
        for variable in (Kratos.YOUNG_MODULUS, Kratos.DENSITY, Kratos.THICKNESS, Kratos.POISSON_RATIO):
            derivatives = CalculateFrequencySensitivities(basis, modes, part.Elements, variable).sum(axis=1)
            value, results = model_part.GetProperties(2)[variable], []
            for sign in (-1.0, 1.0):
                _, other, solve_other = _CreateModel(0.8)
                other.GetProperties(2)[variable] = value * (1.0 + 1e-3 * sign)
                results.append(solve_other().frequencies[modes])
            expected = (results[1] - results[0]) / (2e-3 * value)
            numpy.testing.assert_allclose(derivatives, expected, atol=1e-4 * numpy.abs(expected).max(), err_msg=variable.Name())
            self.assertGreater(numpy.abs(expected).max() * value / basis.frequencies[3], 1e-3)

    def test_RepeatedEigenvalues(self):
        self.assertRaisesRegex(RuntimeError, "modes 2 and 3 have the same eigenvalue", CheckEigenvalueGaps, numpy.array([1.0, 2.0, 2.0, 3.0]), [0, 2], 1e-6)
        CheckEigenvalueGaps(numpy.array([1.0, 2.0, 2.0, 3.0]), [0, 3], 1e-6)

    def test_FrequencyUpdating(self):
        """The stiffness of a part from three frequencies, and its deviation. And two parameters with the modes in other order"""
        model, _, solve = _CreateModel(0.6)
        measured = solve()
        frequencies = measured.frequencies[:3]

        _, model_part, solve = _CreateModel()
        initial = solve().frequencies[:3]
        self.assertGreater(numpy.abs(initial / frequencies - 1.0).max(), 0.02)
        updating = FrequencyUpdating(solve, [(model_part.GetSubModelPart("Damaged"), Kratos.YOUNG_MODULUS)], frequencies, [0.001] * 3)
        self.assertTrue(updating.Run())
        self.assertAlmostEqual(updating.factors[0], 0.6, 5)
        self.assertLess(len(updating.history), 10)
        elements = model_part.GetSubModelPart("Damaged").Elements
        for element in elements: self.assertAlmostEqual(element.Properties[Kratos.YOUNG_MODULUS] / 210.0e9, 0.6, 5)
        # The linear estimation of the deviation: samples of the measurement
        deviation = math.sqrt(updating.CalculateCovariance()[0, 0])
        generator, samples = numpy.random.default_rng(3), []
        for _ in range(30):
            updating.measured_frequencies = frequencies * (1.0 + 0.001 * generator.standard_normal(3))
            updating.Run(tolerance=1e-4)
            samples.append(updating.logarithms[0])
        self.assertAlmostEqual(numpy.std(samples) / deviation, 1.0, delta=0.35)

        # Two parameters and the modes paired with the shapes in the sensors
        sensors = _CreateSensors(model, POINTS)
        shapes, order = CalculateSensorModes(sensors, measured)[:4], [2, 0, 3, 1]
        other_model, model_part, solve = _CreateModel()
        arguments = {"list_of_sensors" : _CreateSensors(other_model, POINTS), "measured_shapes" : shapes[order], "minimum_mac" : 0.7}
        updating = FrequencyUpdating(solve, [(model_part.GetSubModelPart("Damaged"), Kratos.YOUNG_MODULUS), (model_part, Kratos.DENSITY)], measured.frequencies[order], find_modes_settings=arguments)
        self.assertTrue(updating.Run())
        numpy.testing.assert_allclose(updating.factors, [0.6, 1.0], rtol=1e-4)
        self.assertEqual(updating.mode_indices, order)

        self.assertRaisesRegex(RuntimeError, "Use a prior deviation", FrequencyUpdating, solve, [(model_part, Kratos.DENSITY), (model_part, Kratos.YOUNG_MODULUS)], [1.0])
        self.assertRaisesRegex(RuntimeError, "with the same variable", FrequencyUpdating, solve, [(model_part, Kratos.DENSITY), (model_part, Kratos.DENSITY)], [1.0, 2.0])
        arguments["measured_shapes"] = numpy.array([[1.0, -1.0, 1.0, -1.0, 1.0, -1.0]])
        self.assertRaisesRegex(RuntimeError, "Compute more modes", FindModes, solve(), 1, **arguments)

    def _WriteProject(self, folder, measured):
        nodes, elements, is_damaged = _Mesh()
        with open(os.path.join(folder, "plate.mdpa"), "w") as file:
            file.write("Begin Properties 1\nEnd Properties\nBegin Nodes\n" + "".join("{} {} {} {}\n".format(i, *point) for i, point in nodes.items()) + "End Nodes\n")
            file.write("Begin Elements ShellThinElement3D3N\n" + "".join("{} 1 {} {} {}\n".format(i + 1, *ids) for i, ids in enumerate(elements)) + "End Elements\n")
            for name, node_ids, element_ids in (("Support", [i for i, point in nodes.items() if point[0] == 0.0], []), ("Damaged", sorted({n for ids, value in zip(elements, is_damaged) if value for n in ids}), [i + 1 for i, value in enumerate(is_damaged) if value])):
                file.write("Begin SubModelPart {}\nBegin SubModelPartNodes\n{}\nEnd SubModelPartNodes\nBegin SubModelPartElements\n{}\nEnd SubModelPartElements\nEnd SubModelPart\n".format(name, "\n".join(map(str, node_ids)), "\n".join(map(str, element_ids))))
        materials = {"properties" : [{"model_part_name" : "Structure", "properties_id" : 1, "Material" : {"constitutive_law" : {"name" : "LinearElasticPlaneStress2DLaw"}, "Variables" : properties}}]}
        with open(os.path.join(folder, "materials.json"), "w") as file: json.dump(materials, file)
        fix = lambda variable: {"python_module" : "assign_vector_variable_process", "kratos_module" : "KratosMultiphysics", "Parameters" : {"model_part_name" : "Structure.Support", "variable_name" : variable, "value" : [0.0, 0.0, 0.0]}}
        analysis = {"problem_data" : {"problem_name" : "plate", "parallel_type" : "OpenMP", "start_time" : 0.0, "end_time" : 1.0, "echo_level" : 0},
            "solver_settings" : {"solver_type" : "eigen_value", "model_part_name" : "Structure", "domain_size" : 3, "rotation_dofs" : True, "time_stepping" : {"time_step" : 1.1}, "echo_level" : 0,
                "model_import_settings" : {"input_type" : "use_input_model_part"}, "material_import_settings" : {"materials_filename" : os.path.join(folder, "materials.json")},
                "eigensolver_settings" : {"solver_type" : "spectra_sym_g_eigs_shift", "number_of_eigenvalues" : 6, "max_iteration" : 2000, "echo_level" : 0}},
            "processes" : {"constraints" : [fix("DISPLACEMENT"), fix("ROTATION")]}}
        measured.WriteCSV(os.path.join(folder, "measured.csv"))
        sensors = [{"type" : "displacement_sensor", "name" : "s_{}".format(i + 1), "location" : list(point), "direction" : [0.0, 0.0, 1.0], "weight" : 1.0, "variable_data" : {}} for i, point in enumerate(POINTS)]
        part = {"primal_model_part_name" : "Structure.Damaged", "adjoint_model_part_name" : "Structure.Damaged"}
        return {"problem_data" : {"parallel_type" : "OpenMP", "echo_level" : 0},
            "model_parts" : [{"type" : "mdpa_model_part_controller", "settings" : {"model_part_name" : "Structure", "domain_size" : 3, "input_filename" : os.path.join(folder, "plate")}},
                {"type" : "sensor_model_part_controller", "module" : "KratosMultiphysics.SystemIdentificationApplication.sensor_io", "settings" : {"sensor_group_name" : "sensors", "domain_model_part_name" : "Structure", "list_of_sensors" : sensors}}],
            "analyses" : [{"name" : "modes", "type" : "kratos_analysis_execution_policy", "settings" : {"model_part_names" : ["Structure"], "analysis_module" : "KratosMultiphysics.StructuralMechanicsApplication", "analysis_type" : "StructuralMechanicsAnalysis", "analysis_settings" : analysis}}],
            "responses" : [{"name" : "frequencies", "type" : "eigenfrequency_response", "module" : "KratosMultiphysics.SystemIdentificationApplication.responses",
                "settings" : {"primal_analysis_name" : "modes", "evaluated_model_part_names" : ["Structure"], "measured_modes_file_name" : os.path.join(folder, "measured.csv"), "sensor_group_name" : "sensors"}}],
            "controls" : [{"name" : "stiffness", "type" : "material_properties_control", "module" : "KratosMultiphysics.SystemIdentificationApplication.controls",
                "settings" : {"model_part_names" : [part], "control_variable_name" : "YOUNG_MODULUS", "control_variable_bounds" : [0.0, 300.0e9], "filter_settings" : {"filter_type" : "explicit_filter", "filter_radius_settings" : {"filter_radius" : 5.0, "filter_radius_type" : "constant"}}}}],
            "algorithm_settings" : {"type" : "algorithm_steepest_descent", "settings" : {"echo_level" : 0, "line_search" : {"type" : "const_step", "init_step" : 0.01, "gradient_scaling" : "inf_norm"}, "conv_settings" : {"max_iter" : 25}},
                "controls" : ["stiffness"], "objective" : {"response_name" : "frequencies", "type" : "minimization", "scaling" : 1.0}},
            "processes" : {"kratos_processes" : {}, "optimization_data_processes" : {}}}

    def test_EigenfrequencyResponse(self):
        """In the optimization process. With the steepest descent the error decreases, and the derivatives are the ones of the differences"""
        model, _, solve = _CreateModel(0.6)
        basis = solve()
        shapes = CalculateSensorModes(_CreateSensors(model, POINTS), basis)[:3]
        with tempfile.TemporaryDirectory() as folder:
            project = self._WriteProject(folder, MeasuredModes(basis.frequencies[:3], shapes, ["s_{}".format(i + 1) for i in range(len(POINTS))]))
            model = Kratos.Model()
            analysis = OptimizationAnalysis(model, Kratos.Parameters(json.dumps(project)))
            analysis.Run()
            response = analysis.optimization_problem.GetResponse("frequencies")
            elements = model["Structure.Damaged"].Elements
            values = [element.Properties[Kratos.YOUNG_MODULUS] for element in elements]
            self.assertAlmostEqual(numpy.mean(values) / 210.0e9, 0.6, delta=0.05)

            value = response.CalculateValue()
            gradient = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor([Kratos.TensorAdaptors.VariableTensorAdaptor(elements, Kratos.YOUNG_MODULUS)])
            response.CalculateGradient({Kratos.YOUNG_MODULUS : gradient})
            self.assertEqual(gradient.data.shape, (len(elements),))
            element = next(iter(elements))
            original, results = element.Properties[Kratos.YOUNG_MODULUS], []
            for sign in (-1.0, 1.0):
                element.Properties[Kratos.YOUNG_MODULUS] = original * (1.0 + 1e-2 * sign)
                results.append(response.CalculateValue())
            self.assertAlmostEqual(gradient.data[0] * original / value, (results[1] - results[0]) / (2e-2 * value), delta=1e-3 * abs(gradient.data[0] * original / value))

    def test_ResponseErrors(self):
        from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
        from KratosMultiphysics.SystemIdentificationApplication.responses.eigenfrequency_response import EigenfrequencyResponse

        model = Kratos.Model()
        model.CreateModelPart("Structure")

        class Problem(OptimizationProblem):
            def GetExecutionPolicy(self, _): return None
        for settings, message in ((""" "measured_frequencies" : [] """, "must be positive"), (""" "measured_frequencies" : [1.0, 2.0], "weights" : [1.0] """, "1 weights"),
                                  (""" "measured_modes_file_name" : "auxiliary_files/modal/modes.unv" """, "need the \"sensor_group_name\""), (""" "measured_modes_file_name" : "a.csv", "measured_frequencies" : [1.0] """, "must be empty")):
            self.assertRaisesRegex(RuntimeError, message, EigenfrequencyResponse, "r", model, Kratos.Parameters("{" + settings + ', "evaluated_model_part_names" : ["Structure"]}'), Problem())


if __name__ == '__main__':
    Kratos.Logger.GetDefaultOutput().SetSeverity(Kratos.Logger.Severity.WARNING)
    UnitTest.main()
