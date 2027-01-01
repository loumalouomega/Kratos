import json
import math
import os

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as kratos_utilities
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication import phase_field_fracture_solver
from KratosMultiphysics.StructuralMechanicsApplication.phase_field_fracture_analysis import PhaseFieldFractureAnalysis
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

from test_fatigue_crack_growth import _insert, _project_parameters, _read, _write_mesh

has_laws = kratos_utilities.CheckIfApplicationsAvailable("ConstitutiveLawsApplication")
if has_laws: import KratosMultiphysics.ConstitutiveLawsApplication


def _grid(xs, ys, notch=None):
    """Quadrilaterals. The notch is horizontal, in the line of nodes at y, until x"""
    number = len(xs)
    points = [(x, y) for y in ys for x in xs]
    cells = [[j * number + i, j * number + i + 1, (j + 1) * number + i + 1, (j + 1) * number + i] for j in range(len(ys) - 1) for i in range(number - 1)]
    if notch is not None:
        row = int(np.argmin(np.abs(np.array(ys) - notch[1])))
        copies = {}
        for i, x in enumerate(xs):
            if x < notch[0] - 1.0e-9:
                copies[row * number + i] = len(points)
                points.append((x, ys[row]))
        cells = [[copies.get(i, i) for i in cell] if min(cell) >= row * number else cell for cell in cells]
    return points, cells


def _create_solver(points, cells, material, phase_field_settings, **solver_settings):
    settings = {"solver_type" : "phase_field_fracture", "model_part_name" : "Structure", "domain_size" : 2, "echo_level" : 0, "model_import_settings" : {"input_type" : "use_input_model_part"},
        "material_import_settings" : {"materials_filename" : ""}, "time_stepping" : {"time_step" : 1.0}, "analysis_type" : "non_linear", "convergence_criterion" : "residual_criterion",
        "residual_relative_tolerance" : 1.0e-8, "residual_absolute_tolerance" : 1.0e-9, "phase_field_settings" : phase_field_settings}
    settings.update(solver_settings)
    solver = phase_field_fracture_solver.CreateSolver(KM.Model(), KM.Parameters(json.dumps(settings)))
    solver.AddVariables()
    model_part = solver.main_model_part
    for i, point in enumerate(points): model_part.CreateNewNode(i + 1, float(point[0]), float(point[1]), 0.0)
    properties = model_part.CreateNewProperties(1)
    for name, value in material.items(): properties[KM.KratosGlobals.GetVariable(name)] = value
    properties[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw("SmallStrainPhaseFieldPlaneStrain2DLaw").Clone()
    for i, cell in enumerate(cells): model_part.CreateNewElement("SmallDisplacementElement2D4N", i + 1, [j + 1 for j in cell], properties)
    solver.ImportModelPart()
    solver.PrepareModelPart()
    solver.AddDofs()
    for node in model_part.Nodes: node.Fix(KM.DISPLACEMENT_Z)
    return solver


def _solve_step(solver, time, apply_conditions=lambda time: None):
    solver.AdvanceInTime(time - 1.0)
    apply_conditions(time)
    solver.InitializeSolutionStep()
    solver.Predict()
    is_converged = solver.SolveSolutionStep()
    solver.FinalizeSolutionStep()
    return is_converged


def _phase_field(model_part):
    return np.array([node.GetSolutionStepValue(SMA.CRACK_PHASE_FIELD) for node in model_part.Nodes])


def _run_notched_plate(points, cells, material, settings, displacements, component=KM.DISPLACEMENT_Y):
    """Square of side 1. Returns for each step: displacement, reaction, strain energy and energy of the cracks, and the energies of the passes"""
    solver = _create_solver(points, cells, material, dict(settings, calculate_energies=True))
    nodes = list(solver.main_model_part.Nodes)
    bottom, top = [node for node in nodes if node.Y0 < 1.0e-9], [node for node in nodes if node.Y0 > 1.0 - 1.0e-9]
    for node in bottom + top:
        node.Fix(KM.DISPLACEMENT_X)
        node.Fix(KM.DISPLACEMENT_Y)

    def apply_conditions(time):
        for node in top: node.SetSolutionStepValue(component, displacements[int(round(time)) - 1])
    solver.Initialize()
    results, passes = [], []
    for step in range(1, len(displacements) + 1):
        _solve_step(solver, float(step), apply_conditions)
        reaction = sum(node.GetSolutionStepValue(KM.REACTION_Y if component == KM.DISPLACEMENT_Y else KM.REACTION_X) for node in top)
        passes.append(np.array(solver.GetEnergies()))
        results.append([displacements[step - 1], reaction, *passes[-1][-1]])
    return solver, np.array(results), passes


# kN, mm
STEEL = {"YOUNG_MODULUS" : 210.0, "POISSON_RATIO" : 0.3, "FRACTURE_ENERGY" : 2.7e-3, "PHASE_FIELD_TENSILE_STRENGTH" : 2.5}


class _ResultsMixin:
    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        model_part = self._GetSolver().main_model_part
        nodes = model_part.GetSubModelPart("Y1").Nodes
        self.results = getattr(self, "results", []) + [[next(iter(nodes)).GetSolutionStepValue(KM.DISPLACEMENT_Y), sum(node.GetSolutionStepValue(KM.REACTION_Y) for node in nodes), model_part.NumberOfNodes()]]


class _AdaptiveAnalysis(_ResultsMixin, PhaseFieldFractureAnalysis):
    pass


class _Analysis(_ResultsMixin, StructuralMechanicsAnalysis):
    pass


def _create_project(name, divisions, increment, steps, phase_field_settings):
    """Files of the notched plate, with triangles"""
    _write_mesh(name, [np.linspace(0.0, 1.0, divisions + 1)] * 2)
    model, model_part = _read(name)
    _insert(model_part, {"type" : "polyline", "points" : [[-0.1, 0.5, 0.0], [0.5, 0.5, 0.0]]}, front_size=0.0)
    KM.ModelPartIO(name, KM.IO.WRITE).WriteModelPart(model_part)
    parameters = _project_parameters(name, 2, {})
    with open(name + "_materials.json") as file: materials = json.load(file)
    materials["properties"][0]["Material"]["constitutive_law"]["name"] = "SmallStrainPhaseFieldPlaneStrain2DLaw"
    materials["properties"][0]["Material"]["Variables"] = dict(STEEL, PHASE_FIELD_MODEL="PF_CZM")
    with open(name + "_materials.json", "w") as file: json.dump(materials, file)
    parameters["solver_settings"].update({"solver_type" : "phase_field_fracture", "analysis_type" : "non_linear", "convergence_criterion" : "residual_criterion", "residual_relative_tolerance" : 1.0e-8,
        "residual_absolute_tolerance" : 1.0e-10, "time_stepping" : {"time_step" : 1.0}, "phase_field_settings" : dict({"length_scale" : 0.05, "staggered_tolerance" : 1.0e-3}, **phase_field_settings)})
    parameters["problem_data"]["end_time"] = steps - 0.5
    parameters["processes"] = {"constraints" : [{"python_module" : "assign_vector_variable_process", "kratos_module" : "KratosMultiphysics", "Parameters" : {"model_part_name" : "Structure." + part,
        "variable_name" : "DISPLACEMENT", "constrained" : [True] * 3, "value" : value, "interval" : [0.0, "End"]}} for part, value in (("Y0", [0.0] * 3), ("Y1", [0.0, "{!r}*t".format(increment), 0.0]))]}
    return parameters


@KratosUnittest.skipIfApplicationsNotAvailable("ConstitutiveLawsApplication")
class TestPhaseFieldFracture(KratosUnittest.TestCase):

    def _check_profile(self, model, size, tolerance):
        """A crack in the middle of a bar, without strains"""
        length = 1.0
        xs = np.linspace(-10.0, 10.0, int(round(20.0 / size)) + 1)
        solver = _create_solver(*_grid(xs, [0.0, size]), {"YOUNG_MODULUS" : 1000.0, "POISSON_RATIO" : 0.0, "FRACTURE_ENERGY" : 1.0, "PHASE_FIELD_TENSILE_STRENGTH" : 1.0, "THICKNESS" : 1.0 / size},
            {"model" : model, "length_scale" : length, "irreversibility" : "bound", "calculate_energies" : True}, convergence_criterion="displacement_criterion")
        model_part = solver.main_model_part
        for node in model_part.Nodes:
            node.Fix(KM.DISPLACEMENT_Y)
            if node.Y < 1.0e-9 and abs(node.X) > 9.99 : node.Fix(KM.DISPLACEMENT_X)
            if abs(node.X) < 1.0e-9:
                node.SetSolutionStepValue(SMA.CRACK_PHASE_FIELD, 0, 1.0)
                node.Fix(SMA.CRACK_PHASE_FIELD)
        solver.Check()
        solver.Initialize()
        self.assertTrue(_solve_step(solver, 1.0))
        x = np.abs([node.X for node in model_part.Nodes]) / length
        exact = {"AT2" : np.exp(-x), "AT1" : np.maximum(1.0 - 0.5 * x, 0.0)**2, "PF_CZM" : np.where(x < 0.5 * math.pi, 1.0 - np.sin(x), 0.0)}[model]
        self.assertLess(np.abs(_phase_field(model_part) - exact).max(), tolerance)
        self.assertAlmostEqual(solver.GetEnergies()[-1][1], 1.0, delta=0.006)

    def test_profile(self):
        """The profile of a crack, and its energy, which is the one of the material"""
        for model, tolerances in (("AT1", (1.0e-6, 1.0e-6)), ("AT2", (1.5e-3, 4.0e-4)), ("PF_CZM", (4.0e-3, 2.0e-3))):
            for size, tolerance in zip((0.25, 0.125), tolerances):
                with self.subTest(model=model, size=size): self._check_profile(model, size, tolerance)

    def test_homogeneous_strength(self):
        """One element with the same strain in all its points"""
        young, energy, length, strength = 210.0e3, 2.7, 0.015, 2000.0
        for model, step_size, theory in (("AT2", 1.0e-4, 9.0 / 16.0 * math.sqrt(young * energy / (3.0 * length))), ("AT1", 1.0e-4, math.sqrt(3.0 * young * energy / (8.0 * length))), ("PF_CZM", 1.0e-4, strength)):
            for irreversibility in ("history_field", "bound"):
                with self.subTest(model=model, irreversibility=irreversibility):
                    solver = _create_solver(*_grid([0.0, 0.01], [0.0, 0.01]), {"YOUNG_MODULUS" : young, "POISSON_RATIO" : 0.0, "FRACTURE_ENERGY" : energy, "PHASE_FIELD_TENSILE_STRENGTH" : strength},
                        {"model" : model, "length_scale" : length, "irreversibility" : irreversibility, "staggered_tolerance" : 1.0e-6})
                    model_part = solver.main_model_part
                    for node in model_part.Nodes:
                        node.Fix(KM.DISPLACEMENT_X)
                        node.Fix(KM.DISPLACEMENT_Y)
                    solver.Initialize()

                    def apply_conditions(time):
                        for node in model_part.Nodes: node.SetSolutionStepValue(KM.DISPLACEMENT_X, node.X0 * time * step_size)
                    # A little beyond the peak
                    last = {"AT2" : 180, "AT1" : 185, "PF_CZM" : 110}[model]
                    stresses, fields = [], []
                    for step in range(1, last + 1):
                        self.assertTrue(_solve_step(solver, float(step), apply_conditions))
                        stresses.append(model_part.GetElement(1).CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, model_part.ProcessInfo)[0][0])
                        fields.append(_phase_field(model_part).max())
                    self.assertAlmostEqual(max(stresses) / theory, 1.0, delta=0.01)
                    strains = np.arange(1, last + 1) * step_size
                    if model == "AT2":
                        energies = young * strains**2
                        np.testing.assert_allclose(fields, energies / (energies + energy / length), atol=1.0e-6)
                    else:
                        # The elastic stage is exact
                        elastic = young * strains < 0.999 * theory
                        self.assertGreater(np.count_nonzero(elastic), 90)
                        self.assertLess(np.array(fields)[elastic].max(), 1.0e-9)
                        np.testing.assert_allclose(np.array(stresses)[elastic], young * strains[elastic], rtol=1.0e-6)
                        self.assertGreater(fields[-1], 0.01)

    def test_energy_decrease(self):
        """With the bound and a law that derives from an energy, each pass of a step reduces it"""
        points, cells = _grid(np.linspace(0.0, 1.0, 21), np.linspace(0.0, 1.0, 21), (0.5, 0.5))
        for model, split in (("AT1", "volumetric_deviatoric"), ("AT2", "spectral")):
            _, results, passes = _run_notched_plate(points, cells, STEEL, {"model" : model, "length_scale" : 0.1, "energy_split" : split, "irreversibility" : "bound", "acceleration" : "none",
                "max_staggered_iterations" : 40}, [2.5e-3, 3.5e-3, 5.0e-3])
            self.assertGreater(max(len(energies) for energies in passes), 10)
            for energies in passes:
                total = energies.sum(axis=1)
                self.assertLess(np.diff(total).max(), 1.0e-7 * total[0])
            self.assertGreater(results[-1, 3], 0.0)

    def test_acceleration(self):
        """Aitken needs less passes, for the same solution. In the step of the rupture there is not a clear gain"""
        points, cells = _grid(np.linspace(0.0, 1.0, 21), np.linspace(0.0, 1.0, 21), (0.5, 0.5))
        for displacements, ratio in (([4.0e-3, 4.5e-3], 0.6), ([4.5e-3, 6.0e-3], 1.2)):
            curves, numbers = [], []
            for acceleration in ("none", "aitken"):
                solver, results, passes = _run_notched_plate(points, cells, STEEL, {"length_scale" : 0.05, "acceleration" : acceleration, "staggered_tolerance" : 1.0e-6, "max_staggered_iterations" : 2000}, displacements)
                curves.append(results)
                numbers.append(sum(len(energies) for energies in passes))
            for column in (1, 3):
                np.testing.assert_allclose(curves[1][:, column], curves[0][:, column], atol=1.0e-4 * curves[0][:, column].max())
            self.assertLess(numbers[1], ratio * numbers[0])
        self.assertGreater(_phase_field(solver.main_model_part).max(), 0.9)

    def test_adaptive_mesh(self):
        """The curve is the one of the fine mesh, with less nodes. The crack is in all the width"""
        with KratosUnittest.WorkFolderScope(".", __file__):
            name, results = "phase_field_plate", []
            try:
                for divisions, analysis, target in ((40, _Analysis, 0.0), (10, _AdaptiveAnalysis, 0.025)):
                    parameters = _create_project(name, divisions, 4.0e-4, 15, {"max_staggered_iterations" : 400, "mesh_refinement" : {"target_size" : target}})
                    simulation = analysis(KM.Model(), KM.Parameters(json.dumps(parameters)))
                    simulation.Run()
                    results.append(np.array(simulation.results))
                model_part = simulation._GetSolver().main_model_part
            finally:
                for extension in (".mdpa", ".time", "_materials.json"): kratos_utilities.DeleteFileIfExisting(name + extension)
        uniform, adaptive = results
        np.testing.assert_allclose(adaptive[:, 0], uniform[:, 0])
        # There is a rupture, in the same step
        self.assertLess(uniform[-1, 1], 0.1 * uniform[:, 1].max())
        # With the coarse mesh the first steps are stiffer
        np.testing.assert_allclose(adaptive[:, 1], uniform[:, 1], atol=0.045 * uniform[:, 1].max())
        self.assertAlmostEqual(adaptive[:, 1].max() / uniform[:, 1].max(), 1.0, delta=0.015)
        self.assertLess(adaptive[-1, 2], uniform[-1, 2])
        self.assertLess(adaptive[10, 2], 0.5 * uniform[10, 2])
        # The sides have the new nodes and conditions, and the crack
        side = model_part.GetSubModelPart("X1")
        self.assertEqual(side.NumberOfConditions(), side.NumberOfNodes() - 1)
        self.assertGreater(_phase_field(side).max(), 0.9)

    def test_restart(self):
        """The analysis can be stopped and continued"""
        with KratosUnittest.WorkFolderScope(".", __file__):
            name, results = "phase_field_restart", []
            folder = "Structure__restart_files"
            try:
                parameters = _create_project(name, 20, 1.0e-3, 5, {})
                parameters["output_processes"] = {"restart" : [{"python_module" : "save_restart_process", "kratos_module" : "KratosMultiphysics", "Parameters" : {"model_part_name" : "Structure",
                    "restart_save_frequency" : 1.0, "restart_control_type" : "step"}}]}
                simulations = []
                for is_restart in (False, True):
                    if is_restart:
                        parameters["solver_settings"]["model_import_settings"] = {"input_type" : "rest", "input_filename" : "Structure", "restart_load_file_label" : "4", "input_output_path" : folder}
                        parameters["problem_data"]["start_time"] = 3.0
                        parameters["output_processes"] = {}
                    simulations.append(_Analysis(KM.Model(), KM.Parameters(json.dumps(parameters))))
                    simulations[-1].Run()
                fields = [_phase_field(simulation._GetSolver().main_model_part) for simulation in simulations]
            finally:
                for extension in (".mdpa", ".time", "_materials.json"): kratos_utilities.DeleteFileIfExisting(name + extension)
                kratos_utilities.DeleteDirectoryIfExisting(folder)
        self.assertGreater(fields[0].max(), 0.5)
        np.testing.assert_allclose(fields[1], fields[0], atol=1.0e-8)
        self.assertAlmostEqual(simulations[1].results[-1][1] / simulations[0].results[-1][1], 1.0, 7)

    def test_errors(self):
        points, cells = _grid([0.0, 1.0], [0.0, 1.0])
        with self.assertRaisesRegex(Exception, "irreversibility"): _create_solver(points, cells, STEEL, {"length_scale" : 0.05, "irreversibility" : "other"})
        with self.assertRaisesRegex(Exception, "mechanical_solver_type"): _create_solver(points, cells, STEEL, {"length_scale" : 0.05}, mechanical_solver_type="other")
        with self.assertRaisesRegex(Exception, "too large|PHASE_FIELD_LENGTH_SCALE"):
            _create_solver(points, cells, STEEL, {"length_scale" : 0.5}).Check()


@KratosUnittest.skipIfApplicationsNotAvailable("ConstitutiveLawsApplication")
class TestPhaseFieldFractureLong(KratosUnittest.TestCase):

    def test_strength_independent_of_length(self):
        """The maximum load with PF_CZM and a length scale over a factor 4"""
        loads = []
        for length, divisions in ((0.05, 40), (0.025, 80), (0.0125, 160)):
            # Fine only near the crack
            size = 1.0 / divisions
            ys = np.concatenate((np.linspace(0.0, 0.4, 9)[:-1], 0.4 + size * np.arange(int(round(0.2 * divisions)) + 1), np.linspace(0.6, 1.0, 9)[1:]))
            points, cells = _grid(np.linspace(0.0, 1.0, divisions + 1), ys, (0.5, 0.5))
            _, results, _ = _run_notched_plate(points, cells, STEEL, {"length_scale" : length, "staggered_tolerance" : 1.0e-3, "max_staggered_iterations" : 60}, np.arange(3.6e-3, 5.2e-3, 1.0e-4))
            loads.append(results[:, 1].max())
            self.assertLess(results[-1, 1], 0.5 * loads[-1])
        self.assertLess(max(loads) / min(loads), 1.12)

    def test_shear_crack_path(self):
        """Miehe, Hofacker and Welschinger 2010: the crack of the plate in shear goes down, and the one in tension is straight"""
        points, cells = _grid(np.linspace(0.0, 1.0, 51), np.linspace(0.0, 1.0, 51), (0.5, 0.5))
        for component, displacements in ((KM.DISPLACEMENT_X, np.append(np.linspace(6.0e-3, 9.0e-3, 4), np.arange(9.5e-3, 1.5e-2, 5.0e-4))), (KM.DISPLACEMENT_Y, np.arange(4.0e-3, 7.5e-3, 5.0e-4))):
            solver, _, _ = _run_notched_plate(points, cells, STEEL, {"model" : "AT2", "length_scale" : 0.04, "energy_split" : "spectral", "staggered_tolerance" : 1.0e-3, "max_staggered_iterations" : 60},
                displacements, component)
            crack = np.array([[node.X0, node.Y0] for node in solver.main_model_part.Nodes if node.GetSolutionStepValue(SMA.CRACK_PHASE_FIELD) > 0.9 and node.X0 > 0.55])
            if component == KM.DISPLACEMENT_Y:
                self.assertLess(np.abs(crack[:, 1] - 0.5).max(), 0.045)
                self.assertAlmostEqual(crack[:, 0].max(), 1.0)
            else:
                self.assertLess(crack[:, 1].max(), 0.5)
                self.assertLess(crack[:, 1].min(), 0.35)
                self.assertTrue(0.55 < crack[crack[:, 1].argmin(), 0] < 0.85)

    def test_branching(self):
        """Plate with a notch and a sudden traction of 1 MPa (Borden, Verhoosel, Scott, Hughes and Landis 2012). The crack divides in two symmetric branches, with the implicit and the explicit solvers"""
        width, height, size, traction, end = 100.0, 40.0, 1.0, 1.0, 6.5e-5
        points, cells = _grid(np.linspace(0.0, width, int(width / size) + 1), np.linspace(0.0, height, int(height / size) + 1), (50.0, 0.5 * height))
        for solver_type, settings, time_step in (("implicit_dynamic", {"scheme_type" : "bossak"}, 5.0e-7), ("explicit_dynamic", {"scheme_type" : "central_differences", "time_step_prediction_level" : 0}, 1.0e-7)):
            solver = _create_solver(points, cells, {"YOUNG_MODULUS" : 32.0e3, "POISSON_RATIO" : 0.2, "DENSITY" : 2.45e-9, "FRACTURE_ENERGY" : 3.0e-3}, {"model" : "AT2", "length_scale" : 2.0, "energy_split" : "spectral",
                "hybrid_formulation" : True, "staggered_tolerance" : 5.0e-3, "max_staggered_iterations" : 20}, mechanical_solver_type=solver_type, time_stepping={"time_step" : time_step}, **settings)
            model_part = solver.main_model_part
            number = int(width / size) + 1
            last = (int(height / size)) * number
            for i in range(1, number):
                for ids, sign in (([i, i + 1], -1.0), ([last + i + 1, last + i], 1.0)):
                    model_part.CreateNewCondition("LineLoadCondition2D2N", model_part.NumberOfConditions() + 1, ids, model_part.Properties[1]).SetValue(SMA.LINE_LOAD, KM.Array3([0.0, sign * traction, 0.0]))
            model_part.ProcessInfo[KM.DELTA_TIME] = time_step
            solver.Initialize()
            time, tips = 0.0, {}
            while time < end:
                time = solver.AdvanceInTime(time)
                solver.InitializeSolutionStep()
                solver.Predict()
                self.assertTrue(solver.SolveSolutionStep())
                solver.FinalizeSolutionStep()
                if abs(time - 5.0e-5) < 0.5 * time_step or time >= end:
                    crack = np.array([[node.X0, node.Y0] for node in model_part.Nodes if node.GetSolutionStepValue(SMA.CRACK_PHASE_FIELD) > 0.95 and node.X0 > 50.0])
                    tips[time] = crack[:, 0].max()
            with self.subTest(solver_type=solver_type):
                ends = crack[crack[:, 0] > crack[:, 0].max() - 1.0e-6][:, 1] - 0.5 * height
                self.assertAlmostEqual(ends.max(), -ends.min())
                self.assertGreater(ends.max(), 3.0)
                # Nothing between the branches
                self.assertGreater(np.abs(ends).min(), 2.0)
                # The velocity is less than 0.6 of the one of the Rayleigh waves, 2.1e6 mm/s
                (first_time, first), (last_time, last_tip) = tips.items()
                velocity = (last_tip - first) / (last_time - first_time)
                self.assertTrue(3.0e5 < velocity < 0.6 * 2.1e6, msg=str(velocity))


if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
