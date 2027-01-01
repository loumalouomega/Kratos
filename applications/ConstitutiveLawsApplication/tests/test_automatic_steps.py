import os

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_load_stepping_analysis import StructuralMechanicsLoadSteppingAnalysis


class SteppingAnalysis(StructuralMechanicsLoadSteppingAnalysis):
    """The mesh is built by a function, and another one gives the values of each attempt."""

    def __init__(self, model, settings, build, apply, output=None):
        self.apply, self.output = apply, output
        self.steps, self.iterations, self.events, self.values = [], 0, [], []
        super().__init__(model, settings)
        build(model["Structure"])

    def ApplyBoundaryConditions(self):
        super().ApplyBoundaryConditions()
        self.apply(self.model["Structure"], self.time)

    def _SolveAttempt(self, step_controller, model_part):
        is_converged = super()._SolveAttempt(step_controller, model_part)
        self.iterations += model_part.ProcessInfo[KM.NL_ITERATION_NUMBER]
        if self.uses_events: self.events.append(step_controller.monitor.GetEvent())
        if is_converged:
            self.steps.append(self.time)
            if self.output: self.values.append(self.output(model_part))
        return is_converged


def _settings(number_of_steps=1, end_time=1.0, dimension=2, controller="""{"type" : "event_step_controller"}""", **solver_values):
    settings = KM.Parameters("""{
        "problem_data" : {"problem_name" : "test", "parallel_type" : "OpenMP", "echo_level" : 0, "start_time" : 0.0, "end_time" : 1.0},
        "solver_settings" : {
            "solver_type" : "static", "analysis_type" : "non_linear", "model_part_name" : "Structure", "domain_size" : 2, "echo_level" : 0, "buffer_size" : 2,
            "model_import_settings" : {"input_type" : "use_input_model_part"}, "time_stepping" : {"time_step" : 1.0},
            "residual_relative_tolerance" : 1.0e-6, "residual_absolute_tolerance" : 1.0e-9, "max_iteration" : 20, "move_mesh_flag" : false
        },
        "processes" : {"list" : []}
    }""")
    step = end_time / number_of_steps
    settings["problem_data"]["end_time"].SetDouble(end_time - 0.5 * step)
    solver = settings["solver_settings"]
    solver["time_stepping"]["time_step"].SetDouble(step)
    solver["domain_size"].SetInt(dimension)
    for name, value in solver_values.items():
        solver.RemoveValue(name)
        if isinstance(value, str) and value.startswith("{"):
            solver.AddValue(name, KM.Parameters(value))
        elif isinstance(value, str):
            solver.AddString(name, value)
        elif isinstance(value, int):
            solver.AddInt(name, value)
        else:
            solver.AddDouble(name, value)
    settings.AddValue("step_controller_settings", KM.Parameters(controller))
    return settings


def _properties(model_part, law, parameters, properties_id=1):
    """law: the parameters of "constitutive_law", or a name"""
    properties = model_part.CreateNewProperties(properties_id)
    for name, value in parameters.items():
        properties[KM.KratosGlobals.GetVariable(name)] = value
    settings = KM.Parameters(law if law.startswith("{") else """{"name" : "%s"}""" % law)
    properties[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw(settings["name"].GetString()).Create(settings)
    return properties


def _create_cube(model_part, properties, element="SmallDisplacementElement3D8N"):
    """Uniaxial stress in X with a prescribed displacement in the face x = 1"""
    points = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
    for i, point in enumerate(points):
        node = model_part.CreateNewNode(i + 1, *map(float, point))
        node.Fix(KM.DISPLACEMENT_X)
        if node.Y == 0.0: node.Fix(KM.DISPLACEMENT_Y)
        if node.Z == 0.0: node.Fix(KM.DISPLACEMENT_Z)
    model_part.CreateNewElement(element, 1, list(range(1, 9)), properties)


def _get_force(model_part):
    return sum(node.GetSolutionStepValue(KM.REACTION_X) for node in model_part.Nodes if node.X0 > 0.999)


class TestAutomaticSteps(KratosUnittest.TestCase):
    def test_relaxation(self):
        # sigma^(1 - n) = sigma_0^(1 - n) + (n - 1) E t / K^n. Steps from the ratio of the increment of the creep strain and the elastic one
        stress, young, k, n = 200.0, 150000.0, 500.0, 5.0
        def build(model_part):
            _create_cube(model_part, _properties(model_part, "SmallStrainImplicitLemaitreCreep3DLaw", {"YOUNG_MODULUS" : young, "POISSON_RATIO" : 0.3, "CREEP_K" : k, "CREEP_N" : n}))
        def apply(model_part, time):
            for node in model_part.Nodes:
                if node.X0 > 0.5: node.SetSolutionStepValue(KM.DISPLACEMENT_X, stress / young)
        def solve(target):
            # The ratio uses the deviatoric elastic strain: 2 / 3 (1 + nu) of the uniaxial one
            controller = """{"type" : "event_step_controller", "delta_t_init" : 1.0e-7, "number_of_easy_steps" : 1, "maximum_growth" : 5.0,
                "limits" : [{"variable" : "INELASTIC_STRAIN_RATIO", "location" : "integration_points", "target" : %r, "maximum" : %r}]}""" % (target, 2.0 * target)
            analysis = SteppingAnalysis(KM.Model(), _settings(1, 100.0, 3, controller), build, apply, _get_force)
            analysis.Run()
            exact = (stress**(1.0 - n) + (n - 1.0) * young * np.array(analysis.steps) / k**n)**(1.0 / (1.0 - n))
            return analysis, np.abs(np.array(analysis.values) / exact - 1.0).max()
        analysis, error = solve(0.018)
        self.assertLess(error, 0.01)
        self.assertEqual(analysis.steps[-1], 100.0)
        self.assertLess(abs(analysis.values[-1] / 26.862 - 1.0), 0.01)
        # With steps of the same size, the same accuracy in the first times needs more than a hundred thousand
        self.assertLess(len(analysis.steps), 250)
        self.assertGreater(100.0 / np.diff([0.0] + analysis.steps).min(), 1.0e5)
        # First order
        coarse = solve(0.036)
        self.assertLess(len(coarse[0].steps), 0.65 * len(analysis.steps))
        self.assertLess(abs(coarse[1] / error - 2.0), 0.3)

    def test_local_failure(self):
        # The law of plane stress has no solution with this Poisson ratio, which is used only in the large steps
        def build(model_part):
            law = """{"name" : "PlaneStressReduction2DLaw", "base_law" : "LinearElastic3DLaw"}"""
            properties = _properties(model_part, law, {"YOUNG_MODULUS" : 1000.0, "POISSON_RATIO" : 0.3, "THICKNESS" : 1.0})
            for i, point in enumerate([(0, 0), (1, 0), (1, 1), (0, 1)]):
                node = model_part.CreateNewNode(i + 1, *map(float, point), 0.0)
                node.Fix(KM.DISPLACEMENT_X)
                if node.Y == 0.0: node.Fix(KM.DISPLACEMENT_Y)
            model_part.CreateNewElement("SmallDisplacementElement2D4N", 1, [1, 2, 3, 4], properties)
        def apply(model_part, time):
            model_part.GetProperties(1)[KM.POISSON_RATIO] = 0.5 if model_part.ProcessInfo[KM.DELTA_TIME] > 0.3 else 0.3
            for node in model_part.Nodes:
                if node.X0 > 0.5: node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0.01 * time)
        analysis = SteppingAnalysis(KM.Model(), _settings(), build, apply, _get_force)
        analysis.Run()
        self.assertEqual(analysis.events[:3], ["local_integration", "local_integration", ""])
        self.assertEqual(analysis.steps[0], 0.25)
        self.assertEqual(analysis.steps[-1], 1.0)
        np.testing.assert_allclose(analysis.values, 10.0 * np.array(analysis.steps), rtol=1.0e-8)
        # Without the controller there is an error
        settings = _settings()
        settings.RemoveValue("step_controller_settings")
        with self.assertRaisesRegex(Exception, "zero stress in the other directions"):
            SteppingAnalysis(KM.Model(), settings, build, apply).Run()

    def _solve_softening_bar(self, controller, energy=0.1, storage="memory", strong_stress=300.0, **others):
        """Bar with a weaker element. The damage is in one element"""
        number = 10
        def build(model_part):
            parameters = {"YOUNG_MODULUS" : 30000.0, "POISSON_RATIO" : 0.0, "FRACTURE_ENERGY" : energy, "SOFTENING_TYPE" : 1, "THICKNESS" : 1.0}
            strong = _properties(model_part, "SmallStrainIsotropicDamagePlaneStressVonMises", {**parameters, "YIELD_STRESS" : strong_stress, "FRACTURE_ENERGY" : energy * (strong_stress / 2.7)**2})
            weak = _properties(model_part, "SmallStrainIsotropicDamagePlaneStressVonMises", {**parameters, "YIELD_STRESS" : 2.7}, 2)
            size = 10.0
            for j in range(2):
                for i in range(number + 1):
                    node = model_part.CreateNewNode(j * (number + 1) + i + 1, size * i, size * j, 0.0)
                    if i in (0, number): node.Fix(KM.DISPLACEMENT_X)
                    if j == 0: node.Fix(KM.DISPLACEMENT_Y)
            for i in range(number):
                model_part.CreateNewElement("SmallDisplacementElement2D4N", i + 1, [i + 1, i + 2, i + 13, i + 12], weak if i == 4 else strong)
        def apply(model_part, time):
            for node in model_part.Nodes:
                if node.X0 > 99.0: node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0.05 * time)
        settings = _settings(5, controller=controller, **others)
        settings.AddString("state_storage", storage)
        analysis = SteppingAnalysis(KM.Model(), settings, build, apply, lambda model_part: sum(n.GetSolutionStepValue(KM.REACTION_X) for n in model_part.Nodes if n.X0 > 99.0))
        try:
            analysis.Run()
        finally:
            if os.path.exists("serialization.rest"): os.remove("serialization.rest")
        return analysis

    def test_softening_bar(self):
        # sigma = f exp(A (1 - E eps / f)) in the weak element, and the elongation is the sum of the one of each element
        young, yield_stress, size, length = 30000.0, 2.7, 10.0, 50.0**0.5
        a = 1.0 / (0.1 * young / (length * yield_stress**2) - 0.5)
        def get_error(analysis):
            errors = []
            for time, force in zip(analysis.steps, analysis.values):
                stress = force / size
                strain = (0.05 * time - 9.0 * size * stress / young) / size
                errors.append(abs(stress - (young * strain if young * strain < yield_stress else yield_stress * np.exp(a * (1.0 - young * strain / yield_stress)))))
            return max(errors)
        # The other elements can have damage, so a large step can find another equilibrium
        arguments = {"strong_stress" : 3.0, "max_iteration" : 10}
        rule = """{"type" : "event_step_controller", "minimum_cut" : 0.5, "maximum_cut" : 0.5, "maximum_growth" : 1.5, "number_of_easy_steps" : 1}"""
        geometric = self._solve_softening_bar(rule, iteration_monitor_settings="""{"normal_iterations" : 0}""", **arguments)
        events = self._solve_softening_bar("""{"type" : "event_step_controller"}""", iteration_monitor_settings="""{"normal_iterations" : 5}""", **arguments)
        for analysis in (geometric, events):
            self.assertLess(get_error(analysis), 1.0e-3)
            self.assertEqual(analysis.steps[-1], 1.0)
        self.assertIn("forecast", events.events)
        self.assertNotIn("forecast", geometric.events)
        self.assertLess(events.iterations, 0.6 * geometric.iterations)

    def test_thermal_expansion(self):
        # The accepted error of the stress does not depend on the first residual: large with the temperature, and small with a small increment of the load
        def build(model_part):
            properties = _properties(model_part, "ThermalElasticIsotropic3D", {"YOUNG_MODULUS" : 200000.0, "POISSON_RATIO" : 0.3, "THERMAL_EXPANSION_COEFFICIENT" : 1.0e-5, "REFERENCE_TEMPERATURE" : 0.0})
            _create_cube(model_part, properties, "TotalLagrangianElement3D8N")
            for node in model_part.Nodes:
                if node.X > 0.5: node.Free(KM.DISPLACEMENT_X)
            model_part.CreateNewCondition("SurfaceLoadCondition3D4N", 1, [2, 3, 7, 6], properties)
        def solve(temperatures, loads, criterion):
            def apply(model_part, time):
                i = round(time) - 1
                KM.VariableUtils().SetVariable(KM.TEMPERATURE, temperatures[i], model_part.Nodes)
                model_part.GetCondition(1).SetValue(SMA.SURFACE_LOAD, KM.Array3([loads[i], 0.0, 0.0]))
            def output(model_part):
                stress = np.array(model_part.GetElement(1).CalculateOnIntegrationPoints(KM.PK2_STRESS_VECTOR, model_part.ProcessInfo)[0])
                # The load is for the reference area
                stretch = 1.0 + model_part.GetNode(2).GetSolutionStepValue(KM.DISPLACEMENT_X)
                return abs(stress[0] - loads[model_part.ProcessInfo[KM.STEP] - 1] / stretch), model_part.ProcessInfo[KM.NL_ITERATION_NUMBER]
            settings = _settings(len(loads), float(len(loads)), 3, convergence_criterion=criterion)
            settings["solver_settings"]["residual_relative_tolerance"].SetDouble(2.0e-2)
            settings["solver_settings"]["move_mesh_flag"].SetBool(True)
            settings["solver_settings"].AddValue("reference_residual_settings", KM.Parameters("""{"tolerance" : 2.0e-2, "variables" : {"DISPLACEMENT" : {"reference_stress" : 50.0}}}"""))
            settings["solver_settings"].AddValue("auxiliary_variables_list", KM.Parameters("""["TEMPERATURE"]"""))
            settings.RemoveValue("step_controller_settings")
            analysis = SteppingAnalysis(KM.Model(), settings, build, apply, output)
            analysis.Run()
            return analysis.values
        for temperatures, loads in (([1000.0], [0.0]), ([0.0, 0.0], [100.0, 100.001])):
            reference, relative = (solve(temperatures, loads, criterion)[-1] for criterion in ("reference_residual_criterion", "residual_criterion"))
            # 2 % of 50 MPa
            self.assertLess(reference[0], 1.0)
            if loads[0] == 0.0:
                self.assertGreater(relative[0], 10.0)
            else:
                self.assertLessEqual(reference[1], relative[1])

    def _solve_plate(self, law, controller, number_of_steps, **others):
        """Quarter of a plate with a hole in plane strain, in tension"""
        radial, angular = 8, 8
        number = lambda i, j: j * (radial + 1) + i + 1
        def build(model_part):
            properties = _properties(model_part, law, {"YOUNG_MODULUS" : 200000.0, "POISSON_RATIO" : 0.3, "YIELD_STRESS" : 200.0, "ISOTROPIC_HARDENING_MODULUS" : 1000.0, "THICKNESS" : 1.0})
            for j in range(angular + 1):
                angle = 0.5 * np.pi * j / angular
                direction = np.array([np.cos(angle), np.sin(angle)])
                outer = 5.0 * direction / np.abs(direction).max()
                for i in range(radial + 1):
                    x = direction + (i / radial)**1.5 * (outer - direction)
                    node = model_part.CreateNewNode(number(i, j), x[0] if j < angular else 0.0, x[1] if j > 0 else 0.0, 0.0)
                    if j == 0: node.Fix(KM.DISPLACEMENT_Y)
                    if j == angular: node.Fix(KM.DISPLACEMENT_X)
                    if node.Y > 4.999: node.Fix(KM.DISPLACEMENT_Y)
            for j in range(angular):
                for i in range(radial):
                    model_part.CreateNewElement("SmallDisplacementElement2D4N", j * radial + i + 1, [number(i, j), number(i + 1, j), number(i + 1, j + 1), number(i, j + 1)], properties)
        def apply(model_part, time):
            for node in model_part.Nodes:
                if node.Y0 > 4.999: node.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0.015 * time)
        settings = _settings(number_of_steps, controller=controller or "{}", **others)
        if not controller: settings.RemoveValue("step_controller_settings")
        analysis = SteppingAnalysis(KM.Model(), settings, build, apply, lambda model_part: sum(n.GetSolutionStepValue(KM.REACTION_Y) for n in model_part.Nodes if n.Y0 > 4.999))
        analysis.Run()
        return analysis

    def test_plate_with_a_hole(self):
        law = "SmallStrainImplicitVonMisesPlaneStrain2DLaw"
        reference = self._solve_plate(law, "", 100)
        previous = self._solve_plate(law, "", 20)
        new = self._solve_plate(law, """{"type" : "event_step_controller", "delta_t_init" : 0.05, "number_of_easy_steps" : 1, "limits" : [{"variable" : "INELASTIC_STRAIN_INCREMENT", "location" : "integration_points", "target" : 2.0e-3, "maximum" : 4.0e-3}]}""", 1,
            convergence_criterion="reference_residual_criterion", reference_residual_settings="""{"tolerance" : 1.0e-3, "variables" : {"DISPLACEMENT" : {"reference_stress" : 200.0}}}""")
        errors = [abs(analysis.values[-1] / reference.values[-1] - 1.0) for analysis in (previous, new)]
        self.assertLess(new.iterations, previous.iterations)
        self.assertLess(errors[1], 2.0e-3)

    def test_adaptive_linear_tolerance(self):
        """Plastic cantilever in 3D with an iterative solver"""
        n = (12, 3, 3)
        number = lambda i, j, k: (k * (n[1] + 1) + j) * (n[0] + 1) + i + 1
        def build(model_part):
            properties = _properties(model_part, "SmallStrainImplicitVonMises3DLaw", {"YOUNG_MODULUS" : 200000.0, "POISSON_RATIO" : 0.3, "YIELD_STRESS" : 200.0, "ISOTROPIC_HARDENING_MODULUS" : 2000.0})
            for k in range(n[2] + 1):
                for j in range(n[1] + 1):
                    for i in range(n[0] + 1):
                        node = model_part.CreateNewNode(number(i, j, k), float(i), float(j), float(k))
                        if i == 0:
                            for name in "XYZ": node.Fix(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + name))
                        elif i == n[0]:
                            model_part.CreateNewCondition("PointLoadCondition3D1N", model_part.NumberOfConditions() + 1, [node.Id], properties)
            for k in range(n[2]):
                for j in range(n[1]):
                    for i in range(n[0]):
                        face = lambda m: [number(i, j, m), number(i + 1, j, m), number(i + 1, j + 1, m), number(i, j + 1, m)]
                        model_part.CreateNewElement("SmallDisplacementElement3D8N", model_part.NumberOfElements() + 1, face(k) + face(k + 1), properties)
        def apply(model_part, time):
            # The yield stress is reached with 75, and the section is plastic with 112
            for condition in model_part.Conditions:
                condition.SetValue(SMA.POINT_LOAD, KM.Array3([0.0, 0.0, 130.0 * time / model_part.NumberOfConditions()]))
        def solve(tolerance_settings):
            settings = _settings(4, dimension=3, residual_relative_tolerance=1.0e-7, adaptive_linear_tolerance_settings=tolerance_settings,
                linear_solver_settings="""{"solver_type" : "amgcl", "tolerance" : 1.0e-10, "max_iteration" : 1000, "krylov_type" : "gmres", "smoother_type" : "spai0", "block_size" : 3, "coarse_enough" : 50}""")
            settings.RemoveValue("step_controller_settings")
            analysis = SteppingAnalysis(KM.Model(), settings, build, apply, lambda model_part: model_part.GetNode(number(*n)).GetSolutionStepValue(KM.DISPLACEMENT_Z))
            analysis.Run()
            return analysis._GetSolver()._GetSolutionStrategy().GetNumberOfLinearIterations(), analysis.iterations, analysis.values
        constant, adaptive = (solve(settings) for settings in ("""{"maximum_tolerance" : 1.0e-10}""", """{"gamma" : 0.9}"""))
        self.assertLess(adaptive[0], 0.8 * constant[0])
        np.testing.assert_allclose(adaptive[2], constant[2], rtol=1.0e-5)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
