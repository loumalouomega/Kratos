import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis

from constitutive_law_test_utilities import CreateModelPart
from test_cohesive_interfaces import AddDofs, CreateBeam, Insert, Law
from test_cohesive_interfaces import CreateModelPart as CreateInterfaceModelPart
from test_cohesive_laws import SetProperties
from test_concrete_damage_laws import mu_parameters, mazars_parameters

YOUNG, ENERGY, STRENGTH = 30000.0, 0.1, 3.0


def CreateStrategy(model_part, settings, iterations=25, tolerance=1.0e-8):
    """The loads are the ones of the sub model part load"""
    parameters = KM.Parameters(settings)
    parameters.AddStringArray("loads_sub_model_part_list", ["load"])
    parameters.AddStringArray("loads_variable_list", ["POINT_LOAD"])
    parameters.AddInt("max_iteration", iterations)
    strategy = KM.PathFollowingStrategy(model_part, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.ResidualCriteria(tolerance, 1.0e-9), KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver()), parameters)
    strategy.Initialize()
    return strategy


def SolveStep(strategy, model_part):
    """Returns the size of the step, or None without convergence"""
    model_part.CloneTimeStep(model_part.ProcessInfo[KM.TIME] + 1.0)
    strategy.InitializeSolutionStep()
    strategy.Predict()
    is_converged = strategy.SolveSolutionStep()
    size = strategy.GetStepSize()
    strategy.FinalizeSolutionStep()
    return size if is_converged else None


def AddLoad(model_part, nodes, load):
    """A total load divided between the nodes"""
    part = model_part.CreateSubModelPart("load")
    part.AddNodes([node.Id for node in nodes])
    for i, node in enumerate(nodes): part.CreateNewCondition("PointLoadCondition2D1N", i + 1, [node.Id], model_part.Properties[1]).SetValue(SMA.POINT_LOAD, [value / len(nodes) for value in load])


def GetValues(model_part, name):
    variable = KM.KratosGlobals.GetVariable(name)
    return np.concatenate([element.CalculateOnIntegrationPoints(variable, model_part.ProcessInfo) for element in model_part.Elements])


class TestPathFollowingLaws(KratosUnittest.TestCase):

    def _create_bar(self, length, law="MixedModeBilinearCohesive"):
        """Bar with a cohesive crack in its middle. The load is a stress of 1"""
        model_part = CreateBeam(1.0, 0.5 * length, 1.0, 1, 1, {"YOUNG_MODULUS" : YOUNG, "POISSON_RATIO" : 0.0}, quadratic=False)
        parameters = {"COHESIVE_NORMAL_STRENGTH" : STRENGTH, "COHESIVE_SHEAR_STRENGTH" : STRENGTH, "FRACTURE_ENERGY_MODE_I" : ENERGY, "FRACTURE_ENERGY_MODE_II" : ENERGY}
        if law.startswith("Mixed"): parameters["COHESIVE_NORMAL_STIFFNESS"] = 1.0e6
        Insert(model_part, "lower", "upper", law, parameters, 1.0)
        for node in model_part.Nodes:
            node.Fix(KM.DISPLACEMENT_X)
            if node.Y0 == 0.0: node.Fix(KM.DISPLACEMENT_Y)
        for name in ("lower", "upper"):
            nodes = [node.Id for node in model_part.GetSubModelPart(name).Nodes if abs(node.Y0 - 0.5 * length) < 1.0e-6 * length]
            self.assertEqual(len(nodes), 2)
            model_part.CreateSubModelPart("crack_" + name).AddNodes(nodes)
        self.end = [node for node in model_part.Nodes if node.Y0 > 0.75 * length]
        AddLoad(model_part, self.end, [0.0, 1.0, 0.0])
        return model_part

    def _opening(self, model_part):
        return np.mean([node.GetSolutionStepValue(KM.DISPLACEMENT_Y) for node in model_part.GetSubModelPart("crack_upper").Nodes]) - np.mean([node.GetSolutionStepValue(KM.DISPLACEMENT_Y) for node in model_part.GetSubModelPart("crack_lower").Nodes])

    def test_snap_back(self):
        """Bar with a length above and below the one of the snap-back, which is 666.7 mm. The path has the slope of the theory with each control"""
        opening = '"terms" : [{"model_part_name" : "crack_upper", "variable" : "DISPLACEMENT_Y"}, {"model_part_name" : "crack_lower", "variable" : "DISPLACEMENT_Y", "weight" : -1.0}]'
        final = 2.0 * ENERGY / STRENGTH
        for length in (300.0, 2000.0):
            for name, settings in (
                    ("opening", '{"constraint" : {"type" : "dof", %s}, "initial_step" : 2.0e-6, "maximum_step_factor" : 1000.0}' % opening),
                    ("elastic_predictor", '{"constraint" : {"type" : "elastic_predictor", "model_part_name" : "interface"}, "initial_step" : 0.05, "maximum_step_growth" : 1.0}'),
                    ("switch", '{"initial_load_factor" : 0.3, "maximum_step_growth" : 1.0, "switch_dissipation" : 2.0e-3}')):
                with self.subTest(length=length, name=name):
                    model_part = self._create_bar(length)
                    strategy = CreateStrategy(model_part, settings)
                    path, controls, sizes = [], [], []
                    for _ in range(80):
                        sizes.append(SolveStep(strategy, model_part))
                        self.assertTrue(sizes[-1])
                        controls.append(strategy.GetActiveConstraintName())
                        path.append((np.mean([node.GetSolutionStepValue(KM.DISPLACEMENT_Y) for node in self.end]), strategy.GetLoadFactor(), self._opening(model_part)))
                        if path[-1][1] < 0.03 * STRENGTH and len(path) > 2: break
                    if name == "switch": self.assertEqual(set(controls), {"arc_length", "dissipation"})
                    elongations, stresses, openings = np.array(path).T
                    self.assertLess(stresses[-1], 0.03 * STRENGTH)
                    self.assertGreater(stresses.max(), 0.85 * STRENGTH)
                    onset = STRENGTH / 1.0e6
                    expected = np.where(openings < onset, 1.0e6 * openings, np.maximum(STRENGTH * (final - openings) / (final - onset), 0.0) + 1.0e-3 * openings) # The damage is not complete
                    np.testing.assert_allclose(stresses, expected, atol=1.0e-6)
                    np.testing.assert_allclose(elongations, stresses * length / YOUNG + openings, atol=1.0e-8)
                    # The slope of the branch after the peak, which has the sign of the snap-back
                    branch = (openings > onset) & (openings < final)
                    slope = np.polyfit(stresses[branch], elongations[branch], 1)[0]
                    self.assertAlmostEqual(slope / (length / YOUNG - final / STRENGTH), 1.0, delta=2.0e-3)
                    self.assertEqual(slope > 0.0, length > 2.0 * YOUNG * ENERGY / STRENGTH**2)
                    if name == "elastic_predictor":
                        # The step is the part of the softening. The first one starts at the onset
                        np.testing.assert_allclose(np.diff(np.append(onset, openings)) / (final - onset), sizes, rtol=1.0e-5)

    def test_dissipation_control(self):
        """The sizes of the steps are the energies that they dissipate, and their sum is the fracture energy"""
        model_part = self._create_bar(2000.0)
        strategy = CreateStrategy(model_part, '{"initial_load_factor" : 0.3, "maximum_step_growth" : 1.0, "maximum_step_factor" : 2.0, "switch_dissipation" : 2.0e-3}')
        total, sizes = 0.0, []
        elongation, stress = 0.0, 0.0
        for _ in range(100):
            size = SolveStep(strategy, model_part)
            self.assertTrue(size)
            new_elongation, new_stress = np.mean([node.GetSolutionStepValue(KM.DISPLACEMENT_Y) for node in self.end]), strategy.GetLoadFactor()
            dissipation = 0.5 * (stress * new_elongation - new_stress * elongation)
            if strategy.GetActiveConstraintName() == "dissipation" and sizes: self.assertAlmostEqual(dissipation / size, 1.0, delta=1.0e-4)
            if strategy.GetActiveConstraintName() == "dissipation": sizes.append(dissipation)
            total += dissipation
            elongation, stress = new_elongation, new_stress
            if stress < 0.03 * STRENGTH: break
        self.assertGreater(len(sizes), 10)
        self.assertAlmostEqual(total / ENERGY, 1.0, delta=0.03)

    def test_notched_beam(self):
        """The same path with two controls"""
        peaks = [self._solve_notched_beam(*values) for values in (
            ('{"initial_load_factor" : 3.0, "maximum_step_factor" : 1.0, "switch_dissipation" : 0.01}', {"arc_length", "dissipation"}),
            ('{"constraint" : {"type" : "elastic_predictor", "model_part_name" : "interface"}, "initial_step" : 0.1, "maximum_step_growth" : 1.0}', {"elastic_predictor"}))]
        self.assertAlmostEqual(peaks[0] / peaks[1], 1.0, delta=0.01)

    def _solve_notched_beam(self, settings, expected_names):
        """Three point bending with a cohesive crack in the middle section, above a notch. A slender beam has a snap-back, and the work until the separation is the fracture energy of the ligament"""
        length, height, notch, elements, layers = 800.0, 100.0, 20.0, 20, 5
        model_part = CreateInterfaceModelPart(2)
        properties = model_part.CreateNewProperties(1)
        SetProperties(properties, {"YOUNG_MODULUS" : YOUNG, "POISSON_RATIO" : 0.2})
        properties[KM.THICKNESS], properties[KM.CONSTITUTIVE_LAW] = 1.0, Law("LinearElasticPlaneStress2DLaw")
        lower, upper = model_part.CreateSubModelPart("lower"), model_part.CreateSubModelPart("upper")
        # Smaller elements next to the crack
        xs = 0.5 * length * (1.0 + np.sign(np.linspace(-1.0, 1.0, elements + 1)) * np.abs(np.linspace(-1.0, 1.0, elements + 1))**1.5)
        number, rows = 0, 2 * layers
        for side, part in ((0, lower), (1, upper)):
            first = number
            columns = elements // 2 + 1
            for i in range(columns):
                for j in range(rows + 1):
                    number += 1
                    model_part.CreateNewNode(number, xs[i + side * (columns - 1)], height * j / rows, 0.0)
            ids = list(range(first + 1, number + 1))
            part.AddNodes(ids)
            for i in range(columns - 1):
                for j in range(rows):
                    a = first + 1 + i * (rows + 1) + j
                    part.CreateNewElement("SmallDisplacementElement2D4N", model_part.NumberOfElements() + 1, [a, a + rows + 1, a + rows + 2, a + 1], properties)
        AddDofs(model_part)
        find = lambda part, x, y: min(part.Nodes, key=lambda node: (node.X0 - x)**2 + (node.Y0 - y)**2)
        # The cohesive elements are created by hand, because the notch is free
        material = model_part.CreateNewProperties(2)
        for name, value in {"COHESIVE_NORMAL_STRENGTH" : STRENGTH, "COHESIVE_SHEAR_STRENGTH" : STRENGTH, "FRACTURE_ENERGY_MODE_I" : 0.02, "FRACTURE_ENERGY_MODE_II" : 0.02, "COHESIVE_NORMAL_STIFFNESS" : 1.0e5}.items():
            material[KM.KratosGlobals.GetVariable(name)] = value
        material[KM.THICKNESS], material[KM.CONSTITUTIVE_LAW] = 1.0, Law("MixedModeBilinearCohesive2DLaw")
        interface = model_part.CreateSubModelPart("interface")
        for j in range(rows):
            y = [height * k / rows for k in (j, j + 1)]
            if y[0] < notch - 1.0e-6: continue
            nodes = [find(part, 0.5 * length, value).Id for part, value in ((upper, y[0]), (upper, y[1]), (lower, y[1]), (lower, y[0]))]
            interface.AddNodes(nodes)
            interface.CreateNewElement("SmallDisplacementCohesiveElement2D4N", model_part.NumberOfElements() + 1, nodes, material)
        for node in model_part.Nodes: node.Fix(KM.DISPLACEMENT_Z)
        support = find(lower, 0.0, 0.0)
        support.Fix(KM.DISPLACEMENT_X)
        support.Fix(KM.DISPLACEMENT_Y)
        find(upper, length, 0.0).Fix(KM.DISPLACEMENT_Y)
        loaded = [find(part, 0.5 * length, height) for part in (lower, upper)]
        AddLoad(model_part, loaded, [0.0, -1.0, 0.0])

        strategy = CreateStrategy(model_part, settings)
        path, names = [(0.0, 0.0)], set()
        for _ in range(400):
            self.assertTrue(SolveStep(strategy, model_part))
            names.add(strategy.GetActiveConstraintName())
            path.append((-np.mean([node.GetSolutionStepValue(KM.DISPLACEMENT_Y) for node in loaded]), strategy.GetLoadFactor()))
            if path[-1][1] < 0.02 * max(load for _, load in path): break
        deflections, loads = np.array(path).T
        work = np.sum(0.5 * np.diff(deflections) * (loads[1:] + loads[:-1]))
        self.assertEqual(names, expected_names)
        self.assertLess(loads[-1], 0.02 * loads.max())
        self.assertLess(np.diff(deflections).min(), 0.0)
        # All the integration points are broken except the last one, which is the compressed zone and has half of the last element
        self.assertAlmostEqual(work / (0.02 * (height - notch)), 15.0 / 16.0, delta=0.01)
        # Navier with the strength, and the limit of the plastic section
        modulus = (height - notch)**2 / 6.0
        self.assertTrue(4.0 * STRENGTH * modulus / length * 0.5 < loads.max() < 3.0 * 4.0 * STRENGTH * modulus / length)
        return loads.max()

    def _create_strip(self, law, parameters, elements=4, weak=None, size=10.0):
        nodes = [(size * i, size * j) for j in range(2) for i in range(elements + 1)]
        connectivities = [(i + 1, i + 2, i + elements + 3, i + elements + 2) for i in range(elements)]
        text = KM.Parameters("{}")
        for name, value in parameters.items(): text.AddBool(name, value) if isinstance(value, bool) else text.AddDouble(name, value)
        self.model, model_part = CreateModelPart(2, nodes, "SmallDisplacementElement2D4N", connectivities, law, text.WriteJsonString())
        for node in model_part.Nodes:
            if node.X0 == 0.0: node.Fix(KM.DISPLACEMENT_X)
            if node.Y0 == 0.0: node.Fix(KM.DISPLACEMENT_Y)
        if weak:
            # Another thickness in one element, so the damage is only in it
            properties = model_part.CreateNewProperties(100)
            for name, value in parameters.items(): properties[KM.KratosGlobals.GetVariable(name)] = value
            properties[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw(law).Clone()
            properties[KM.THICKNESS] = weak
            model_part.GetElement(2).Properties = properties
        self.end = [node for node in model_part.Nodes if node.X0 == size * elements]
        AddLoad(model_part, self.end, [10.0, 0.0, 0.0])
        return model_part

    def test_damage_control(self):
        """Strip with softening. The most damaged point has the prescribed increment in each step, and the other elements unload"""
        for law, parameters in (("SmallStrainMuDamagePlaneStrain2DLaw", mu_parameters), ("SmallStrainMazarsDamagePlaneStrain2DLaw", mazars_parameters)):
            with self.subTest(law=law):
                model_part = self._create_strip(law, parameters, weak=0.95)
                strategy = CreateStrategy(model_part, '{"constraint" : {"type" : "elastic_predictor"}, "initial_step" : 0.1, "maximum_step_growth" : 1.0}')
                loads, damage = [], np.zeros(16)
                for _ in range(100):
                    size = SolveStep(strategy, model_part)
                    self.assertTrue(size)
                    loads.append(strategy.GetLoadFactor())
                    previous, damage = damage, GetValues(model_part, "DAMAGE")
                    self.assertAlmostEqual(np.max((damage - previous) / (1.0 - previous)) / size, 1.0, delta=0.02)
                    if loads[-1] < 0.3 * max(loads): break
                self.assertLess(loads[-1], 0.35 * max(loads))

    def test_plasticity_controls(self):
        """Strip with von Mises. The elastic predictor and the strain increment of the most loaded point are the prescribed ones"""
        parameters = {"YOUNG_MODULUS" : 2.0e5, "POISSON_RATIO" : 0.3, "YIELD_STRESS" : 200.0, "ISOTROPIC_HARDENING_MODULUS" : 1000.0}
        law = "SmallStrainImplicitVonMisesPlaneStrain2DLaw"
        model_part = self._create_strip(law, parameters, weak=0.9)
        strategy = CreateStrategy(model_part, '{"constraint" : {"type" : "elastic_predictor"}, "initial_step" : 0.2, "maximum_step_growth" : 1.0}')
        plastic = np.zeros(16)
        for _ in range(10):
            size = SolveStep(strategy, model_part)
            self.assertTrue(size)
            # J_trial = (1 + size) k = k + H dp + 3 G dp
            previous, plastic = plastic, GetValues(model_part, "ACCUMULATED_PLASTIC_STRAIN")
            self.assertAlmostEqual(np.max((plastic - previous) * (1000.0 + 3.0 * 2.0e5 / 2.6) / (200.0 + 1000.0 * previous)) / size, 1.0, delta=1.0e-4)

        model_part = self._create_strip(law, parameters, weak=0.9)
        strategy = CreateStrategy(model_part, '{"constraint" : {"type" : "strain_increment"}, "initial_step" : 2.0e-4, "maximum_step_growth" : 1.0}')
        previous = [np.zeros(3)] * 16
        for step in range(12):
            size = SolveStep(strategy, model_part)
            self.assertTrue(size)
            strains = [np.array(strain) for element in model_part.Elements for strain in element.CalculateOnIntegrationPoints(KM.GREEN_LAGRANGE_STRAIN_VECTOR, model_part.ProcessInfo)]
            if step: self.assertAlmostEqual(max(old @ (new - old) / np.linalg.norm(old) for old, new in zip(previous, strains)) / size, 1.0, delta=1.0e-5)
            else: self.assertAlmostEqual(max(np.linalg.norm(new) for new in strains) / size, 1.0, delta=1.0e-5)
            previous = strains

    def _run_point(self, law, parameters, controls, steps, implex):
        settings = KM.Parameters("""{"constitutive_law" : "%s", "material_parameters" : {}, "controls" : {}, "time_steps" : {"end_time" : 1.0, "number_of_steps" : %d}}""" % (law, steps))
        for name, value in dict(parameters, IMPLEX_INTEGRATION=implex).items(): settings["material_parameters"].AddBool(name, value) if isinstance(value, bool) else settings["material_parameters"].AddDouble(name, value)
        for name, table in controls.items(): settings["controls"].AddValue(name, KM.Parameters("""{"type" : "strain", "table" : %s}""" % str(table)))
        analysis = MaterialPointAnalysis(settings)
        analysis.Run()
        return analysis

    def test_implex_error(self):
        """The difference from the implicit integration. During the plastic flow or the damage it is of second order, and in the step of the onset of first order"""
        steel = {"YOUNG_MODULUS" : 2.0e5, "POISSON_RATIO" : 0.3, "YIELD_STRESS" : 200.0, "ISOTROPIC_HARDENING_MODULUS" : 5000.0, "EXPONENTIAL_SATURATION_YIELD_STRESS" : 400.0, "HARDENING_EXPONENT" : 50.0}
        for law, parameters, strain in (("SmallStrainImplicitVonMises3DLaw", steel, 0.01), ("SmallStrainMuDamage3DLaw", mu_parameters, 5.0e-4), ("SmallStrainMazarsDamage3DLaw", mazars_parameters, 2.0e-4)):
            # All the components, so the direction of the stress is not constant
            controls = {name : [[0.0, 0.0]] + [[time, value * strain] for time, value in points] for name, points in
                        (("XX", ((0.5, 1.0), (1.0, 1.5))), ("YY", ((1.0, -0.3),)), ("ZZ", ((1.0, -0.2),)), ("XY", ((0.5, 0.2), (1.0, 1.0))), ("YZ", ((1.0, 0.0),)), ("XZ", ((1.0, 0.0),)))}
            final, largest = [], []
            for steps in (100, 200, 400):
                implicit, implex = (np.array(self._run_point(law, parameters, controls, steps, value).results["CAUCHY_STRESS_VECTOR"]) for value in (False, True))
                errors = np.linalg.norm(implicit - implex, axis=1) / np.abs(implicit).max()
                final.append(errors[-1])
                largest.append(errors.max())
            with self.subTest(law=law):
                for i in range(2):
                    self.assertAlmostEqual(final[i] / final[i + 1], 4.0, delta=0.4)
                    self.assertAlmostEqual(largest[i] / largest[i + 1], 2.0, delta=0.8)

    def test_implex_mesh(self):
        """Each step is linear, so the second iteration only confirms it, also with the softening. The result converges to the implicit one"""
        loads = {}
        for implex, steps in ((False, 100), (True, 100), (True, 200), (True, 400)):
            parameters = dict(mu_parameters, IMPLEX_INTEGRATION=implex)
            model_part = self._create_strip("SmallStrainMuDamagePlaneStrain2DLaw", parameters, weak=0.9)
            for node in self.end: node.Fix(KM.DISPLACEMENT_X)
            strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.ResidualCriteria(1.0e-9, 1.0e-9), KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver()), 50, True, False, False)
            strategy.Initialize()
            for condition in model_part.Conditions: condition.SetValue(SMA.POINT_LOAD, [0.0, 0.0, 0.0])
            loads[implex, steps], iterations = [], []
            for step in range(1, steps + 1):
                model_part.CloneTimeStep(step / steps)
                for node in self.end: node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0.012 * step / steps)
                strategy.InitializeSolutionStep()
                strategy.Predict()
                self.assertTrue(strategy.SolveSolutionStep())
                strategy.FinalizeSolutionStep()
                iterations.append(model_part.ProcessInfo[KM.NL_ITERATION_NUMBER])
                loads[implex, steps].append(sum(node.GetSolutionStepValue(KM.REACTION_X) for node in self.end))
            loads[implex, steps] = np.array(loads[implex, steps])[steps // 100 - 1::steps // 100]
            if implex: self.assertLessEqual(max(iterations), 2)
        # The error is large only after the peak, because the other elements also have an extrapolated damage
        errors = [np.linalg.norm(loads[True, steps] - loads[False, 100]) / np.linalg.norm(loads[False, 100]) for steps in (100, 200, 400)]
        for i in range(2): self.assertLess(errors[i + 1], 0.7 * errors[i])
        for steps in (100, 200, 400): self.assertAlmostEqual(loads[True, steps][-1] / loads[False, 100][-1], 1.0, delta=1.0e-3)
        self.assertLess(loads[False, 100][-1], 0.5 * loads[False, 100].max())

    def test_implex_step_size(self):
        """The event controller with the limit of the increment of the variable: the steps are smaller where the damage grows"""
        from KratosMultiphysics.StructuralMechanicsApplication.step_controller import EventStepController
        model_part = self._create_strip("SmallStrainMuDamagePlaneStrain2DLaw", dict(mu_parameters, IMPLEX_INTEGRATION=True), weak=0.9)
        for node in self.end: node.Fix(KM.DISPLACEMENT_X)
        strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.ResidualCriteria(1.0e-9, 1.0e-9), KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver()), 50, True, False, False)
        strategy.Initialize()
        controller = EventStepController(0.0, 1.0, KM.Parameters("""{"type" : "event_step_controller", "delta_t_init" : 0.01, "maximum_growth" : 1.2, "number_of_easy_steps" : 1,
            "limits" : [{"variable" : "IMPLEX_INCREMENT", "location" : "integration_points", "target" : 0.02, "maximum" : 0.05}]}"""))
        time, next_time, increments = 0.0, controller.GetFirstStep(0.0, 1.0), []
        while True:
            model_part.CloneTimeStep(next_time)
            for node in self.end: node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0.012 * next_time)
            strategy.InitializeSolutionStep()
            strategy.Predict()
            converged = controller.IsAccepted(model_part, strategy.SolveSolutionStep())
            if converged:
                strategy.FinalizeSolutionStep()
                time = next_time
                increments.append(GetValues(model_part, "IMPLEX_INCREMENT").max())
                if controller.IsCompleted(time, True): break
            else:
                model_part.ReduceTimeStep(model_part, time)
                for node in model_part.Nodes: node.SetSolutionStepValue(KM.DISPLACEMENT, node.GetSolutionStepValue(KM.DISPLACEMENT, 1))
            next_time = controller.GetNextStep(time, converged)
        self.assertLessEqual(max(increments), 0.05)
        self.assertLess(len(increments), 200)

    def test_implex_check(self):
        """The laws without this integration give an error"""
        with self.assertRaisesRegex(Exception, "does not have the IMPL-EX integration"):
            self._run_point("SmallStrainImplicitModifiedCamClay3DLaw", {"YOUNG_MODULUS" : 1.0}, {"XX" : [[0.0, 0.0], [1.0, 1.0e-3]]}, 1, True)


if __name__ == '__main__':
    KratosUnittest.main()
