import math

import KratosMultiphysics as KM
import KratosMultiphysics.GeoMechanicsApplication as Geo
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.kratos_utilities import CheckIfApplicationsAvailable

has_laws = CheckIfApplicationsAvailable("ConstitutiveLawsApplication", "LinearSolversApplication")
if has_laws:
    import KratosMultiphysics.ConstitutiveLawsApplication as CLA
    import KratosMultiphysics.LinearSolversApplication as LinearSolvers

# kPa, m, s
CLAY = {"CRITICAL_STATE_LINE" : 1.2, "NORMAL_COMPRESSION_SLOPE" : 0.2, "SWELLING_SLOPE" : 0.04, "INITIAL_VOID_RATIO" : 1.0, "SHEAR_MODULUS" : 3000.0, "OVER_CONSOLIDATION_RATIO" : 1.0}
# Undrained strength in plane strain, of a normally consolidated clay with an initial isotropic stress of 100 kPa: q / sqrt(3)
STRENGTH = 1.2 * 100.0 * 0.5**0.8 / math.sqrt(3.0)


def _create_model(model, xs, ys, parameters, law, settings, initial_stress, permeability, retention=None, variables=()):
    """Grid of quadratic elements with linear pressure, and the nodes by their positions in a grid with half of the size"""
    model_part = model.CreateModelPart("soil", 2)
    for variable in (KM.DISPLACEMENT, KM.REACTION, KM.VELOCITY, KM.ACCELERATION, KM.WATER_PRESSURE, KM.REACTION_WATER_PRESSURE, Geo.DT_WATER_PRESSURE, KM.VOLUME_ACCELERATION, SMA.POINT_LOAD,
                     Geo.TOTAL_DISPLACEMENT, Geo.INCREMENTAL_DISPLACEMENT, Geo.HYDRAULIC_DISCHARGE, Geo.HYDRAULIC_HEAD) + variables:
        model_part.AddNodalSolutionStepVariable(variable)
    properties = model_part.CreateNewProperties(1)
    for name, value in {"DENSITY_SOLID" : 0.0, "DENSITY_WATER" : 0.0, "POROSITY" : 0.5, "BULK_MODULUS_SOLID" : 1.0e9, "BULK_MODULUS_FLUID" : 2.0e6, "DYNAMIC_VISCOSITY" : 1.0e-6, "BIOT_COEFFICIENT" : 1.0,
                        "PERMEABILITY_XX" : permeability, "PERMEABILITY_YY" : permeability, "PERMEABILITY_XY" : 0.0, **parameters, **(retention or {"SATURATED_SATURATION" : 1.0})}.items():
        properties[KM.KratosGlobals.GetVariable(name)] = value
    properties[KM.KratosGlobals.GetVariable("RETENTION_LAW")] = "VanGenuchtenLaw" if retention else "SaturatedLaw"
    properties[KM.KratosGlobals.GetVariable("GEO_DRAINAGE_TYPE")] = "FULLY_COUPLED"
    law_settings = KM.Parameters('{"name" : "GeoSolidLawAdapterPlaneStrain2D", "base_law" : "%s"}' % law)
    law_settings.AddMissingParameters(KM.Parameters(settings))
    properties[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw("GeoSolidLawAdapterPlaneStrain2D").Create(law_settings)

    nodes = {}
    def coordinate(values, i): return values[i // 2] if i % 2 == 0 else 0.5 * (values[i // 2] + values[i // 2 + 1])
    for j in range(2 * len(ys) - 1):
        for i in range(2 * len(xs) - 1):
            if i % 2 == 0 or j % 2 == 0: nodes[i, j] = model_part.CreateNewNode(len(nodes) + 1, coordinate(xs, i), coordinate(ys, j), 0.0)
    for j in range(0, 2 * len(ys) - 2, 2):
        for i in range(0, 2 * len(xs) - 2, 2):
            ids = [nodes[i + a, j + b].Id for a, b in ((0, 0), (2, 0), (2, 2), (0, 2), (1, 0), (2, 1), (1, 2), (0, 1))]
            element = model_part.CreateNewElement("SmallStrainUPwDiffOrderElement2D8N", model_part.NumberOfElements() + 1, ids, properties)
            number_of_points = len(element.GetIntegrationPoints())
            element.SetValuesOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, [KM.Vector(initial_stress)] * number_of_points, len(initial_stress), model_part.ProcessInfo)
    for variable, reaction in ((KM.DISPLACEMENT_X, KM.REACTION_X), (KM.DISPLACEMENT_Y, KM.REACTION_Y), (KM.DISPLACEMENT_Z, KM.REACTION_Z), (KM.WATER_PRESSURE, KM.REACTION_WATER_PRESSURE)):
        KM.VariableUtils().AddDof(variable, reaction, model_part)
    return model_part, nodes


def _create_strategy(model_part):
    model_part.ProcessInfo[Geo.VELOCITY_COEFFICIENT] = 1.0
    model_part.ProcessInfo[Geo.DT_PRESSURE_COEFFICIENT] = 1.0
    builder = KM.ResidualBasedBlockBuilderAndSolver(LinearSolvers.SparseLUSolver())
    strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, Geo.BackwardEulerQuasistaticUPwScheme(), KM.ResidualCriteria(1.0e-8, 1.0e-8), builder, 30, True, False, False)
    strategy.Initialize()
    return strategy


def _solve(model_part, strategy, time, update, extrapolate=False):
    # The increment of the last step as the initial guess. Without it the imposed displacements only deform the elements next to them
    increments = [[(node, variable, node.GetSolutionStepValue(variable) - node.GetSolutionStepValue(variable, 1)) for node in model_part.Nodes if not node.IsFixed(variable)]
        for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.WATER_PRESSURE)] if extrapolate else []
    model_part.CloneTimeStep(time)
    for node, variable, increment in sum(increments, []): node.SetSolutionStepValue(variable, node.GetSolutionStepValue(variable) + increment)
    model_part.ProcessInfo[KM.STEP] += 1
    update()
    strategy.InitializeSolutionStep()
    strategy.Predict()
    converged = strategy.SolveSolutionStep()
    strategy.FinalizeSolutionStep()
    return converged


@KratosUnittest.skipUnless(has_laws, "Missing ConstitutiveLawsApplication or LinearSolversApplication")
class TestSolidLawAdapter(KratosUnittest.TestCase):

    def test_undrained_compression(self):
        """Plane strain compression of one element"""
        model = KM.Model()
        model_part, nodes = _create_model(model, [0.0, 1.0], [0.0, 1.0], CLAY, "SmallStrainImplicitModifiedCamClay3DLaw", "{}", [-100.0, -100.0, -100.0, 0.0], 1.0e-20)
        for (i, j), node in nodes.items():
            if i == 0: node.Fix(KM.DISPLACEMENT_X)
            if j in (0, 2): node.Fix(KM.DISPLACEMENT_Y)
            if i == 2: # The initial total stress
                condition = model_part.CreateNewCondition("PointLoadCondition2D1N", node.Id, [node.Id], model_part.Properties[1])
                node.SetSolutionStepValue(SMA.POINT_LOAD_X, -100.0 * (4.0 if j == 1 else 1.0) / 6.0)
        strategy = _create_strategy(model_part)
        for step in range(1, 61):
            def update():
                for (i, j), node in nodes.items():
                    if j == 2: node.SetSolutionStepValue(KM.DISPLACEMENT_Y, -0.1 * step / 60.0)
            self.assertTrue(_solve(model_part, strategy, float(step), update))
        element = next(iter(model_part.Elements))
        for stress in element.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, model_part.ProcessInfo):
            # The pores have a small compressibility
            self.assertAlmostEqual(-sum(stress[i] for i in range(3)) / 3.0 / (100.0 * 0.5**0.8), 1.0, 2)
            self.assertAlmostEqual(0.5 * (stress[0] - stress[1]) / STRENGTH, 1.0, 2)
        # The total lateral stress is still 100 kPa
        pressure = nodes[0, 0].GetSolutionStepValue(KM.WATER_PRESSURE)
        self.assertAlmostEqual((stress[0] + pressure) / -100.0, 1.0, 5)
        self.assertLess(pressure, -50.0)

    def test_suction(self):
        """Wetting of an unsaturated soil under load. In the equilibrium the net stress is the load, and there is collapse"""
        parameters = dict(CLAY, COMPRESSION_SLOPE_RATIO=0.75, SUCTION_STIFFENING_RATE=0.0125, COLLAPSE_REFERENCE_PRESSURE=10.0, SUCTION_COHESION_SLOPE=0.6, SUCTION_REFERENCE_PRESSURE=101.325, SUCTION_SWELLING_SLOPE=0.008,
            PRE_CONSOLIDATION_STRESS=60.0)
        retention = {"SATURATED_SATURATION" : 1.0, "RESIDUAL_SATURATION" : 0.1, "VAN_GENUCHTEN_AIR_ENTRY_PRESSURE" : 50.0, "VAN_GENUCHTEN_GN" : 1.5, "VAN_GENUCHTEN_GL" : 0.5, "MINIMUM_RELATIVE_PERMEABILITY" : 1.0e-4}
        suction, load = 200.0, 100.0
        m = 1.0 - 1.0 / 1.5
        bishop = (1.0 + (suction / 50.0)**1.5)**-m
        effective = -load - bishop * suction
        model = KM.Model()
        model_part, nodes = _create_model(model, [0.0, 1.0], [0.0, 1.0], parameters, "SmallStrainImplicitBarcelonaBasic3DLaw", '{"uses_suction" : true}', [effective, effective, effective, 0.0], 1.0e-10, retention)
        for (i, j), node in nodes.items():
            if i == 0: node.Fix(KM.DISPLACEMENT_X)
            if j == 0: node.Fix(KM.DISPLACEMENT_Y)
            if i == 2 or j == 2: model_part.CreateNewCondition("PointLoadCondition2D1N", node.Id, [node.Id], model_part.Properties[1])
            force = [-load * (4.0 if j == 1 else 1.0) / 6.0 if i == 2 else 0.0, -load * (4.0 if i == 1 else 1.0) / 6.0 if j == 2 else 0.0, 0.0]
            node.Fix(KM.WATER_PRESSURE)
            for step in range(2):
                node.SetSolutionStepValue(SMA.POINT_LOAD, step, force)
                node.SetSolutionStepValue(KM.WATER_PRESSURE, step, suction)
        strategy = _create_strategy(model_part)
        element = next(iter(model_part.Elements))
        for step in range(0, 21):
            def update():
                for node in nodes.values(): node.SetSolutionStepValue(KM.WATER_PRESSURE, suction * (1.0 - step / 20.0))
            self.assertTrue(_solve(model_part, strategy, float(step + 1), update))
            if step == 0: # It was already in equilibrium
                self.assertLess(max(abs(node.GetSolutionStepValue(KM.DISPLACEMENT_X)) for node in nodes.values()), 1.0e-8)
        for stress in element.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, model_part.ProcessInfo):
            self.assertAlmostEqual(stress[0], -load, 4)
            self.assertAlmostEqual(stress[1], -load, 4)
        shortening = -nodes[2, 2].GetSolutionStepValue(KM.DISPLACEMENT_X)
        self.assertAlmostEqual(-nodes[2, 2].GetSolutionStepValue(KM.DISPLACEMENT_Y), shortening, 8)
        self.assertGreater(shortening, 0.01)
        # The same path in the law, in plane strain
        from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis
        settings = KM.Parameters("""{"constitutive_law" : "SmallStrainImplicitBarcelonaBasic3DLaw", "material_parameters" : {"INITIAL_SUCTION" : 200.0}, "initial_stress" : [-100.0, -100.0, -100.0, 0.0, 0.0, 0.0],
            "controls" : {"XX" : {"type" : "stress", "value" : -100.0}, "YY" : {"type" : "stress", "value" : -100.0}, "ZZ" : {"type" : "strain", "value" : 0.0}}, "nodal_variables" : {"SUCTION" : {"table" : [[0.0, 200.0], [1.0, 0.0]]}},
            "time_steps" : {"number_of_steps" : 20}}""")
        for name, value in parameters.items(): settings["material_parameters"].AddDouble(name, value)
        results = MaterialPointAnalysis(settings).Run()
        self.assertAlmostEqual(-results["STRAIN"][-1][0] / shortening, 1.0, 5)

    def test_footing(self):
        """Undrained bearing capacity of a rigid and smooth strip footing: (2 + pi) times the strength of the clay"""
        xs = [0.0, 0.3, 0.6, 0.85, 1.0, 1.15, 1.4, 1.75, 2.25, 3.0, 4.0]
        ys = [-3.0, -2.2, -1.6, -1.15, -0.8, -0.5, -0.25, -0.1, 0.0]
        footing = 8 # Position of the edge
        model = KM.Model()
        model_part, nodes = _create_model(model, xs, ys, CLAY, "SmallStrainImplicitModifiedCamClay3DLaw", "{}", [-100.0, -100.0, -100.0, 0.0], 1.0e-20)
        last_x, last_y = 2 * len(xs) - 2, 2 * len(ys) - 2
        for (i, j), node in nodes.items():
            if i in (0, last_x): node.Fix(KM.DISPLACEMENT_X)
            if j == 0:
                node.Fix(KM.DISPLACEMENT_X)
                node.Fix(KM.DISPLACEMENT_Y)
            if j == last_y and i <= footing: node.Fix(KM.DISPLACEMENT_Y)
            if j == last_y: # The initial stress of the surface
                if i % 2 == 1: weight = 4.0 / 6.0 * (xs[i // 2 + 1] - xs[i // 2])
                else: weight = ((xs[i // 2] - xs[i // 2 - 1] if i > 0 else 0.0) + (xs[i // 2 + 1] - xs[i // 2] if i < last_x else 0.0)) / 6.0
                model_part.CreateNewCondition("PointLoadCondition2D1N", node.Id, [node.Id], model_part.Properties[1])
                node.SetSolutionStepValue(SMA.POINT_LOAD_Y, -100.0 * weight)
        strategy = _create_strategy(model_part)
        pressures, steps = [], 100
        for step in range(1, steps + 1):
            def update():
                for i in range(footing + 1):
                    if (i, last_y) in nodes: nodes[i, last_y].SetSolutionStepValue(KM.DISPLACEMENT_Y, -0.2 * step / steps)
            self.assertTrue(_solve(model_part, strategy, float(step), update, True))
            pressures.append(sum(nodes[i, last_y].GetSolutionStepValue(KM.REACTION_Y) for i in range(footing + 1)))
        capacity = abs(pressures[-1]) / STRENGTH
        # The limit load has been reached, and the one of the mesh is above the exact one
        self.assertLess(abs(pressures[-1] / pressures[-6] - 1.0), 0.03)
        self.assertGreater(capacity, 2.0 + math.pi - 0.1)
        self.assertLess(capacity, 1.08 * (2.0 + math.pi))

    def test_robustness(self):
        from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite
        for name, size in (("GeoSolidLawAdapterPlaneStrain2D", 4), ("GeoSolidLawAdapter3D", 6)):
            settings = KM.Parameters("""{"analysis" : {"constitutive_law" : {}, "material_parameters" : {}, "initial_stress" : [], "time_steps" : {"number_of_steps" : 60}, "controls" : {
                "XX" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, 0.01], [1.0, -0.02]]}, "YY" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, -0.06]]}, "XY" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.03]]}}},
                "optional_parameters" : ["OVER_CONSOLIDATION_RATIO"], "tolerances" : {"tangent_skipped_steps" : 1}}""")
            settings["analysis"]["constitutive_law"] = KM.Parameters('{"name" : "%s", "base_law" : "SmallStrainImplicitModifiedCamClay3DLaw"}' % name)
            settings["analysis"]["initial_stress"].SetVector(KM.Vector([-100.0] * 3 + [0.0] * (size - 3)))
            for key, value in CLAY.items(): settings["analysis"]["material_parameters"].AddDouble(key, value)
            for result in RunLawRobustnessSuite(settings).values():
                with self.subTest(law=name, check=result.name):
                    self.assertTrue(result.passed, msg=str(result))

    def test_strength_reduction(self):
        """The c-phi reduction process gives the factor to the laws that reduce their own strength"""
        soil = {"YOUNG_MODULUS" : 1.0e4, "POISSON_RATIO" : 0.3, "COHESION" : 10.0, "FRICTION_ANGLE" : 30.0, "DILATANCY_ANGLE" : 0.0}
        model = KM.Model()
        model_part, nodes = _create_model(model, [0.0, 1.0], [0.0, 1.0], soil, "SmallStrainImplicitMohrCoulomb3DLaw", "{}", [-100.0, -100.0, -100.0, 0.0], 1.0)
        for (i, j), node in nodes.items():
            node.Fix(KM.WATER_PRESSURE)
            node.Fix(KM.DISPLACEMENT_Y)
            if i == 0: node.Fix(KM.DISPLACEMENT_X)
            if i == 2:
                model_part.CreateNewCondition("PointLoadCondition2D1N", node.Id, [node.Id], model_part.Properties[1])
                node.SetSolutionStepValue(SMA.POINT_LOAD_X, -100.0 * (4.0 if j == 1 else 1.0) / 6.0)
        process = Geo.ApplyCPhiReductionProcess(model, KM.Parameters('{"model_part_name" : "soil"}'))
        process.Check()
        strategy = _create_strategy(model_part)
        element = next(iter(model_part.Elements))
        for step, factor in enumerate((1.0, 0.9, 0.8)):
            if step > 0: process.ExecuteInitializeSolutionStep()
            def update():
                for (i, j), node in nodes.items(): node.SetSolutionStepValue(KM.DISPLACEMENT_Y, -0.05 * 0.5 * j)
            self.assertTrue(_solve(model_part, strategy, float(step + 1), update))
            if step > 0:
                process.ExecuteFinalizeSolutionStep()
                self.assertAlmostEqual(element.Properties[KM.KratosGlobals.GetVariable("STRENGTH_REDUCTION_FACTOR")], 1.0 / factor, 12)
            angle = math.atan(factor * math.tan(math.radians(30.0)))
            slope = (1.0 + math.sin(angle)) / (1.0 - math.sin(angle))
            stress = element.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, model_part.ProcessInfo)[0]
            self.assertAlmostEqual(-stress[0], 100.0, 4)
            self.assertAlmostEqual(-stress[1] / (100.0 * slope + 2.0 * factor * 10.0 * math.sqrt(slope)), 1.0, 6)

        # A law without strength reduction
        model = KM.Model()
        _create_model(model, [0.0, 1.0], [0.0, 1.0], CLAY, "SmallStrainImplicitModifiedCamClay3DLaw", "{}", [-100.0, -100.0, -100.0, 0.0], 1.0)
        with self.assertRaisesRegex(RuntimeError, "strength that can be reduced"):
            Geo.ApplyCPhiReductionProcess(model, KM.Parameters('{"model_part_name" : "soil"}')).Check()

    def test_errors(self):
        law = KM.KratosGlobals.GetConstitutiveLaw("GeoSolidLawAdapterPlaneStrain2D")
        with self.assertRaisesRegex(RuntimeError, "is not registered"):
            law.Create(KM.Parameters('{"name" : "GeoSolidLawAdapterPlaneStrain2D", "base_law" : "Unknown"}'))
        with self.assertRaisesRegex(RuntimeError, "strain components"):
            law.Create(KM.Parameters('{"name" : "GeoSolidLawAdapterPlaneStrain2D", "base_law" : "SmallStrainImplicitModifiedCamClayPlaneStrain2DLaw"}'))


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
