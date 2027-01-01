import os

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.GeoMechanicsApplication as Geo
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.GeoMechanicsApplication.slope_limit_equilibrium import LayeredSlope, MeshSlope, SlopeLimitEquilibrium
from KratosMultiphysics.kratos_utilities import CheckIfApplicationsAvailable, DeleteFileIfExisting

METHODS = ("ordinary", "bishop", "spencer", "morgenstern_price")


def _slope(height, ratio, extension=3.0, bottom=None, **material):
    """Slope of one material with its toe in y = 0, that goes down in the direction of x. The ratio is horizontal / vertical"""
    top = [[0.0, height], [extension * height, height], [(extension + ratio) * height, 0.0], [(2.0 * extension + ratio) * height, 0.0]]
    return {"layers" : [{"top" : top, **material}], "bottom" : -2.0 * height if bottom is None else bottom}


def _create_mesh(height, ratio, extension, depth, size, element="UPwSmallStrainElement2D6N"):
    """Triangles of six nodes in a slope with a base of a given depth"""
    model = KM.Model()
    model_part = model.CreateModelPart("soil", 2)
    for variable in (KM.DISPLACEMENT, KM.REACTION, KM.VELOCITY, KM.ACCELERATION, KM.WATER_PRESSURE, KM.REACTION_WATER_PRESSURE, Geo.DT_WATER_PRESSURE, KM.VOLUME_ACCELERATION,
                     Geo.TOTAL_DISPLACEMENT, Geo.INCREMENTAL_DISPLACEMENT, Geo.HYDRAULIC_DISCHARGE, Geo.HYDRAULIC_HEAD):
        model_part.AddNodalSolutionStepVariable(variable)
    properties = model_part.CreateNewProperties(1)
    length = (2.0 * extension + ratio) * height
    nx, ny = 2 * int(round(length / size)), 2 * int(round((height + depth) / size))
    ground = [[0.0, extension * height, (extension + ratio) * height, length], [height, height, 0.0, 0.0]]
    nodes = {}
    for i in range(nx + 1):
        x = length * i / nx
        for j in range(ny + 1): nodes[i, j] = model_part.CreateNewNode(len(nodes) + 1, x, -depth + (np.interp(x, *ground) + depth) * j / ny, 0.0)
    for i in range(0, nx, 2):
        for j in range(0, ny, 2):
            corner = lambda a, b: nodes[i + a, j + b].Id
            for triangle in (((0, 0), (2, 0), (0, 2)), ((2, 0), (2, 2), (0, 2))):
                middles = [((a[0] + b[0]) // 2, (a[1] + b[1]) // 2) for a, b in zip(triangle, triangle[1:] + triangle[:1])]
                model_part.CreateNewElement(element, model_part.NumberOfElements() + 1, [corner(*point) for point in triangle + tuple(middles)], properties)
    for variable, reaction in ((KM.DISPLACEMENT_X, KM.REACTION_X), (KM.DISPLACEMENT_Y, KM.REACTION_Y), (KM.DISPLACEMENT_Z, KM.REACTION_Z), (KM.WATER_PRESSURE, KM.REACTION_WATER_PRESSURE)):
        KM.VariableUtils().AddDof(variable, reaction, model_part)
    for (i, j), node in nodes.items():
        if i in (0, nx) or j == 0: node.Fix(KM.DISPLACEMENT_X)
        if j == 0: node.Fix(KM.DISPLACEMENT_Y)
        node.Fix(KM.WATER_PRESSURE)
    return model, model_part, nodes


class TestSlopeLimitEquilibrium(KratosUnittest.TestCase):
    def test_published_slopes(self):
        """Values of other programs or methods, with the differences that are usual between them"""
        angle = np.radians(36.87)
        cases = ((1.534, 0.01, _slope(4.5, 2.0, unit_weight=16.0, cohesion=5.0, friction_angle=20.0), {}),
                 (1.32, 0.02, _slope(15.0, 1.0 / np.tan(angle), unit_weight=19.62, cohesion=35.0, friction_angle=15.0), {"seismic_coefficient" : 0.025}),
                 (0.132, 0.004, _slope(25.0, 3.0, unit_weight=19.62, cohesion=25.0, friction_angle=30.0, pore_pressure_ratio=0.5), {"objective" : "critical_acceleration"}))
        for reference, tolerance, data, settings in cases:
            slope = LayeredSlope(data)
            values = {method : SlopeLimitEquilibrium(slope, {"method" : method, **settings}).SearchCircles().value for method in METHODS}
            self.assertAlmostEqual(values["bishop"], reference, delta=tolerance)
            self.assertLess(values["ordinary"], values["bishop"])
            # The methods with all the equations are close to Bishop
            self.assertAlmostEqual(values["spencer"] / values["bishop"], 1.0, delta=0.01 if reference > 1.0 else 0.05)
            self.assertAlmostEqual(values["morgenstern_price"] / values["spencer"], 1.0, delta=0.005)
        # A general surface is a little lower than the circle
        analysis = SlopeLimitEquilibrium(slope, {"method" : "morgenstern_price", "objective" : "critical_acceleration"})
        general = analysis.SearchGeneralSurfaces()
        self.assertTrue(0.95 * values["morgenstern_price"] < general.value < values["morgenstern_price"])
        self.assertAlmostEqual(general.value, 0.132, delta=0.003)

    def test_undrained_circle(self):
        """Without friction the factor is the quotient of moments, in all the methods"""
        height, cohesion, weight = 10.0, 30.0, 20.0
        slope = LayeredSlope(_slope(height, 1.0, unit_weight=weight, cohesion=cohesion))
        centre, radius = (38.0, 14.0), 17.0
        entry, exit = centre[0] - np.sqrt(radius**2 - 4.0**2), centre[0] + np.sqrt(radius**2 - 14.0**2)
        arc = radius * (np.arcsin((exit - centre[0]) / radius) + np.arcsin((centre[0] - entry) / radius))
        x = np.linspace(entry, exit, 200001)
        depth = slope.GetGround(x) - centre[1] + np.sqrt(radius**2 - (x - centre[0])**2)
        moment = -weight * np.sum(0.5 * (depth * (x - centre[0]))[1:] + 0.5 * (depth * (x - centre[0]))[:-1]) * (x[1] - x[0])
        reference = cohesion * arc * radius / moment
        for method in METHODS:
            result = SlopeLimitEquilibrium(slope, {"method" : method, "number_of_slices" : 200, "minimum_m_alpha" : 0.05}).CalculateCircle(centre, radius)
            self.assertAlmostEqual(result.value / reference, 1.0, delta=3.0e-3)
        # Stability number of Taylor for a deep base: F = 5.52 c / (g H) for any angle
        values = SlopeLimitEquilibrium(LayeredSlope(_slope(height, 1.0, 8.0, -80.0, unit_weight=weight, cohesion=cohesion)), {"number_of_entries" : 30, "number_of_exits" : 30}).SearchCircles()
        self.assertAlmostEqual(values.value * weight * height / cohesion, 5.52, delta=0.03)

    def test_plane(self):
        """A plane surface is a rigid wedge, with its exact solution"""
        weight, cohesion, friction = 20.0, 10.0, np.radians(25.0)
        slope = LayeredSlope(_slope(10.0, 1.0, unit_weight=weight, cohesion=cohesion, friction_angle=25.0))
        # From the toe (40, 0) to (25, 10)
        angle = np.arctan2(10.0, 15.0)
        area, length = 0.5 * 5.0 * 10.0, np.hypot(15.0, 10.0)
        # The slices have a limit in the crest
        for k in (0.0, 0.15):
            normal, tangential = weight * area * (np.cos(angle) - k * np.sin(angle)), weight * area * (np.sin(angle) + k * np.cos(angle))
            reference = (cohesion * length + normal * np.tan(friction)) / tangential
            for method in ("spencer", "morgenstern_price"):
                result = SlopeLimitEquilibrium(slope, {"method" : method, "seismic_coefficient" : k, "number_of_slices" : 45}).CalculateSurface([[25.0, 10.0], [40.0, 0.0]])
                self.assertAlmostEqual(result.value, reference, delta=1.0e-6)
        critical = (cohesion * length + weight * area * (np.cos(angle) * np.tan(friction) - np.sin(angle))) / (weight * area * (np.cos(angle) + np.sin(angle) * np.tan(friction)))
        self.assertAlmostEqual(SlopeLimitEquilibrium(slope, {"method" : "spencer", "objective" : "critical_acceleration", "number_of_slices" : 45}).CalculateSurface([[40.0, 0.0], [25.0, 10.0]]).value, critical, delta=1.0e-6)

    def test_equilibrium_of_slices(self):
        """The results fulfil the equations of each slice, and the seismic coefficient kc gives a factor of one"""
        slope = LayeredSlope({**_slope(10.0, 2.0, unit_weight=19.0, cohesion=8.0, friction_angle=28.0), "water_table" : [[0.0, 7.0], [30.0, 6.0], [50.0, 0.0], [80.0, 0.0]]})
        for method in METHODS:
            critical = SlopeLimitEquilibrium(slope, {"method" : method, "objective" : "critical_acceleration"}).SearchCircles()
            factor = SlopeLimitEquilibrium(slope, {"method" : method, "seismic_coefficient" : critical.value})
            self.assertAlmostEqual(factor.CalculateCircle(critical.centre, critical.radius).value, 1.0, delta=2.0e-3)
            # It is also the lowest one
            self.assertAlmostEqual(factor.SearchCircles().value, 1.0, delta=2.0e-3)
        k = 0.1
        result = SlopeLimitEquilibrium(slope, {"method" : "morgenstern_price", "seismic_coefficient" : k}).SearchCircles()
        data = result.slices
        x = np.linspace(0.0, 1.0, len(data["x"]) + 1)
        E = data["inter_slice_force"]
        X = result.inter_slice_factor * np.sin(np.pi * x) * E
        length = data["width"] / np.cos(data["angle"])
        shear = (data["cohesion"] * length + data["normal_force"] * data["tangent"]) / result.value
        normal = data["normal_force"] + data["pressure"] * length
        sine, cosine = np.sin(data["angle"]), np.cos(data["angle"])
        scale = data["weight"].sum()
        np.testing.assert_allclose(E[:-1] - E[1:] + k * data["weight"] + normal * sine - shear * cosine, 0.0, atol=1.0e-9 * scale)
        np.testing.assert_allclose(-data["weight"] - X[:-1] + X[1:] + normal * cosine + shear * sine, 0.0, atol=1.0e-9 * scale)
        self.assertAlmostEqual(E[-1] / scale, 0.0, delta=1.0e-7)
        # Moment about a fixed point of all the external forces. The normal forces are in the middle of the bases
        moment = (data["x"] * (normal * cosine + shear * sine - data["weight"]) - data["y"] * (normal * sine - shear * cosine) - k * data["weight"] * (data["y"] + data["height"])).sum()
        self.assertAlmostEqual(moment / (scale * 40.0), 0.0, delta=1.0e-7)

    def test_water(self):
        """The water table, the pore pressure of a mesh and the pore pressure ratio of the same water give the same factor"""
        # Water on the ground of all the slope: the vertical stress times this ratio is the hydrostatic pressure
        data = _slope(10.0, 3.0, unit_weight=20.0, cohesion=10.0, friction_angle=30.0)
        by_ratio = LayeredSlope({**data, "layers" : [{**data["layers"][0], "pore_pressure_ratio" : 0.4}]})
        by_table = LayeredSlope({**data, "water_table" : data["layers"][0]["top"], "water_unit_weight" : 8.0})
        values = [SlopeLimitEquilibrium(slope, {"method" : "bishop"}).SearchCircles() for slope in (by_ratio, by_table)]
        self.assertAlmostEqual(values[0].value, values[1].value, delta=1.0e-9)

        _, model_part, _ = _create_mesh(10.0, 3.0, 3.0, 20.0, 2.5)
        properties = model_part.GetProperties()[1]
        for variable, value in ((KM.KratosGlobals.GetVariable("DENSITY_SOLID"), 2000.0), (KM.POROSITY, 0.0), (KM.KratosGlobals.GetVariable("GEO_COHESION"), 10.0e3), (KM.KratosGlobals.GetVariable("GEO_FRICTION_ANGLE"), 30.0)): properties[variable] = value
        ground = lambda x: np.interp(x, [0.0, 30.0, 60.0, 90.0], [10.0, 10.0, 0.0, 0.0])
        for node in model_part.Nodes: node.SetSolutionStepValue(KM.WATER_PRESSURE, -8.0e3 * (ground(node.X) - node.Y))
        mesh = MeshSlope(model_part, KM.Parameters("""{"gravity" : 10.0}"""))
        for method in ("bishop", "spencer"):
            circle = SlopeLimitEquilibrium(mesh, {"method" : method}).CalculateCircle(values[0].centre, values[0].radius)
            reference = SlopeLimitEquilibrium(by_ratio, {"method" : method}).CalculateCircle(values[0].centre, values[0].radius)
            self.assertAlmostEqual(circle.value, reference.value, delta=1.0e-3)
        self.assertAlmostEqual(SlopeLimitEquilibrium(mesh, {"method" : "bishop"}).SearchCircles().value, values[0].value, delta=2.0e-3)
        # Without the pressure
        dry = SlopeLimitEquilibrium(MeshSlope(model_part, {"gravity" : 10.0, "pore_pressure" : False}), {"method" : "bishop"}).SearchCircles()
        self.assertAlmostEqual(dry.value, SlopeLimitEquilibrium(LayeredSlope(data), {"method" : "bishop"}).SearchCircles().value, delta=3.0e-3)

        with self.assertRaisesRegex(ValueError, "free water"): LayeredSlope({**data, "water_table" : [[0.0, 10.0], [90.0, 10.0]]})

    def test_suction(self):
        """A constant suction is a cohesion"""
        # The suction at a depth z under a water table at the depth of 10 m
        angle, exponent, entry = 15.0, 2.0, 50.0
        data = _slope(5.0, 1.5, unit_weight=18.0, cohesion=2.0, friction_angle=30.0)
        table = {"water_table" : [[0.0, -10.0], [40.0, -10.0]], "water_unit_weight" : 10.0}
        point = np.array([[16.0]]), np.array([[2.0]])
        suction = 120.0
        for parameters, strength in (({}, 2.0), ({"phi_b" : angle}, 2.0 + suction * np.tan(np.radians(angle))),
                                     ({"retention" : [entry, exponent]}, 2.0 + suction * (1.0 + (suction / entry)**exponent)**(1.0 / exponent - 1.0) * np.tan(np.radians(30.0)))):
            slope = LayeredSlope({**data, **table, "layers" : [{**data["layers"][0], **parameters}]})
            _, _, cohesion, _, pressure, _ = slope.Evaluate(*point)
            self.assertAlmostEqual(cohesion[0, 0], strength, delta=1.0e-9)
            self.assertEqual(pressure[0, 0], 0.0)
        factors = [SlopeLimitEquilibrium(LayeredSlope({**data, **table, "layers" : [{**data["layers"][0], **parameters}]})).SearchCircles().value for parameters in ({}, {"phi_b" : angle})]
        self.assertGreater(factors[1], 2.0 * factors[0])

    def test_weak_band(self):
        """Undrained slope 1:2 with a thin weak band parallel to it, flat in the base and that goes up at 45 degrees: the circles do not find the movement along the band"""
        height, size = 10.0, 0.4
        top = [[0.0, height], [2.0 * height, height], [4.0 * height, 0.0], [6.0 * height, 0.0]]
        upper = [[0.0, height], [8.0, height], [36.0, -4.0], [49.0, -4.0], [53.0, 0.0], [60.0, 0.0]]
        lower = [[0.0, height - 1.0e-9], [8.0 - 2.0 * size, height], [36.0 - size, -4.0 - size], [49.0 + size, -4.0 - size], [53.0 + 2.0 * size, 0.0], [60.0, 0.0]]
        strong, weak = {"unit_weight" : 20.0, "cohesion" : 0.25 * 20.0 * height}, {"unit_weight" : 20.0, "cohesion" : 0.05 * 20.0 * height}
        slope = LayeredSlope({"layers" : [{"top" : top, **strong}, {"top" : upper, **weak}, {"top" : lower, **strong}], "bottom" : -height})
        analysis = SlopeLimitEquilibrium(slope, {"method" : "spencer"})
        circle = analysis.SearchCircles()
        general = analysis.SearchGeneralSurfaces(circle, maximum_iterations=150)
        self.assertGreater(circle.value, 1.2)
        # With finite elements, Griffiths and Lane have 0.5 in a similar slope
        self.assertAlmostEqual(general.value, 0.5, delta=0.03)
        # A slope to the other side gives the same
        mirror = lambda line: [[60.0 - x, y] for x, y in line[::-1]]
        other = LayeredSlope({"layers" : [{"top" : mirror(top), **strong}, {"top" : mirror(upper), **weak}, {"top" : mirror(lower), **strong}], "bottom" : -height})
        points = general.points.copy()
        points[:, 0] = 60.0 - points[:, 0]
        self.assertAlmostEqual(SlopeLimitEquilibrium(other, {"method" : "spencer", "number_of_slices" : 300}).CalculateSurface(points).value,
                               SlopeLimitEquilibrium(slope, {"method" : "spencer", "number_of_slices" : 300}).CalculateSurface(general.points).value, delta=1.0e-6)
        self.assertAlmostEqual(SlopeLimitEquilibrium(other, {"method" : "spencer"}).SearchCircles().value, circle.value, delta=5.0e-3)

    def test_strength_reduction(self):
        """Finite elements with reduced strength from the result of the slices, in the same mesh: both safety factors are equal within 3 %"""
        if not CheckIfApplicationsAvailable("LinearSolversApplication", "ConstitutiveLawsApplication"): self.skipTest("It needs the LinearSolversApplication and the ConstitutiveLawsApplication")
        import KratosMultiphysics.ConstitutiveLawsApplication
        import KratosMultiphysics.LinearSolversApplication as LinearSolvers
        model, model_part, _ = _create_mesh(4.5, 2.0, 1.5, 2.25, 0.75)
        properties = model_part.GetProperties()[1]
        for name, value in {"DENSITY_SOLID" : 1600.0, "DENSITY_WATER" : 1000.0, "POROSITY" : 0.0, "BULK_MODULUS_SOLID" : 1.0e12, "BULK_MODULUS_FLUID" : 2.0e9, "DYNAMIC_VISCOSITY" : 1.0e-3, "BIOT_COEFFICIENT" : 1.0,
                            "PERMEABILITY_XX" : 1.0e-12, "PERMEABILITY_YY" : 1.0e-12, "PERMEABILITY_XY" : 0.0, "YOUNG_MODULUS" : 3.0e7, "POISSON_RATIO" : 0.3, "COHESION" : 5.0e3, "FRICTION_ANGLE" : 20.0, "DILATANCY_ANGLE" : 0.0,
                            "SATURATED_SATURATION" : 1.0}.items():
            properties[KM.KratosGlobals.GetVariable(name)] = value
        properties[KM.KratosGlobals.GetVariable("RETENTION_LAW")] = "SaturatedLaw"
        properties[KM.KratosGlobals.GetVariable("GEO_DRAINAGE_TYPE")] = "CONSTANT_PW_FIELD"
        properties[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw("GeoSolidLawAdapterPlaneStrain2D").Create(
            KM.Parameters("""{"name" : "GeoSolidLawAdapterPlaneStrain2D", "base_law" : "SmallStrainImplicitMohrCoulomb3DLaw"}"""))
        slices = SlopeLimitEquilibrium(MeshSlope(model_part, {"gravity" : 10.0}), {"method" : "bishop"}).SearchCircles().value
        self.assertAlmostEqual(slices, 1.534, delta=0.02)

        process = Geo.ApplyCPhiReductionProcess(model, KM.Parameters("""{"model_part_name" : "soil", "initial_safety_factor" : %f, "initial_increment" : 0.02}""" % (0.9 * slices)))
        model_part.ProcessInfo[Geo.VELOCITY_COEFFICIENT] = model_part.ProcessInfo[Geo.DT_PRESSURE_COEFFICIENT] = 1.0
        strategy = KM.LineSearchStrategy(model_part, Geo.BackwardEulerQuasistaticUPwScheme(), KM.ResidualCriteria(1.0e-4, 1.0e-3), KM.ResidualBasedBlockBuilderAndSolver(LinearSolvers.SparseLUSolver()),
            KM.Parameters("""{"max_iteration" : 40, "compute_reactions" : true, "reform_dofs_at_each_step" : false, "move_mesh_flag" : false, "max_line_search_iterations" : 10, "min_alpha" : 1.0e-3,
            "line_search_tolerance" : 0.3}"""))
        strategy.SetEchoLevel(0)
        strategy.Initialize()

        def solve():
            strategy.InitializeSolutionStep()
            strategy.Predict()
            is_converged = strategy.SolveSolutionStep()
            if is_converged: strategy.FinalizeSolutionStep()
            return is_converged

        # Gravity with the full strength
        for part in np.linspace(0.25, 1.0, 4):
            model_part.CloneTimeStep(part)
            for node in model_part.Nodes: node.SetSolutionStepValue(KM.VOLUME_ACCELERATION, [0.0, -10.0 * part, 0.0])
            self.assertTrue(solve())

        model_part.ProcessInfo[KM.KratosGlobals.GetVariable("NUMBER_OF_CYCLES")] = 1
        attempts = 0
        with self.assertRaisesRegex(RuntimeError, "Final safety"):
            for _ in range(60):
                if model_part.ProcessInfo[KM.KratosGlobals.GetVariable("NUMBER_OF_CYCLES")] == 1: model_part.CloneTimeStep(model_part.ProcessInfo[KM.TIME] + 1.0)
                process.ExecuteInitializeSolutionStep()
                attempts += 1
                if solve():
                    process.ExecuteFinalizeSolutionStep()
                    model_part.ProcessInfo[KM.KratosGlobals.GetVariable("NUMBER_OF_CYCLES")] = 1
                else:
                    model_part.ProcessInfo[KM.KratosGlobals.GetVariable("NUMBER_OF_CYCLES")] += 1
                    model_part.OverwriteSolutionStepData(1, 0)
        self.assertAlmostEqual(process.GetSafetyFactor() / slices, 1.0, delta=0.03)
        self.assertLess(attempts, 20)

    def test_wrong_settings_and_plot(self):
        data = _slope(10.0, 2.0, unit_weight=19.0, cohesion=8.0, friction_angle=28.0)
        slope = LayeredSlope(KM.Parameters("""{"layers" : [{"top" : [[0, 10], [30, 10], [50, 0], [80, 0]], "unit_weight" : 19.0, "cohesion" : 8.0, "friction_angle" : 28.0}], "bottom" : -20.0}"""))
        result = SlopeLimitEquilibrium(slope).SearchCircles()
        self.assertAlmostEqual(result.value, SlopeLimitEquilibrium(LayeredSlope(data)).SearchCircles().value, delta=1.0e-12)
        # The scan has all the circles
        self.assertEqual(len(result.scan), 24 * 24 * 16)
        self.assertLessEqual(result.value, result.scan[:, 3].min())
        for settings, message in (({"method" : "other"}, "unknown method"), ({"slices" : 3}, "unknown settings"), ({"objective" : "other"}, "unknown objective")):
            with self.assertRaisesRegex(ValueError, message): SlopeLimitEquilibrium(slope, settings)
        with self.assertRaisesRegex(ValueError, "general surfaces"): SlopeLimitEquilibrium(slope).SearchGeneralSurfaces(result)
        with self.assertRaisesRegex(ValueError, "direction"): SlopeLimitEquilibrium(LayeredSlope({"layers" : [{"top" : [[0, 0], [5, 3], [10, 0]], "unit_weight" : 19.0}]}))
        with self.assertRaisesRegex(ValueError, "parameter"): LayeredSlope({"layers" : [{"top" : [[0, 1], [5, 0]], "unit_weight" : 19.0, "friction" : 3.0}]})
        try:
            import matplotlib
        except ImportError:
            return
        name = "slope_limit_equilibrium.png"
        self.addCleanup(DeleteFileIfExisting, name)
        SlopeLimitEquilibrium(slope).Plot(result, name)
        self.assertTrue(os.path.exists(name))


if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
