import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.LinearSolversApplication as LinearSolvers
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite
from constitutive_law_test_utilities import CreateModelPart, CreateStrategy, IntegrationPoint, NewtonResiduals
from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis
from test_critical_state_laws import _run, _isotropic, _settings

# MPa
ROCK = {"YOUNG_MODULUS" : 10000.0, "POISSON_RATIO" : 0.25, "UNIAXIAL_COMPRESSIVE_STRENGTH" : 50.0, "HOEK_BROWN_MI" : 10.0, "GEOLOGICAL_STRENGTH_INDEX" : 50.0, "HOEK_BROWN_DILATION_RATIO" : 1.0}
SOIL = {"YOUNG_MODULUS" : 100.0, "POISSON_RATIO" : 0.3, "COHESION" : 0.02, "FRICTION_ANGLE" : 30.0, "DILATANCY_ANGLE" : 10.0}
HB, MC, SMOOTH = ("SmallStrainImplicit%s3DLaw" % name for name in ("HoekBrown", "MohrCoulomb", "SmoothMohrCoulomb"))


def _hoek_brown_parameters(index, intact=10.0, disturbance=0.0):
    return intact * math.exp((index - 100.0) / (28.0 - 14.0 * disturbance)), math.exp((index - 100.0) / (9.0 - 3.0 * disturbance)), 0.5 + (math.exp(-index / 15.0) - math.exp(-20.0 / 3.0)) / 6.0


def _hoek_brown_strength(s3, parameters, strength=50.0):
    m, s, a = parameters
    return s3 + strength * (m * s3 / strength + s)**a


def _principal(stress):
    """Compressions, from the largest one"""
    xx, yy, zz, xy, yz, xz = stress
    return -np.linalg.eigvalsh([[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]])


def _triaxial(law, parameters, confinement, axial_strain, steps=100):
    """Triaxial test. In the edge of the surface the stresses do not give how the plastic strain is divided between the lateral directions, so their strains are made equal"""
    settings = _settings(law, parameters, _isotropic(confinement), {"ZZ" : ("strain", axial_strain), "XY" : ("strain", 0.0), "YZ" : ("strain", 0.0), "XZ" : ("strain", 0.0)}, steps)
    settings["controls"].RemoveValue("YY")
    settings["linear_conditions"].AddValue("YY", KM.Parameters("""{"strain_factors" : [-1.0, 1.0, 0.0, 0.0, 0.0, 0.0], "value" : 0.0}"""))
    results = MaterialPointAnalysis(settings).Run()
    return np.array(results["STRAIN"]), np.array(results["CAUCHY_STRESS_VECTOR"])


def _json(parameters):
    return "{" + ", ".join('"%s" : %r' % item for item in parameters.items()) + "}"


class TestPrincipalStressLaws(KratosUnittest.TestCase):

    def test_hoek_brown_strength(self):
        m, s, a = _hoek_brown_parameters(50.0)
        self.assertAlmostEqual(m, 1.6768, 4)
        self.assertAlmostEqual(s, 0.003866, 6)
        self.assertAlmostEqual(a, 0.50573, 5)
        for confinement in (0.0, 1.0, 5.0, 20.0):
            stress = _triaxial(HB, ROCK, confinement, -0.02)[1]
            expected = _hoek_brown_strength(confinement, (m, s, a))
            self.assertAlmostEqual(-stress[-1, 2] / expected, 1.0, 9)
            if confinement == 5.0: self.assertAlmostEqual(-stress[-1, 2], 25.50, 2)
        # Extension: the axial stress is the smallest compression
        stress = _triaxial(HB, ROCK, 20.0, 0.02)[1]
        self.assertAlmostEqual(_hoek_brown_strength(-stress[-1, 2], (m, s, a)) / 20.0, 1.0, 9)
        # Tension, where the apex is the strength
        stress = _run(HB, ROCK, _isotropic(0.0), {name : ("strain", 0.001) for name in ("XX", "YY", "ZZ")}, 4)[1]
        np.testing.assert_allclose(stress[-1, :3], s * 50.0 / m, rtol=1.0e-9)
        # The parameters can also be given directly, and the disturbance changes them
        direct = {key : value for key, value in ROCK.items() if key not in ("HOEK_BROWN_MI", "GEOLOGICAL_STRENGTH_INDEX")}
        direct.update(HOEK_BROWN_MB=2.0, HOEK_BROWN_S=0.01, HOEK_BROWN_A=0.55)
        self.assertAlmostEqual(-_triaxial(HB, direct, 3.0, -0.02)[1][-1, 2], _hoek_brown_strength(3.0, (2.0, 0.01, 0.55)), 8)
        disturbed = dict(ROCK, DISTURBANCE_FACTOR=0.7)
        self.assertAlmostEqual(-_triaxial(HB, disturbed, 3.0, -0.02)[1][-1, 2], _hoek_brown_strength(3.0, _hoek_brown_parameters(50.0, 10.0, 0.7)), 8)

    def test_dilatancy(self):
        """Quotient of the plastic strains in triaxial compression"""
        slope = 1.0 + (lambda m, s, a: a * m * (m * 5.0 / 50.0 + s)**(a - 1.0))(*_hoek_brown_parameters(50.0))
        angle = {key : value for key, value in ROCK.items() if key != "HOEK_BROWN_DILATION_RATIO"}
        for law, parameters, ratio in ((HB, ROCK, slope), (HB, dict(angle, DILATANCY_ANGLE=20.0), (1.0 + math.sin(math.radians(20.0))) / (1.0 - math.sin(math.radians(20.0)))),
                                       (MC, SOIL, (1.0 + math.sin(math.radians(10.0))) / (1.0 - math.sin(math.radians(10.0))))):
            confinement = 5.0 if law == HB else 0.1
            strain = _triaxial(law, parameters, confinement, -0.04)[0]
            increment = strain[-1] - strain[-10]
            self.assertAlmostEqual(-2.0 * increment[0] / increment[2], ratio, 8)

    def test_mohr_coulomb_strength(self):
        sine = math.sin(math.radians(30.0))
        factor = (1.0 + sine) / (1.0 - sine)
        for confinement in (0.01, 0.1, 1.0):
            expected = factor * confinement + 2.0 * 0.02 * math.sqrt(factor)
            exact = -_triaxial(MC, SOIL, confinement, -0.3)[1][-1, 2]
            self.assertAlmostEqual(exact / expected, 1.0, 9)
            smooth = -_triaxial(SMOOTH, SOIL, confinement, -0.3)[1][-1, 2]
            self.assertLess(smooth, exact)
            # The edge has the largest distance
            self.assertGreater(smooth, 0.93 * exact)
            tight = dict(SOIL, LODE_ROUNDING_ANGLE=29.5, APEX_ROUNDING=0.001)
            self.assertAlmostEqual(-_triaxial(SMOOTH, tight, confinement, -0.3)[1][-1, 2] / expected, 1.0, delta=0.006)
        # Without friction, the criterion of Tresca
        clay = dict(SOIL, FRICTION_ANGLE=0.0, DILATANCY_ANGLE=0.0)
        self.assertAlmostEqual(-_triaxial(MC, clay, 0.1, -0.1)[1][-1, 2], 0.14, 9)
        for law in (MC, SMOOTH): # Apex without dilatancy
            stress = _run(law, dict(SOIL, DILATANCY_ANGLE=0.0), _isotropic(0.0), {name : ("strain", 0.01) for name in ("XX", "YY", "ZZ")}, 4)[1]
            np.testing.assert_allclose(stress[-1, :3], 0.02 / math.tan(math.radians(30.0)) * (0.95 if law == SMOOTH else 1.0), rtol=1.0e-8)

    def test_random_strains(self):
        """From any strain the stress ends on the surface with the principal directions of the strain, and the tangent is the derivative"""
        generator = np.random.default_rng(3)
        sine, cosine = math.sin(math.radians(30.0)), math.cos(math.radians(30.0))
        m, s, a = _hoek_brown_parameters(50.0)
        def mohr_coulomb(c): return (c[0] - c[2] - (c[0] + c[2]) * sine) / (2.0 * 0.02 * cosine) - 1.0
        surfaces = {HB : lambda c: (c[0] - c[2]) / 50.0 - (max(m * c[2] / 50.0 + s, 0.0))**a, MC : mohr_coulomb, SMOOTH : mohr_coulomb}
        regions = {HB : set(), MC : set()}
        for law, parameters, size in ((HB, ROCK, 0.01), (HB, dict(ROCK, HOEK_BROWN_DILATION_RATIO=0.3), 0.01), (HB, dict(ROCK, RESIDUAL_GEOLOGICAL_STRENGTH_INDEX=35.0, SOFTENING_PLASTIC_STRAIN=0.05), 0.01), (MC, SOIL, 0.01),
                                      (MC, dict(SOIL, DILATANCY_ANGLE=30.0), 0.01), (SMOOTH, SOIL, 0.01), (SMOOTH, dict(SOIL, DILATANCY_ANGLE=0.0), 0.01)):
            point = IntegrationPoint(law, _json(parameters))
            softens = "SOFTENING_PLASTIC_STRAIN" in parameters
            for trial in range(150):
                strain = size * generator.normal(size=6)
                strain[:3] -= size * generator.choice((0.0, 0.5, 2.0))
                stress, tangent = point.Call(strain=strain)
                c = _principal(stress)
                value = surfaces[law](c)
                if law == SMOOTH: self.assertLess(value, 1.0e-9)
                else:
                    self.assertLess(value, 1.0e-7)
                    shear_modulus = 0.5 * parameters["YOUNG_MODULUS"] / (1.0 + parameters["POISSON_RATIO"])
                    is_plastic = abs(stress[3:] - shear_modulus * strain[3:]).max() > 1.0e-9 * shear_modulus * size
                    if is_plastic and not softens: self.assertGreater(value, -1.0e-7, msg=str(c))
                    if not is_plastic: continue
                if law in regions: regions[law].add((bool(c[0] - c[1] < 1.0e-7 * abs(c[0])), bool(c[1] - c[2] < 1.0e-7 * abs(c[0]))))
                S = np.array([[stress[0], stress[3], stress[5]], [stress[3], stress[1], stress[4]], [stress[5], stress[4], stress[2]]])
                E = np.array([[strain[0], strain[3] / 2, strain[5] / 2], [strain[3] / 2, strain[1], strain[4] / 2], [strain[5] / 2, strain[4] / 2, strain[2]]])
                self.assertLess(np.abs(S @ E - E @ S).max(), 1.0e-9 * np.abs(S).max() * np.abs(E).max() + 1.0e-14)
                numeric = np.empty((6, 6))
                h = 1.0e-7 * size
                for j in range(6):
                    values = []
                    for sign in (1.0, -1.0):
                        perturbed = strain.copy()
                        perturbed[j] += sign * h
                        values.append(point.Call(strain=perturbed)[0])
                    numeric[:, j] = (values[0] - values[1]) / (2.0 * h)
                self.assertLess(np.abs(numeric - tangent).max(), 1.0e-4 * parameters["YOUNG_MODULUS"], msg="%s %s %s" % (law, parameters, strain))
        for found in regions.values(): self.assertEqual(len(found), 4)

    def test_smooth_surface_distance(self):
        """In the whole surface: inside of the exact one, and near it"""
        sine, cosine = math.sin(math.radians(30.0)), math.cos(math.radians(30.0))
        point = IntegrationPoint(SMOOTH, _json(SOIL))
        tight = IntegrationPoint(SMOOTH, _json(dict(SOIL, LODE_ROUNDING_ANGLE=29.0, APEX_ROUNDING=0.01)))
        distances, tight_distances = [], []
        for angle in np.linspace(0.0, math.pi / 3.0, 41):
            deviator = np.array([math.cos(angle), math.cos(angle - 2.0 * math.pi / 3.0), math.cos(angle + 2.0 * math.pi / 3.0)])
            for p, values in ((point, distances), (tight, tight_distances)):
                strain = np.concatenate((0.03 * deviator - 0.01, np.zeros(3)))
                c = np.sort(-p.Call(strain=strain)[0][:3])[::-1]
                values.append(((c[0] + c[2]) * sine + 2.0 * 0.02 * cosine) / (c[0] - c[2]) - 1.0)
        self.assertGreater(min(distances), 0.0)
        self.assertLess(max(distances), 0.07)
        self.assertLess(max(tight_distances), 0.02)

    def test_robustness(self):
        cases = [("HoekBrown", ROCK, 0.02), ("HoekBrown", dict(ROCK, RESIDUAL_GEOLOGICAL_STRENGTH_INDEX=40.0, SOFTENING_PLASTIC_STRAIN=0.05), 0.02), ("HoekBrown", dict(ROCK, STRENGTH_REDUCTION_FACTOR=1.3), 0.02),
                 ("MohrCoulomb", SOIL, 0.05), ("SmoothMohrCoulomb", SOIL, 0.05)]
        for model, parameters, size in cases:
            for hypothesis in ("3D", "Axisymmetric2D", "PlaneStrain2D"):
                name = "SmallStrainImplicit%s%sLaw" % (model, hypothesis)
                settings = KM.Parameters("""{"analysis" : {"material_parameters" : {}, "time_steps" : {"number_of_steps" : 40}, "controls" : {}},
                    "optional_parameters" : ["DISTURBANCE_FACTOR", "STRENGTH_REDUCTION_FACTOR", "HOEK_BROWN_DILATION_RATIO", "SOFTENING_PLASTIC_STRAIN", "RESIDUAL_GEOLOGICAL_STRENGTH_INDEX"]}""")
                settings["analysis"].AddString("constitutive_law", name)
                for key, value in parameters.items(): settings["analysis"]["material_parameters"].AddDouble(key, value)
                for component, factors in (("XX", (0.3, 0.1)), ("YY", (-0.5, -1.0)), ("XY", (0.2, 0.7)), ("ZZ", (0.0, 0.0))):
                    if component == "ZZ" and hypothesis == "PlaneStrain2D": continue
                    settings["analysis"]["controls"].AddValue(component, KM.Parameters("""{"type" : "strain", "table" : %s}""" % [[0.0, 0.0], [0.5, factors[0] * size], [1.0, factors[1] * size]]))
                for result in RunLawRobustnessSuite(settings).values():
                    with self.subTest(law=name, check=result.name):
                        self.assertTrue(result.passed, msg=str(result))

    def test_strength_reduction(self):
        """The Mohr envelope is divided by the factor"""
        factor = 1.5
        # Mohr-Coulomb has a closed solution
        reduced = math.atan(math.tan(math.radians(30.0)) / factor)
        slope = (1.0 + math.sin(reduced)) / (1.0 - math.sin(reduced))
        for law in (MC, SMOOTH):
            parameters = dict(SOIL, DILATANCY_ANGLE=0.0)
            equivalent = dict(parameters, COHESION=0.02 / factor, FRICTION_ANGLE=math.degrees(reduced))
            stresses = [_run(law, values, _isotropic(0.1), {"XX" : ("strain", 0.03), "YY" : ("strain", 0.01), "ZZ" : ("strain", -0.1), "XY" : ("strain", 0.02)})[1][-1] for values in (dict(parameters, STRENGTH_REDUCTION_FACTOR=factor), equivalent)]
            np.testing.assert_allclose(stresses[0], stresses[1], rtol=1.0e-10, atol=1.0e-12)
        self.assertAlmostEqual(-_triaxial(MC, dict(SOIL, STRENGTH_REDUCTION_FACTOR=factor), 0.1, -0.1)[1][-1, 2], 0.1 * slope + 0.04 / factor * math.sqrt(slope), 9)

        # Hoek-Brown: for each normal stress, the envelope is the largest shear stress of all the circles
        parameters = _hoek_brown_parameters(50.0)
        s3 = np.linspace(-0.1, 60.0, 400001)
        s1 = _hoek_brown_strength(np.maximum(s3, -parameters[1] * 50.0 / parameters[0]), parameters)
        for factor in (0.8, 1.3, 2.0):
            rock = dict(ROCK, STRENGTH_REDUCTION_FACTOR=factor)
            for confinement in (0.5, 5.0):
                stress = _triaxial(HB, rock, confinement, -0.03)[1][-1]
                centre, radius = 0.5 * (confinement - stress[2]), 0.5 * (-stress[2] - confinement)
                # The circle touches the reduced envelope: the largest quotient of its shear stress and the original strength is 1 / F
                quotients = []
                for angle in np.linspace(0.05, 1.5, 300):
                    normal, shear = centre - radius * math.sin(angle), radius * math.cos(angle)
                    squares = (0.5 * (s1 - s3))**2 - (normal - 0.5 * (s1 + s3))**2
                    quotients.append(shear / math.sqrt(squares.max()))
                self.assertAlmostEqual(max(quotients) * factor, 1.0, 3)
            self.assertTrue(KM.KratosGlobals.GetConstitutiveLaw(HB).Clone().Has(KM.KratosGlobals.GetVariable("STRENGTH_REDUCTION_FACTOR")))

    def test_tunnel(self):
        """Excavation of a circular tunnel with isotropic initial stress: convergence and radius of the plastic zone"""
        rock = {"YOUNG_MODULUS" : 5700.0, "POISSON_RATIO" : 0.3, "UNIAXIAL_COMPRESSIVE_STRENGTH" : 30.0, "HOEK_BROWN_MB" : 1.7, "HOEK_BROWN_S" : 0.0039, "HOEK_BROWN_A" : 0.55, "DILATANCY_ANGLE" : 10.0}
        initial, radius, number = 15.0, 5.0, 160
        shear_modulus, m, s, a = 5700.0 / 2.6, 1.7, 0.0039, 0.55

        # Reference solution: equilibrium in the plastic zone, and the plastic strains without axial component
        def strength(stress): return 30.0 * (m * stress / 30.0 + s)**a
        lower, upper = 0.0, initial
        for _ in range(100):
            critical = 0.5 * (lower + upper)
            lower, upper = (critical, upper) if 2.0 * critical + strength(critical) < 2.0 * initial else (lower, critical)
        def convergence(pressure):
            if pressure >= critical: return radius * (initial - pressure) / (2.0 * shear_modulus), radius
            def primitive(stress): return (m * stress / 30.0 + s)**(1.0 - a) / ((1.0 - a) * m)
            plastic_radius = radius * math.exp(primitive(critical) - primitive(pressure))
            r = np.linspace(radius, plastic_radius, 20001)
            radial = ((((1.0 - a) * m * (np.log(r / radius) + primitive(pressure)))**(1.0 / (1.0 - a))) - s) * 30.0 / m
            hoop = radial + strength(radial)
            # Elastic strains from the initial state, in plane strain and positive in extension
            strain_r, strain_t = (-((1.0 - 0.3) * (x - initial) - 0.3 * (y - initial)) / (2.0 * shear_modulus) for x, y in ((radial, hoop), (hoop, radial)))
            factor = (1.0 + math.sin(math.radians(10.0))) / (1.0 - math.sin(math.radians(10.0)))
            values = r**factor * (strain_r + factor * strain_t)
            integral = np.sum(0.5 * (values[1:] + values[:-1])) * (r[1] - r[0])
            boundary = plastic_radius * (initial - critical) / (2.0 * shear_modulus)
            return (plastic_radius**factor * boundary + integral) / radius**factor, plastic_radius

        x = radius * 60.0**(np.linspace(0.0, 1.0, number + 1))
        nodes = [(r, z) for r in x for z in (0.0, 0.1)]
        _, model_part = CreateModelPart(2, nodes, "AxisymSmallDisplacementElement2D4N", [(2 * i + 1, 2 * i + 3, 2 * i + 4, 2 * i + 2) for i in range(number)], "SmallStrainImplicitHoekBrownAxisymmetric2DLaw", _json(rock))
        for node in model_part.Nodes:
            node.Fix(KM.DISPLACEMENT_Y)
            if node.Id in (1, 2, 2 * number + 1, 2 * number + 2): model_part.CreateNewCondition("PointLoadCondition2D1N", node.Id, [node.Id], model_part.Properties[1])
        strategy = CreateStrategy(model_part)
        KM.SetInitialStateProcess2D(model_part, KM.Vector([0.0] * 4), KM.Vector([-initial] * 3 + [0.0]), KM.Matrix(2, 2, 0.0)).ExecuteInitializeSolutionStep()
        for step, pressure in enumerate((15.0, 10.0, 7.0, 5.0, 4.0, 3.0, 2.0, 1.5, 1.0)):
            model_part.CloneTimeStep(float(step + 1))
            for i, sign, value in ((0, 1.0, pressure), (number, -1.0, initial)):
                for j in (1, 2): model_part.GetNode(2 * i + j).SetSolutionStepValue(SMA.POINT_LOAD_X, sign * value * 2.0 * math.pi * x[i] * 0.05)
            strategy.InitializeSolutionStep()
            strategy.Predict()
            residuals = NewtonResiduals(strategy, model_part, 20, 1.0e-7)
            self.assertLess(residuals[-1], 1.0e-6)
            strategy.FinalizeSolutionStep()
            expected, plastic_radius = convergence(pressure)
            if step == 0: self.assertLess(abs(model_part.GetNode(1).GetSolutionStepValue(KM.DISPLACEMENT_X)), 1.0e-10)
            else: self.assertAlmostEqual(-model_part.GetNode(1).GetSolutionStepValue(KM.DISPLACEMENT_X) / expected, 1.0, delta=0.005)
            strains = [max(element.CalculateOnIntegrationPoints(KM.KratosGlobals.GetVariable("EQUIVALENT_PLASTIC_STRAIN"), model_part.ProcessInfo)) for element in model_part.Elements]
            computed = max([x[i + 1] for i in range(number) if strains[i] > 0.0], default=radius)
            self.assertAlmostEqual(computed / plastic_radius, 1.0, delta=0.03)
        self.assertGreater(plastic_radius, 1.5 * radius)
        self.assertLess(len(residuals), 10)

    def _solve_slope(self, law, parameters, ratio, unit_weight, factors):
        """Slope with a height of 10 m on a rigid base. Returns for which strength reduction factors there is equilibrium"""
        height, nx, ny = 10.0, 12, 8
        nodes, ids = [], {}
        for j in range(2 * ny + 1):
            for i in range(2 * nx + 1):
                if i % 2 and j % 2: continue
                y = height * j / (2 * ny)
                ids[i, j] = len(nodes) + 1
                nodes.append((ratio * y + ((ratio + 1.5) * height - ratio * y) * (i / (2 * nx))**1.3, y))
        elements = [[ids[i + a, j + b] for a, b in ((0, 0), (2, 0), (2, 2), (0, 2), (1, 0), (2, 1), (1, 2), (0, 1))] for j in range(0, 2 * ny, 2) for i in range(0, 2 * nx, 2)]
        _, model_part = CreateModelPart(2, nodes, "SmallDisplacementElement2D8N", elements, law, _json(dict(parameters, DENSITY=1.0)))
        for (i, j), node in ids.items():
            if j == 0: model_part.GetNode(node).Fix(KM.DISPLACEMENT_Y)
            if j == 0 or i == 2 * nx: model_part.GetNode(node).Fix(KM.DISPLACEMENT_X)
        model_part.ProcessInfo[KM.KratosGlobals.GetVariable("LOCAL_INTEGRATION_FAILURE_ALLOWED")] = True
        strategy = KM.LineSearchStrategy(model_part, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.ResidualCriteria(1.0e-6, 1.0e-3),
            KM.ResidualBasedBlockBuilderAndSolver(LinearSolvers.SparseLUSolver()), 60, True, False, False)
        strategy.Initialize()
        converged = {}
        for step, (factor, gravity) in enumerate([(factors[0], value) for value in (0.25, 0.5, 0.75)] + [(value, 1.0) for value in factors]):
            model_part.GetProperties(1)[KM.KratosGlobals.GetVariable("STRENGTH_REDUCTION_FACTOR")] = factor
            model_part.CloneTimeStep(step + 1.0)
            for node in model_part.Nodes: node.SetSolutionStepValue(KM.VOLUME_ACCELERATION_Y, -unit_weight * gravity)
            strategy.InitializeSolutionStep()
            strategy.Predict()
            converged[factor] = strategy.SolveSolutionStep()
            if not converged[factor]: break
            strategy.FinalizeSolutionStep()
        return converged

    def test_slope(self):
        """Safety factor as the largest strength reduction with equilibrium. The method of Bishop, with the circles through the toe, gives 1.41 and 1.16 (with the tangent to the curved envelope)"""
        soil = {"YOUNG_MODULUS" : 1.0e5, "POISSON_RATIO" : 0.3, "COHESION" : 10.0, "FRICTION_ANGLE" : 20.0, "DILATANCY_ANGLE" : 0.0}
        for law in ("SmallStrainImplicitMohrCoulombPlaneStrain2DLaw", "SmallStrainImplicitSmoothMohrCoulombPlaneStrain2DLaw"):
            self.assertEqual(self._solve_slope(law, soil, 2.0, 20.0, [1.0, 1.1, 1.2, 1.25, 1.3, 1.35, 1.37, 1.45]), {1.0 : True, 1.1 : True, 1.2 : True, 1.25 : True, 1.3 : True, 1.35 : True, 1.37 : True, 1.45 : False})
        rock = {"YOUNG_MODULUS" : 5.0e6, "POISSON_RATIO" : 0.3, "UNIAXIAL_COMPRESSIVE_STRENGTH" : 30000.0, "HOEK_BROWN_MI" : 2.0, "GEOLOGICAL_STRENGTH_INDEX" : 5.0, "HOEK_BROWN_DILATION_RATIO" : 1.0}
        self.assertEqual(self._solve_slope("SmallStrainImplicitHoekBrownPlaneStrain2DLaw", rock, 1.0, 25.0, [0.9, 1.0, 1.1, 1.14, 1.22]), {0.9 : True, 1.0 : True, 1.1 : True, 1.14 : True, 1.22 : False})

    def test_softening_energy(self):
        """Shear of a layer of soil under a vertical load, where one element is weaker. The dissipation does not depend on the mesh"""
        energies, length, steps = {}, 3.0, 80
        for regularised in (True, False):
            for elements in (3, 9):
                nodes = [(x, y, length * k / elements) for k in range(elements + 1) for x, y in ((0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0))]
                parameters = {"YOUNG_MODULUS" : 10000.0, "POISSON_RATIO" : 0.25, "COHESION" : 5.0, "FRICTION_ANGLE" : 0.0, "DILATANCY_ANGLE" : 0.0, "RESIDUAL_COHESION" : 1.0, "SOFTENING_PLASTIC_STRAIN" : 0.02}
                # The size of these elements is not the one in the direction of the band
                if regularised: parameters.update(SOFTENING_REFERENCE_LENGTH=1.0, REGULARIZATION_LENGTH=length / elements)
                _, model_part = CreateModelPart(3, nodes, "SmallDisplacementElement3D8N", [[4 * k + i for i in range(1, 9)] for k in range(elements)], MC, _json(parameters))
                weak = model_part.CreateNewProperties(2)
                for name in parameters: weak[KM.KratosGlobals.GetVariable(name)] = parameters[name] * (0.95 if name == "COHESION" else 1.0)
                weak[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw(MC).Clone()
                model_part.GetElement(elements // 2 + 1).Properties = weak
                for node in model_part.Nodes:
                    node.Fix(KM.DISPLACEMENT_Y)
                    if node.Z0 == 0.0: node.Fix(KM.DISPLACEMENT_Z)
                    if node.Z0 in (0.0, length): node.Fix(KM.DISPLACEMENT_X)
                    if node.Z0 == length:
                        condition = model_part.CreateNewCondition("PointLoadCondition3D1N", node.Id, [node.Id], model_part.Properties[1])
                        node.SetSolutionStepValue(SMA.POINT_LOAD_Z, -0.25)
                    # The layer is infinite
                    if (node.Id - 1) % 4:
                        master = model_part.GetNode(4 * ((node.Id - 1) // 4) + 1)
                        for k, variable in enumerate((KM.DISPLACEMENT_X, KM.DISPLACEMENT_Z)):
                            if not node.IsFixed(variable): model_part.CreateNewMasterSlaveConstraint("LinearMasterSlaveConstraint", 2 * node.Id + k, master, variable, node, variable, 1.0, 0.0)
                strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.DisplacementCriteria(1.0e-9, 1.0e-12),
                    KM.ResidualBasedBlockBuilderAndSolver(LinearSolvers.SparseLUSolver()), 30, True, False, False)
                strategy.Initialize()
                forces, displacements = [0.0], [0.0]
                for step in range(1, steps + 1):
                    model_part.CloneTimeStep(float(step))
                    displacements.append(0.004 * step / 5 if step <= 5 else 0.004 + 0.076 * (step - 5) / (steps - 5))
                    for node in model_part.Nodes:
                        # The initial guess is the elastic one and, when the strength is reached, all the increment in the weak element.
                        # With a uniform increment all the elements would soften
                        if step <= 4: node.SetSolutionStepValue(KM.DISPLACEMENT_X, displacements[-1] * node.Z0 / length)
                        elif node.Z0 > 0.5 * length: node.SetSolutionStepValue(KM.DISPLACEMENT_X, node.GetSolutionStepValue(KM.DISPLACEMENT_X, 1) + displacements[-1] - displacements[-2])
                    strategy.InitializeSolutionStep()
                    strategy.Predict()
                    self.assertTrue(strategy.SolveSolutionStep())
                    strategy.FinalizeSolutionStep()
                    forces.append(sum(node.GetSolutionStepValue(KM.REACTION_X) for node in model_part.Nodes if node.Z0 == length))
                energies[regularised, elements] = np.sum(0.5 * (np.array(forces[1:]) + np.array(forces[:-1])) * np.diff(displacements))
        self.assertAlmostEqual(energies[True, 3] / energies[True, 9], 1.0, 2)
        self.assertGreater(energies[False, 3] / energies[False, 9], 1.2)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
