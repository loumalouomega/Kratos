import itertools
import json
import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.multiaxial_fatigue_process import MultiaxialFatigueProcess

from test_fatigue import TestFatigueAnalysis as _FatigueAnalysis

F, T = 320.0, 200.0 # Limits in tension and torsion, MPa
PHASES = np.linspace(0.0, 2.0 * math.pi, 73)
STRAIN_LIFE = {"shear_modulus" : 77000.0, "yield_stress" : 400.0, "normal_stress_factor" : 1.0, "shear_strength_coefficient" : 500.0, "shear_strength_exponent" : -0.1, "shear_ductility_coefficient" : 0.4, "shear_ductility_exponent" : -0.5}
SN_CURVE = {"coefficients" : [1.0e20], "exponents" : [6.0]}


def _criterion(name, **settings):
    return SMA.MultiaxialFatigueCriterion(KM.Parameters(json.dumps({"criterion" : name, **({} if name == "fatemi_socie" else {"tension_fatigue_limit" : F, "torsion_fatigue_limit" : T}), **settings})))


def _tension_torsion(tension, torsion, phase=0.0, mean=0.0):
    """Histories of xx, yy, zz, xy, yz, xz"""
    result = np.zeros((len(PHASES), 6))
    result[:, 0], result[:, 3] = mean + tension * np.sin(PHASES), torsion * np.sin(PHASES - phase)
    return result


def _elastic_strain(stresses, young=200000.0, poisson=0.3):
    strains = (1.0 + poisson) / young * stresses
    strains[:, :3] -= poisson / young * stresses[:, :3].sum(axis=1)[:, None]
    strains[:, 3:] *= 2.0
    return strains


def _rotate(tensors, rotation, is_strain=False):
    result = np.empty_like(tensors)
    factor = 0.5 if is_strain else 1.0
    for row, s in zip(result, tensors):
        matrix = rotation @ np.array([[s[0], factor * s[3], factor * s[5]], [factor * s[3], s[1], factor * s[4]], [factor * s[5], factor * s[4], s[2]]]) @ rotation.T
        row[:] = matrix[0, 0], matrix[1, 1], matrix[2, 2], matrix[0, 1] / factor, matrix[1, 2] / factor, matrix[0, 2] / factor
    return result


def _random_rotation(generator):
    matrix = np.linalg.qr(generator.standard_normal((3, 3)))[0]
    return matrix * np.sign(np.linalg.det(matrix))


def _ball(points):
    """Smallest ball, with all the balls that have some points in their boundary"""
    best = math.inf
    for number in range(1, min(len(points), points.shape[1] + 1) + 1):
        for subset in itertools.combinations(range(len(points)), number):
            p = points[list(subset)]
            d = p[1:] - p[0]
            centre = p[0] + (np.linalg.lstsq(d, 0.5 * np.sum(d**2, axis=1), rcond=None)[0] if number > 1 else 0.0)
            distances = np.linalg.norm(points - centre, axis=1)
            if np.ptp(distances[list(subset)]) < 1.0e-9: best = min(best, distances.max())
    return best


class TestMultiaxialFatigue(KratosUnittest.TestCase):
    def test_enclosing_ball(self):
        generator = np.random.default_rng(1)
        for size in (2, 5):
            for number in (1, 2, 3, 7, 9):
                for kind in ("random", "grid", "line", "repeated"):
                    points = generator.standard_normal((number, size))
                    if kind == "grid": points = np.round(points)
                    if kind == "line": points = np.outer(generator.standard_normal(number), points[0]) + 3.0
                    if kind == "repeated": points = np.vstack((points, points, points[:1] + 1.0e-13))
                    centre, radius = SMA.CalculateSmallestEnclosingBall(KM.Matrix(points))
                    with self.subTest(size=size, number=number, kind=kind):
                        self.assertAlmostEqual(radius, _ball(points[:number] if kind == "repeated" else points), 10)
                        self.assertLessEqual(np.linalg.norm(points - np.array(centre), axis=1).max(), radius * (1.0 + 1.0e-12) + 1.0e-14)
            # Many points of a sphere
            points = generator.standard_normal((3000, size))
            points *= 2.5 / np.linalg.norm(points, axis=1)[:, None]
            centre, radius = SMA.CalculateSmallestEnclosingBall(KM.Matrix(points + 10.0))
            self.assertAlmostEqual(radius, 2.5, 3)
            self.assertLessEqual(radius, 2.5 + 1.0e-9)

    def test_limits(self):
        """In reversed tension and torsion the index of all the criteria is the quotient with each limit, in any axes"""
        generator = np.random.default_rng(2)
        for name, settings in (("dang_van", {}), ("dang_van", {"shear_measure" : "tresca"}), ("crossland", {}), ("matake", {}), ("findley", {})):
            criterion = _criterion(name, **settings)
            for stresses, expected in ((_tension_torsion(F, 0.0), 1.0), (_tension_torsion(0.0, T), 1.0), (_tension_torsion(0.0, 0.5 * T), 0.5)):
                stresses = _rotate(stresses, _random_rotation(generator))
                with self.subTest(criterion=name, settings=settings, expected=expected):
                    self.assertAlmostEqual(criterion.Calculate(stresses)[0], expected, 3 if name == "matake" else 5)
                    self.assertGreaterEqual(criterion.CalculateUpperBound(stresses), expected * (1.0 - 1.0e-9))

    def test_sphere_criteria(self):
        # Mean stress: the deviator has the same amplitude and the pressure is larger
        factor = (T - F / math.sqrt(3.0)) / (F / 3.0)
        for name in ("dang_van", "crossland"):
            self.assertAlmostEqual(_criterion(name).Calculate(_tension_torsion(200.0, 0.0, mean=100.0))[0], (200.0 / math.sqrt(3.0) + factor * 100.0) / T, 9)
            # A static torsion is not important
            stresses = _tension_torsion(200.0, 0.0)
            stresses[:, 3] = 70.0
            self.assertAlmostEqual(_criterion(name).Calculate(stresses)[0], 200.0 / F, 9)
            # Path with a constant von Mises stress: the radius is the amplitude of each component
            self.assertAlmostEqual(_criterion(name).Calculate(_tension_torsion(200.0, 200.0 / math.sqrt(3.0), 0.5 * math.pi))[0], 200.0 / F, 9)
        # The largest pressure and the largest shear are at different times, so Crossland is larger
        stresses = _tension_torsion(0.0, 150.0)
        stresses[:, :3] = 100.0 * np.cos(PHASES)[:, None]
        values = [_criterion(name).Calculate(stresses)[0] for name in ("dang_van", "crossland")]
        self.assertAlmostEqual(values[1], (150.0 + factor * 100.0) / T, 9)
        self.assertAlmostEqual(values[0], np.max(150.0 * np.abs(np.sin(PHASES)) + factor * 100.0 * np.cos(PHASES)) / T, 9)
        # The largest shear stress of a tension is half of it
        self.assertAlmostEqual(_criterion("dang_van", shear_measure="tresca").Calculate(_tension_torsion(200.0, 0.0, mean=100.0))[0], (100.0 + (T - 0.5 * F) / (F / 3.0) * 100.0) / T, 9)

    def test_planes(self):
        """Angles of the critical plane with the axis"""
        get_angle = lambda normal, axis: math.degrees(math.acos(min(abs(normal[axis]), 1.0)))
        normal = _criterion("matake").Calculate(_tension_torsion(300.0, 0.0))[2]
        self.assertAlmostEqual(get_angle(normal, 0), 45.0, delta=0.5)
        normal = _criterion("matake").Calculate(_tension_torsion(0.0, 300.0))[2]
        self.assertAlmostEqual(min(get_angle(normal, 0), get_angle(normal, 1)), 0.0, delta=0.5)
        factor = (2.0 - F / T) / (2.0 * math.sqrt(F / T - 1.0))
        normal = _criterion("findley").Calculate(_tension_torsion(300.0, 0.0))[2]
        self.assertAlmostEqual(get_angle(normal, 0), 0.5 * math.degrees(math.atan(1.0 / factor)), delta=0.5)
        normal = _criterion("findley").Calculate(_tension_torsion(0.0, 300.0))[2]
        self.assertAlmostEqual(min(get_angle(normal, 0), get_angle(normal, 1)), 0.5 * math.degrees(math.atan(factor)), delta=0.5)

    def test_search(self):
        """Random histories against a fine grid of planes, calculated here"""
        generator = np.random.default_rng(3)
        number = 4000
        z, angle = (np.arange(number) + 0.5) / number, math.pi * (1.0 + math.sqrt(5.0)) * np.arange(number)
        normals = np.column_stack((np.sqrt(1.0 - z**2) * np.cos(angle), np.sqrt(1.0 - z**2) * np.sin(angle), z))
        findley, fatemi = _criterion("findley"), _criterion("fatemi_socie", strain_life_settings=STRAIN_LIFE)
        a = (2.0 - F / T) / (2.0 * math.sqrt(F / T - 1.0))
        for trial in range(4):
            stresses = 150.0 * generator.standard_normal((6, 6))
            strains = _elastic_strain(stresses)
            tensors = np.array([[[s[0], s[3], s[5]], [s[3], s[1], s[4]], [s[5], s[4], s[2]]] for s in stresses])
            vectors = np.einsum("tij,nj->nti", tensors, normals)
            normal_stress = np.einsum("nti,ni->nt", vectors, normals)
            shear = vectors - normal_stress[:, :, None] * normals[:, None, :]
            best = 0.0
            for n in np.argsort(-np.ptp(shear, axis=1).max(axis=1))[:number // 2]:
                first = np.cross(normals[n], [1.0, 0.0, 0.0]); first /= np.linalg.norm(first)
                radius = SMA.CalculateSmallestEnclosingBall(KM.Matrix(np.column_stack((shear[n] @ first, shear[n] @ np.cross(normals[n], first)))))[1]
                best = max(best, (radius + a * normal_stress[n].max()) / (T * math.sqrt(1.0 + a**2)))
            index, _, normal = findley.Calculate(stresses)
            self.assertGreater(index, best * (1.0 - 2.0e-3))
            self.assertLess(index, best * 1.01)
            # Other axes
            rotation = _random_rotation(generator)
            rotated, damage = findley.Calculate(_rotate(stresses, rotation)), fatemi.Calculate(stresses, strains)[1]
            self.assertAlmostEqual(rotated[0] / index, 1.0, 3)
            self.assertAlmostEqual(abs(np.dot(rotation @ np.array(normal), np.array(rotated[2]))), 1.0, 3)
            self.assertAlmostEqual(fatemi.Calculate(_rotate(stresses, rotation), _rotate(strains, rotation, True))[1] / damage, 1.0, 1)

    def _life(self, damage):
        """Left side of the strain life curve"""
        reversals = 2.0 / damage
        return 500.0 / 77000.0 * reversals**-0.1 + 0.4 * reversals**-0.5

    def test_fatemi_socie(self):
        criterion = _criterion("fatemi_socie", strain_life_settings=STRAIN_LIFE, residue="repeat")
        # Torsion: without normal stress in the critical plane, or with a static one
        for mean in (0.0, 200.0):
            strains = np.zeros((len(PHASES), 6))
            strains[:, 3] = 0.01 * np.sin(PHASES)
            stresses = np.zeros((len(PHASES), 6))
            stresses[:, 0] = mean
            _, damage, normal = criterion.Calculate(stresses, strains)
            self.assertAlmostEqual(self._life(damage) / (0.01 * (1.0 + mean / 400.0)), 1.0, 5)
            if mean > 0.0: self.assertAlmostEqual(abs(normal[0]), 1.0, 4)
        # The elastic and plastic parts of an uniaxial strain, whose lateral one is -0.4 of it. The normal stress is the one of each plane
        strains = np.zeros((len(PHASES), 6))
        strains[:, 0] = 0.01 * np.sin(PHASES)
        strains[:, 1] = strains[:, 2] = -0.4 * strains[:, 0]
        angles = np.radians(np.linspace(0.0, 90.0, 9001))
        expected = np.max(1.4 * 0.01 * np.sin(2.0 * angles) * (1.0 + 300.0 * np.cos(angles)**2 / 400.0))
        self.assertAlmostEqual(self._life(criterion.Calculate(_tension_torsion(300.0, 0.0), strains)[1]) / expected, 1.0, 5)

    @KratosUnittest.skipIfApplicationsNotAvailable("ConstitutiveLawsApplication")
    def test_out_of_phase(self):
        """Strains of a cyclic plastic law. With the same largest equivalent strain, the life is shorter if the tension and the torsion are not in phase"""
        from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis
        cycles, lives = 6, []
        times = np.arange(1, 48 * cycles + 1) / 48.0
        for phase, amplitude in ((0.0, 0.008 / math.sqrt(2.0)), (0.5 * math.pi, 0.008)):
            ramp = np.minimum(times, 1.0)
            tension, torsion = (ramp * amplitude * factor * np.sin(2.0 * math.pi * times - delay) for factor, delay in ((1.0, 0.0), (math.sqrt(3.0), phase)))
            equivalent = np.sqrt(tension**2 + torsion**2 / 3.0)
            self.assertAlmostEqual(equivalent[-48:].max(), 0.008, 5)
            table = lambda values: {"type" : "strain", "table" : [[0.0, 0.0]] + np.column_stack((times, values)).tolist()}
            settings = {"constitutive_law" : "SmallStrainImplicitChaboche3DLaw", "time_steps" : {"times" : times.tolist()}, "controls" : {"XX" : table(tension), "XY" : table(torsion)},
                "material_parameters" : {"YOUNG_MODULUS" : 200000.0, "POISSON_RATIO" : 0.3, "YIELD_STRESS" : 250.0, "CHABOCHE_C" : [60000.0, 5000.0], "CHABOCHE_GAMMA" : [400.0, 20.0]}}
            results = MaterialPointAnalysis(KM.Parameters(json.dumps(settings))).Run()
            stresses, strains = (np.array(results[name])[-49:] for name in ("CAUCHY_STRESS_VECTOR", "STRAIN"))
            lives.append(1.0 / _criterion("fatemi_socie", strain_life_settings=STRAIN_LIFE, residue="repeat").Calculate(stresses, strains)[1])
        self.assertLess(lives[1], 0.8 * lives[0])

    def test_variable_amplitude(self):
        """With f = 2 t an uniaxial load has the damage of the rainflow method for the stress"""
        generator = np.random.default_rng(4)
        history = 300.0 * generator.uniform(-1.0, 1.0, 200)
        stresses = np.zeros((200, 6))
        stresses[:, 1] = history
        model = SMA.FatigueDamageModel(KM.Parameters(json.dumps(SN_CURVE)))
        for residue in ("half_cycles", "repeat"):
            expected = model.CalculateDamage(SMA.CountRainflowCycles(history.tolist(), residue))
            for name in ("matake", "findley"):
                _, damage, normal = _criterion(name, torsion_fatigue_limit=0.5 * F, damage_settings=SN_CURVE, residue=residue).Calculate(stresses)
                self.assertAlmostEqual(damage / expected, 1.0, 5)
                self.assertAlmostEqual(abs(normal[1]), math.sqrt(0.5), 2)
        # Reversed cycles, and a = 0.25. Then the equivalent amplitude is the one of the stress
        for name in ("matake", "findley"):
            damage = _criterion(name, damage_settings=SN_CURVE, residue="repeat").Calculate(_tension_torsion(250.0, 0.0))[1]
            self.assertAlmostEqual(damage / (1.0 / model.CalculateCyclesToFailure(-250.0, 250.0)), 1.0, 2 if name == "matake" else 5)
        # The normal stress is only the one during each cycle: the order of the blocks changes nothing, and a mean tension in the block of small cycles does
        small, large = _tension_torsion(0.0, 50.0), _tension_torsion(0.0, 150.0)
        small_mean = small + np.array([150.0, 0.0, 0.0, 0.0, 0.0, 0.0])
        criterion = _criterion("findley", damage_settings=SN_CURVE)
        values = [criterion.Calculate(np.vstack(blocks))[1] for blocks in ((small, large), (large, small), (small_mean, large))]
        self.assertAlmostEqual(values[0] / values[1], 1.0, 2)
        self.assertGreater(values[2], values[0])

    def test_model_part(self):
        helper = _FatigueAnalysis()
        factors = np.random.default_rng(5).uniform(-1.0, 1.0, (12, 2))
        for law, is_plane_strain in ((SMA.LinearElasticPlaneStress2DLaw(), False), (SMA.LinearElasticPlaneStrain2DLaw(), True)):
            for name, settings in (("dang_van", {"tension_fatigue_limit" : F, "torsion_fatigue_limit" : T}), ("fatemi_socie", {"strain_life_settings" : STRAIN_LIFE, "residue" : "repeat"})):
                model, model_part = helper._create_model_part()
                model_part.GetProperties(1)[KM.CONSTITUTIVE_LAW] = law.Clone()
                for element in model_part.Elements: element.Initialize(model_part.ProcessInfo)
                settings = {"criterion" : name, **settings}
                process = MultiaxialFatigueProcess(model, KM.Parameters(json.dumps({"model_part_name" : "Main", "start_time" : 1.0, "fatigue_settings" : settings})))
                helper._set_displacement(model_part, [5.0, 5.0]) # Before the start
                process.ExecuteBeforeSolutionLoop()
                for i, values in enumerate(factors):
                    model_part.ProcessInfo[KM.TIME] = i + 1.0
                    helper._set_displacement(model_part, values)
                    process.ExecuteFinalizeSolutionStep()
                process.ExecuteBeforeOutputStep()
                process.ExecuteFinalize()
                variable = SMA.FATIGUE_INDEX if name == "dang_van" else SMA.FATIGUE_DAMAGE
                values = [element.GetValue(variable) for element in model_part.Elements]
                self.assertEqual(process.maximum, max(values))
                self.assertEqual(process.element_id, 1 + int(np.argmax(values)))

                # Integration points of the element 4, with the three-dimensional tensors
                history = np.zeros((4, len(factors), 6))
                for i, row in enumerate(factors):
                    helper._set_displacement(model_part, row)
                    for p, stress in enumerate(model_part.GetElement(4).CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, model_part.ProcessInfo)):
                        history[p, i, [0, 1, 3]] = stress
                        if is_plane_strain: history[p, i, 2] = 0.3 * (stress[0] + stress[1])
                criterion = SMA.MultiaxialFatigueCriterion(KM.Parameters(json.dumps(settings)))
                results = [criterion.Calculate(stresses, _elastic_strain(stresses)) for stresses in history]
                self.assertAlmostEqual(max(result[0 if name == "dang_van" else 1] for result in results) / values[3], 1.0, 6)
                if name == "fatemi_socie": self.assertAlmostEqual(model_part.GetElement(4).GetValue(SMA.FATIGUE_LIFE) * values[3], 1.0, 9)

                # Unit cases, and only the worst point
                if name == "dang_van": settings["only_worst_point"] = True
                utility = SMA.MultiaxialFatigueUtility(model_part, KM.Parameters(json.dumps(settings)))
                for i in range(2):
                    helper._set_displacement(model_part, [1.0 - i, i])
                    utility.Update()
                utility.SetCombinations(KM.Matrix(factors))
                value, element_id, _ = utility.Calculate()
                self.assertAlmostEqual(value / process.maximum, 1.0, 9)
                self.assertEqual(element_id, process.element_id)
                for element, other in zip(model_part.Elements, values): self.assertGreaterEqual(element.GetValue(variable), other * (1.0 - 1.0e-9))

    def test_worst_point(self):
        """In a large mesh few points are calculated"""
        model = KM.Model()
        model_part = model.CreateModelPart("Main")
        for variable in (KM.DISPLACEMENT, KM.VOLUME_ACCELERATION): model_part.AddNodalSolutionStepVariable(variable)
        properties = model_part.CreateNewProperties(1)
        properties[KM.YOUNG_MODULUS], properties[KM.POISSON_RATIO], properties[KM.THICKNESS], properties[KM.CONSTITUTIVE_LAW] = 200000.0, 0.3, 1.0, SMA.LinearElasticPlaneStress2DLaw()
        number = 40
        for j in range(number + 1):
            for i in range(number + 1): model_part.CreateNewNode(j * (number + 1) + i + 1, i / number, j / number, 0.0)
        for j in range(number):
            for i in range(number):
                first = j * (number + 1) + i + 1
                model_part.CreateNewElement("SmallDisplacementElement2D4N", j * number + i + 1, [first, first + 1, first + number + 2, first + number + 1], properties)
        for element in model_part.Elements: element.Initialize(model_part.ProcessInfo)
        results = []
        for only_worst in (False, True):
            utility = SMA.MultiaxialFatigueUtility(model_part, KM.Parameters(json.dumps({"criterion" : "findley", "tension_fatigue_limit" : F, "torsion_fatigue_limit" : T, "only_worst_point" : only_worst})))
            for time in np.linspace(0.0, 1.0, 9):
                for node in model_part.Nodes: node.SetSolutionStepValue(KM.DISPLACEMENT, [1.0e-3 * math.sin(6.0 * time) * node.X0**3, 1.0e-3 * math.cos(6.0 * time) * node.X0 * node.Y0**2, 0.0])
                utility.Update()
            results.append(utility.Calculate())
        self.assertAlmostEqual(results[0][0], results[1][0], 12)
        self.assertEqual(results[0][1], results[1][1])
        self.assertEqual(results[0][2], 4 * number**2)
        self.assertLess(results[1][2], 0.25 * results[0][2])

    def test_errors(self):
        for name, settings, message in (("other", {}, "not an option"), ("dang_van", {"torsion_fatigue_limit" : 0.5 * F}, "needs at least"), ("dang_van", {"damage_settings" : SN_CURVE}, "only for the criteria"),
                ("findley", {"torsion_fatigue_limit" : 1.1 * F}, "larger than"), ("fatemi_socie", {}, "must be positive"), ("matake", {"tension_fatigue_limit" : 0.0}, "must be positive")):
            with self.assertRaisesRegex(Exception, message): _criterion(name, **settings)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
