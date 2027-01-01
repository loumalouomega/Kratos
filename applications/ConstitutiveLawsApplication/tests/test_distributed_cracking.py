import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis
from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite

# MPa, mm. With these values w = 3.5
E, NU, FT, FC, F0, P = 34.0e3, 0.2, 3.0, 40.0, 16.0, 1.0
EC = E * (1.0 - NU) / ((1.0 + NU) * (1.0 - 2.0 * NU))
W, SPACING = 3.5, 300.0
concrete = {"YOUNG_MODULUS" : E, "POISSON_RATIO" : NU, "YIELD_STRESS_TENSION" : FT, "YIELD_STRESS_COMPRESSION" : FC, "DAMAGE_ONSET_STRESS_COMPRESSION" : F0, "FRACTURE_ENERGY" : W * SPACING * FT**2 / (2.0 * EC), "CRACK_SPACING" : SPACING,
    "SOFTENING_SHAPE_PARAMETER" : P}
LAW = "SmallStrainImplicitDistributedCracking3DLaw"
NAMES = ("XX", "YY", "ZZ", "XY", "YZ", "XZ")


def _settings(parameters, controls, steps, variables=(), law=LAW):
    settings = KM.Parameters("""{"material_parameters" : {}, "controls" : {}, "time_steps" : {}}""")
    settings.AddString("constitutive_law", law)
    for name, value in parameters.items(): settings["material_parameters"].AddDouble(name, value)
    for name, (control_type, table) in controls.items():
        if not isinstance(table, list): table = [[0.0, 0.0], [1.0, table]]
        settings["controls"].AddValue(name, KM.Parameters("""{"type" : "%s", "table" : %s}""" % (control_type, [[float(a), float(b)] for a, b in table])))
    settings["time_steps"].AddInt("number_of_steps", steps)
    settings.AddStringArray("output_variables", list(variables))
    return settings


def _run(*args, **kwargs):
    results = MaterialPointAnalysis(_settings(*args, **kwargs)).Run()
    return np.array(results["STRAIN"]), np.array(results["CAUCHY_STRESS_VECTOR"]), results


def _confined(table):
    return {**{name : ("strain", 0.0) for name in NAMES}, "XX" : ("strain", table)}


def _hardening(a):
    m = 1.5 * math.pi * (P + 2.0)**-1.5
    d = 0.75 * math.pi * math.sqrt(1.0 + P)
    r = (2.0 * (d - 1.0) - m) / (2.0 - m)
    return 1.0 - a + 0.5 * W * (m * a + (d - m) * a**r)


class TestDistributedCracking(KratosUnittest.TestCase):

    def test_uniaxial_compression(self):
        strain, stress, _ = _run(concrete, {"XX" : ("strain", [[0.0, 0.0], [0.4, -40.0 / E], [0.5, -20.0 / E], [1.0, -0.01]])}, 1000)
        e = -strain[:, 0]
        exact = np.where(e * E < F0, E * e, F0 + (FC - F0) * np.tanh((E * e - F0) / (FC - F0)))
        np.testing.assert_allclose(-stress[:400, 0], exact[:400], rtol=1.0e-8)
        self.assertAlmostEqual(-stress[399, 0], 34.28, 2)
        # Secant unloading
        np.testing.assert_allclose(-stress[400:500, 0] / e[400:500], exact[399] / e[399], rtol=1.0e-8)
        self.assertAlmostEqual(-stress[-1, 0] / FC, 1.0, 6)

    def test_confined_tension(self):
        """The curve, the strain without stress and the dissipated energy"""
        self.assertAlmostEqual(_hardening(1.0) * FT / EC, 4.631e-4, 7)
        strain, stress, results = _run(concrete, _confined(5.0e-4), 4000, ["DAMAGE_TENSION", "STRAIN_ENERGY"])
        e, s, a = strain[:, 0], stress[:, 0], np.array(results["DAMAGE_TENSION"])
        softening = (a > 0.0) & (a < 1.0)
        np.testing.assert_allclose(e[softening] * EC / FT, [_hardening(x) for x in a[softening]], rtol=1.0e-9)
        np.testing.assert_allclose(s[softening], (1.0 - a[softening]) * FT, atol=3.0e-5 * FT)
        self.assertEqual(a[-1], 1.0)
        self.assertLess(s[-1], 1.0e-4)
        work = np.sum(0.5 * (s + np.append(0.0, s[:-1])) * np.diff(np.append(0.0, e)))
        self.assertAlmostEqual((work - results["STRAIN_ENERGY"][-1]) / 4.169e-4, 1.0, 3)
        self.assertAlmostEqual((work - results["STRAIN_ENERGY"][-1]) / (W * FT**2 / (2.0 * EC)), 1.0, 4)

    def test_elasticity_with_constant_damage(self):
        """After the damage, in a closed cycle below the previous strains the work is zero, also if the cracks close and the principal directions rotate"""
        loading = {"XX" : 4.0e-4, "YY" : -7.0e-4, "XY" : 4.0e-4, "XZ" : -1.0e-4}
        path = {"XX" : (0.5, -0.5, 0.2), "YY" : (0.4, 0.2, 0.6), "XY" : (-0.3, 0.4, -0.1), "XZ" : (0.2, 0.9, -0.2)}
        controls = {name : ("strain", 0.0) for name in NAMES}
        for name, value in loading.items():
            controls[name] = ("strain", [[0.0, 0.0], [0.2, value], [0.3, 0.5 * value]] + [[0.45 + 0.15 * i, 0.5 * factor * value] for i, factor in enumerate(path[name])] + [[0.9, 0.5 * value], [1.0, 0.5 * value]])
        strain, stress, results = _run(concrete, controls, 4000, ["DAMAGE_TENSION", "DAMAGE_COMPRESSION", "STRAIN_ENERGY"])
        first = 1200
        for name in ("DAMAGE_TENSION", "DAMAGE_COMPRESSION"):
            self.assertGreater(results[name][first], 0.01)
            self.assertEqual(results[name][first], results[name][-1])
        increments = np.sum(0.5 * (stress[first:] + stress[first - 1:-1]) * np.diff(strain[first - 1:], axis=0), axis=1)
        work = np.cumsum(increments)
        energy = np.array(results["STRAIN_ENERGY"])
        np.testing.assert_allclose(work, energy[first:] - energy[first - 1], atol=1.0e-4 * energy.max())
        self.assertLess(abs(work[-1]), 1.0e-4 * np.abs(work).max())

    def test_biaxial_strength(self):
        """In plane stress the strength in tension is f_t with any lateral stress, until the lateral compression damages the concrete. This is more than in the tests of Kupfer and Gerstle, 1 + 0.8 s2 / f_c"""
        def strength(ratio):
            settings = _settings(concrete, {"XX" : ("strain", 3.0e-4 if ratio > -6.0 else 6.0e-4)}, 2000)
            settings.AddValue("linear_conditions", KM.Parameters("""{"YY" : {"stress_factors" : [%f, 1.0, 0.0, 0.0, 0.0, 0.0], "strain_factors" : [0.0, 0.0, 0.0, 0.0, 0.0, 0.0], "value" : 0.0}}""" % -ratio))
            stress = np.array(MaterialPointAnalysis(settings).Run()["CAUCHY_STRESS_VECTOR"])
            return stress[np.argmax(stress[:, 0]), :2]
        for ratio in (1.0, 0.5, 0.0, -0.5, -1.0, -3.0, -5.0): self.assertAlmostEqual(strength(ratio)[0] / FT, 1.0, 2)
        points = [strength(ratio) for ratio in (-8.0, -10.0, -12.0)]
        self.assertTrue(FT > points[0][0] > points[1][0] > points[2][0])
        for tension, compression in points:
            self.assertLess(compression, -F0)
            self.assertGreater(tension / FT, 1.0 + 0.8 * compression / FC)
        # Compression in all the directions or in two
        for controls in ({name : ("strain", -3.0e-3) for name in ("XX", "YY", "ZZ")}, {"XX" : ("strain", -3.0e-3), "YY" : ("strain", -3.0e-3)}, {"XX" : ("strain", -3.0e-3)}):
            _, stress, results = _run(concrete, controls, 50, ["DAMAGE_TENSION"])
            self.assertEqual(results["DAMAGE_TENSION"][-1], 0.0)

    def test_relaxation(self):
        """With a small relaxation time the results are the ones without it"""
        _, reference, _ = _run(concrete, _confined(4.0e-4), 1000)
        errors = []
        for time in (0.01, 0.0025, 0.000625):
            _, stress, _ = _run(dict(concrete, DAMAGE_RELAXATION_TIME=time), _confined(4.0e-4), 1000)
            errors.append(np.abs(stress[:, 0] - reference[:, 0]).max())
        self.assertGreater(errors[0], 3.0 * errors[1])
        self.assertGreater(errors[1], 2.0 * errors[2])
        self.assertLess(errors[2], 0.05 * FT)

    def test_reinforced_tie(self):
        """The force of a tie of concrete and steel does not depend on the mesh, and without weak zones it is the sum of both materials.
        The steel must have more stiffness than the one that the concrete loses, so the spacing is 100 mm. With 300 mm the tie softens, and the cracks start in one row of elements"""
        length, height, area, steel_young = 1200.0, 100.0, 6.0, 200.0e3
        material = dict(concrete, CRACK_SPACING=100.0)
        curves = []
        for elements, weak_strength in ((8, 1.0), (24, 1.0), (8, 0.5), (24, 0.5), (48, 0.5)):
            model_part = KM.Model().CreateModelPart("tie")
            model_part.ProcessInfo.SetValue(KM.DOMAIN_SIZE, 2)
            for variable in (KM.DISPLACEMENT, KM.REACTION, KM.VOLUME_ACCELERATION): model_part.AddNodalSolutionStepVariable(variable)
            solid, bars, weak = [model_part.CreateNewProperties(i) for i in (1, 2, 3)]
            for properties, strength in ((solid, FT), (weak, weak_strength * FT)):
                for name, value in material.items(): properties[KM.KratosGlobals.GetVariable(name)] = value
                properties[KM.KratosGlobals.GetVariable("YIELD_STRESS_TENSION")] = strength
                properties[KM.THICKNESS] = 1.0
                properties[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw("PlaneStressReduction2DLaw").Create(KM.Parameters("""{"name" : "PlaneStressReduction2DLaw", "base_law" : "%s"}""" % LAW))
            bars[KM.YOUNG_MODULUS], bars[KM.DENSITY], bars[SMA.CROSS_AREA], bars[SMA.TRUSS_PRESTRESS_PK2] = steel_young, 0.0, 0.5 * area, 0.0
            bars[KM.CONSTITUTIVE_LAW] = SMA.TrussConstitutiveLaw()
            for i in range(elements + 1):
                for j in range(2): model_part.CreateNewNode(1 + 2 * i + j, length * i / elements, height * j, 0.0)
            for i in range(elements):
                a = 1 + 2 * i
                model_part.CreateNewElement("SmallDisplacementElement2D4N", 1 + 3 * i, [a, a + 2, a + 3, a + 1], weak if (i + 0.5) / elements > 0.875 else solid)
                for j in range(2): model_part.CreateNewElement("TrussLinearElement3D2N", 2 + 3 * i + j, [a + j, a + 2 + j], bars)
            for variable, reaction in ((KM.DISPLACEMENT_X, KM.REACTION_X), (KM.DISPLACEMENT_Y, KM.REACTION_Y), (KM.DISPLACEMENT_Z, KM.REACTION_Z)): KM.VariableUtils().AddDof(variable, reaction, model_part)
            model_part.SetBufferSize(2)
            end = [node for node in model_part.Nodes if node.X0 > length - 1.0e-6]
            for node in model_part.Nodes:
                node.Fix(KM.DISPLACEMENT_Z)
                if node.X0 < 1.0e-6 or node in end: node.Fix(KM.DISPLACEMENT_X)
                if node.Y0 < 1.0e-6: node.Fix(KM.DISPLACEMENT_Y)
            strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, KM.ResidualBasedIncrementalUpdateStaticScheme(), KM.ResidualCriteria(1.0e-9, 1.0e-7), KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver()), 30, True, False, False)
            strategy.Initialize()
            forces = []
            for step in range(1, 41):
                model_part.CloneTimeStep(float(step))
                for node in end: node.SetSolutionStepValue(KM.DISPLACEMENT_X, 1.0e-3 * length * step / 40)
                strategy.InitializeSolutionStep()
                strategy.Predict()
                self.assertTrue(strategy.SolveSolutionStep())
                strategy.FinalizeSolutionStep()
                forces.append(sum(node.GetSolutionStepValue(KM.REACTION_X) for node in end))
            curves.append(np.array(forces))
        np.testing.assert_allclose(curves[0], curves[1], rtol=1.0e-6)
        for curve in curves[2:4]: np.testing.assert_allclose(curve, curves[4], rtol=2.0e-3)
        self.assertGreater(np.abs(curves[4] - curves[1]).max(), 5.0e-3 * curves[1].max())
        strain, stress, _ = _run(material, {"XX" : ("strain", 1.0e-3)}, 40)
        np.testing.assert_allclose(curves[1], height * stress[:, 0] + area * steel_young * strain[:, 0], rtol=1.0e-6)
        # Tension stiffening: the force is never below the one of the bars
        self.assertTrue(np.all(curves[1] > area * steel_young * strain[:, 0]))
        self.assertGreater(curves[1][10], 1.2 * area * steel_young * strain[10, 0])

    def test_robustness(self):
        factors = {"XX" : (2.0, -3.0), "YY" : (-8.0, 1.0), "ZZ" : (0.5, -6.0), "XY" : (3.0, 5.0), "YZ" : (1.0, -2.0), "XZ" : (-1.0, 2.0)}
        for hypothesis, names in (("3D", NAMES), ("Axisymmetric2D", NAMES[:4]), ("PlaneStrain2D", ("XX", "YY", "XY"))):
            for size in (1.0e-4, 1.0e-3):
                controls = {name : ("strain", [[0.0, 0.0], [0.5, factors[name][0] * size], [1.0, factors[name][1] * size]]) for name in names}
                settings = KM.Parameters("""{"analysis" : {}, "optional_parameters" : ["CRACK_SPACING", "SOFTENING_SHAPE_PARAMETER"]}""")
                settings["analysis"] = _settings(concrete, controls, 73, law="SmallStrainImplicitDistributedCracking" + hypothesis + "Law")
                for result in RunLawRobustnessSuite(settings).values():
                    with self.subTest(hypothesis=hypothesis, size=size, check=result.name): self.assertTrue(result.passed, msg=str(result))

    def test_errors(self):
        for changes, message in (({"CRACK_SPACING" : 700.0}, "too large for FRACTURE_ENERGY"), ({"DAMAGE_ONSET_STRESS_COMPRESSION" : 5.0}, "two times"), ({"DAMAGE_ONSET_STRESS_COMPRESSION" : 50.0}, "must be larger"), ({"SOFTENING_SHAPE_PARAMETER" : 10.0}, "between")):
            with self.assertRaisesRegex(Exception, message): _run(dict(concrete, **changes), {"XX" : ("strain", 1.0e-4)}, 1)


if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
