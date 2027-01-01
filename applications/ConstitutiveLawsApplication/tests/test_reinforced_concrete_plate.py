import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis
from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite
from KratosMultiphysics.ConstitutiveLawsApplication import reinforced_concrete_plate_identification as identification

# MN, m
E, H, N_CR, M_CR, G_T, G_F = 32.0e3, 0.2, 0.5, 0.015, 0.1, 0.25
INERTIA = H**3 / 12.0
concrete = {"DENSITY" : 0.0025, "YOUNG_MODULUS" : E, "POISSON_RATIO" : 0.0, "THICKNESS" : H, "CRACKING_FORCE" : N_CR, "CRACKING_MOMENT" : M_CR, "CRACKED_TENSION_RATIO" : G_T, "CRACKED_BENDING_RATIO" : G_F}
AREA, YIELD, ARM = 8.0e-4, 500.0, 0.15
steel = {"STEEL_AREA_X_TOP" : AREA, "STEEL_AREA_Y_TOP" : AREA, "STEEL_AREA_X_BOTTOM" : AREA, "STEEL_AREA_Y_BOTTOM" : AREA, "STEEL_YIELD_STRESS" : YIELD, "STEEL_LEVER_ARM" : ARM}
NAMES = ("XX", "YY", "XY", "KXX", "KYY", "KXY", "YZ", "XZ")


def _settings(parameters, controls, steps, variables=()):
    """controls: {component : (type, final value or table)}"""
    settings = KM.Parameters("""{"constitutive_law" : "ReinforcedConcretePlateConstitutiveLaw", "material_parameters" : {}, "controls" : {}, "time_steps" : {}}""")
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


def _work(strain, stress):
    strain, stress = np.vstack((np.zeros(8), strain)), np.vstack((np.zeros(8), stress))
    return np.sum(0.5 * (stress[1:] + stress[:-1]) * np.diff(strain, axis=0))


class TestReinforcedConcretePlate(KratosUnittest.TestCase):

    def test_slopes(self):
        """Tension and bending: the cracking force, the slope after it, the unloading to zero and the stiffness when the cracks close"""
        for name, index, elastic, cracking, ratio in (("XX", 0, E * H, N_CR, G_T), ("KXX", 3, E * INERTIA, M_CR, G_F), ("KYY", 4, E * INERTIA, M_CR, G_F)):
            limit = cracking / elastic
            table = [[0.0, 0.0], [0.5, 10.0 * limit], [0.75, 0.0], [1.0, -0.5 * limit]]
            strain, stress, results = _run(concrete, {name : ("strain", table)}, 200, ["DAMAGE_TOP_FACE", "DAMAGE_BOTTOM_FACE"])
            e, n = strain[:, index], stress[:, index]
            loading = np.where(e < limit, elastic * e, cracking + ratio * elastic * (e - limit))
            np.testing.assert_allclose(n[:100], loading[:100], rtol=1.0e-9)
            secant = loading[99] / e[99]
            np.testing.assert_allclose(n[100:150], secant * e[100:150], atol=1.0e-9 * cracking)
            np.testing.assert_allclose(n[150:], elastic * e[150:], atol=1.0e-9 * cracking)
            np.testing.assert_allclose(np.delete(stress, index, axis=1), 0.0, atol=1.0e-9 * cracking)
            # In bending only the face in tension is damaged
            self.assertGreater(results["DAMAGE_TOP_FACE"][-1], 1.0)
            if name == "XX": self.assertAlmostEqual(results["DAMAGE_BOTTOM_FACE"][-1], results["DAMAGE_TOP_FACE"][-1], 9)
            else: self.assertEqual(results["DAMAGE_BOTTOM_FACE"][-1], 0.0)
        # The other sign of the curvature
        _, _, results = _run(concrete, {"KXX" : ("strain", -10.0 * M_CR / (E * INERTIA))}, 10, ["DAMAGE_TOP_FACE", "DAMAGE_BOTTOM_FACE"])
        self.assertEqual(results["DAMAGE_TOP_FACE"][-1], 0.0)
        self.assertGreater(results["DAMAGE_BOTTOM_FACE"][-1], 1.0)

    def test_cracking_with_lateral_strains(self):
        """With POISSON_RATIO the cracking force and moment are still the given ones, also in compression"""
        parameters = dict(concrete, POISSON_RATIO=0.2, CRACKED_COMPRESSION_RATIO=0.6, COMPRESSION_DAMAGE_FORCE=4.0 * N_CR)
        for name, value in (("XX", N_CR), ("XX", -4.0 * N_CR), ("KXX", M_CR), ("YY", N_CR), ("KYY", -M_CR)):
            for factor, is_damaged in ((0.999, False), (1.001, True)):
                _, _, results = _run(parameters, {name : ("stress", factor * value)}, 1, ["DAMAGE_TOP_FACE", "DAMAGE_BOTTOM_FACE"])
                self.assertEqual(max(results["DAMAGE_TOP_FACE"][0], results["DAMAGE_BOTTOM_FACE"][0]) > 0.0, is_damaged)
        with self.assertRaisesRegex(Exception, "lateral extension"):
            _run(dict(parameters, COMPRESSION_DAMAGE_FORCE=10.0 * N_CR), {}, 1)

    def test_shear_and_rotation(self):
        """In pure shear there is damage, with the same energy as in tension and compression at 45 degrees"""
        g = 20.0 * N_CR / (E * H)
        strain, stress, results = _run(concrete, {"XX" : ("strain", 0.0), "YY" : ("strain", 0.0), "XY" : ("strain", g)}, 50, ["DAMAGE_TOP_FACE"])
        self.assertGreater(results["DAMAGE_TOP_FACE"][-1], 1.0)
        _, rotated, _ = _run(concrete, {"XX" : ("strain", 0.5 * g), "YY" : ("strain", -0.5 * g)}, 50)
        np.testing.assert_allclose(stress[:, 2], 0.5 * (rotated[:, 0] - rotated[:, 1]), rtol=1.0e-9)
        # The diagonal in compression keeps its stiffness, and the one in tension has the slope of the cracks
        principal = 0.5 * g
        self.assertAlmostEqual(stress[-1, 2] / (0.5 * (E * H * principal + N_CR + G_T * (E * H * principal - N_CR))), 1.0, 9)

    def test_dissipation(self):
        """The work minus the stored energy is k_0 (d_1 + d_2), and with steel also the work of the yield forces"""
        threshold = 0.5 * (1.0 - G_T) * 0.5 * E * H * (N_CR / (E * H))**2
        size, curvature = 10.0 * N_CR / (E * H), 8.0 * M_CR / (E * INERTIA)
        controls = {"XX" : ("strain", [[0.0, 0.0], [0.3, size], [0.6, -size], [1.0, 0.5 * size]]), "YY" : ("strain", [[0.0, 0.0], [0.5, 1.5 * size], [1.0, 0.0]]), "XY" : ("strain", [[0.0, 0.0], [0.4, -size], [1.0, 2.0 * size]]),
            "KXX" : ("strain", [[0.0, 0.0], [0.2, curvature], [0.8, -curvature], [1.0, 0.0]]), "KYY" : ("strain", [[0.0, 0.0], [1.0, 0.5 * curvature]]), "KXY" : ("strain", [[0.0, 0.0], [0.7, curvature], [1.0, 0.0]])}
        errors = []
        for steps in (400, 1600):
            strain, stress, results = _run(concrete, controls, steps, ["DAMAGE_TOP_FACE", "DAMAGE_BOTTOM_FACE", "STRAIN_ENERGY"])
            dissipation = threshold * (results["DAMAGE_TOP_FACE"][-1] + results["DAMAGE_BOTTOM_FACE"][-1])
            work = _work(strain, stress)
            self.assertGreater(dissipation, 0.1 * work)
            errors.append(abs(work - results["STRAIN_ENERGY"][-1] - dissipation) / dissipation)
        self.assertLess(errors[1], 2.0e-4)
        self.assertLess(errors[1], 0.3 * errors[0])

        # Loading of tension until yielding, without other components
        parameters = dict(concrete, STEEL_HARDENING_MODULUS=2.0e3, **steel)
        strain, stress, results = _run(parameters, {"XX" : ("strain", 0.008)}, 2000, ["DAMAGE_TOP_FACE", "DAMAGE_BOTTOM_FACE", "STRAIN_ENERGY", "PLASTIC_STRAIN_VECTOR"])
        plastic = np.array(results["PLASTIC_STRAIN_VECTOR"][-1])
        dissipation = threshold * (results["DAMAGE_TOP_FACE"][-1] + results["DAMAGE_BOTTOM_FACE"][-1]) + AREA * YIELD * (plastic[0] + plastic[3])
        self.assertGreater(plastic[0], 1.0e-4)
        self.assertAlmostEqual((_work(strain, stress) - results["STRAIN_ENERGY"][-1]) / dissipation, 1.0, 4)

    def test_yielding(self):
        """Yield force and moments in both directions and in torsion, and residual curvature"""
        # With a very small hardening, because with perfect plasticity the free strains are not unique
        concrete_steel = dict(concrete, STEEL_HARDENING_MODULUS=1.0, **steel)
        orthotropic = dict(concrete_steel)
        orthotropic["STEEL_AREA_Y_TOP"] = 0.5 * AREA
        cases = [("XX", 0.05, 2.0 * AREA * YIELD), ("KXX", 1.0, AREA * YIELD * ARM), ("KYY", 1.0, 0.5 * AREA * YIELD * ARM), ("KYY", -1.0, -AREA * YIELD * ARM), ("KXY", 1.0, None)]
        for name, size, strength in cases:
            index = NAMES.index(name)
            _, stress, _ = _run(orthotropic, {name : ("strain", size)}, 50)
            if name == "KXY": strength = math.sqrt(0.5) * AREA * YIELD * ARM # Johansen in the face with less reinforcement in y
            self.assertAlmostEqual(stress[-1, index] / strength, 1.0, delta=5.0e-4)
        # Rotated 45 degrees with the same reinforcement in both directions, the moment is the same one
        isotropic = dict(concrete_steel)
        _, stress, _ = _run(isotropic, {"KXY" : ("strain", 1.0)}, 50)
        self.assertAlmostEqual(stress[-1, 5] / (AREA * YIELD * ARM), 1.0, delta=5.0e-4)
        # Axial force and moment: the face in tension yields with N / 2 + M / z
        _, stress, _ = _run(isotropic, {"XX" : ("stress", [[0.0, 0.0], [0.5, -0.4], [1.0, -0.4]]), "KXX" : ("strain", [[0.0, 0.0], [0.5, 0.0], [1.0, 0.5]])}, 100)
        self.assertAlmostEqual(stress[-1, 3] / ((AREA * YIELD + 0.2) * ARM), 1.0, delta=5.0e-4)

        # With hardening, and unloading to zero moment
        hardening = dict(isotropic, STEEL_HARDENING_MODULUS=5.0e3)
        strain, stress, results = _run(hardening, {"KXX" : ("strain", [[0.0, 0.0], [0.5, 0.1], [1.0, 0.0]])}, 1000, ["PLASTIC_STRAIN_VECTOR"])
        plastic = results["PLASTIC_STRAIN_VECTOR"][499][0]
        self.assertAlmostEqual(stress[499, 3] / ARM / (AREA * YIELD + 5.0e3 * AREA * plastic), 1.0, 6)
        unloading = stress[500:, 3]
        i = int(np.argmax(unloading < 0.0))
        self.assertAlmostEqual(strain[500 + i, 3] / (plastic / ARM), 1.0, delta=0.01)

    def test_identification(self):
        """The parameters of a section of layers of concrete and steel"""
        steel_young, strength, area = 200.0e3, 2.5, 8.0e-4
        known = identification.IdentifyFromSection(H, E, 0.0, strength, steel_young, area, ARM)
        z = (np.arange(4000) + 0.5) * H / 4000.0 - 0.5 * H
        bars = np.array([-0.5 * ARM, 0.5 * ARM])

        def section(strain, curvature, stiffening):
            """Brittle concrete in tension, with a residual stress"""
            e = strain + curvature * z
            s = np.where(e * E > strength, stiffening * strength, E * e)
            e_s = strain + curvature * bars
            s_s = steel_young * e_s - np.where(e_s * E > strength, stiffening * strength, E * e_s)
            n = s * H / len(z)
            return n.sum() + area * s_s.sum(), (n * z).sum() + area * (s_s * bars).sum()

        def moment(curvature, stiffening):
            lower, upper = -0.5 * H * curvature, 0.5 * H * curvature
            for _ in range(60):
                middle = 0.5 * (lower + upper)
                if section(middle, curvature, stiffening)[0] > 0.0: upper = middle
                else: lower = middle
            return section(middle, curvature, stiffening)[1]

        # The stiffness before and after the cracks
        self.assertAlmostEqual(section(1.0e-6, 0.0, 0.0)[0] / 1.0e-6 / (known["YOUNG_MODULUS"] * H), 1.0, 6)
        self.assertAlmostEqual(section(1.0e-3, 0.0, 0.0)[0] / 1.0e-3 / (known["YOUNG_MODULUS"] * H) / known["CRACKED_TENSION_RATIO"], 1.0, 6)
        self.assertAlmostEqual(moment(1.0e-5, 0.0) / 1.0e-5 / (known["BENDING_YOUNG_MODULUS"] * INERTIA), 1.0, 5)
        self.assertAlmostEqual(moment(0.05, 0.0) / 0.05 / (known["BENDING_YOUNG_MODULUS"] * INERTIA) / known["CRACKED_BENDING_RATIO"], 1.0, 2)
        self.assertAlmostEqual(known["CRACKING_MOMENT"] / (known["BENDING_YOUNG_MODULUS"] * INERTIA) * 0.5 * H * E / strength, 1.0, 9)

        # The fit gives the parameters of the law
        curves = []
        for name, size in (("XX", 1.0e-3), ("KXX", 1.0e-2)):
            strain, stress, _ = _run(concrete, {name : ("strain", size)}, 157)
            curves.extend([strain[:, NAMES.index(name)], stress[:, NAMES.index(name)]])
        for name, value in identification.IdentifyFromCurves(H, 0.0, *curves).items():
            if name != "POISSON_RATIO": self.assertAlmostEqual(value / {**concrete, "BENDING_YOUNG_MODULUS" : E}[name], 1.0, 4)

        # The law follows the curves of the layers with tension stiffening. The fall of the force when the concrete cracks is not in the law
        strains, curvatures = np.linspace(0.0, 1.5e-3, 101)[1:], np.linspace(0.0, 1.5e-2, 101)[1:]
        forces, moments = [section(e, 0.0, 0.4)[0] for e in strains], [moment(k, 0.4) for k in curvatures]
        fitted = identification.IdentifyFromCurves(H, 0.0, strains, forces, curvatures, moments)
        for name, size, reference in (("XX", 1.5e-3, forces), ("KXX", 1.5e-2, moments)):
            _, stress, _ = _run(dict(fitted, DENSITY=0.0025), {name : ("strain", size)}, 100)
            error = np.abs(stress[:, NAMES.index(name)] - reference)
            self.assertLess(error[30:].max(), 0.05 * max(reference))

    def test_large_strains(self):
        """The local equations have a solution for any strain in one step"""
        generator = np.random.default_rng(0)
        for i in range(150):
            strain = generator.normal(size=6) * (1.0e-4, 1.0e-3, 1.0e-2, 0.05, 0.3)[i % 5]
            strain[3:] *= 10.0 if i % 2 else 1.0
            parameters = dict(concrete, POISSON_RATIO=0.2, CRACKED_COMPRESSION_RATIO=0.7, COMPRESSION_DAMAGE_FORCE=4.0 * N_CR, STEEL_HARDENING_MODULUS=2.0e3 * (i // 5 % 2), **steel)
            _, stress, _ = _run(parameters, {name : ("strain", value) for name, value in zip(NAMES, strain)}, 1)
            if i // 5 % 2 == 0:
                for sign in (1.0, -1.0):
                    face = 0.5 * stress[-1, :3] + sign / ARM * stress[-1, 3:6]
                    self.assertLess(np.linalg.eigvalsh([[face[0], face[2]], [face[2], face[1]]])[1], AREA * YIELD * (1.0 + 1.0e-6))

    def test_robustness(self):
        membrane = dict(concrete, POISSON_RATIO=0.2, BENDING_YOUNG_MODULUS=36.0e3, CRACKED_COMPRESSION_RATIO=0.7, COMPRESSION_DAMAGE_FORCE=4.0 * N_CR)
        complete = dict(membrane, STEEL_HARDENING_MODULUS=2.0e3, **steel)
        factors = {"XX" : (4.0, -3.0), "YY" : (-1.0, 5.0), "XY" : (5.0, 12.0), "KXX" : (12.0, -20.0), "KYY" : (-3.0, 15.0), "KXY" : (10.0, 2.0), "YZ" : (1.0, 2.0), "XZ" : (-1.0, 1.0)}
        for parameters, size in ((membrane, 1.0), (complete, 1.0), (complete, 15.0)):
            controls = {}
            for name, (first, last) in factors.items():
                scale = size * (M_CR / (E * INERTIA) if name[0] == "K" else N_CR / (E * H))
                controls[name] = ("strain", [[0.0, 0.0], [0.5, first * scale], [1.0, last * scale]])
            settings = KM.Parameters("""{"analysis" : {}, "optional_parameters" : ["BENDING_YOUNG_MODULUS", "CRACKED_COMPRESSION_RATIO", "STEEL_HARDENING_MODULUS", "STEEL_YIELD_STRESS"],
                "tolerances" : {"tangent" : 1e-4, "units" : 1e-7}}""")
            settings["analysis"] = _settings(parameters, controls, 60)
            # With the same area in both directions the reinforcement is isotropic
            for result in RunLawRobustnessSuite(settings).values():
                with self.subTest(size=size, check=result.name): self.assertTrue(result.passed, msg=str(result))

    def test_wall(self):
        """A wall with cyclic forces in its plane, and a plate strip in bending, with shells"""
        model = KM.Model()
        model_part = model.CreateModelPart("wall")
        model_part.ProcessInfo.SetValue(KM.DOMAIN_SIZE, 3)
        for variable in (KM.DISPLACEMENT, KM.ROTATION, KM.REACTION, KM.REACTION_MOMENT, KM.VOLUME_ACCELERATION): model_part.AddNodalSolutionStepVariable(variable)
        properties = model_part.CreateNewProperties(1)
        for name, value in dict(concrete, POISSON_RATIO=0.2, STEEL_HARDENING_MODULUS=2.0e3, **steel).items(): properties[KM.KratosGlobals.GetVariable(name)] = value
        properties[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw("ReinforcedConcretePlateConstitutiveLaw").Clone()
        n, length = 4, 2.0
        for j in range(n + 1):
            for i in range(n + 1): model_part.CreateNewNode(1 + i + (n + 1) * j, length * i / n, 0.0, length * j / n)
        for j in range(n):
            for i in range(n):
                a = 1 + i + (n + 1) * j
                model_part.CreateNewElement("MITCThickShellElement3D4N", 1 + i + n * j, [a, a + 1, a + n + 2, a + n + 1], properties)
        for variable, reaction in ((KM.DISPLACEMENT_X, KM.REACTION_X), (KM.DISPLACEMENT_Y, KM.REACTION_Y), (KM.DISPLACEMENT_Z, KM.REACTION_Z), (KM.ROTATION_X, KM.REACTION_MOMENT_X), (KM.ROTATION_Y, KM.REACTION_MOMENT_Y), (KM.ROTATION_Z, KM.REACTION_MOMENT_Z)):
            KM.VariableUtils().AddDof(variable, reaction, model_part)
        model_part.SetBufferSize(2)
        top, bottom = [node for node in model_part.Nodes if node.Z0 > length - 1.0e-9], [node for node in model_part.Nodes if node.Z0 < 1.0e-9]
        for node in model_part.Nodes:
            node.Fix(KM.DISPLACEMENT_Y)
            node.Fix(KM.ROTATION_X)
            node.Fix(KM.ROTATION_Z)
        for node in bottom:
            for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Z, KM.ROTATION_Y): node.Fix(variable)
        for node in top: node.Fix(KM.DISPLACEMENT_X)
        scheme = KM.ResidualBasedIncrementalUpdateStaticScheme()
        builder = KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver())
        criterion = KM.ResidualCriteria(1.0e-8, 1.0e-9)
        strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, scheme, criterion, builder, 40, True, False, False)
        strategy.Initialize()
        amplitudes, steps, forces, drifts = (0.0, 2.0e-3, -2.0e-3, 8.0e-3, -8.0e-3, 0.0), 20, [0.0], [0.0]
        time = 0.0
        for start, end in zip(amplitudes, amplitudes[1:]):
            for step in range(1, steps + 1):
                time += 1.0
                model_part.CloneTimeStep(time)
                drift = start + (end - start) * step / steps
                for node in top: node.SetSolutionStepValue(KM.DISPLACEMENT_X, drift)
                strategy.InitializeSolutionStep()
                strategy.Predict()
                self.assertTrue(strategy.SolveSolutionStep())
                strategy.FinalizeSolutionStep()
                drifts.append(drift)
                forces.append(sum(node.GetSolutionStepValue(KM.REACTION_X) for node in top))
        drifts, forces = np.array(drifts), np.array(forces)
        # The stiffness falls with the cracks, and the last cycle dissipates energy and leaves a force
        initial = forces[1] / drifts[1]
        self.assertLess(forces[20] / drifts[20], 0.6 * initial)
        self.assertLess(forces[60] / drifts[60], forces[20] / drifts[20])
        self.assertAlmostEqual(abs(forces[80] / forces[60]), 1.0, delta=0.1)
        self.assertGreater(np.sum(0.5 * (forces[1:] + forces[:-1]) * np.diff(drifts)), 0.0)
        # Strength of the section in the base with the steel in tension and the yielding of the web: an upper bound
        self.assertLess(np.abs(forces).max(), 2.0 * AREA * YIELD * length * 1.5)


if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
