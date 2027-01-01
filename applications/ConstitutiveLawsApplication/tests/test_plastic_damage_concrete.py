import json
import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.ConstitutiveLawsApplication as CLA

from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis
from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite

from constitutive_law_test_utilities import NewtonResiduals, CreateStrategy, CreateModelPart
from test_concrete_damage_laws import _settings, _run

# MPa and mm
E, NU, FT, FC, F0, GT, GC, LENGTH = 31000.0, 0.18, 3.5, 27.6, 13.8, 0.1, 10.0, 50.0
parameters = {"YOUNG_MODULUS" : E, "POISSON_RATIO" : NU, "YIELD_STRESS_TENSION" : FT, "YIELD_STRESS_COMPRESSION" : FC, "DAMAGE_ONSET_STRESS_COMPRESSION" : F0, "FRACTURE_ENERGY_TENSION" : GT,
    "FRACTURE_ENERGY_COMPRESSION" : GC, "DILATANCY_ANGLE" : 31.0, "REGULARIZATION_LENGTH" : LENGTH}
law = "SmallStrainImplicitLeeFenves3DLaw"
Q = 2.0 * FC / F0 - 1.0 + 2.0 * math.sqrt(FC / F0 * (FC / F0 - 1.0))
PT, PC = 1.0, math.log(0.6) / math.log(0.5 * (1.0 + Q) / Q)


def _rate(f, q, p, energy):
    """The energy has the part of the plastic strains, and the one of the loss of stiffness, which is integrated numerically in x = exp(-b e)"""
    points, weights = np.polynomial.legendre.leggauss(60)
    x = 0.5 * (1.0 + points)
    stiffness_energy = np.sum(0.5 * weights * (f * (1.0 + q - q * x) * x**(1.0 - p))**2 * p * x**(p - 1.0)) / (2.0 * E)
    return f * (1.0 + 0.5 * q) / (energy / LENGTH - stiffness_energy)


BT, BC = _rate(FT, 0.0, PT, GT), _rate(F0, Q, PC, GC)


def _stress(strains, f, q, p, b):
    """Monotonic uniaxial stress. Solves e_p + c(e_p) / E = e with bisections"""
    result = []
    for strain in strains:
        if strain * E <= f:
            result.append(E * strain)
            continue
        low, high = 0.0, strain
        for _ in range(100):
            e = 0.5 * (low + high)
            x = math.exp(-b * e)
            low, high = (e, high) if e + f * ((1.0 + q) * x - q * x**2) / x**p / E < strain else (low, e)
        result.append(f * ((1.0 + q) * x - q * x**2))
    return np.array(result)


def _run_ratio(ratio, strain, steps, **others):
    """The stress YY is the stress XX multiplied by the ratio"""
    settings = _settings(law, dict(parameters, **others), {"XX" : [strain]}, steps)
    conditions = KM.Parameters("""{"YY" : {"stress_factors" : [0.0, 1.0, 0.0, 0.0, 0.0, 0.0], "strain_factors" : [0.0, 0.0, 0.0, 0.0, 0.0, 0.0], "value" : 0.0}}""")
    conditions["YY"]["stress_factors"].SetVector(KM.Vector([-ratio, 1.0, 0.0, 0.0, 0.0, 0.0]))
    settings.AddValue("linear_conditions", conditions)
    return np.array(MaterialPointAnalysis(settings).Run()["CAUCHY_STRESS_VECTOR"])


class TestLeeFenvesPlasticDamage(KratosUnittest.TestCase):

    def test_uniaxial(self):
        # The result does not depend on the size of the steps
        for steps in (7, 60):
            strains, stresses = _run(law, parameters, {"XX" : [3.0e-3]}, steps)
            np.testing.assert_allclose(stresses[:, 0], _stress(strains[:, 0], FT, 0.0, PT, BT), atol=1.0e-7)
            strains, stresses = _run(law, parameters, {"XX" : [-1.2e-2]}, steps)
            np.testing.assert_allclose(-stresses[:, 0], _stress(-strains[:, 0], F0, Q, PC, BC), rtol=2.0e-5) # The rate of the test has errors of integration
            self.assertLess(np.abs(stresses[:, 1:]).max(), 1.0e-8)
        self.assertAlmostEqual(-stresses[:, 0].min() / FC, 1.0, 2)

    def test_damage_at_the_reference_points(self):
        settings = _settings(law, parameters, {"XX" : [3.0e-3]}, 1000)
        settings.AddStringArray("output_variables", ["DAMAGE_TENSION", "DAMAGE"])
        results = MaterialPointAnalysis(settings).Run()
        stresses = np.array(results["CAUCHY_STRESS_VECTOR"])[:, 0]
        peak = np.argmax(stresses)
        self.assertAlmostEqual(np.interp(-0.5 * FT, -stresses[peak:], np.array(results["DAMAGE_TENSION"])[peak:]), 0.5, 3)
        settings = _settings(law, parameters, {"XX" : [-6.0e-3]}, 1000)
        settings.AddStringArray("output_variables", ["DAMAGE_COMPRESSION"])
        results = MaterialPointAnalysis(settings).Run()
        stresses = np.array(results["CAUCHY_STRESS_VECTOR"])[:, 0]
        self.assertAlmostEqual(np.array(results["DAMAGE_COMPRESSION"])[np.argmin(stresses)], 0.4, 2)

    def test_biaxial_envelope(self):
        # Onset without hardening: the curve of Lubliner in the plane of two principal stresses
        alpha = (1.16 - 1.0) / (2.0 * 1.16 - 1.0)
        beta = (1.0 - alpha) * F0 / FT - (1.0 + alpha)
        for ratio in (1.0, 0.7, 0.5, 0.2, 0.0, -0.05, -0.2):
            direction = np.array([-1.0, -ratio, 0.0])
            von_mises = math.sqrt(0.5 * ((direction[0] - direction[1])**2 + direction[0]**2 + direction[1]**2))
            strength = (1.0 - alpha) * F0 / (von_mises + alpha * direction.sum() + beta * max(0.0, direction.max()))
            stresses = _run_ratio(ratio, -2.0e-3, 2000)
            # The first step where the response is not linear
            increments = np.diff(stresses[:, 0])
            first = np.argmax(np.abs(increments / increments[0] - 1.0) > 1.0e-3)
            with self.subTest(ratio=ratio):
                self.assertAlmostEqual(-stresses[first, 0] / strength, 1.0, delta=5.0e-3)
        # Equal biaxial tension
        self.assertAlmostEqual(_run_ratio(1.0, 3.0e-4, 1000)[:, 0].max() * (1.0 + 2.0 * alpha + beta) / ((1.0 - alpha) * F0), 1.0, 3)
        # Peak in biaxial compression
        uniaxial, biaxial = -_run_ratio(0.0, -6.0e-3, 300)[:, 0].min(), -_run_ratio(1.0, -6.0e-3, 300)[:, 0].min()
        self.assertAlmostEqual(biaxial / uniaxial, 1.16, 2)
        # Another strength
        self.assertAlmostEqual(-_run_ratio(1.0, -6.0e-3, 300, BIAXIAL_COMPRESSION_MULTIPLIER=1.3)[:, 0].min() / uniaxial, 1.3, 2)

    def test_confinement(self):
        # With equal lateral pressures the maximum principal stress is -p
        alpha = (1.16 - 1.0) / (2.0 * 1.16 - 1.0)
        pressure, gamma = 3.0, 3.0
        settings = _settings(law, dict(parameters, DAMAGE_AT_COMPRESSIVE_STRENGTH=0.0), {"XX" : [-6.0e-3]}, 600)
        for name in ("YY", "ZZ"):
            settings["controls"].AddValue(name, KM.Parameters("""{"type" : "stress", "table" : [[0.0, 0.0], [0.02, -3.0], [1.0, -3.0]]}"""))
        stress = np.array(MaterialPointAnalysis(settings).Run()["CAUCHY_STRESS_VECTOR"])[:, 0]
        # s - p - a (s + 2 p) - g p = (1 - a) fc, with s = -sig_1
        strength = ((1.0 - alpha) * FC + pressure * (1.0 + 2.0 * alpha + gamma)) / (1.0 - alpha)
        self.assertAlmostEqual(-stress.min() / strength, 1.0, 3)

    def test_cycle(self):
        n = 50
        for recovery in (1.0, 0.0, 0.6):
            strains, stresses = _run(law, dict(parameters, STIFFNESS_RECOVERY_FACTOR=recovery), {"XX" : [5.0e-4, -3.0e-4, 1.5e-3]}, n)
            strains, stresses = strains[:, 0], stresses[:, 0]
            envelope = _stress(strains[:n], FT, 0.0, PT, BT)
            np.testing.assert_allclose(stresses[:n], envelope, atol=1.0e-7)
            # Unloading with the damaged stiffness, to the plastic strain
            damage = 1.0 - envelope[-1] / FT # With p = 1 the effective stress is constant
            plastic_strain = strains[n - 1] - FT / E
            self.assertGreater(damage, 0.5)
            self.assertGreater(plastic_strain, 3.0e-4)
            opened = strains[n:2 * n] > plastic_strain
            np.testing.assert_allclose(stresses[n:2 * n][opened], (1.0 - damage) * E * (strains[n:2 * n][opened] - plastic_strain), atol=1.0e-7)
            # In compression
            closed = strains[n:2 * n] < plastic_strain
            closed &= E * (strains[n:2 * n] - plastic_strain) > -F0
            self.assertGreater(np.count_nonzero(closed), 10)
            modulus = E * (1.0 - (1.0 - recovery) * damage)
            np.testing.assert_allclose(stresses[n:2 * n][closed], modulus * (strains[n:2 * n][closed] - plastic_strain), atol=1.0e-7)
            # Tension again: the strength is not recovered
            self.assertLess(stresses[2 * n:].max(), envelope[-1] * (1.0 + 1.0e-9))

    def test_fracture_energy(self):
        """All the work of one element is the energy multiplied by the area, for any size"""
        others = dict(parameters)
        del others["REGULARIZATION_LENGTH"]
        for size in (10.0, 50.0, 150.0):
            for energy, name, end in ((GT, "TENSION", 1.0), (GC, "COMPRESSION", -12.0)):
                final_strain = end / size
                element_size = size * 6.0**(1.0 / 3.0) # The driver has a tetrahedron, which has a sixth of the volume of the cube
                strains, stresses = _run(law, others, {"XX" : [0.02 * final_strain, 0.1 * final_strain, final_strain]}, 1000, element_size=element_size)
                strains, stresses = np.append(0.0, strains[:, 0]), np.append(0.0, stresses[:, 0])
                computed = size * np.sum(0.5 * np.diff(strains) * (stresses[1:] + stresses[:-1]))
                with self.subTest(size=size, name=name):
                    self.assertAlmostEqual(computed / energy, 1.0, delta=0.005)
        with self.assertRaisesRegex(RuntimeError, "too large for the fracture energy"):
            _run(law, others, {"XX" : [1.0e-4]}, 1, element_size=2000.0)

    def test_plane_stress(self):
        path = {"XX" : [3.0e-4, -2.0e-3], "YY" : [1.0e-4, 1.0e-4], "XY" : [2.0e-4, -5.0e-4]}
        _, reference = _run(law, parameters, path, 50)
        _, stresses = _run(("PlaneStressReduction2DLaw", law), parameters, path, 50)
        np.testing.assert_allclose(stresses, reference[:, [0, 1, 3]], atol=1.0e-6)

    def test_viscous_branch(self):
        # The stress of the branch is added to the one of this law, and it disappears with a long time. The plastic strains keep a small difference, because the
        # branch also has lateral stresses
        path = {"XX" : [1.0e-3] * 2}
        others = dict(parameters, VISCOUS_STABILISATION_STIFFNESS=0.1 * E, VISCOUS_STABILISATION_TIME=0.02)
        _, reference = _run(law, parameters, path, 50)
        _, stresses = _run(("ViscousStabilisation3DLaw", law), others, path, 50)
        self.assertGreater(stresses[49, 0], 1.02 * reference[49, 0])
        self.assertAlmostEqual(stresses[-1, 0] / reference[-1, 0], 1.0, delta=0.01)

    def test_robustness(self):
        path = {"XX" : [3.1e-4, -2.3e-3], "YY" : [-1.1e-4, 2.7e-4], "XY" : [2.3e-4, 1.1e-3]}
        for name in ("3D", "Axisymmetric2D", "PlaneStrain2D"):
            settings = KM.Parameters("""{"analysis" : {}, "optional_parameters" : ["REGULARIZATION_LENGTH"]}""")
            settings["analysis"] = _settings("SmallStrainImplicitLeeFenves" + name + "Law", parameters, path if name == "PlaneStrain2D" else dict(path, ZZ=[0.9e-4, 1.2e-4]), 20)
            for result in RunLawRobustnessSuite(settings).values():
                with self.subTest(name=name, check=result.name):
                    self.assertTrue(result.passed, msg=str(result))

    def test_hydrostatic_tension(self):
        # The vertex of the yield surface
        strains, stresses = _run(law, parameters, {"XX" : [1.0e-3], "YY" : [1.0e-3], "ZZ" : [1.0e-3]}, 100)
        np.testing.assert_allclose(stresses[:, 0], stresses[:, 1], atol=1.0e-9)
        alpha = (1.16 - 1.0) / (2.0 * 1.16 - 1.0)
        beta = (1.0 - alpha) * F0 / FT - (1.0 + alpha)
        self.assertLess(stresses[:, 0].max(), (1.0 - alpha) * F0 / (3.0 * alpha + beta) * (1.0 + 1.0e-9))
        self.assertGreater(stresses[:, 0].max(), 0.9 * (1.0 - alpha) * F0 / (3.0 * alpha + beta))
        self.assertLess(stresses[-1, 0], 0.5 * FT)

    def _bend(self, size, number_of_steps, last_displacement):
        """Beam of 400 x 100 mm with a notch of 50 mm in the centre, under a displacement in the centre. Returns the displacements and the forces for a thickness of 1"""
        nx, ny = round(400.0 / size), round(100.0 / size)
        if nx % 2 == 0: nx += 1 # One column of elements in the centre
        x = np.append(np.linspace(0.0, 200.0 - 0.5 * size, (nx - 1) // 2 + 1), np.linspace(200.0 + 0.5 * size, 400.0, (nx - 1) // 2 + 1))
        nodes = [(float(a), size * j) for j in range(ny + 1) for a in x]
        elements = [[j * (nx + 1) + i + 1, j * (nx + 1) + i + 2, (j + 1) * (nx + 1) + i + 2, (j + 1) * (nx + 1) + i + 1] for j in range(ny) for i in range(nx) if i != nx // 2 or j >= ny // 2]
        others = dict(parameters, REGULARIZATION_LENGTH=size)
        model, model_part = CreateModelPart(2, nodes, "SmallDisplacementElement2D4N", elements, "SmallStrainImplicitLeeFenvesPlaneStrain2DLaw", json.dumps(others))
        loaded = []
        for node in model_part.Nodes:
            if node.Y0 == 0.0 and node.X0 in (0.0, 400.0): node.Fix(KM.DISPLACEMENT_Y)
            if node.Y0 == 0.0 and node.X0 == 0.0: node.Fix(KM.DISPLACEMENT_X)
            if node.Y0 == 100.0 and abs(node.X0 - 200.0) < size:
                node.Fix(KM.DISPLACEMENT_Y)
                loaded.append(node)
        strategy = CreateStrategy(model_part)
        displacements, forces, self.iterations = [0.0], [0.0], []
        for step in range(1, number_of_steps + 1):
            model_part.CloneTimeStep(float(step))
            # Smaller steps at the beginning
            displacements.append(last_displacement * (step / number_of_steps)**2)
            for node in loaded: node.SetSolutionStepValue(KM.DISPLACEMENT_Y, -displacements[-1])
            strategy.InitializeSolutionStep()
            strategy.Predict()
            residuals = NewtonResiduals(strategy, model_part, 40, 1.0e-7)
            self.assertLess(residuals[-1], 1.0e-6, msg="{} {} {}".format(size, step, residuals))
            self.iterations.append(len(residuals))
            strategy.FinalizeSolutionStep()
            forces.append(-sum(node.GetSolutionStepValue(KM.REACTION_Y) for node in loaded))
        return np.array(displacements), np.array(forces)

    def test_notched_beam(self):
        """The peak and the work do not depend on the mesh, and the crack dissipates the fracture energy"""
        results = []
        for size, number_of_steps in ((10.0, 40), (5.0, 80)):
            u, f = self._bend(size, number_of_steps, 0.4)
            results.append((f.max(), np.sum(0.5 * np.diff(u) * (f[1:] + f[:-1]))))
            self.assertLess(f[-1], 0.15 * f.max())
            self.assertLess(max(self.iterations), 12)
        self.assertAlmostEqual(results[0][0] / results[1][0], 1.0, delta=0.02)
        self.assertAlmostEqual(results[0][1] / results[1][1], 1.0, delta=0.02)
        # The ligament has 50 mm. The rest of the work is the one of the zones near the crack
        self.assertGreater(results[1][1], 50.0 * GT)
        self.assertLess(results[1][1], 1.15 * 50.0 * GT)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
