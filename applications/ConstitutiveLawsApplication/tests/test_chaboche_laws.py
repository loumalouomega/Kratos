import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.ConstitutiveLawsApplication as CLA

from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis
from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite

LAW = "SmallStrainImplicitChaboche3DLaw"
UNIAXIAL_LAW = "UniaxialChabocheLaw"

# MPa. Q = 50, one back stress
YOUNG, YIELD, Q, B, C, GAMMA = 200000.0, 100.0, 50.0, 10.0, 20000.0, 100.0
PARAMETERS = {"YOUNG_MODULUS" : YOUNG, "POISSON_RATIO" : 0.3, "YIELD_STRESS" : YIELD, "YIELD_STRESS_INFINITY" : YIELD + Q, "ISOTROPIC_HARDENING_EXPONENT" : B,
    "CHABOCHE_C" : [C], "CHABOCHE_GAMMA" : [GAMMA]}


def _to_json(parameters):
    values = []
    for name, value in parameters.items():
        values.append('"{}" : {}'.format(name, value))
    return KM.Parameters("{" + ", ".join(values) + "}")


def _settings(parameters, controls, number_of_steps, end_time=1.0, law=LAW, **others):
    """controls: {"XX" : ("strain", [[time, value], ...])}"""
    settings = KM.Parameters("""{"controls" : {}, "time_steps" : {}}""")
    settings.AddString("constitutive_law", law)
    settings.AddValue("material_parameters", _to_json(parameters))
    for name, (kind, table) in controls.items():
        settings["controls"].AddValue(name, KM.Parameters("""{"type" : "%s", "table" : %s}""" % (kind, [list(map(float, row)) for row in table])))
    settings["time_steps"].AddDouble("end_time", end_time)
    settings["time_steps"].AddInt("number_of_steps", number_of_steps)
    for name, value in others.items():
        settings.AddValue(name, KM.Parameters(value))
    return settings


def _run(parameters, controls, number_of_steps, end_time=1.0, law=LAW, **others):
    """Strains, stresses and plastic strains"""
    analysis = MaterialPointAnalysis(_settings(parameters, controls, number_of_steps, end_time, law, **others))
    results = analysis.Run()
    strains, stresses = np.array(results["STRAIN"]), np.array(results["CAUCHY_STRESS_VECTOR"])
    return strains, stresses, strains[:, 0] - stresses[:, 0] / parameters["YOUNG_MODULUS"], analysis


def _cycles(amplitude, number, mean=0.0):
    return [[0.0, 0.0]] + [[i + 1.0, mean + (amplitude if i % 2 == 0 else -amplitude)] for i in range(number)]


def _solve_total_strain(plastic_strain, law_stress):
    return plastic_strain + law_stress / YOUNG


class TestChabocheLaws(KratosUnittest.TestCase):
    def test_monotonic(self):
        """The tension test is exact with any number of steps, in 3D and with the uniaxial law."""
        stress = lambda p: YIELD + Q * (1.0 - np.exp(-B * p)) + C / GAMMA * (1.0 - np.exp(-GAMMA * p))
        self.assertAlmostEqual(stress(0.01), 231.18, 2)
        controls = {"XX" : ("strain", [[0.0, 0.0], [1.0, _solve_total_strain(0.01, stress(0.01))]])}
        for law in (LAW, UNIAXIAL_LAW):
            for steps in (1, 7):
                _, stresses, plastic, analysis = _run(PARAMETERS, controls, steps, law=law)
                np.testing.assert_allclose(stresses[:, 0], np.minimum(stress(plastic), YOUNG * plastic + stress(plastic)), rtol=1.0e-9)
                self.assertAlmostEqual(plastic[-1], 0.01, 9)
                self.assertAlmostEqual(analysis.driver.GetConstitutiveLaw().GetValue(KM.ACCUMULATED_PLASTIC_STRAIN if hasattr(KM, "ACCUMULATED_PLASTIC_STRAIN") else CLA.ACCUMULATED_PLASTIC_STRAIN), 0.01, 9)

    def test_other_isotropic_hardening(self):
        parameters = {**PARAMETERS, "ISOTROPIC_HARDENING_MODULUS" : 500.0, "SECOND_HARDENING_STRESS" : 30.0, "SECOND_HARDENING_EXPONENT" : 200.0, "POWER_HARDENING_STRESS" : 40.0,
            "POWER_HARDENING_STRAIN" : 0.002, "POWER_HARDENING_EXPONENT" : 0.3, "LUDERS_YIELD_STRESS" : 130.0, "CHABOCHE_C" : [20000.0, 5000.0, 1000.0], "CHABOCHE_GAMMA" : [300.0, 20.0, 0.0],
            "CHABOCHE_C_RATIO" : 1.0}
        _, stresses, plastic, _ = _run(parameters, {"XX" : ("strain", [[0.0, 0.0], [1.0, 0.03]])}, 200)
        radius = YIELD + Q * (1.0 - np.exp(-B * plastic)) + 500.0 * plastic + 30.0 * (1.0 - np.exp(-200.0 * plastic)) + 40.0 * ((1.0 + plastic / 0.002)**0.3 - 1.0)
        back_stress = 20000.0 / 300.0 * (1.0 - np.exp(-300.0 * plastic)) + 250.0 * (1.0 - np.exp(-20.0 * plastic)) + 1000.0 * plastic
        is_plastic = plastic > 1.0e-10
        self.assertGreater(np.sum(radius[is_plastic] < 130.0), 5)
        np.testing.assert_allclose(stresses[is_plastic, 0], (np.maximum(radius, 130.0) + back_stress)[is_plastic], rtol=1.0e-9)

    def test_stabilised_cycle(self):
        stress = YIELD + Q + C / GAMMA * math.tanh(GAMMA * 0.005)
        self.assertAlmostEqual(stress, 242.42, 2)
        controls = {"XX" : ("strain", _cycles(_solve_total_strain(0.005, stress), 120))}
        for law in (LAW, UNIAXIAL_LAW):
            _, stresses, plastic, _ = _run(PARAMETERS, controls, 600, 120.0, law)
            self.assertLess(abs(stresses[-10:, 0].max() - stress), 0.001)
            self.assertLess(abs(plastic[-1] + 0.005), 1.0e-6)

    def test_ratcheting(self):
        """With one back stress the strain of each cycle is constant. With another one that is linear, it stops."""
        parameters = {**PARAMETERS, "YIELD_STRESS_INFINITY" : YIELD}
        maximum, minimum = 250.0, -150.0
        controls = {"XX" : ("stress", [[0.0, 0.0]] + [[i + 1.0, maximum if i % 2 == 0 else minimum] for i in range(41)])}
        saturation = C / GAMMA
        strain_per_cycle = math.log((saturation**2 - (minimum + YIELD)**2) / (saturation**2 - (maximum - YIELD)**2)) / GAMMA
        for law in (LAW, UNIAXIAL_LAW):
            strains, _, _, _ = _run(parameters, controls, 41 * 4, 41.0, law)
            peaks = strains[3::8, 0]
            np.testing.assert_allclose(np.diff(peaks), strain_per_cycle, rtol=1.0e-6)
        strains, _, _, _ = _run({**parameters, "CHABOCHE_C" : [C, 2000.0], "CHABOCHE_GAMMA" : [GAMMA, 0.0]}, controls, 41 * 4, 41.0)
        increments = np.diff(strains[3::8, 0])
        self.assertLess(increments[-1], 0.3 * increments[0])

    def test_uniaxial_law(self):
        """All the options in the uniaxial law and the one in 3D, in a path with cycles"""
        parameters = {**PARAMETERS, "CHABOCHE_C" : [20000.0, 3000.0], "CHABOCHE_GAMMA" : [200.0, 10.0], "NORTON_K" : 100.0, "NORTON_N" : 5.0, "CHABOCHE_C_RATIO" : 1.5, "CHABOCHE_C_EXPONENT" : 20.0,
            "CHABOCHE_GAMMA_RATIO" : 0.6, "CHABOCHE_RECOVERY_TIME" : [3.0, 0.0], "CHABOCHE_RECOVERY_STRESS" : [50.0, 1.0], "CHABOCHE_RECOVERY_EXPONENT" : [3.0, 1.0], "CHABOCHE_MEMORY_Q0" : 20.0,
            "CHABOCHE_MEMORY_QM" : 120.0, "CHABOCHE_MEMORY_MU" : 100.0, "HARDENING_RESTORATION_RATE" : 0.05}
        controls = {"XX" : ("strain", [[0.0, 0.0], [1.0, 0.01], [2.0, -0.008], [3.0, 0.015], [5.0, 0.015]])}
        results = [_run(parameters, controls, 50, 5.0, law)[1][:, 0] for law in (LAW, UNIAXIAL_LAW)]
        self.assertGreater(results[0].max(), 250.0)
        np.testing.assert_allclose(results[0], results[1], atol=1.0e-5)

    def test_viscosity(self):
        """Without viscosity, K -> 0 gives the same result. The steady stress has the viscous part, and the relaxation is the one of a fine reference."""
        controls = {"XX" : ("strain", [[0.0, 0.0], [1.0, 0.01], [2.0, -0.01]])}
        reference = _run(PARAMETERS, controls, 40, 2.0)[1]
        np.testing.assert_allclose(_run({**PARAMETERS, "NORTON_K" : 1.0e-7, "NORTON_N" : 4.0}, controls, 40, 2.0)[1], reference, atol=1.0e-5)

        # Without hardening, with a constant rate of strain
        parameters = {"YOUNG_MODULUS" : YOUNG, "POISSON_RATIO" : 0.3, "YIELD_STRESS" : YIELD, "CHABOCHE_C" : [0.0], "CHABOCHE_GAMMA" : [0.0], "NORTON_K" : 200.0, "NORTON_N" : 5.0}
        _, stresses, _, _ = _run(parameters, {"XX" : ("strain", [[0.0, 0.0], [1.0, 0.05]])}, 100)
        self.assertLess(abs(stresses[-1, 0] / (YIELD + 200.0 * 0.05**0.2) - 1.0), 1.0e-5)

        # Relaxation from 400 MPa: d(s)/dt = -E (s / K)^n, with s the stress over the yield stress
        strain = 400.0 / YOUNG
        controls = {"XX" : ("strain", [[0.0, 0.0], [1.0e-9, strain], [1.0, strain]])}
        exact = YIELD + (300.0**-4 + 4.0 * YOUNG * 1.0 / 200.0**5)**-0.25
        errors = [abs(_run(parameters, controls, steps)[1][-1, 0] - exact) for steps in (400, 800)]
        self.assertLess(errors[1], 0.1)
        self.assertGreater(errors[0] / errors[1], 1.7)

    def test_temperature(self):
        """If only the parameters of the back stress change, without load there are not plastic strains."""
        parameters = {name : value for name, value in PARAMETERS.items() if name not in ("CHABOCHE_C", "CHABOCHE_GAMMA")}
        parameters["CHABOCHE_TEMPERATURE_TABLE"] = [[20.0, C, GAMMA], [400.0, 0.5 * C, GAMMA], [600.0, 0.1 * C, 2.0 * GAMMA]]
        settings = _settings(parameters, {"XX" : ("strain", [[0.0, 0.0], [1.0, 0.01]])}, 10, temperature="""{"value" : 210.0}""")
        analysis = MaterialPointAnalysis(settings)
        stresses = np.array(analysis.Run()["CAUCHY_STRESS_VECTOR"])
        reference = _run({**PARAMETERS, "CHABOCHE_C" : [0.75 * C]}, {"XX" : ("strain", [[0.0, 0.0], [1.0, 0.01]])}, 10)[1]
        np.testing.assert_allclose(stresses, reference, rtol=1.0e-9)

        # Load, unload, and change of the temperature
        settings = _settings(parameters, {"XX" : ("stress", [[0.0, 0.0], [1.0, 180.0], [2.0, 0.0], [4.0, 0.0]])}, 40, 4.0, temperature="""{"table" : [[2.0, 20.0], [4.0, 700.0]]}""")
        strains = np.array(MaterialPointAnalysis(settings).Run()["STRAIN"])
        self.assertGreater(strains[20, 0], 0.001)
        np.testing.assert_allclose(strains[20:], strains[[20]].repeat(20, 0), atol=1.0e-12)

    def test_memory(self):
        """The stress of small cycles is larger after a large one, and does not change with eta = 1/2. With a smaller eta it is forgotten."""
        parameters = {**PARAMETERS, "CHABOCHE_MEMORY_Q0" : 10.0, "CHABOCHE_MEMORY_QM" : 150.0, "CHABOCHE_MEMORY_MU" : 60.0}
        small, large = _cycles(0.004, 40), _cycles(0.015, 40)
        first = _run(parameters, {"XX" : ("strain", small)}, 400, 40.0)
        both_path = large + [[40.0 + time, value] for time, value in small[1:]]
        both = _run(parameters, {"XX" : ("strain", both_path)}, 800, 80.0)
        memory = [result[3].driver.GetConstitutiveLaw().GetValue(CLA.PLASTIC_STRAIN_MEMORY) for result in (first, both)]
        # It is half of the largest range of the plastic strain
        for radius, plastic in ((memory[0], first[2]), (memory[1], both[2])):
            self.assertLess(abs(radius / (0.5 * (plastic.max() - plastic.min())) - 1.0), 1.0e-6)
        amplitudes = [result[1][-20:, 0].max() for result in (first, both)]
        self.assertGreater(amplitudes[1] - amplitudes[0], 40.0)
        # The sphere only grows when the strain goes out of it, so the other values of eta change the speed
        low = _run({**parameters, "CHABOCHE_MEMORY_ETA" : 0.1}, {"XX" : ("strain", large)}, 400, 40.0)
        self.assertLess(low[3].driver.GetConstitutiveLaw().GetValue(CLA.PLASTIC_STRAIN_MEMORY), memory[1])

    def test_non_proportional_loads(self):
        """Tension with cycles of shear. delta only acts if the direction changes, and it reduces the ratcheting."""
        parameters = {**PARAMETERS, "YIELD_STRESS_INFINITY" : YIELD}
        tension = {"XX" : ("strain", [[0.0, 0.0], [1.0, 0.01], [2.0, -0.01]])}
        np.testing.assert_allclose(_run({**parameters, "CHABOCHE_DELTA" : [0.1]}, tension, 20, 2.0)[1], _run(parameters, tension, 20, 2.0)[1], atol=1.0e-9)
        controls = {"XX" : ("stress", [[0.0, 0.0], [1.0, 60.0], [31.0, 60.0]]), "XY" : ("strain", [[0.0, 0.0], [1.0, 0.0]] + [[i + 2.0, 0.008 * (-1.0)**i] for i in range(30)])}
        strains = [_run({**parameters, "CHABOCHE_DELTA" : [delta]}, controls, 31 * 20, 31.0)[0][-1, 0] for delta in (1.0, 0.5, 0.0)]
        self.assertGreater(strains[0], 0.02)
        self.assertLess(strains[1], 0.8 * strains[0])
        self.assertLess(strains[2], 0.3 * strains[0])

    def test_recovery(self):
        """The back stress disappears with time when there is not a load. Afterwards the compression yields later."""
        def solve(**others):
            path = [[0.0, 0.0], [1.0, 180.0], [2.0, 0.0], [102.0, 0.0]]
            analysis = _run({**PARAMETERS, **others}, {"XX" : ("stress", path)}, 102, 102.0)[3]
            law = analysis.driver.GetConstitutiveLaw()
            return np.array(law.GetValue(KM.INTERNAL_VARIABLES))[6:-6]
        initial = solve()
        back_strain = initial[16:22] # p, p_h, r, q, plastic strain and center of the memory
        self.assertGreater(back_strain[0], 1.0e-3)
        zero = solve(CHABOCHE_RECOVERY_TIME=[0.0], CHABOCHE_RECOVERY_STRESS=[50.0], CHABOCHE_RECOVERY_EXPONENT=[4.0])
        np.testing.assert_array_equal(zero, initial)
        # Power law, with the exact solution of the 101 s after the maximum: the result does not depend on the steps
        recovered = solve(CHABOCHE_RECOVERY_TIME=[50.0], CHABOCHE_RECOVERY_STRESS=[50.0], CHABOCHE_RECOVERY_EXPONENT=[4.0])[16]
        stress = C * back_strain[0]
        self.assertLess(abs(recovered / back_strain[0] - (1.0 + 3.0 * (stress / 50.0)**3 * 101.0 / 50.0)**(-1.0 / 3.0)), 0.01)
        restored = solve(HARDENING_RESTORATION_RATE=0.1)
        self.assertLess(abs(restored[16] / back_strain[0]), 1.0e-4)
        self.assertLess(restored[1], 1.0e-4 * restored[0])

    def test_reductions(self):
        """Plane strain, axisymmetric, plane stress and uniaxial, compared with the law in 3D"""
        path = [[0.0, 0.0], [1.0, 0.01], [2.0, -0.01]]
        reference = _run(PARAMETERS, {"XX" : ("strain", path)}, 20, 2.0)[1]
        for law, others in (("SmallStrainImplicitChabocheAxisymmetric2DLaw", {}), ("""{"name" : "PlaneStressReduction2DLaw", "base_law" : "%s"}""" % LAW, {}),
                            ("""{"name" : "UniaxialReduction1DLaw", "base_law" : "%s"}""" % LAW, {})):
            settings = _settings(PARAMETERS, {"XX" : ("strain", path)}, 20, 2.0)
            settings.RemoveValue("constitutive_law")
            if law.startswith("{"): settings.AddValue("constitutive_law", KM.Parameters(law))
            else: settings.AddString("constitutive_law", law)
            stresses = np.array(MaterialPointAnalysis(settings).Run()["CAUCHY_STRESS_VECTOR"])
            np.testing.assert_allclose(stresses[:, 0], reference[:, 0], rtol=1.0e-7)
        controls = {"XX" : ("strain", path), "ZZ" : ("strain", [[0.0, 0.0], [1.0, 0.0]])}
        plane_strain = _run(PARAMETERS, {"XX" : ("strain", path)}, 20, 2.0, "SmallStrainImplicitChabochePlaneStrain2DLaw")[1]
        np.testing.assert_allclose(plane_strain[:, :2], _run(PARAMETERS, controls, 20, 2.0)[1][:, :2], atol=1.0e-6)

    def test_robustness(self):
        several = {**PARAMETERS, "CHABOCHE_C" : [60000.0, 8000.0, 500.0], "CHABOCHE_GAMMA" : [600.0, 60.0, 0.0]}
        cases = {
            "basic" : PARAMETERS,
            "several" : several,
            "viscous" : {**several, "NORTON_K" : 150.0, "NORTON_N" : 8.0},
            "without threshold" : {**several, "YIELD_STRESS" : 0.0, "YIELD_STRESS_INFINITY" : 0.0, "NORTON_K" : 300.0, "NORTON_N" : 12.0},
            "non proportional" : {**several, "CHABOCHE_DELTA" : [0.1, 0.5, 1.0], "CHABOCHE_C_RATIO" : 1.4, "CHABOCHE_C_EXPONENT" : 50.0, "CHABOCHE_GAMMA_RATIO" : 0.5},
            "memory and recovery" : {**several, "CHABOCHE_MEMORY_Q0" : 10.0, "CHABOCHE_MEMORY_QM" : 90.0, "CHABOCHE_MEMORY_MU" : 50.0, "NORTON_K" : 100.0, "NORTON_N" : 4.0,
                "CHABOCHE_RECOVERY_TIME" : [0.5, 2.0, 0.0], "CHABOCHE_RECOVERY_STRESS" : [50.0, 50.0, 1.0], "CHABOCHE_RECOVERY_EXPONENT" : [2.0, 3.0, 1.0], "HARDENING_RESTORATION_RATE" : 0.1}
        }
        controls = {"XX" : ("strain", [[0.0, 0.0], [0.5, 0.006], [1.0, -0.004]]), "XY" : ("strain", [[0.0, 0.0], [0.3, 0.0], [0.6, 0.007], [1.0, 0.001]]), "YZ" : ("strain", [[0.0, 0.0], [1.0, 0.003]])}
        for name, parameters in cases.items():
            settings = KM.Parameters("""{"analysis" : {}, "optional_parameters" : []}""")
            settings["analysis"] = _settings(parameters, controls, 200)
            optional = [key for key in parameters if key not in ("YOUNG_MODULUS", "POISSON_RATIO", "YIELD_STRESS", "CHABOCHE_C", "CHABOCHE_GAMMA")]
            settings["optional_parameters"].SetStringArray(optional)
            for result in RunLawRobustnessSuite(settings).values():
                with self.subTest(case=name, check=result.name):
                    self.assertTrue(result.passed, msg=str(result))
        uniaxial = KM.Parameters("""{"analysis" : {}, "optional_parameters" : []}""")
        uniaxial["analysis"] = _settings(cases["memory and recovery"], {"XX" : controls["XX"]}, 800, law=UNIAXIAL_LAW)
        uniaxial["optional_parameters"].SetStringArray([key for key in cases["memory and recovery"] if key not in ("YOUNG_MODULUS", "YIELD_STRESS", "CHABOCHE_C", "CHABOCHE_GAMMA")])
        for result in RunLawRobustnessSuite(uniaxial).values():
            with self.subTest(case="uniaxial", check=result.name):
                self.assertTrue(result.passed is not False, msg=str(result))

    def test_check(self):
        def check(**others):
            parameters = {**PARAMETERS, **others}
            _run({name : value for name, value in parameters.items() if value is not None}, {"XX" : ("strain", [[0.0, 0.0], [1.0, 0.001]])}, 1)
        check()
        for parameters, message in (({"CHABOCHE_GAMMA" : [1.0, 2.0]}, "has 2 values instead of 1"), ({"CHABOCHE_C" : [1.0] * 6, "CHABOCHE_GAMMA" : [1.0] * 6}, "The maximum is 5"), ({"CHABOCHE_C" : [-1.0]}, "negative values"),
                                    ({"NORTON_K" : 10.0}, "NORTON_N is not defined"), ({"CHABOCHE_MEMORY_MU" : 1.0}, "CHABOCHE_MEMORY_Q0 is not defined"), ({"CHABOCHE_C" : None}, "CHABOCHE_C is not defined"),
                                    ({"CHABOCHE_RECOVERY_TIME" : [1.0], "CHABOCHE_RECOVERY_EXPONENT" : [2.0]}, "CHABOCHE_RECOVERY_STRESS is needed"), ({"CHABOCHE_DELTA" : [2.0]}, "must be between 0 and 1")):
            with self.assertRaisesRegex(Exception, message):
                check(**parameters)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
