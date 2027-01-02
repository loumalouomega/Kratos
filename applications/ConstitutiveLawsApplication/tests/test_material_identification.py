import math
import os

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.ConstitutiveLawsApplication.material_identification import CreateExperiment, FunctionExperiment, MaterialIdentification, _student_factor

STEEL = {"YOUNG_MODULUS" : 200.0e3, "YIELD_STRESS" : 200.0, "YIELD_STRESS_INFINITY" : 260.0, "ISOTROPIC_HARDENING_EXPONENT" : 10.0, "CHABOCHE_C" : [60000.0, 8000.0], "CHABOCHE_GAMMA" : [600.0, 60.0]}


def _path(points, number):
    return np.concatenate([np.linspace(a, b, number + 1)[1:] for a, b in zip([0.0] + points[:-1], points)])


def _measure(law, material, test, column, noise, seed, others=()):
    """Values of the law with noise"""
    size = len(next(value for value in test["data"].values()))
    for name in (column,) + tuple(others): test["data"][name] = np.zeros(size)
    experiment = CreateExperiment(law, test)
    values = experiment.Calculate(material).reshape(-1, size)
    generator = np.random.default_rng(seed)
    for observation, exact in zip(experiment.observations, values):
        deviation = noise * np.abs(exact).max()
        test["data"][observation["name"]] = exact + deviation * generator.standard_normal(size)
        test.setdefault("standard_deviation", {})[observation["name"]] = deviation
    return test


class TestMaterialIdentification(KratosUnittest.TestCase):

    def _check(self, result, exact, confidence_factor=3.3):
        """In the interval of 99.9 %, and with errors that are not large"""
        for name, value in exact.items():
            self.assertNotIn(name, result.undetermined)
            self.assertLess(abs(math.log(result.values[name] / value)), confidence_factor * result.relative_errors[name] + 1.0e-5, msg=name)

    def _steel_settings(self, tests):
        constant = {**STEEL, "CHABOCHE_C" : [1.0, 1.0], "CHABOCHE_GAMMA" : [1.0, 1.0]}
        return {"constitutive_law" : "UniaxialChabocheLaw", "material_parameters" : constant, "tests" : tests, "parameters" : {
            "YOUNG_MODULUS" : {"initial" : 150.0e3, "bounds" : [1.0e5, 3.0e5]},
            "YIELD_STRESS" : {"initial" : 150.0, "bounds" : [50.0, 400.0]},
            "CHABOCHE_C[0]" : {"initial" : 30000.0, "bounds" : [2.0e4, 2.0e5]},
            "CHABOCHE_GAMMA[0]" : {"initial" : 300.0, "bounds" : [200.0, 2000.0]},
            "CHABOCHE_C[1]" : {"initial" : 4000.0, "bounds" : [1.0e3, 2.0e4]},
            "CHABOCHE_GAMMA[1]" : {"initial" : 30.0, "bounds" : [5.0, 200.0]},
            "YIELD_STRESS_INFINITY" : {"initial" : 300.0, "bounds" : [200.0, 500.0]},
            "ISOTROPIC_HARDENING_EXPONENT" : {"initial" : 5.0, "bounds" : [1.0, 50.0]}}}

    def test_chaboche(self):
        """Tension and cycles with 1 % of noise"""
        law = "UniaxialChabocheLaw"
        tension = _measure(law, STEEL, {"type" : "tension", "data" : {"strain" : np.linspace(0.0, 0.05, 101)}}, "stress", 0.01, 1)
        cycles = _measure(law, STEEL, {"type" : "cyclic", "data" : {"strain" : _path([0.01, -0.01] * 6, 20)}}, "stress", 0.01, 2)
        result = MaterialIdentification(self._steel_settings([tension, cycles])).Run()
        exact = {name : value for name, value in STEEL.items() if not isinstance(value, list)}
        for i in range(2): exact.update({"CHABOCHE_C[%d]" % i : STEEL["CHABOCHE_C"][i], "CHABOCHE_GAMMA[%d]" % i : STEEL["CHABOCHE_GAMMA"][i]})
        self.assertEqual(result.at_bounds, [])
        self.assertAlmostEqual(result.noise, 1.0, delta=0.1)
        self._check(result, exact)
        self.assertLess(result.relative_errors["YIELD_STRESS"], 0.03)
        parameters = result.GetMaterialParameters()
        self.assertAlmostEqual(parameters["CHABOCHE_C"][1].GetDouble(), result.values["CHABOCHE_C[1]"])
        self.assertIn("YIELD_STRESS_INFINITY", str(result))

    def test_undetermined(self):
        """Without plasticity only the elastic modulus is seen. In one tension test the isotropic and the kinematic hardening are the same"""
        law = "UniaxialChabocheLaw"
        settings = self._steel_settings([_measure(law, STEEL, {"type" : "tension", "data" : {"strain" : np.linspace(1.0e-5, 5.0e-4, 30)}}, "stress", 0.01, 1)])
        result = MaterialIdentification(settings).Run()
        self.assertEqual(set(result.undetermined) | set(result.at_bounds), set(result.values) - {"YOUNG_MODULUS"})
        self.assertAlmostEqual(result.values["YOUNG_MODULUS"] / STEEL["YOUNG_MODULUS"], 1.0, 1)
        self.assertIn("NOT DETERMINED", str(result))

        bilinear = {"YOUNG_MODULUS" : 200.0e3, "YIELD_STRESS" : 200.0, "ISOTROPIC_HARDENING_MODULUS" : 1000.0, "CHABOCHE_C" : [1000.0], "CHABOCHE_GAMMA" : [0.0]}
        parameters = {"YIELD_STRESS" : {"initial" : 250.0}, "ISOTROPIC_HARDENING_MODULUS" : {"initial" : 500.0}, "CHABOCHE_C[0]" : {"initial" : 700.0}}
        tension = _measure(law, bilinear, {"type" : "tension", "data" : {"strain" : np.linspace(0.0, 0.1, 51)}}, "stress", 0.005, 3)
        settings = {"constitutive_law" : law, "material_parameters" : bilinear, "parameters" : parameters, "tests" : [tension]}
        result = MaterialIdentification(settings).Run()
        self.assertEqual(set(result.undetermined), {"ISOTROPIC_HARDENING_MODULUS", "CHABOCHE_C[0]"})
        self.assertAlmostEqual((result.values["ISOTROPIC_HARDENING_MODULUS"] + result.values["CHABOCHE_C[0]"]) / 2000.0, 1.0, 1)
        # One cycle is enough
        settings["tests"].append(_measure(law, bilinear, {"type" : "cyclic", "data" : {"strain" : _path([0.05, -0.05], 25)}}, "stress", 0.005, 4))
        result = MaterialIdentification(settings).Run()
        self.assertEqual(result.undetermined, [])
        self._check(result, {"YIELD_STRESS" : 200.0, "ISOTROPIC_HARDENING_MODULUS" : 1000.0, "CHABOCHE_C[0]" : 1000.0})

    def test_coverage(self):
        """The exact value is in the interval of 95 % in 95 % of the cases"""
        exact, strain, inside = np.array([3.0, 0.5]), np.linspace(0.1, 1.0, 12), 0
        generator = np.random.default_rng(5)
        function = lambda material: material["A"] * strain**material["B"]
        number = 400
        for _ in range(number):
            settings = {"parameters" : {"A" : {"initial" : 1.0}, "B" : {"initial" : 1.0}}, "relative_increment" : 1.0e-6}
            identification = MaterialIdentification(settings)
            identification.AddExperiment(FunctionExperiment("power", function, exact[0] * strain**exact[1] + 0.05 * generator.standard_normal(12), 0.05))
            result = identification.Run()
            inside += sum(interval[0] < value < interval[1] for value, interval in zip(exact, result.intervals.values()))
        self.assertAlmostEqual(inside / (2.0 * number), 0.95, delta=0.03)
        for freedom, value in ((5, 2.5706), (10, 2.2281), (100, 1.9840)): self.assertAlmostEqual(_student_factor(0.95, freedom), value, delta=0.005)

    def test_creep(self):
        law, steel = "SmallStrainImplicitLemaitreCreep3DLaw", {"YOUNG_MODULUS" : 150.0e3, "POISSON_RATIO" : 0.3, "CREEP_K" : 2000.0, "CREEP_N" : 5.0, "CREEP_M_INVERSE" : 0.1}
        tests = []
        for i, stress in enumerate((100.0, 150.0, 200.0)):
            tests.append(_measure(law, steel, {"type" : "creep", "data" : {"time" : np.geomspace(1.0, 1.0e4, 15)}, "stress" : stress, "only_creep_strain" : i == 1, "name" : "{} MPa".format(stress)}, "strain", 0.01, 10 + i))
        tests.append(_measure(law, steel, {"type" : "relaxation", "data" : {"time" : np.geomspace(1.0, 1.0e4, 15)}, "strain" : 1.0e-3}, "stress", 0.01, 20))
        settings = {"constitutive_law" : law, "material_parameters" : steel, "tests" : tests, "parameters" : {
            "CREEP_K" : {"initial" : 1000.0}, "CREEP_N" : {"initial" : 3.0, "bounds" : [1.0, 20.0]}, "CREEP_M_INVERSE" : {"initial" : 0.05, "bounds" : [0.0, 1.0], "scale" : "linear"}}}
        result = MaterialIdentification(settings).Run()
        for name in settings["parameters"]:
            factor = steel[name] if name != "CREEP_M_INVERSE" else 1.0
            self.assertLess(abs(result.values[name] - steel[name]), 3.3 * result.relative_errors[name] * factor)
            self.assertAlmostEqual(result.values[name] / steel[name], 1.0, delta=0.15)
        self.assertEqual(list(result.experiment_errors), ["100.0 MPa", "150.0 MPa", "200.0 MPa", "relaxation"])

    def test_soils(self):
        """Drained and undrained triaxial tests, and an oedometer, with Cam clay"""
        law = "SmallStrainImplicitModifiedCamClay3DLaw"
        clay = {"CRITICAL_STATE_LINE" : 1.2, "NORMAL_COMPRESSION_SLOPE" : 0.2, "SWELLING_SLOPE" : 0.04, "INITIAL_VOID_RATIO" : 1.0, "SHEAR_MODULUS" : 3000.0, "OVER_CONSOLIDATION_RATIO" : 1.0}
        strain = np.linspace(0.002, 0.15, 30)
        stresses = np.concatenate((np.geomspace(110.0, 800.0, 12), np.geomspace(700.0, 200.0, 6)))
        tests = [
            _measure(law, clay, {"type" : "triaxial", "cell_pressure" : 100.0, "data" : {"axial_strain" : strain}}, "deviator", 0.01, 30, ["volumetric_strain"]),
            _measure(law, clay, {"type" : "triaxial", "cell_pressure" : 100.0, "undrained" : True, "data" : {"axial_strain" : strain}}, "deviator", 0.01, 31, ["pore_pressure"]),
            _measure(law, clay, {"type" : "oedometer", "initial_stress" : 100.0, "data" : {"axial_stress" : stresses}}, "axial_strain", 0.01, 32)]
        # Undrained strength, and the pressure is the total mean stress minus the effective one
        self.assertAlmostEqual(tests[1]["data"]["deviator"][-1] / (1.2 * 100.0 * 0.5**0.8), 1.0, delta=0.05)
        self.assertAlmostEqual(tests[1]["data"]["pore_pressure"][-1] / (100.0 + 1.2 * 100.0 * 0.5**0.8 / 3.0 - 100.0 * 0.5**0.8), 1.0, delta=0.05)
        names = ("CRITICAL_STATE_LINE", "NORMAL_COMPRESSION_SLOPE", "SWELLING_SLOPE", "SHEAR_MODULUS")
        result = MaterialIdentification({"constitutive_law" : law, "material_parameters" : clay, "tests" : tests, "parameters" : {name : {"initial" : factor * clay[name]} for name, factor in zip(names, (0.8, 1.3, 0.7, 2.0))}}).Run()
        self._check(result, {name : clay[name] for name in names})
        self.assertAlmostEqual(result.noise, 1.0, delta=0.15)

    def test_starts(self):
        """A function with several minima, and bounds"""
        x = np.linspace(0.0, 3.0, 40)
        settings = {"parameters" : {"W" : {"initial" : 1.0, "bounds" : [0.5, 20.0]}}, "random_seed" : 1}
        results = []
        for starts in (1, 12):
            identification = MaterialIdentification({**settings, "number_of_starts" : starts})
            identification.AddExperiment(FunctionExperiment("sine", lambda material: np.sin(material["W"] * x), np.sin(7.0 * x)))
            results.append(identification.Run())
        self.assertGreater(abs(results[0].values["W"] - 7.0), 0.5)
        self.assertAlmostEqual(results[1].values["W"], 7.0, 6)
        self.assertEqual(len(results[1].costs), 12)
        identification = MaterialIdentification({"parameters" : {"W" : {"initial" : 1.0, "bounds" : [0.5, 2.0]}, "A" : {"initial" : 1.0}}})
        identification.AddExperiment(FunctionExperiment("line", lambda material: material["A"] + material["W"] * x, 2.0 + 3.0 * x))
        result = identification.Run()
        self.assertEqual(result.at_bounds, ["W"])
        self.assertAlmostEqual(result.values["W"], 2.0, 12)
        self.assertAlmostEqual(result.values["A"], 2.0 + x.mean(), 6)

    def test_files_and_processes(self):
        """The data in a file, the settings in Parameters, and the calculations in two processes"""
        name = "identification_data.csv"
        self.addCleanup(lambda: os.path.exists(name) and os.remove(name))
        steel = {"YOUNG_MODULUS" : 200.0e3, "YIELD_STRESS" : 200.0, "ISOTROPIC_HARDENING_MODULUS" : 1000.0, "CHABOCHE_C" : [0.0], "CHABOCHE_GAMMA" : [0.0]}
        strain = np.linspace(0.0, 0.01, 21)
        stress = CreateExperiment("UniaxialChabocheLaw", {"type" : "tension", "data" : {"strain" : strain, "stress" : strain}}).Calculate(steel)
        np.savetxt(name, np.column_stack((strain, stress)), delimiter=",", header="strain,stress", comments="")
        results = []
        for processes in (1, 2):
            settings = KM.Parameters("""{"constitutive_law" : "UniaxialChabocheLaw", "material_parameters" : {"YOUNG_MODULUS" : 200.0e3, "CHABOCHE_C" : [0.0], "CHABOCHE_GAMMA" : [0.0]}, "number_of_processes" : %d,
                "parameters" : {"YIELD_STRESS" : {"initial" : 100.0}, "ISOTROPIC_HARDENING_MODULUS" : {"initial" : 3000.0}}, "tests" : [{"type" : "tension", "data_file" : "%s"}]}""" % (processes, name))
            results.append(MaterialIdentification(settings).Run())
            self.assertAlmostEqual(results[-1].values["YIELD_STRESS"] / 200.0, 1.0, 5)
            self.assertAlmostEqual(results[-1].values["ISOTROPIC_HARDENING_MODULUS"] / 1000.0, 1.0, 3)
        self.assertEqual(results[0].values, results[1].values)

    def test_errors(self):
        law = "UniaxialChabocheLaw"
        with self.assertRaisesRegex(Exception, "Unknown type of test"): CreateExperiment(law, {"type" : "torsion"})
        with self.assertRaisesRegex(Exception, "needs the column \"stress\""): CreateExperiment(law, {"type" : "tension", "data" : {"strain" : [0.1]}})
        with self.assertRaisesRegex(Exception, "does not use the columns time"): CreateExperiment(law, {"type" : "tension", "data" : {"strain" : [0.1], "stress" : [1.0], "time" : [0.0]}})
        with self.assertRaisesRegex(Exception, "axisymmetric solids"): CreateExperiment(law, {"type" : "triaxial", "data" : {"axial_strain" : [0.1], "deviator" : [1.0]}})
        with self.assertRaisesRegex(Exception, "out of its bounds"): MaterialIdentification({"parameters" : {"A" : {"initial" : 1.0, "bounds" : [2.0, 3.0]}}})
        with self.assertRaisesRegex(Exception, "\"linear\""): MaterialIdentification({"parameters" : {"A" : {"initial" : -1.0, "bounds" : [-2.0, 3.0]}}})
        with self.assertRaisesRegex(Exception, "There are no tests"): MaterialIdentification({"parameters" : {"A" : {"initial" : 1.0}}}).Run()


if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
