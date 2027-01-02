import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite
from test_critical_state_laws import _settings, _run

K, RATE = 3.0, 1.0e-2


class TestNortonHoffLaw(KratosUnittest.TestCase):

    def test_von_mises(self):
        """q = k (e_eq / e0)^(m-1)"""
        for exponent in (2.0, 1.5, 1.05):
            parameters = {"YIELD_STRESS" : K, "NORTON_HOFF_EXPONENT" : exponent, "NORTON_HOFF_REFERENCE_RATE" : RATE}
            controls = {name : ("strain", value) for name, value in (("XX", -0.01), ("YY", -0.01), ("ZZ", 0.02), ("XY", 0.0), ("YZ", 0.0), ("XZ", 0.0))}
            _, stress, _ = _run("SmallStrainNortonHoff3DLaw", parameters, [0.0] * 6, controls, 4)
            for step in range(4):
                expected = K * (0.02 * (step + 1) / 4 / RATE)**(exponent - 1.0)
                self.assertAlmostEqual((stress[step, 2] - stress[step, 0]) / expected, 1.0, 6)

    def test_drucker_prager(self):
        """With the exponent near 1 and the strains normal to the surface, the stress is on it: q + 3 a mean = k"""
        a = 0.2
        strain = np.array([-0.01, -0.01, 0.02]) + a * 0.02
        controls = {name : ("strain", float(value)) for name, value in zip(("XX", "YY", "ZZ", "XY", "YZ", "XZ"), list(strain) + [0.0] * 3)}
        parameters = {"YIELD_STRESS" : K, "DRUCKER_PRAGER_COEFFICIENT" : a, "NORTON_HOFF_EXPONENT" : 1.001, "NORTON_HOFF_REFERENCE_RATE" : 0.02}
        _, stress, _ = _run("SmallStrainNortonHoff3DLaw", parameters, [0.0] * 6, controls, 1)
        self.assertAlmostEqual((stress[-1, 2] - stress[-1, 0] + a * stress[-1, :3].sum()) / K, 1.0, 2)

    def test_missing_data(self):
        """They can be in the ProcessInfo, which Check does not see, so the calculation reports them"""
        parameters = {"YIELD_STRESS" : K, "NORTON_HOFF_EXPONENT" : 1.5, "NORTON_HOFF_REFERENCE_RATE" : RATE}
        for name in ("NORTON_HOFF_EXPONENT", "NORTON_HOFF_REFERENCE_RATE"):
            with self.assertRaisesRegex(Exception, name):
                _run("SmallStrainNortonHoff3DLaw", {key : value for key, value in parameters.items() if key != name}, [0.0] * 6, {"XX" : ("strain", 0.01)}, 1)

    def test_robustness(self):
        tables = {"XX" : ("strain", [[0.0, 0.0], [0.4, -0.012], [1.0, 0.02]]), "YY" : ("strain", [[0.0, 0.0], [0.4, 0.02], [1.0, -0.03]]), "XY" : ("strain", [[0.0, 0.0], [0.5, 0.03], [1.0, 0.01]]), "ZZ" : ("strain", [[0.0, 0.0], [1.0, 0.01]])}
        for a in (0.0, 0.2):
            parameters = {"YIELD_STRESS" : K, "DRUCKER_PRAGER_COEFFICIENT" : a, "NORTON_HOFF_EXPONENT" : 1.3, "NORTON_HOFF_REFERENCE_RATE" : RATE, "NORTON_HOFF_VOLUMETRIC_PENALTY" : 10.0}
            for hypothesis, size in (("3D", 6), ("Axisymmetric2D", 4), ("PlaneStrain2D", 3)):
                settings = KM.Parameters("""{"analysis" : {}, "optional_parameters" : ["DRUCKER_PRAGER_COEFFICIENT", "NORTON_HOFF_EXPONENT", "NORTON_HOFF_REFERENCE_RATE", "NORTON_HOFF_VOLUMETRIC_PENALTY"], "tolerances" : {"tangent" : 1e-5, "units" : 1e-7}}""")
                settings["analysis"] = _settings("SmallStrainNortonHoff" + hypothesis + "Law", parameters, [0.0] * size, {key : value for key, value in tables.items() if size > 3 or key != "ZZ"}, 50)
                for result in RunLawRobustnessSuite(settings).values():
                    with self.subTest(coefficient=a, hypothesis=hypothesis, check=result.name):
                        self.assertTrue(result.passed, msg=str(result))


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
