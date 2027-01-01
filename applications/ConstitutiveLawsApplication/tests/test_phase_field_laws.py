import json

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis
from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite

E, NU = 210.0e3, 0.3
MATERIAL = {"YOUNG_MODULUS" : E, "POISSON_RATIO" : NU, "FRACTURE_ENERGY" : 2.7, "PHASE_FIELD_LENGTH_SCALE" : 0.015, "PHASE_FIELD_MODEL" : "AT2"}
LAME, SHEAR = E * NU / ((1.0 + NU) * (1.0 - 2.0 * NU)), 0.5 * E / (1.0 + NU)
NAMES = ("XX", "YY", "ZZ", "XY", "YZ", "XZ")
SPLITS = ("none", "volumetric_deviatoric", "spectral", "no_tension", "rankine")
RESIDUAL = 1.0e-7


def _settings(strain, phase_field, law="SmallStrainPhaseField3DLaw", names=NAMES, steps=1, variables=("CRACK_DRIVING_ENERGY", "CRACK_DRIVING_ENERGY_HISTORY", "DAMAGE"), conditions=(), **changes):
    """The strain is a value for each component, or several ones at equal intervals"""
    table = lambda values: [[i / max(1, len(values) - 1), float(value)] for i, value in enumerate(values)]
    controls = {name : {"type" : "strain", "table" : table([0.0] + list(np.atleast_1d(value)))} for name, value in zip(names, strain)}
    controls.update({name : {"type" : "stress", "table" : [[0.0, 0.0], [1.0, 0.0]]} for name in conditions})
    return KM.Parameters(json.dumps({"constitutive_law" : law, "material_parameters" : dict(MATERIAL, **changes), "controls" : controls, "time_steps" : {"number_of_steps" : steps},
        "nodal_variables" : {"CRACK_PHASE_FIELD" : {"table" : [[0.0, phase_field], [1.0, phase_field]]}}, "output_variables" : list(variables)}))


def _run(*args, **kwargs):
    results = MaterialPointAnalysis(_settings(*args, **kwargs)).Run()
    return {name : np.array(values) for name, values in results.items()}


def _elastic(strain):
    return LAME * strain.sum() + 2.0 * SHEAR * strain


class TestPhaseFieldLaws(KratosUnittest.TestCase):

    def test_energy_splits(self):
        """Energies and stresses with the closed expressions of each split"""
        d = 0.6
        g = (1.0 - RESIDUAL) * (1.0 - d)**2 + RESIDUAL
        positive = lambda x: np.maximum(x, 0.0)
        for strain in np.array([[1.0, 2.0, 0.5], [1.0, -0.2, -0.1], [-1.0, -2.0, -0.3], [1.0, -2.0, 0.3], [0.1, -2.0, -3.0]]) * 1.0e-3:
            stress, trace = _elastic(strain), strain.sum()
            # The negative stress of the masonry is the nearest admissible one, with the norm of the compliance
            best = None
            for active in np.ndindex(2, 2, 2):
                free = np.flatnonzero(active)
                candidate = np.zeros(3)
                if len(free):
                    compliance = (1.0 + NU) / E * np.eye(3) - NU / E
                    candidate[free] = np.linalg.solve(compliance[np.ix_(free, free)], strain[free])
                if candidate.max() > 1.0e-9: continue
                compliance = (1.0 + NU) / E * np.eye(3) - NU / E
                distance = (stress - candidate) @ compliance @ (stress - candidate)
                if best is None or distance < best[0]: best = (distance, candidate)
            negative = {"none" : np.zeros(3), "rankine" : np.zeros(3), "volumetric_deviatoric" : np.full(3, (LAME + 2.0 * SHEAR / 3.0) * min(trace, 0.0)),
                "spectral" : LAME * min(trace, 0.0) + 2.0 * SHEAR * np.minimum(strain, 0.0), "no_tension" : best[1]}
            deviator = strain - trace / 3.0
            energy = {"none" : 0.5 * stress @ strain, "rankine" : 0.5 * max(stress.max(), 0.0)**2 / E, "volumetric_deviatoric" : 0.5 * (LAME + 2.0 * SHEAR / 3.0) * max(trace, 0.0)**2 + SHEAR * deviator @ deviator,
                "spectral" : 0.5 * LAME * max(trace, 0.0)**2 + SHEAR * np.sum(positive(strain)**2), "no_tension" : 0.5 * best[0]}
            for split in SPLITS:
                with self.subTest(strain=strain, split=split):
                    results = _run(list(strain) + [0.0] * 3, d, PHASE_FIELD_ENERGY_SPLIT=split)
                    np.testing.assert_allclose(results["CAUCHY_STRESS_VECTOR"][-1][:3], g * (stress - negative[split]) + negative[split], atol=1.0e-9 * E)
                    self.assertAlmostEqual(results["CRACK_DRIVING_ENERGY"][-1], energy[split], delta=1.0e-9)
                    self.assertAlmostEqual(results["DAMAGE"][-1], 1.0 - g, 12)
                    hybrid = _run(list(strain) + [0.0] * 3, d, PHASE_FIELD_ENERGY_SPLIT=split, PHASE_FIELD_HYBRID_FORMULATION=True)
                    np.testing.assert_allclose(hybrid["CAUCHY_STRESS_VECTOR"][-1][:3], g * stress, atol=1.0e-9 * E)
                    self.assertAlmostEqual(hybrid["CRACK_DRIVING_ENERGY"][-1], energy[split], delta=1.0e-9)

    def test_history(self):
        """The largest energy is kept in the unloading, and the stress has no memory"""
        results = _run([[1.0e-3, 0.0, 2.0e-3, 0.0]] + [0.0] * 5, 0.3, steps=8, PHASE_FIELD_ENERGY_SPLIT="spectral")
        energy, history = results["CRACK_DRIVING_ENERGY"], results["CRACK_DRIVING_ENERGY_HISTORY"]
        np.testing.assert_allclose(history, np.maximum.accumulate(energy), atol=1.0e-12)
        self.assertGreater(history[3], 0.0)
        np.testing.assert_allclose(results["CAUCHY_STRESS_VECTOR"][3], 0.0, atol=1.0e-9)

    def test_plane_stress(self):
        """With the wrapper of plane stress and a sound material"""
        law = {"name" : "PlaneStressReduction2DLaw", "base_law" : {"name" : "SmallStrainPhaseField3DLaw"}}
        strain = np.array([1.0e-3, -2.0e-4, 3.0e-4])
        for split in ("spectral", "rankine"):
            results = _run(strain, 0.0, law=law, names=("XX", "YY", "XY"), variables=(), PHASE_FIELD_ENERGY_SPLIT=split)
            modulus = E / (1.0 - NU**2)
            exact = [modulus * (strain[0] + NU * strain[1]), modulus * (strain[1] + NU * strain[0]), SHEAR * strain[2]]
            np.testing.assert_allclose(results["CAUCHY_STRESS_VECTOR"][-1], exact, rtol=1.0e-6)

    def test_robustness(self):
        factors = {"XX" : (2.0, -3.0), "YY" : (-3.0, 1.0), "ZZ" : (0.5, -2.0), "XY" : (3.0, 5.0), "YZ" : (1.0, -2.0), "XZ" : (-1.0, 2.0)}
        for hypothesis, names in (("3D", NAMES), ("Axisymmetric2D", NAMES[:4]), ("PlaneStrain2D", ("XX", "YY", "XY"))):
            for split in SPLITS:
                strain = [[1.0e-3 * factor for factor in factors[name]] for name in names]
                settings = KM.Parameters("""{"optional_parameters" : ["PHASE_FIELD_ENERGY_SPLIT", "PHASE_FIELD_MODEL"]}""")
                settings.AddValue("analysis", _settings(strain, 0.5, law="SmallStrainPhaseField" + hypothesis + "Law", names=names, steps=37, PHASE_FIELD_ENERGY_SPLIT=split))
                for result in RunLawRobustnessSuite(settings).values():
                    with self.subTest(hypothesis=hypothesis, split=split, check=result.name): self.assertTrue(result.passed is not False, msg=str(result))

    def test_errors(self):
        for changes, message in (({"PHASE_FIELD_ENERGY_SPLIT" : "other"}, "must be \"none\""), ({"PHASE_FIELD_MODEL" : "other"}, "PHASE_FIELD_MODEL"),
                ({"PHASE_FIELD_MODEL" : "PF_CZM", "PHASE_FIELD_TENSILE_STRENGTH" : 2.0e4}, "PHASE_FIELD_LENGTH_SCALE")):
            with self.assertRaisesRegex(Exception, message): _run([1.0e-4] + [0.0] * 5, 0.0, **changes)


if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
