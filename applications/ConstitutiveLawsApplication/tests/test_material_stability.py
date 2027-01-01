import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA
from KratosMultiphysics.ConstitutiveLawsApplication.material_stability_process import MaterialStabilityProcess


def _elastic_matrix(young, poisson):
    shear = young / (2.0 * (1.0 + poisson))
    lame = young * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson))
    matrix = np.zeros((6, 6))
    matrix[:3, :3] = lame
    matrix += np.diag([2.0 * shear] * 3 + [shear] * 3)
    return matrix


def _plastic_matrix(stress, young, poisson, hardening=0.0):
    """Continuum tangent of von Mises in three dimensions. Returns also the elastic one."""
    elastic = _elastic_matrix(young, poisson)
    deviator = np.array(stress, dtype=float)
    deviator[:3] -= deviator[:3].mean()
    equivalent = math.sqrt(1.5 * (np.sum(deviator[:3]**2) + 2.0 * np.sum(deviator[3:]**2)))
    flow = 1.5 * deviator / equivalent * np.array([1.0, 1.0, 1.0, 2.0, 2.0, 2.0])
    product = elastic @ flow
    return elastic - np.outer(product, product) / (flow @ product + hardening), elastic


def _plane_stress(matrix):
    """Removes the component of the thickness, without stress. The shear components of the thickness are not coupled."""
    kept = [0, 1, 3]
    return matrix[np.ix_(kept, kept)] - np.outer(matrix[kept, 2], matrix[2, kept]) / matrix[2, 2]


def _calculate(tangent, elastic):
    value, direction = CLA.MaterialStabilityUtility.CalculateLocalization(KM.Matrix(tangent.tolist()), KM.Matrix(elastic.tolist()))
    return value, np.array(direction)


class TestMaterialStability(KratosUnittest.TestCase):
    def test_band_in_plane_stress(self):
        # The band is at 54.7 degrees from the axis of the tension, so its normal is at 35.3
        tangent, elastic = (_plane_stress(matrix) for matrix in _plastic_matrix([1.0, 0.0, 0.0, 0.0, 0.0, 0.0], 200.0, 0.3))
        value, direction = _calculate(tangent, elastic)
        self.assertAlmostEqual(value, 0.0, 10)
        self.assertLess(abs(math.degrees(math.acos(abs(direction[0]))) - 35.264), 1.0e-2)
        self.assertEqual(direction[2], 0.0)

    def test_band_in_plane_strain(self):
        # Pure shear in the plane, with the deviator of a flow without thickness change: 45 degrees
        full, full_elastic = _plastic_matrix([1.0, -1.0, 0.0, 0.0, 0.0, 0.0], 200.0, 0.3)
        for kept in ([0, 1, 3], [0, 1, 2, 3]):
            value, direction = _calculate(full[np.ix_(kept, kept)], full_elastic[np.ix_(kept, kept)])
            self.assertAlmostEqual(value, 0.0, 10)
            self.assertLess(abs(math.degrees(math.acos(abs(direction[0]))) - 45.0), 1.0e-2)

    def test_three_dimensions(self):
        # The same band in a rotated frame is a plane at 45 degrees from the two principal directions with opposite stresses
        angles = (0.4, 0.9, -0.6)
        c, s = np.cos(angles), np.sin(angles)
        rotation = np.array([[c[0], -s[0], 0], [s[0], c[0], 0], [0, 0, 1]]) @ np.array([[1, 0, 0], [0, c[1], -s[1]], [0, s[1], c[1]]]) @ np.array([[c[2], 0, s[2]], [0, 1, 0], [-s[2], 0, c[2]]])
        tensor = rotation @ np.diag([1.0, -1.0, 0.0]) @ rotation.T
        stress = [tensor[0, 0], tensor[1, 1], tensor[2, 2], tensor[0, 1], tensor[1, 2], tensor[0, 2]]
        value, direction = _calculate(*_plastic_matrix(stress, 200.0, 0.3))
        self.assertAlmostEqual(value, 0.0, 9)
        local = np.abs(rotation.T @ direction)
        np.testing.assert_allclose(local, [math.sqrt(0.5), math.sqrt(0.5), 0.0], atol=1.0e-3)
        # Uniaxial tension in three dimensions: there is no band without softening
        value, _ = _calculate(*_plastic_matrix([1.0, 0.0, 0.0, 0.0, 0.0, 0.0], 200.0, 0.3))
        self.assertGreater(value, 1.0e-3)

    def test_elastic_and_hardening(self):
        elastic = _elastic_matrix(200.0, 0.3)
        self.assertAlmostEqual(_calculate(elastic, elastic)[0], 1.0, 12)
        values = [_calculate(*(_plane_stress(m) for m in _plastic_matrix([1.0, 0.0, 0.0, 0.0, 0.0, 0.0], 200.0, 0.3, h)))[0] for h in (20.0, 2.0, -2.0)]
        self.assertGreater(values[0], values[1])
        self.assertGreater(values[1], 0.0)
        self.assertLess(values[2], 0.0)

    def test_stress_path(self):
        calculate = lambda a, b: CLA.MaterialStabilityUtility.CalculateStressPathIndicator(KM.Vector(a), KM.Vector(b))
        self.assertAlmostEqual(calculate([1.0, 2.0, 3.0], [2.0, 4.0, 6.0]), 0.0, 12)
        self.assertAlmostEqual(calculate([1.0, 2.0, 3.0], [0.5, 1.0, 1.5]), 2.0, 12)
        # Normal increments. The shear counts two times
        self.assertAlmostEqual(calculate([1.0, 2.0, 0.0, 0.0, 0.0, 0.0], [3.0, 1.0, 0.0, 0.0, 0.0, 0.0]), 1.0, 12)
        self.assertAlmostEqual(calculate([2.0, 0.0, 1.0], [1.0, 0.0, 2.0]), 1.0, 12)
        # Without stress, or without increment
        self.assertEqual(calculate([0.0, 0.0, 0.0], [1.0, 1.0, 0.0]), 0.0)
        self.assertEqual(calculate([1.0, 1.0, 0.0], [1.0, 1.0, 0.0]), 0.0)


class _Cube:
    """Element with given displacements. The steps are the ones of an analysis, with its two moments for the processes."""

    def __init__(self, law, properties, element="SmallDisplacementElement3D8N"):
        self.model = KM.Model()
        self.model_part = self.model.CreateModelPart("cube")
        for variable in (KM.DISPLACEMENT, KM.REACTION):
            self.model_part.AddNodalSolutionStepVariable(variable)
        values = self.model_part.CreateNewProperties(1)
        for variable, value in properties.items():
            values[variable] = value
        values[KM.CONSTITUTIVE_LAW] = KM.KratosGlobals.GetConstitutiveLaw(law).Clone()
        points = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
        points = points if "3D" in element else points[:4]
        for i, point in enumerate(points):
            self.model_part.CreateNewNode(i + 1, *map(float, point))
        for name in "XYZ":
            KM.VariableUtils().AddDof(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + name), KM.KratosGlobals.GetVariable("REACTION_" + name), self.model_part)
            KM.VariableUtils().ApplyFixity(KM.KratosGlobals.GetVariable("DISPLACEMENT_" + name), True, self.model_part.Nodes)
        self.element = self.model_part.CreateNewElement(element, 1, list(range(1, len(points) + 1)), values)
        self.info = self.model_part.ProcessInfo
        self.info[KM.DELTA_TIME] = 1.0
        self.element.Initialize(self.info)
        # Only to call the methods of the steps of the element
        self.scheme = KM.ResidualBasedIncrementalUpdateStaticScheme()
        self.system = (KM.CompressedMatrix(), KM.Vector(), KM.Vector())

    def solve(self, strain, processes):
        """strain: matrix of the gradient of the displacement"""
        gradient = np.array(strain, dtype=float)
        self.scheme.InitializeSolutionStep(self.model_part, *self.system)
        for node in self.model_part.Nodes:
            node.SetSolutionStepValue(KM.DISPLACEMENT, KM.Array3((gradient @ [node.X0, node.Y0, node.Z0]).tolist()))
        force = KM.Vector()
        self.element.CalculateRightHandSide(force, self.info)
        size = len(force) // self.model_part.NumberOfNodes()
        for i, node in enumerate(self.model_part.Nodes):
            node.SetSolutionStepValue(KM.REACTION, KM.Array3([-force[size * i + j] if j < size else 0.0 for j in range(3)]))
        # After the end of the step, the laws with creep give the stress of another one
        stress = np.array(self.element.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, self.info)[0])
        for process in processes:
            process.ExecuteBeforeFinalizeSolutionStep()
        self.scheme.FinalizeSolutionStep(self.model_part, *self.system)
        for process in processes:
            process.ExecuteFinalizeSolutionStep()
        self.info[KM.TIME] += 1.0
        return stress


class TestMaterialStabilityInElements(KratosUnittest.TestCase):
    def test_damage(self):
        # Softening in tension: the band is normal to the stress
        cube = _Cube("SmallStrainIsotropicDamage3DLaw", {KM.YOUNG_MODULUS: 3.0e4, KM.POISSON_RATIO: 0.0, CLA.STRESS_LIMITS: KM.Vector([3.0, 3.0]), CLA.HARDENING_PARAMETERS: KM.Vector([-0.1, -0.1])})
        process = MaterialStabilityProcess(cube.model, KM.Parameters("""{"model_part_name" : "cube"}"""))
        process.ExecuteBeforeSolutionLoop()
        values = []
        for strain in (0.5e-4, 0.9e-4, 2.0e-4):
            cube.solve(np.diag([strain, 0.0, 0.0]), [process])
            values.append(cube.element.GetValue(CLA.LOCALIZATION_INDICATOR))
        self.assertAlmostEqual(values[0], 1.0, 9)
        self.assertAlmostEqual(values[1], 1.0, 9)
        self.assertLess(values[2], 0.0)
        self.assertGreater(abs(cube.element.GetValue(CLA.LOCALIZATION_DIRECTION)[0]), 0.95)
        self.assertEqual(process.time_of_localization, 2.0)
        self.assertLess(cube.element.GetValue(CLA.STRESS_PATH_INDICATOR), 2.1)

    def test_plasticity(self):
        # Shear without volume change, with a small hardening: the indicator falls when the plasticity starts
        cube = _Cube("SmallStrainImplicitVonMises3DLaw", {KM.YOUNG_MODULUS: 2.0e5, KM.POISSON_RATIO: 0.3, KM.YIELD_STRESS: 200.0, KM.KratosGlobals.GetVariable("ISOTROPIC_HARDENING_MODULUS"): 20.0})
        process = MaterialStabilityProcess(cube.model, KM.Parameters("""{"model_part_name" : "cube"}"""))
        process.ExecuteBeforeSolutionLoop()
        cube.solve(np.diag([5.0e-4, -5.0e-4, 0.0]), [process])
        self.assertAlmostEqual(cube.element.GetValue(CLA.LOCALIZATION_INDICATOR), 1.0, 9)
        # A large part of the increment is elastic in the consistent matrix, so there are several steps
        for strain in np.linspace(1.0e-3, 5.0e-3, 9):
            cube.solve(np.diag([strain, -strain, 0.0]), [process])
        self.assertLess(cube.element.GetValue(CLA.LOCALIZATION_INDICATOR), 0.01)
        self.assertGreater(cube.element.GetValue(CLA.LOCALIZATION_INDICATOR), 0.0)
        np.testing.assert_allclose(np.abs(np.array(cube.element.GetValue(CLA.LOCALIZATION_DIRECTION))), [math.sqrt(0.5), math.sqrt(0.5), 0.0], atol=0.02)
        self.assertLess(cube.element.GetValue(CLA.STRESS_PATH_INDICATOR), 1.0e-6)
        # Unloading
        cube.solve(np.diag([4.9e-3, -4.9e-3, 0.0]), [process])
        self.assertAlmostEqual(cube.element.GetValue(CLA.STRESS_PATH_INDICATOR), 2.0, 3)
        self.assertAlmostEqual(cube.element.GetValue(CLA.LOCALIZATION_INDICATOR), 1.0, 6)


class TestEnergyOfMaterials(KratosUnittest.TestCase):
    def _solve(self, law, properties, strains):
        from KratosMultiphysics.StructuralMechanicsApplication.energy_balance_process import EnergyBalanceProcess
        cube = _Cube(law, properties)
        process = EnergyBalanceProcess(cube.model, KM.Parameters("""{"model_part_name" : "cube"}"""))
        process.ExecuteBeforeSolutionLoop()
        stresses = [np.zeros(6)] + [cube.solve(strain, [process]) for strain in strains]
        # Work of the stresses in a unit cube, with the same rule
        components = [np.zeros(6)] + [np.array([e[0][0], e[1][1], e[2][2], e[0][1] + e[1][0], e[1][2] + e[2][1], e[0][2] + e[2][0]]) for e in strains]
        work = sum(0.5 * (stresses[i] + stresses[i + 1]) @ (components[i + 1] - components[i]) for i in range(len(strains)))
        last = process.history[-1]
        self.assertLess(abs(last["internal"] / work - 1.0), 1.0e-9)
        self.assertLess(abs(last["residual"]), 1.0e-9 * work)
        return last, stresses[-1], components[-1], cube

    def test_plasticity(self):
        # Pure shear, without hardening: the dissipation is the yield stress by the plastic strain
        strains = [[[0.0, g, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]] for g in np.linspace(0.0, 0.01, 401)[1:]]
        yield_shear = 200.0 / math.sqrt(3.0)
        shear = 2.0e5 / 2.6
        properties = {KM.YOUNG_MODULUS: 2.0e5, KM.POISSON_RATIO: 0.3, KM.YIELD_STRESS: 200.0, KM.FRACTURE_ENERGY: 1.0e10}
        implicit = dict(properties)
        implicit[KM.KratosGlobals.GetVariable("ISOTROPIC_HARDENING_MODULUS")] = 0.0
        generic = dict(properties)
        generic[CLA.HARDENING_CURVE] = 3
        generic[CLA.YIELD_STRESS_TENSION] = generic[CLA.YIELD_STRESS_COMPRESSION] = 200.0
        for law, values in (("SmallStrainImplicitVonMises3DLaw", implicit), ("SmallStrainIsotropicPlasticity3DVonMisesVonMises", generic)):
            with self.subTest(law=law):
                last, stress, _, _ = self._solve(law, values, strains)
                self.assertLess(abs(stress[3] / yield_shear - 1.0), 1.0e-3)
                self.assertLess(abs(last["strain"] / (0.5 * yield_shear**2 / shear) - 1.0), 2.0e-3)
                self.assertLess(abs(last["dissipated"] / (yield_shear * (0.01 - yield_shear / shear)) - 1.0), 3.0e-3)

    def test_damage(self):
        # The elastic energy is the one of the unloading
        strains = [np.diag([e, 0.0, 0.0]) for e in np.linspace(0.0, 5.0e-4, 101)[1:]]
        common = {KM.YOUNG_MODULUS: 3.0e4, KM.POISSON_RATIO: 0.0}
        generic = {**common, KM.FRACTURE_ENERGY: 0.1, CLA.SOFTENING_TYPE: 1, CLA.YIELD_STRESS_TENSION: 3.0, CLA.YIELD_STRESS_COMPRESSION: 3.0}
        last, stress, strain, _ = self._solve("SmallStrainIsotropicDamage3DVonMises", generic, strains)
        self.assertLess(abs(last["strain"] / (0.5 * stress @ strain) - 1.0), 1.0e-9)
        self.assertGreater(last["dissipated"], 0.1 * last["strain"])
        unloaded, _, _, _ = self._solve("SmallStrainIsotropicDamage3DVonMises", generic, strains + [np.zeros((3, 3))])
        self.assertLess(abs(unloaded["strain"]), 1.0e-12)
        self.assertLess(abs(unloaded["internal"] / last["dissipated"] - 1.0), 1.0e-6)

    def test_creep(self):
        # The stress relaxes, and the energy is dissipated without external work. The state of the step is not used two times
        law = "SmallStrainImplicitLemaitreCreep3DLaw"
        properties = {KM.YOUNG_MODULUS: 2.0e5, KM.POISSON_RATIO: 0.3}
        for name, value in (("CREEP_K", 500.0), ("CREEP_N", 5.0)):
            properties[KM.KratosGlobals.GetVariable(name)] = value
        strain = [[0.0, 1.0e-3, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
        last, stress, _, _ = self._solve(law, properties, [strain] * 10)
        shear = 2.0e5 / 2.6
        self.assertLess(stress[3], 0.95 * shear * 1.0e-3)
        self.assertLess(abs(last["strain"] / (0.5 * stress[3]**2 / shear) - 1.0), 1.0e-9)


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
