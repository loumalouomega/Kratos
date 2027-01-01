import math
import random
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as kratos_utilities
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA

from KratosMultiphysics.StructuralMechanicsApplication.local_approach_fracture_process import LocalApproachFractureProcess
from KratosMultiphysics.StructuralMechanicsApplication.weibull_parameters_fit import FitWeibullParameters, CalibrateWeibullParameters

from constitutive_law_test_utilities import NewtonResiduals, CreateStrategy, CreateModelPart

# MPa and mm
plastic = """{"YOUNG_MODULUS" : 200000.0, "POISSON_RATIO" : 0.3, "YIELD_STRESS" : 400.0, "ISOTROPIC_HARDENING_MODULUS" : %s}"""
elastic = """{"YOUNG_MODULUS" : 200000.0, "POISSON_RATIO" : 0.3}"""


def _create_block(n, size, law_name, parameters):
    """Rectangle or parallelepiped with regular elements and symmetry planes in the coordinate axes"""
    dimension = len(n)
    nx = [i + 1 for i in n] + [1] * (3 - dimension)
    index = lambda i, j, k: 1 + i + nx[0] * (j + nx[1] * k)
    nodes = [tuple(size[d] * ijk[d] / n[d] for d in range(dimension)) for ijk in ((i, j, k) for k in range(nx[2]) for j in range(nx[1]) for i in range(nx[0]))]
    face = lambda i, j, k: [index(i, j, k), index(i + 1, j, k), index(i + 1, j + 1, k), index(i, j + 1, k)]
    if dimension == 3: elements = [face(i, j, k) + face(i, j, k + 1) for k in range(n[2]) for j in range(n[1]) for i in range(n[0])]
    else: elements = [face(i, j, 0) for j in range(n[1]) for i in range(n[0])]
    law = KM.Parameters("""{"name" : ""}""")
    law["name"].SetString(law_name)
    model, model_part = CreateModelPart(dimension, nodes, "SmallDisplacementElement3D8N" if dimension == 3 else "SmallDisplacementElement2D4N", elements, law, parameters)
    for node in model_part.Nodes:
        if node.X0 == 0.0: node.Fix(KM.DISPLACEMENT_X)
        if node.Y0 == 0.0: node.Fix(KM.DISPLACEMENT_Y)
        if dimension == 3 and node.Z0 == 0.0: node.Fix(KM.DISPLACEMENT_Z)
    return model, model_part


def _process(model, settings="{}", file_name=""):
    parameters = KM.Parameters("""{"model_part_name" : "Main"}""")
    parameters.AddValue("model_settings", KM.Parameters(settings))
    parameters.AddString("output_file", file_name)
    process = LocalApproachFractureProcess(model, parameters)
    process.ExecuteBeforeSolutionLoop()
    return process


class TestLocalApproachFracture(KratosUnittest.TestCase):

    def _tension(self, strains, settings, hardening=2000.0, dimension=3, file_name="", lateral_strain=None):
        size = (20.0, 10.0, 5.0)[:dimension]
        model, model_part = _create_block((2, 2, 2)[:dimension], size, "SmallStrainImplicitVonMises3DLaw" if dimension == 3 else "SmallStrainImplicitVonMisesPlaneStrain2DLaw", plastic % hardening)
        right = [node for node in model_part.Nodes if node.X0 == size[0]]
        for node in right: node.Fix(KM.DISPLACEMENT_X)
        if lateral_strain is not None:
            for node in model_part.Nodes: node.Fix(KM.DISPLACEMENT_Z)
        strategy = CreateStrategy(model_part)
        process = _process(model, settings, file_name)
        results = []
        for step, strain in enumerate(strains):
            model_part.CloneTimeStep(step + 1.0)
            for node in right: node.SetSolutionStepValue(KM.DISPLACEMENT_X, strain * size[0])
            strategy.InitializeSolutionStep()
            NewtonResiduals(strategy, model_part, 30, 1.0e-9)
            strategy.FinalizeSolutionStep()
            process.ExecuteFinalizeSolutionStep()
            element = model_part.GetElement(1)
            results.append((element.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, model_part.ProcessInfo)[0][0],
                element.CalculateOnIntegrationPoints(CLA.ACCUMULATED_PLASTIC_STRAIN, model_part.ProcessInfo)[0], dict(process.values)))
        process.ExecuteFinalize()
        return results, process, model_part

    def test_weibull_stress(self):
        """Uniform stress, with an elastic unloading and a compression"""
        file_name = "local_approach.dat"
        settings = """{"weibull" : {"exponent" : 22.0, "reference_volume" : 2.0, "reference_stress" : 800.0, "strain_correction" : false}, "symmetry_factor" : 2.0}"""
        factor = 1000.0**(1.0 / 22.0)
        self.assertAlmostEqual(factor, 1.3689, 4)
        strains = [0.001, 0.01, 0.02, 0.0195, 0.0198, 0.03, 0.02, 0.01]
        results, process, model_part = self._tension(strains, settings, file_name=file_name)
        # Nothing in the elastic step
        self.assertEqual(results[0][2]["WEIBULL_STRESS"], 0.0)
        for i in (1, 2, 5):
            self.assertAlmostEqual(results[i][2]["WEIBULL_STRESS"] / (factor * results[i][0]), 1.0, 9)
            self.assertAlmostEqual(results[i][2]["WEIBULL_PROBABILITY"], 1.0 - math.exp(-(factor * results[i][0] / 800.0)**22.0), 9)
        # Neither the elastic unloading nor the plastic compression change the maximum
        self.assertEqual(results[3][2]["WEIBULL_STRESS"], results[2][2]["WEIBULL_STRESS"])
        self.assertLess(results[-1][0], 0.0)
        self.assertEqual(results[-1][2]["WEIBULL_STRESS"], results[5][2]["WEIBULL_STRESS"])
        # Another exponent with the same history
        self.assertAlmostEqual(process.utility.CalculateWeibullStress(10.0) / (results[5][0] * 1000.0**0.1), 1.0, 9)
        self.assertAlmostEqual(model_part.GetElement(1).GetValue(SMA.WEIBULL_STRESS) / results[5][0], 1.0, 9)
        table = np.loadtxt(file_name)
        self.assertEqual(table.shape, (len(strains), len(process.columns)))
        self.assertAlmostEqual(table[-1, 1], results[-1][2]["WEIBULL_STRESS"], 5)

    def test_weibull_options(self):
        volume = 1000.0
        for threshold_type in ("shift", "volume"):
            settings = """{"weibull" : {"exponent" : 10.0, "reference_stress" : 800.0, "threshold_stress" : 300.0, "threshold_type" : "%s"}}""" % threshold_type
            stress, plastic_strain, values = self._tension([0.02], settings)[0][-1]
            expected = stress * math.exp(-0.5 * plastic_strain) - (300.0 if threshold_type == "shift" else 0.0)
            self.assertAlmostEqual(values["WEIBULL_STRESS"] / (expected * volume**0.1), 1.0, 9)
        settings = """{"weibull" : {"exponent" : 10.0, "reference_stress" : 800.0, "threshold_stress" : 1000.0}}"""
        self.assertEqual(self._tension([0.02], settings)[0][-1][2]["WEIBULL_STRESS"], 0.0)

    def test_dependence_on_temperature(self):
        """A cooling with constant load. Without the filter of the plastic flow the maximum is at the end, where su is smaller."""
        model = KM.Model()
        model_part = model.CreateModelPart("Main")
        for variable in (KM.DISPLACEMENT, KM.TEMPERATURE, KM.VOLUME_ACCELERATION): model_part.AddNodalSolutionStepVariable(variable)
        model_part.ProcessInfo[KM.DOMAIN_SIZE] = 2
        properties = model_part.CreateNewProperties(1)
        properties[KM.YOUNG_MODULUS], properties[KM.POISSON_RATIO], properties[KM.THICKNESS] = 200000.0, 0.3, 2.0
        properties[KM.CONSTITUTIVE_LAW] = SMA.LinearElasticPlaneStress2DLaw()
        for i, (x, y) in enumerate(((0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0))): model_part.CreateNewNode(i + 1, x, y, 0.0)
        model_part.CreateNewElement("SmallDisplacementElement2D4N", 1, [1, 2, 3, 4], properties)
        model_part.GetElement(1).Initialize(model_part.ProcessInfo)
        for node in model_part.Nodes:
            node.SetSolutionStepValue(KM.DISPLACEMENT, [0.001 * node.X, -0.0003 * node.Y, 0.0])
            node.SetSolutionStepValue(KM.TEMPERATURE, 20.0)
        process = _process(model, """{"equivalent_plastic_strain_variable" : "", "weibull" : {"exponent" : 20.0, "reference_stress" : [[-100.0, 1000.0], [100.0, 2000.0]],
            "reference_temperature" : 0.0, "strain_correction" : false}}""")
        process.ExecuteFinalizeSolutionStep()
        self.assertAlmostEqual(process.values["WEIBULL_STRESS"], 1500.0 * 200.0 / 1600.0 * 2.0**0.05, 8)
        for node in model_part.Nodes: node.SetSolutionStepValue(KM.TEMPERATURE, -50.0)
        process.ExecuteFinalizeSolutionStep()
        self.assertAlmostEqual(process.values["WEIBULL_STRESS"], 1500.0 * 200.0 / 1250.0 * 2.0**0.05, 8)

        with self.assertRaisesRegex(Exception, "does not have EQUIVALENT_PLASTIC_STRAIN"): _process(model)

    def test_void_growth(self):
        """Proportional loads with the triaxialities 1/3, 1, 3 and -1/3"""
        for ratio, triaxiality, rate in ((0.0, 1.0 / 3.0, 0.4666), (0.4, 1.0, 1.2683), (8.0 / 11.0, 3.0, 25.475), (0.0, -1.0 / 3.0, -0.4666)):
            size = (2.0, 2.0, 2.0)
            model, model_part = _create_block((1, 1, 1), size, "SmallStrainImplicitVonMises3DLaw", plastic % 20000.0)
            strategy = CreateStrategy(model_part)
            process = _process(model)
            for node in model_part.Nodes: model_part.CreateNewCondition("PointLoadCondition3D1N", node.Id, [node.Id], list(model_part.Properties)[0])
            for step in range(1, 11):
                axial = math.copysign(60.0 * step / (1.0 - ratio), triaxiality)
                for node in model_part.Nodes:
                    node.SetSolutionStepValue(SMA.POINT_LOAD, KM.Array3([axial * f * (1.0 if x == s else 0.0) for x, s, f in zip((node.X0, node.Y0, node.Z0), size, (1.0, ratio, ratio))]))
                model_part.CloneTimeStep(float(step))
                strategy.InitializeSolutionStep()
                NewtonResiduals(strategy, model_part, 30, 1.0e-9)
                strategy.FinalizeSolutionStep()
                process.ExecuteFinalizeSolutionStep()
            plastic_strain = model_part.GetElement(1).CalculateOnIntegrationPoints(CLA.ACCUMULATED_PLASTIC_STRAIN, model_part.ProcessInfo)[0]
            self.assertAlmostEqual(plastic_strain, 0.01, 8)
            exact = math.copysign(0.283 * math.exp(1.5 * abs(triaxiality)), triaxiality)
            self.assertAlmostEqual(exact / rate, 1.0, 3)
            with self.subTest(triaxiality=triaxiality):
                self.assertAlmostEqual(math.log(process.values["MEAN_VOID_GROWTH_RATIO"]), exact * plastic_strain, 8)
                self.assertAlmostEqual(process.values["MAXIMUM_VOID_GROWTH_RATIO"], process.values["MEAN_VOID_GROWTH_RATIO"], 10)
                self.assertAlmostEqual(model_part.GetElement(1).GetValue(SMA.VOID_GROWTH_RATIO), process.values["MEAN_VOID_GROWTH_RATIO"], 10)

    def test_bordet(self):
        """Constant stress in perfect plasticity"""
        settings = """{"bordet" : {"exponent" : 4.0, "reference_stress" : 900.0, "threshold_stress" : 200.0, "reference_strain" : 0.01, "yield_stress" : 500.0, "reference_yield_stress" : 400.0}}"""
        for number_of_steps in (1, 10):
            # The first step arrives to the yield stress
            strains = [0.002 - 1.0e-9] + [0.002 + 0.02 * (i + 1) / number_of_steps for i in range(number_of_steps)]
            results, _, _ = self._tension(strains, settings, hardening=0.0)
            stress, plastic_strain, values = results[-1]
            self.assertAlmostEqual(stress, 400.0, 6)
            expected = ((400.0**4 - 200.0**4) * 0.01 * (1.0 - math.exp(-1.25 * plastic_strain / 0.01)) * 1000.0)**0.25
            self.assertAlmostEqual(values["BORDET_STRESS"] / expected, 1.0, 6)
            self.assertAlmostEqual(values["BORDET_PROBABILITY"], 1.0 - math.exp(-(expected / 900.0)**4), 6)

    def test_plane_strain(self):
        """The plane strain element gives the same as the three-dimensional one, which needs the stress of the thickness"""
        settings = """{"bordet" : {"reference_stress" : 900.0, "reference_strain" : 0.01}}"""
        strains = [0.002, 0.004, 0.006, 0.01]
        in_3d = self._tension(strains, settings, lateral_strain=0.0)[0]
        in_2d = self._tension(strains, settings, dimension=2)[0]
        for a, b in zip(in_3d, in_2d):
            self.assertAlmostEqual(a[2]["MEAN_VOID_GROWTH_RATIO"], b[2]["MEAN_VOID_GROWTH_RATIO"], 9)
            # The thickness is 5 and 1
            self.assertAlmostEqual(a[2]["WEIBULL_STRESS"], b[2]["WEIBULL_STRESS"] * 5.0**(1.0 / 22.0), 6)
            self.assertAlmostEqual(a[2]["BORDET_STRESS"], b[2]["BORDET_STRESS"] * 5.0**0.25, 6)
        self.assertGreater(in_2d[-1][2]["MEAN_VOID_GROWTH_RATIO"], 1.0)

    def test_blocks(self):
        """Pure bending: with blocks the largest stress is the average of the block"""
        height, n = 8.0, 16
        stresses = {}
        for block_size in (0.0, 1.0, 2.0, 100.0):
            model, model_part = _create_block((2, n), (2.0, height), "LinearElasticPlaneStress2DLaw", elastic)
            strategy = CreateStrategy(model_part)
            for node in model_part.Nodes: node.Fix(KM.DISPLACEMENT_X)
            process = _process(model, """{"equivalent_plastic_strain_variable" : "", "block_size" : %s, "weibull" : {"exponent" : 200.0, "strain_correction" : false}}""" % block_size)
            for node in model_part.Nodes: node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0.001 * node.X0 * node.Y0 / height)
            strategy.InitializeSolutionStep()
            NewtonResiduals(strategy, model_part, 5)
            process.ExecuteFinalizeSolutionStep()
            stresses[block_size] = max(element.GetValue(SMA.WEIBULL_STRESS) for element in model_part.Elements)
        # The stress is 200 y / height, apart from the small effect of the supports
        self.assertAlmostEqual(stresses[1.0] / (200.0 * 7.5 / 8.0), 1.0, delta=0.01)
        self.assertAlmostEqual(stresses[2.0] / (200.0 * 7.0 / 8.0), 1.0, delta=0.01)
        self.assertAlmostEqual(stresses[100.0] / 100.0, 1.0, delta=0.01)
        self.assertGreater(stresses[0.0], stresses[1.0])

    def _solve_notch(self, n_front, n_radial, radius=1.0, outer_radius=100.0, intensity=1000.0):
        """Half of a notch with a round end, with the displacements of a crack in mode I far from it. The tip of the crack is in the middle of the radius."""
        E, nu = 200000.0, 0.3
        n_flank = n_front
        inner, angles = [], []
        for i in range(n_front + 1):
            angle = 0.5 * math.pi * i / n_front
            inner.append((radius * math.cos(angle), radius * math.sin(angle)))
            angles.append(angle * 1.2)
        for i in range(1, n_flank + 1):
            x = 0.8 * outer_radius * (math.exp(5.0 * i / n_flank) - 1.0) / (math.exp(5.0) - 1.0)
            inner.append((-x, radius))
            angles.append(0.6 * math.pi + (math.pi - math.asin(radius / outer_radius) - 0.6 * math.pi) * i / n_flank)
        nodes = []
        for (x, y), angle in zip(inner, angles):
            for j in range(n_radial + 1):
                t = (math.exp(6.0 * j / n_radial) - 1.0) / (math.exp(6.0) - 1.0)
                nodes.append(((1.0 - t) * x + t * outer_radius * math.cos(angle), (1.0 - t) * y + t * outer_radius * math.sin(angle)))
        m = n_radial + 1
        elements = [[i * m + j + 1, i * m + j + 2, (i + 1) * m + j + 2, (i + 1) * m + j + 1] for i in range(len(inner) - 1) for j in range(n_radial)]
        model, model_part = CreateModelPart(2, nodes, "SmallDisplacementElement2D4N", elements, KM.Parameters("""{"name" : "LinearElasticPlaneStrain2DLaw"}"""), elastic)
        strategy = CreateStrategy(model_part)
        mu, kappa = 0.5 * E / (1.0 + nu), 3.0 - 4.0 * nu
        for node in model_part.Nodes:
            i, j = divmod(node.Id - 1, m)
            if i == 0: node.Fix(KM.DISPLACEMENT_Y)
            if j == n_radial:
                x, y = node.X0 - 0.5 * radius, node.Y0
                r, a = math.hypot(x, y), math.atan2(y, x)
                factor = intensity / (2.0 * mu) * math.sqrt(r / (2.0 * math.pi)) * (kappa - math.cos(a))
                node.Fix(KM.DISPLACEMENT_X)
                node.Fix(KM.DISPLACEMENT_Y)
                node.SetSolutionStepValue(KM.DISPLACEMENT_X, factor * math.cos(0.5 * a))
                node.SetSolutionStepValue(KM.DISPLACEMENT_Y, factor * math.sin(0.5 * a) if i > 0 else 0.0)
        strategy.InitializeSolutionStep()
        NewtonResiduals(strategy, model_part, 5)
        return model, model_part, intensity**2 * (1.0 - nu**2) / E

    def test_notch_energy(self):
        settings = KM.Parameters("""{"radius" : 1.0, "symmetry_factor" : 2.0, "only_tension" : false, "lengths" : [0.02, 0.05, 0.1, 0.2, 0.4]}""")
        model, model_part, energy_release_rate = self._solve_notch(60, 200)
        values = np.array(SMA.CalculateNotchEnergy(model_part, settings)) / energy_release_rate
        # The J integral of the notch is the limit, here extrapolated with a line
        self.assertAlmostEqual(values[0] + (values[0] - values[1]) * 0.02 / 0.03, 1.0, delta=0.02)
        self.assertTrue(all(values[i] > values[i + 1] for i in range(4)))
        # Near the surface the stress is uniaxial in plane strain. The contraction has the part nu^2 / (1 - nu) of the energy
        settings["only_tension"].SetBool(True)
        in_tension = np.array(SMA.CalculateNotchEnergy(model_part, settings)) / energy_release_rate
        for value in (in_tension / values)[:2]: self.assertAlmostEqual(value, 1.0 - 0.3**2 / 0.7, delta=0.03)

    def test_notch_energy_uniform_stress(self):
        model, model_part = _create_block((100, 50), (4.0, 2.0), "LinearElasticPlaneStress2DLaw", elastic)
        strategy = CreateStrategy(model_part)
        right = [node for node in model_part.Nodes if node.Y0 == 2.0]
        for node in right: node.Fix(KM.DISPLACEMENT_Y)
        for sign in (1.0, -1.0):
            for node in right: node.SetSolutionStepValue(KM.DISPLACEMENT_Y, sign * 0.002)
            strategy.InitializeSolutionStep()
            NewtonResiduals(strategy, model_part, 5)
            value = SMA.CalculateNotchEnergy(model_part, KM.Parameters("""{"center" : [0.5, 0.0, 0.0], "radius" : 1.0, "symmetry_factor" : 2.0, "lengths" : [1.0, 2.0]}"""))
            # Uniaxial stress of 200 MPa. In compression only the lateral strains have energy
            strain, nu, mu, first = 0.001, 0.3, 200000.0 / 2.6, 200000.0 * 0.3 / (1.3 * 0.4)
            energy = 0.5 * first * (0.4 * strain)**2 + mu * strain**2 if sign > 0.0 else 2.0 * mu * (nu * strain)**2
            for i in range(2): self.assertAlmostEqual(value[i] / (2.0 * energy), 1.0, delta=0.01)

    def test_fit(self):
        """Synthetic tests"""
        generator = random.Random(1)
        sample = lambda stress, exponent: stress * (-math.log(1.0 - generator.random()))**(1.0 / exponent)
        exponent, stresses = 22.0, (2600.0, 2900.0)
        groups = []
        for stress in stresses:
            values = [sample(stress, exponent) for _ in range(300)]
            limit = 1.02 * stress
            groups.append({"failed" : [v for v in values if v < limit], "censored" : [limit for v in values if v >= limit]})
        self.assertGreater(len(groups[0]["censored"]), 30)
        result = FitWeibullParameters(groups)
        self.assertTrue(result["exponent_interval"][0] < exponent < result["exponent_interval"][1])
        self.assertLess(result["exponent_interval"][1] / result["exponent_interval"][0], 1.2)
        for stress, interval in zip(stresses, result["reference_stress_intervals"]):
            self.assertTrue(interval[0] < stress < interval[1])
            self.assertLess(interval[1] / interval[0], 1.02)

        # The units do not matter, and a known small sample: the two equations of the maximum likelihood
        values = [1.0, 1.2, 1.5, 1.6, 2.1]
        result = FitWeibullParameters(values)
        m, s = result["exponent"], result["reference_stresses"][0]
        self.assertAlmostEqual(sum((v / s)**m for v in values), 5.0, 9)
        self.assertAlmostEqual(5.0 / m + sum(math.log(v / s) * (1.0 - (v / s)**m) for v in values), 0.0, 9)
        self.assertAlmostEqual(FitWeibullParameters([1.0e3 * v for v in values])["exponent"], m, 9)

        # The coverage of the interval, with 40 tests in each sample
        inside = sum(r[0] < exponent < r[1] for r in (FitWeibullParameters([sample(1.0, exponent) for _ in range(40)])["exponent_interval"] for _ in range(300)))
        self.assertAlmostEqual(inside / 300.0, 0.95, delta=0.04)

        # Specimens with two zones, as if the values were Weibull stresses
        loads = [sample(1.0, 10.0) for _ in range(50)]
        weibull_stresses = lambda m: [load * (1.0 + 20.0 * 0.8**m)**(1.0 / m) for load in loads]
        result = CalibrateWeibullParameters(weibull_stresses)
        self.assertAlmostEqual(FitWeibullParameters(weibull_stresses(result["exponent"]))["exponent"] / result["exponent"], 1.0, 5)

        with self.assertRaisesRegex(Exception, "at least a failed"): FitWeibullParameters([{"failed" : [], "censored" : [1.0]}])

    def tearDown(self):
        kratos_utilities.DeleteFileIfExisting("local_approach.dat")


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
