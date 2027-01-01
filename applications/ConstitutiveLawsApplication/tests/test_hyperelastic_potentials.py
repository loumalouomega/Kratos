import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA

from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis
from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite
from KratosMultiphysics.ConstitutiveLawsApplication.hyperelastic_fit import HyperelasticFit

from constitutive_law_test_utilities import NewtonResiduals, CreateStrategy, CreateModelPart, IntegrationPoint


mooney = """{"HYPERELASTIC_C10" : 0.3e6, "HYPERELASTIC_C01" : 0.05e6, "BULK_MODULUS" : 7.0e6}"""
yeoh = """{"HYPERELASTIC_C10" : 0.3e6, "HYPERELASTIC_C20" : -0.01e6, "HYPERELASTIC_C30" : 0.004e6, "BULK_MODULUS" : 7.0e6}"""
ogden = """{"OGDEN_SHEAR_MODULI" : [0.4095e6, 0.003e6, 0.01e6], "OGDEN_EXPONENTS" : [1.3, 5.0, -2.0], "BULK_MODULUS" : 7.0e6}"""
foam = """{"OGDEN_SHEAR_MODULI" : [0.1e6, 0.05e6], "OGDEN_EXPONENTS" : [2.0, 8.0], "OGDEN_POISSON_RATIOS" : [0.1, 0.3]}"""
materials = {"MooneyRivlin" : mooney, "Yeoh" : yeoh, "Ogden" : ogden, "Foam" : foam}
hypotheses = ("3D", "PlaneStrain2D", "PlaneStress2D", "Axisymmetric2D")


def _point(name, parameters, hypothesis="3D"):
    return IntegrationPoint("HyperElastic" + name + hypothesis + "Law", parameters, 0.0)


def _energy(point, F):
    return point.law.CalculateValue(point.CreateParameters(F), KM.STRAIN_ENERGY)


def _uniaxial(name, parameters, stretch, hypothesis="3D"):
    """Nominal stress and lateral stretch with free lateral strain."""
    settings = KM.Parameters("""{"constitutive_law" : "", "strain_measure" : "deformation_gradient", "time_steps" : {"number_of_steps" : 5},
        "controls" : {"XX" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.0]]}}}""")
    settings["constitutive_law"].SetString("HyperElastic" + name + hypothesis + "Law")
    settings["controls"]["XX"]["table"][1][1].SetDouble(stretch - 1.0)
    settings.AddValue("material_parameters", KM.Parameters(parameters))
    results = MaterialPointAnalysis(settings).Run()
    lateral = 1.0 + np.array(results["STRAIN"][-1])[1]
    return np.array(results["CAUCHY_STRESS_VECTOR"][-1])[0] * lateral**2, lateral


class TestHyperelasticPotentials(KratosUnittest.TestCase):

    def test_stress_and_tangent(self):
        """The stress is the derivative of the energy, and the tangent the one of the stress."""
        general = np.array([[1.3, 0.2, -0.1], [0.1, 0.8, 0.3], [0.05, -0.2, 1.1]])
        gradients = {
            "3D" : [general, np.eye(3), 1.2 * np.eye(3), np.diag([1.5, 0.8, 0.8]), np.diag([1.5, 0.8, 0.8 + 1.0e-9]), np.diag([1.5, 0.8, 0.8 + 1.0e-5]), np.diag([3.0, 0.5, 0.66])],
            "PlaneStrain2D" : [general[:2, :2], np.eye(2), 1.2 * np.eye(2), np.diag([1.0, 1.3])],
            "PlaneStress2D" : [general[:2, :2], np.eye(2), 1.2 * np.eye(2), np.diag([0.6, 1.3])],
            "Axisymmetric2D" : [np.diag([1.0, 1.0, 1.2]) @ np.block([[general[:2, :2], np.zeros((2, 1))], [np.zeros((1, 2)), np.ones((1, 1))]]), np.eye(3), np.diag([1.3, 0.9, 1.3])]}
        # The Green-Lagrange strains are changed, so the law must read them
        shear = {"3D" : ((0, 1), (1, 2), (0, 2)), "PlaneStrain2D" : ((0, 1),), "PlaneStress2D" : ((0, 1),), "Axisymmetric2D" : ((0, 1),)}
        for name, parameters in materials.items():
            for hypothesis in hypotheses:
                point = _point(name, parameters, hypothesis)
                for F in gradients[hypothesis]:
                    E = 0.5 * (F.T @ F - np.eye(len(F)))
                    strain = np.array([E[i, i] for i in range(len(E))] + [2.0 * E[i, j] for i, j in shear[hypothesis]])
                    stress, tangent = point.Call(strain=strain)
                    numerical_stress, numerical_tangent = np.empty(len(strain)), np.empty(tangent.shape)
                    h = 1.0e-4
                    for i in range(len(strain)):
                        increment = h * np.eye(len(strain))[i]
                        energy = lambda factor: point.law.CalculateValue(point.CreateParameters(strain=strain + factor * increment), KM.STRAIN_ENERGY)
                        response = lambda factor: point.Call(strain=strain + factor * increment)[0]
                        numerical_stress[i] = (8.0 * (energy(1) - energy(-1)) - energy(2) + energy(-2)) / (12.0 * h)
                        numerical_tangent[:, i] = (8.0 * (response(1) - response(-1)) - response(2) + response(-2)) / (12.0 * h)
                    message = name + hypothesis + str(F)
                    np.testing.assert_allclose(stress, numerical_stress, atol=1.0e-7 * np.abs(tangent).max(), err_msg=message)
                    np.testing.assert_allclose(tangent, numerical_tangent, atol=1.0e-7 * np.abs(tangent).max(), err_msg=message)
                    np.testing.assert_allclose(tangent, tangent.T, atol=1.0e-12 * np.abs(tangent).max(), err_msg=message)
                    # The deformation gradient gives the same response
                    np.testing.assert_allclose(point.Call(F)[0], stress, atol=1.0e-12 * np.abs(tangent).max(), err_msg=message)

    def test_initial_moduli(self):
        bulk, shear = 7.0e6, {"MooneyRivlin" : 0.7e6, "Yeoh" : 0.6e6, "Ogden" : 0.4225e6}
        for name, mu in shear.items():
            _, tangent = _point(name, materials[name]).Call(np.eye(3))
            self.assertAlmostEqual(tangent[3, 3] / mu, 1.0, 10)
            self.assertAlmostEqual(tangent[0, 0] / (bulk + 4.0 * mu / 3.0), 1.0, 10)
            self.assertAlmostEqual(tangent[0, 1] / (bulk - 2.0 * mu / 3.0), 1.0, 10)
        _, tangent = _point("Foam", foam).Call(np.eye(3))
        self.assertAlmostEqual(tangent[3, 3] / 0.15e6, 1.0, 10)
        self.assertAlmostEqual(tangent[0, 1] / (2.0 * (0.1e6 * 0.1 / 0.8 + 0.05e6 * 0.3 / 0.4)), 1.0, 10)

        # The Poisson ratio can be given instead of the bulk modulus
        _, tangent = _point("MooneyRivlin", """{"HYPERELASTIC_C10" : 0.3e6, "HYPERELASTIC_C01" : 0.05e6, "POISSON_RATIO" : 0.4}""").Call(np.eye(3))
        self.assertAlmostEqual(tangent[0, 1] / (2.0 * 0.7e6 * 0.4 / 0.2), 1.0, 10)

    def test_equivalent_potentials(self):
        F = np.array([[1.3, 0.2, -0.1], [0.1, 0.8, 0.3], [0.05, -0.2, 1.1]])
        neo_hookean = """{"HYPERELASTIC_C10" : 0.3e6, "HYPERELASTIC_C01" : 0.0, "BULK_MODULUS" : 7.0e6}"""
        pairs = ((neo_hookean, [0.6e6], [2.0]), (mooney, [0.6e6, 0.1e6], [2.0, -2.0]))
        for parameters, moduli, exponents in pairs:
            ogden_parameters = KM.Parameters("""{"BULK_MODULUS" : 7.0e6}""")
            ogden_parameters.AddVector("OGDEN_SHEAR_MODULI", KM.Vector(moduli))
            ogden_parameters.AddVector("OGDEN_EXPONENTS", KM.Vector(exponents))
            for function in ("CalculateMaterialResponsePK2", "CalculateMaterialResponseKirchhoff", "CalculateMaterialResponseCauchy"):
                for gradient in (F, np.diag([1.4, 0.7, 0.7]), 1.3 * np.eye(3)):
                    stress, tangent = _point("MooneyRivlin", parameters).Call(gradient, function=function)
                    other_stress, other_tangent = _point("Ogden", ogden_parameters.PrettyPrintJsonString()).Call(gradient, function=function)
                    np.testing.assert_allclose(other_stress, stress, atol=1.0e-5)
                    np.testing.assert_allclose(other_tangent, tangent, atol=1.0e-5)

        # Neo-Hookean law of Kratos. Its volumetric function is other one, with the same value and derivatives in J = 1
        F /= np.linalg.det(F)**(1.0 / 3.0)
        young, poisson = 9.0 * 7.0e6 * 0.6e6 / (3.0 * 7.0e6 + 0.6e6), (3.0 * 7.0e6 - 1.2e6) / (2.0 * (3.0 * 7.0e6 + 0.6e6))
        stress, tangent = IntegrationPoint("HyperElasticSimoTaylorNeoHookean3DLaw", '{"YOUNG_MODULUS" : %r, "POISSON_RATIO" : %r}' % (young, poisson), 0.0).Call(F)
        new_stress, new_tangent = _point("MooneyRivlin", neo_hookean).Call(F)
        np.testing.assert_allclose(new_stress, stress, atol=1.0e-3)
        np.testing.assert_allclose(new_tangent, tangent, atol=1.0e-2)

    def test_uniaxial(self):
        incompressible = """{"HYPERELASTIC_C10" : 0.3, "HYPERELASTIC_C01" : 0.05, "BULK_MODULUS" : 1.0e5}"""
        for hypothesis in ("3D", "PlaneStress2D"):
            stress, _ = _uniaxial("MooneyRivlin", incompressible, 2.0, hypothesis)
            self.assertAlmostEqual(stress, 1.1375, 4)

        for hypothesis in ("3D", "PlaneStress2D"):
            stress, lateral = _uniaxial("Foam", """{"OGDEN_SHEAR_MODULI" : [1.0], "OGDEN_EXPONENTS" : [2.0], "OGDEN_POISSON_RATIOS" : [0.3]}""", 0.6, hypothesis)
            self.assertAlmostEqual(lateral, 0.6**-0.3, 8)
            self.assertAlmostEqual(stress, 2.0 / (2.0 * 0.6) * (0.6**2 - 0.6**-0.6), 8)
        self.assertAlmostEqual(_uniaxial("Foam", """{"OGDEN_SHEAR_MODULI" : [1.0], "OGDEN_EXPONENTS" : [2.0], "OGDEN_POISSON_RATIOS" : [0.3]}""", 0.6)[0], -1.6644, 4)

        # Without Poisson effect
        stress, lateral = _uniaxial("Foam", """{"OGDEN_SHEAR_MODULI" : [1.0], "OGDEN_EXPONENTS" : [3.0], "OGDEN_POISSON_RATIOS" : [0.0]}""", 0.5)
        self.assertAlmostEqual(lateral, 1.0, 10)
        self.assertAlmostEqual(stress, 2.0 / (3.0 * 0.5) * (0.5**3 - 1.0), 8)

    def test_simple_shear(self):
        gamma = 1.5
        stress, _ = _point("MooneyRivlin", mooney).Call([[1.0, gamma, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], function="CalculateMaterialResponseCauchy")
        self.assertAlmostEqual(stress[3] / (2.0 * 0.35e6 * gamma), 1.0, 10)
        self.assertAlmostEqual((stress[0] - stress[2]) / (2.0 * 0.3e6 * gamma**2), 1.0, 10)
        self.assertAlmostEqual((stress[1] - stress[2]) / (-2.0 * 0.05e6 * gamma**2), 1.0, 10)
        # PK1 = det(F) sigma F^-T
        F = np.array([[1.3, 0.2, -0.1], [0.1, 0.8, 0.3], [0.05, -0.2, 1.1]])
        point = _point("MooneyRivlin", mooney)
        S, _ = point.Call(F)
        P, _ = point.Call(F, function="CalculateMaterialResponsePK1")
        expected = F @ np.array([[S[0], S[3], S[5]], [S[3], S[1], S[4]], [S[5], S[4], S[2]]])
        self.assertAlmostEqual(P[0] / expected[0, 0], 1.0, 10)
        self.assertAlmostEqual(P[1] / expected[1, 1], 1.0, 10)

    def test_plane_stress_nearly_incompressible(self):
        """Large strains and a large bulk modulus. The iterations of the thickness must converge."""
        for name in ("MooneyRivlin", "Yeoh", "Ogden"):
            parameters = KM.Parameters(materials[name])
            parameters["BULK_MODULUS"].SetDouble(1.0e12)
            point = _point(name, parameters.PrettyPrintJsonString(), "PlaneStress2D")
            for F in (np.diag([5.0, 5.0]), np.diag([0.5, 0.4]), np.diag([6.0, 0.3]), np.array([[1.0, 4.0], [0.0, 1.0]])):
                stress, _ = point.Call(F)
                strain = point.law.CalculateValue(point.CreateParameters(F), CLA.OUT_OF_PLANE_STRAIN)
                self.assertAlmostEqual((1.0 + 2.0 * strain) * np.linalg.det(F)**2, 1.0, 2)
                self.assertTrue(np.all(np.isfinite(stress)))

    def test_robustness(self):
        controls = {
            "3D" : """{"XX" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.5]]}, "YY" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, -0.2]]}, "XY" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.3]]}, "YZ" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, -0.2]]}}""",
            "2D" : """{"XX" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.5]]}, "YY" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, -0.2]]}, "XY" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.3]]}}"""}
        for name, parameters in materials.items():
            for hypothesis in hypotheses:
                settings = KM.Parameters("""{"analysis" : {"constitutive_law" : "", "strain_measure" : "deformation_gradient", "time_steps" : {"number_of_steps" : 10}}}""")
                settings["analysis"]["constitutive_law"].SetString("HyperElastic" + name + hypothesis + "Law")
                settings["analysis"].AddValue("controls", KM.Parameters(controls["3D" if hypothesis == "3D" else "2D"]))
                settings["analysis"].AddValue("material_parameters", KM.Parameters(parameters))
                for result in RunLawRobustnessSuite(settings).values():
                    with self.subTest(law=name + hypothesis, check=result.name):
                        self.assertTrue(result.passed, msg=str(result))

    def test_elements(self):
        """The same potential written in two ways gives the same results, and the convergence is quadratic."""
        ogden_parameters = """{"OGDEN_SHEAR_MODULI" : [0.6e6, 0.1e6], "OGDEN_EXPONENTS" : [2.0, -2.0], "BULK_MODULUS" : 7.0e6}"""
        nodes = [(x, y, z) for x in (0.0, 1.0, 2.0) for y in (0.0, 1.0) for z in (0.0, 1.0)]
        connectivities = [[o + 1, o + 5, o + 7, o + 3, o + 2, o + 6, o + 8, o + 4] for o in (0, 4)]
        solutions = []
        for law, parameters in (("HyperElasticMooneyRivlin3DLaw", mooney), ("HyperElasticOgden3DLaw", ogden_parameters)):
            for element in ("TotalLagrangianElement3D8N", "UpdatedLagrangianElement3D8N"):
                model, model_part = CreateModelPart(3, nodes, element, connectivities, law, parameters)
                strategy = CreateStrategy(model_part)
                for node in model_part.Nodes:
                    if node.X0 != 1.0:
                        for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z): node.Fix(variable)
                for step in range(1, 5):
                    model_part.CloneTimeStep(float(step))
                    for node in model_part.Nodes:
                        increment = 0.25 * node.X0 / 2.0
                        displacement = np.array(node.GetSolutionStepValue(KM.DISPLACEMENT)) + np.array([increment, 0.5 * increment, 0.0])
                        node.SetSolutionStepValue(KM.DISPLACEMENT, displacement.tolist())
                        node.X, node.Y, node.Z = (np.array([node.X0, node.Y0, node.Z0]) + displacement).tolist()
                    strategy.InitializeSolutionStep()
                    residuals = NewtonResiduals(strategy, model_part)
                    self.assertLess(residuals[-1], 1.0e-8 * residuals[0], msg=str(residuals))
                    self.assertLessEqual(len(residuals), 7)
                    strategy.FinalizeSolutionStep()
                solutions.append(np.array([node.GetSolutionStepValue(KM.DISPLACEMENT) for node in model_part.Nodes]).flatten())
        for solution in solutions[1:]:
            np.testing.assert_allclose(solution, solutions[0], atol=1.0e-8)

    def test_balloon(self):
        """Inflation of a spherical membrane: p = 4 t / R (l^-1 - l^-7) (C10 + C01 l^2), with a limit point."""
        C10, C01, R, t = 0.3e6, 0.02e6, 2.0, 0.01
        parameters = """{"HYPERELASTIC_C10" : 0.3e6, "HYPERELASTIC_C01" : 0.02e6, "BULK_MODULUS" : 1.0e12, "THICKNESS" : 0.01, "DENSITY" : 0.0}"""
        # One eighth of a sphere, with the projection of the three faces of a cube
        n = 6
        nodes, indices, connectivities = [], {}, []
        def AddNode(x):
            x = tuple(np.round(R * np.array(x) / np.linalg.norm(x), 12))
            if x not in indices:
                nodes.append(x)
                indices[x] = len(nodes)
            return indices[x]
        for axis in range(3):
            def Position(i, j):
                angles = np.tan(0.25 * np.pi * np.array([i, j]) / n)
                return np.roll([1.0, angles[0], angles[1]], axis)
            for i in range(n):
                for j in range(n):
                    connectivities.append([AddNode(Position(*k)) for k in ((i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1))])
        model, model_part = CreateModelPart(3, nodes, "MembraneElement3D4N", connectivities, "HyperElasticMooneyRivlinPlaneStress2DLaw", parameters)
        model_part.ProcessInfo[KM.DELTA_TIME] = 1.0
        for node in model_part.Nodes:
            for x, variable in ((node.X0, KM.DISPLACEMENT_X), (node.Y0, KM.DISPLACEMENT_Y), (node.Z0, KM.DISPLACEMENT_Z)):
                if abs(x) < 1.0e-9: node.Fix(variable)
        for element in model_part.Elements: element.Initialize(model_part.ProcessInfo)

        def Pressure(stretch):
            return 4.0 * t / R * (1.0 / stretch - stretch**-7) * (C10 + C01 * stretch**2)

        def SetStretch(stretch):
            for node in model_part.Nodes:
                x = np.array([node.X0, node.Y0, node.Z0])
                node.SetSolutionStepValue(KM.DISPLACEMENT, ((stretch - 1.0) * x).tolist())
                node.X, node.Y, node.Z = (stretch * x).tolist()

        # With an homogeneous expansion, the work of the internal forces gives the pressure of the polyhedron, p dV = sum f dx
        area, volume = 0.0, 0.0
        for element in model_part.Elements:
            x = [np.array([node.X0, node.Y0, node.Z0]) for node in element.GetGeometry()]
            points = element.GetGeometry()
            area += points.Area()
            for a, b, c in ((0, 1, 2), (0, 2, 3)): volume += np.dot(x[a], np.cross(x[b], x[c])) / 12.0
            for a, b, c in ((0, 1, 3), (1, 2, 3)): volume += np.dot(x[a], np.cross(x[b], x[c])) / 12.0 # Mean of the two divisions of the bilinear face
        stretches = np.linspace(1.05, 5.0, 80)
        pressures = []
        for stretch in stretches:
            SetStretch(stretch)
            work = 0.0
            for element in model_part.Elements:
                matrix, vector = KM.Matrix(), KM.Vector()
                element.CalculateLocalSystem(matrix, vector, model_part.ProcessInfo)
                x = np.array([[node.X0, node.Y0, node.Z0] for node in element.GetGeometry()]).flatten()
                work -= np.dot(np.array(vector), x)
            pressures.append(work / (3.0 * stretch**2 * volume))
        geometric_factor = area * R / (3.0 * volume)
        self.assertAlmostEqual(geometric_factor, 1.0, 2)
        np.testing.assert_allclose(np.array(pressures) / geometric_factor, [Pressure(stretch) for stretch in stretches], rtol=2.0e-3)
        # The pressure has a maximum and a minimum
        increments = np.sign(np.diff(pressures))
        self.assertEqual(np.count_nonzero(np.diff(increments)), 2)
        self.assertAlmostEqual(stretches[np.argmax(pressures[:40])], stretches[np.argmax([Pressure(stretch) for stretch in stretches[:40]])])

        # Equilibrium with the pressure on the deformed surface
        for i, connectivity in enumerate(connectivities):
            condition = model_part.CreateNewCondition("SurfaceLoadCondition3D4N", i + 1, connectivity, model_part.GetProperties(1))
            condition.SetValue(KM.NEGATIVE_FACE_PRESSURE, Pressure(1.2))
        strategy = CreateStrategy(model_part)
        model_part.CloneTimeStep(1.0)
        SetStretch(1.15)
        strategy.InitializeSolutionStep()
        # Quadratic convergence, until the rounding errors of a bulk modulus of a million times the shear modulus
        residuals = NewtonResiduals(strategy, model_part, 4)
        self.assertLess(residuals[3], 1.0e-6 * residuals[0], msg=str(residuals))
        radii = [np.linalg.norm([node.X, node.Y, node.Z]) / R for node in model_part.Nodes]
        np.testing.assert_allclose(radii, 1.2, rtol=1.0e-2)

    def test_errors(self):
        for name, parameters, message in (
            ("MooneyRivlin", """{"HYPERELASTIC_C10" : 1.0, "HYPERELASTIC_C01" : 0.0}""", "BULK_MODULUS nor POISSON_RATIO"),
            ("MooneyRivlin", """{"HYPERELASTIC_C10" : -1.0, "HYPERELASTIC_C01" : 0.0, "BULK_MODULUS" : 1.0}""", "shear modulus"),
            ("Ogden", """{"OGDEN_SHEAR_MODULI" : [1.0, 2.0], "OGDEN_EXPONENTS" : [1.0], "BULK_MODULUS" : 1.0}""", "a value for each term"),
            ("Foam", """{"OGDEN_SHEAR_MODULI" : [1.0], "OGDEN_EXPONENTS" : [1.0], "OGDEN_POISSON_RATIOS" : [0.5]}""", "between -1 and 0.5")):
            point = _point(name, parameters)
            with self.assertRaisesRegex(RuntimeError, message):
                point.law.Check(point.properties, point.geometry, point.process_info)
        with self.assertRaisesRegex(RuntimeError, "too distorted"):
            _point("Ogden", ogden).Call(strain=[-0.6, 0.0, 0.0, 0.0, 0.0, 0.0])


class TestHyperelasticFit(KratosUnittest.TestCase):

    def _Settings(self, model, stress_functions, **settings):
        result = KM.Parameters("""{"tests" : []}""")
        result.AddString("model", model)
        for name, (strains, function) in stress_functions.items():
            test = KM.Parameters("{}")
            test.AddString("type", name)
            test.AddVector("strain", KM.Vector([float(x) for x in strains]))
            test.AddVector("stress", KM.Vector([float(function(x)) for x in strains]))
            result["tests"].Append(test)
        for name, value in settings.items():
            result.AddValue(name, KM.Parameters(value))
        return result

    def test_mooney_rivlin(self):
        functions = {
            "uniaxial"     : (np.linspace(0.6, 3.0, 12), lambda l: 2.0 * (l - l**-2) * (0.3 + 0.05 / l)),
            "equibiaxial"  : (np.linspace(1.1, 2.0, 8), lambda l: 2.0 * (l - l**-5) * (0.3 + 0.05 * l**2)),
            "planar"       : (np.linspace(1.0, 2.5, 8), lambda l: 2.0 * (l - l**-3) * (0.3 + 0.05)),
            "simple_shear" : (np.linspace(0.0, 1.0, 8), lambda g: 2.0 * (0.3 + 0.05) * g)}
        results = HyperelasticFit(self._Settings("mooney_rivlin", functions)).Run()
        self.assertAlmostEqual(results["material_parameters"]["HYPERELASTIC_C10"].GetDouble(), 0.3, 10)
        self.assertAlmostEqual(results["material_parameters"]["HYPERELASTIC_C01"].GetDouble(), 0.05, 10)
        self.assertTrue(results["is_stable"].GetBool())
        self.assertAlmostEqual(results["root_mean_square_error"].GetDouble(), 0.0, 10)

    def test_yeoh(self):
        W1 = lambda I1: 0.2 - 2.0 * 0.004 * (I1 - 3.0) + 3.0 * 0.0003 * (I1 - 3.0)**2
        results = HyperelasticFit(self._Settings("yeoh", {"uniaxial" : (np.linspace(1.1, 5.0, 20), lambda l: 2.0 * (l - l**-2) * W1(l**2 + 2.0 / l))}, error='"relative"')).Run()
        for name, value in (("HYPERELASTIC_C10", 0.2), ("HYPERELASTIC_C20", -0.004), ("HYPERELASTIC_C30", 0.0003)):
            self.assertAlmostEqual(results["material_parameters"][name].GetDouble(), value, 9)

    def test_ogden(self):
        moduli, exponents = [0.4095, 0.003, 0.01], [1.3, 5.0, -2.0]
        nominal = lambda l, m: sum(2.0 * mu / a * (l**(a - 1.0) - l**(-m * a - 1.0)) for mu, a in zip(moduli, exponents))
        functions = {"uniaxial" : (np.linspace(1.05, 7.0, 25), lambda l: nominal(l, 0.5)), "equibiaxial" : (np.linspace(1.05, 4.5, 15), lambda l: nominal(l, 2.0))}
        results = HyperelasticFit(self._Settings("ogden", functions, initial_exponents="[1.5, 4.0, -1.0]", error='"relative"')).Run()
        fitted = sorted(zip(results["material_parameters"]["OGDEN_EXPONENTS"].GetVector(), results["material_parameters"]["OGDEN_SHEAR_MODULI"].GetVector()))
        np.testing.assert_allclose(fitted, sorted(zip(exponents, moduli)), rtol=1.0e-4)

        # The law of the element gives the stress of the fit
        material = results["material_parameters"]
        material.AddDouble("BULK_MODULUS", 1.0e5)
        self.assertAlmostEqual(_uniaxial("Ogden", material.PrettyPrintJsonString(), 3.0)[0], nominal(3.0, 0.5), 3)

    def test_stability(self):
        """The fit of a concave curve is negative in one term, and the material is not stable in other load."""
        functions = {"uniaxial" : (np.linspace(1.05, 2.0, 10), lambda l: 2.0 * (l - l**-2) * (0.6 / l - 0.1))}
        results = HyperelasticFit(self._Settings("mooney_rivlin", functions)).Run()
        self.assertAlmostEqual(results["material_parameters"]["HYPERELASTIC_C10"].GetDouble(), -0.1, 9)
        self.assertFalse(results["is_stable"].GetBool())
        self.assertListEqual([load["type"].GetString() for load in results["unstable_loads"].values()], ["equibiaxial"])

        fit = HyperelasticFit(self._Settings("mooney_rivlin", functions, non_negative="true"))
        results = fit.Run()
        self.assertEqual(results["material_parameters"]["HYPERELASTIC_C10"].GetDouble(), 0.0)
        self.assertGreater(results["material_parameters"]["HYPERELASTIC_C01"].GetDouble(), 0.0)
        self.assertTrue(results["is_stable"].GetBool())

    def test_errors(self):
        with self.assertRaisesRegex(Exception, "Unknown test"):
            HyperelasticFit(self._Settings("yeoh", {"biaxial" : ([1.1, 1.2], lambda l: l)})).Run()
        with self.assertRaisesRegex(Exception, "no measures"):
            HyperelasticFit(self._Settings("yeoh", {})).Run()


if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
