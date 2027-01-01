import ctypes
import glob
import os
import shutil
import subprocess
import tempfile
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA

from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis, CreateMaterial
from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite

from constitutive_law_test_utilities import NewtonResiduals, CreateStrategy, CreateModelPart


def _find_umat_library():
    files = glob.glob(os.path.join(KM.KratosPaths.kratos_libs, "*KratosConstitutiveLawsTestUmat.*"))
    return files[0] if files else None


_mfront_library = {}

def _find_mfront_library():
    """Library with the behaviours of the folder mfront. It is compiled the first time, or given in the environment."""
    if "path" not in _mfront_library:
        path = os.environ.get("KRATOS_MFRONT_TEST_LIBRARY")
        if path is None and CLA.IsCompiledWithMGIS() and shutil.which("mfront"):
            directory = tempfile.TemporaryDirectory()
            sources = sorted(glob.glob(os.path.join(os.path.dirname(os.path.abspath(__file__)), "mfront", "*.mfront")))
            result = subprocess.run(["mfront", "--obuild", "--interface=generic"] + sources, cwd=directory.name, capture_output=True, text=True)
            if result.returncode != 0:
                raise RuntimeError("MFront could not compile the behaviours of the tests:\n" + result.stderr)
            _mfront_library["directory"] = directory # Deleted at the end
            path = glob.glob(os.path.join(directory.name, "src", "*Behaviour.*"))[0]
        _mfront_library["path"] = path
    return _mfront_library["path"]


def _umat(name, function, properties, **settings):
    law = KM.Parameters("""{"properties" : []}""")
    law.AddString("name", "Umat" + name + "Law")
    law.AddString("library", _find_umat_library())
    law.AddString("function", function)
    for value in properties:
        law["properties"].Append(KM.Parameters('"{}"'.format(value) if isinstance(value, str) else str(float(value))))
    for key, value in settings.items():
        law.AddValue(key, KM.Parameters(value))
    return law


def _mfront(name, behaviour, **settings):
    law = KM.Parameters("{}")
    law.AddString("name", "MGIS" + name + "Law")
    law.AddString("library", _find_mfront_library())
    law.AddString("behaviour", behaviour)
    for key, value in settings.items():
        law.AddValue(key, KM.Parameters(value))
    return law


def _analysis(law, parameters, controls, steps=20, **settings):
    analysis = KM.Parameters("""{"time_steps" : {"end_time" : 1.0, "number_of_steps" : 20}}""")
    analysis["time_steps"]["number_of_steps"].SetInt(steps)
    if isinstance(law, str):
        analysis.AddString("constitutive_law", law)
    else:
        analysis.AddValue("constitutive_law", law)
    analysis.AddValue("material_parameters", KM.Parameters(parameters))
    analysis.AddValue("controls", KM.Parameters(controls))
    for key, value in settings.items():
        analysis.AddValue(key, KM.Parameters(value))
    return analysis


def _run(*args, **kwargs):
    return np.array(MaterialPointAnalysis(_analysis(*args, **kwargs)).Run()["CAUCHY_STRESS_VECTOR"])


def _stretch_strip(element_name, law, parameters, elongation, steps=4):
    """Two quadrilaterals stretched and sheared. The nodes in the middle are free. Returns their displacements and the reactions."""
    nodes = [(0.0, 0.0), (1.0, 0.0), (2.0, 0.0), (0.0, 1.0), (1.2, 1.0), (2.0, 1.0)]
    model, model_part = CreateModelPart(2, nodes, element_name, [(1, 2, 5, 4), (2, 3, 6, 5)], law, parameters)
    strategy = CreateStrategy(model_part)
    for node in model_part.Nodes:
        if node.X0 in (0.0, 2.0):
            node.Fix(KM.DISPLACEMENT_X)
            node.Fix(KM.DISPLACEMENT_Y)
    for step in range(1, steps + 1):
        model_part.CloneTimeStep(float(step))
        for node in model_part.Nodes:
            # The increment of the free nodes is an initial guess
            factor = elongation / steps * node.X0 / 2.0 * (1.0 + 0.5 * node.Y0)
            displacement = np.array(node.GetSolutionStepValue(KM.DISPLACEMENT)) + np.array([2.0 * factor, 0.5 * factor, 0.0])
            node.SetSolutionStepValue(KM.DISPLACEMENT, displacement.tolist())
            node.X, node.Y = node.X0 + displacement[0], node.Y0 + displacement[1]
        strategy.InitializeSolutionStep()
        residuals = NewtonResiduals(strategy, model_part, 20)
        if residuals[-1] > max(1.0e-8 * max(residuals), 1.0e-3):
            raise RuntimeError("the step has not converged: " + str(residuals))
        strategy.FinalizeSolutionStep()
    return (np.array([node.GetSolutionStepValue(KM.DISPLACEMENT) for node in model_part.Nodes]).flatten(),
        np.array([node.GetSolutionStepValue(KM.REACTION) for node in model_part.Nodes]).flatten())


elastic = """{"YOUNG_MODULUS" : 200.0e9, "POISSON_RATIO" : 0.3}"""
plastic = """{"YOUNG_MODULUS" : 200.0e9, "POISSON_RATIO" : 0.3, "YIELD_STRESS" : 200.0e6, "ISOTROPIC_HARDENING_MODULUS" : 2.0e9}"""
exponential = """{"YOUNG_MODULUS" : 200.0e9, "POISSON_RATIO" : 0.3, "YIELD_STRESS" : 200.0e6, "EXPONENTIAL_SATURATION_YIELD_STRESS" : 300.0e6, "HARDENING_EXPONENT" : 20.0}"""
chaboche = """{"YOUNG_MODULUS" : 200.0e9, "POISSON_RATIO" : 0.3, "YIELD_STRESS" : 200.0e6, "YIELD_STRESS_INFINITY" : 300.0e6,
    "ISOTROPIC_HARDENING_EXPONENT" : 200.0, "CHABOCHE_C" : [40.0e9], "CHABOCHE_GAMMA" : [300.0]}"""

# All the components have different values, to find the ones that are exchanged
controls_3d = """{
    "XX" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5,  0.004], [1.0, -0.002]]},
    "YY" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, -0.001], [1.0,  0.002]]},
    "ZZ" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, -0.002], [1.0,  0.001]]},
    "XY" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5,  0.003], [1.0,  0.006]]},
    "YZ" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5,  0.001], [1.0, -0.004]]},
    "XZ" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, -0.005], [1.0,  0.002]]}
}"""
controls_2d = """{
    "XX" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5,  0.004], [1.0, -0.002]]},
    "YY" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, -0.001], [1.0,  0.002]]},
    "XY" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5,  0.003], [1.0,  0.006]]}
}"""
controls_axisymmetric = """{
    "XX" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5,  0.004], [1.0, -0.002]]},
    "YY" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, -0.001], [1.0,  0.002]]},
    "ZZ" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, -0.002], [1.0,  0.001]]},
    "XY" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5,  0.003], [1.0,  0.006]]}
}"""
all_controls = {"3D" : controls_3d, "PlaneStrain2D" : controls_2d, "PlaneStress2D" : controls_2d, "Axisymmetric2D" : controls_axisymmetric}
elastic_laws = {"3D" : "LinearElastic3DLaw", "PlaneStrain2D" : "LinearElasticPlaneStrain2DLaw", "PlaneStress2D" : "LinearElasticPlaneStress2DLaw", "Axisymmetric2D" : "LinearElasticAxisym2DLaw"}


class _Point:
    """One integration point with the parameters that an element gives to the law."""

    def __init__(self, law, parameters=elastic, temperature=293.15):
        self.model = KM.Model()
        model_part = self.model.CreateModelPart("Main")
        model_part.AddNodalSolutionStepVariable(KM.TEMPERATURE)
        model_part.AddNodalSolutionStepVariable(KM.PRESSURE)
        coordinates = ((0, 0, 0), (2, 0, 0), (2, 1, 0), (0, 1, 0), (0, 0, 3), (2, 0, 3), (2, 1, 3), (0, 1, 3))
        for i, x in enumerate(coordinates):
            model_part.CreateNewNode(i + 1, *map(float, x))
        self.nodes = model_part.Nodes
        KM.VariableUtils().SetVariable(KM.TEMPERATURE, temperature, self.nodes)
        self.geometry = model_part.CreateNewGeometry("Hexahedra3D8", 17, list(range(1, 9)))
        self.N = KM.Vector(8)
        shape_functions = self.geometry.ShapeFunctionsValues()
        for i in range(8):
            self.N[i] = shape_functions[2, i] # Third integration point
        self.law, self.properties = CreateMaterial(law, KM.Parameters(parameters))
        self.process_info = KM.ProcessInfo()
        self.law.InitializeMaterial(self.properties, self.geometry, self.N)

    def Call(self, F=None, strain=None, function="CalculateMaterialResponsePK2"):
        self.strain, self.stress, self.tangent, self.F = KM.Vector(6, 0.0), KM.Vector(6, 0.0), KM.Matrix(6, 6, 0.0), KM.Matrix(3, 3, 0.0)
        options = KM.Flags()
        options.Set(KM.ConstitutiveLaw.COMPUTE_STRESS, True)
        options.Set(KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR, True)
        options.Set(KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN, strain is not None)
        F = np.eye(3) if F is None else np.array(F)
        for i in range(3):
            for j in range(3):
                self.F[i, j] = F[i, j]
        if strain is not None:
            for i in range(6):
                self.strain[i] = strain[i]
        parameters = KM.ConstitutiveLawParameters()
        parameters.SetOptions(options)
        parameters.SetDeformationGradientF(self.F)
        parameters.SetDeterminantF(np.linalg.det(F))
        parameters.SetStrainVector(self.strain)
        parameters.SetStressVector(self.stress)
        parameters.SetConstitutiveMatrix(self.tangent)
        parameters.SetShapeFunctionsValues(self.N)
        parameters.SetProcessInfo(self.process_info)
        parameters.SetMaterialProperties(self.properties)
        parameters.SetElementGeometry(self.geometry)
        getattr(self.law, function)(parameters)
        return np.array(self.stress), np.array(self.tangent)


@KratosUnittest.skipIf(_find_umat_library() is None, "The library of the tests is not compiled")
class TestUmatLaw(KratosUnittest.TestCase):

    def _Record(self):
        library = ctypes.CDLL(_find_umat_library())
        library.get_record_doubles.restype = ctypes.POINTER(ctypes.c_double)
        library.get_record_integers.restype = ctypes.POINTER(ctypes.c_int)
        library.get_record_name.restype = ctypes.c_char_p
        return np.array(library.get_record_doubles()[:64]), library.get_record_integers()[:12], library.get_record_name().decode()

    def test_arguments(self):
        point = _Point(_umat("3D", "umat_record", ["YOUNG_MODULUS", 0.3], number_of_state_variables="2", initial_state_variables="[5.0, 7.0]",
            material_name='"STEEL"', predefined_fields='["PRESSURE", 4.0]'), temperature=300.0)
        for node in point.nodes:
            node.SetSolutionStepValue(KM.TEMPERATURE, 300.0 + 10.0 * node.X)
            node.SetSolutionStepValue(KM.PRESSURE, node.Y)
        x = sum(point.N[i] * np.array([node.X, node.Y, node.Z]) for i, node in enumerate(point.nodes))

        first_strain, second_strain = np.array([1.0, -2.0, 3.0, 4.0, 5.0, 6.0]) * 1.0e-4, np.array([2.0, 1.0, 5.0, -3.0, 7.0, 1.0]) * 1.0e-4
        order = [0, 1, 2, 3, 5, 4]
        point.process_info[KM.TIME], point.process_info[KM.DELTA_TIME], point.process_info[KM.STEP] = 0.5, 0.5, 1
        stress, _ = point.Call(strain=first_strain)
        point.Call(strain=first_strain, function="FinalizeMaterialResponseCauchy")
        self.assertVectorAlmostEqual(point.law.GetValue(KM.INTERNAL_VARIABLES), [6.0, 7.0])

        for node in point.nodes:
            node.SetSolutionStepValue(KM.TEMPERATURE, 350.0)
        point.process_info[KM.TIME], point.process_info[KM.DELTA_TIME], point.process_info[KM.STEP] = 0.75, 0.25, 2
        new_stress, tangent = point.Call(strain=second_strain)
        doubles, integers, name = self._Record()
        np.testing.assert_allclose(doubles[0:6], stress[order])
        np.testing.assert_allclose(doubles[6:12], first_strain[order])
        np.testing.assert_allclose(doubles[12:18], (second_strain - first_strain)[order])
        np.testing.assert_allclose(doubles[18:21], [0.5, 0.5, 0.25])
        np.testing.assert_allclose(doubles[21:25], [300.0 + 10.0 * x[0], 50.0 - 10.0 * x[0], x[1], 0.0], atol=1.0e-12)
        np.testing.assert_allclose(doubles[25:28], x)
        self.assertAlmostEqual(doubles[28], 1.0)
        self.assertAlmostEqual(doubles[29], 6.0**(1.0 / 3.0))
        for start in (30, 39, 48):
            np.testing.assert_allclose(doubles[start:start + 9], np.eye(3).flatten())
        #                                 NDI NSHR NTENS NSTATV NPROPS NOEL NPT LAYER KSPT KSTEP KINC length
        self.assertListEqual(integers, [3, 3, 6, 2, 2, 17, 3, 1, 1, 1, 2, 80])
        self.assertEqual(name, "STEEL".ljust(80))
        np.testing.assert_allclose(new_stress, tangent @ second_strain)

    def test_elasticity(self):
        for name, controls in all_controls.items():
            reference = _run(elastic_laws[name], elastic, controls)
            stress = _run(_umat(name, "umat_record", ["YOUNG_MODULUS", "POISSON_RATIO"]), elastic, controls)
            np.testing.assert_allclose(stress, reference, atol=1.0, err_msg=name)

    def test_plasticity(self):
        for name in ("3D", "PlaneStrain2D", "Axisymmetric2D"):
            reference = _run("SmallStrainImplicitVonMises" + name + "Law", plastic, all_controls[name])
            law = _umat(name, "umat_von_mises", ["YOUNG_MODULUS", "POISSON_RATIO", "YIELD_STRESS", "ISOTROPIC_HARDENING_MODULUS"], number_of_state_variables="1")
            np.testing.assert_allclose(_run(law, plastic, all_controls[name]), reference, atol=10.0, err_msg=name)

    def test_robustness(self):
        for name in ("3D", "PlaneStrain2D", "Axisymmetric2D"):
            settings = KM.Parameters("""{"analysis" : {}}""")
            settings["analysis"] = _analysis(_umat(name, "umat_von_mises", ["YOUNG_MODULUS", "POISSON_RATIO", "YIELD_STRESS", "ISOTROPIC_HARDENING_MODULUS"],
                number_of_state_variables="1"), plastic, all_controls[name], 40)
            for result in RunLawRobustnessSuite(settings).values():
                with self.subTest(law=name, check=result.name):
                    self.assertTrue(result.passed, msg=str(result))

    def test_elements(self):
        reference = _stretch_strip("SmallDisplacementElement2D4N", "SmallStrainImplicitVonMisesPlaneStrain2DLaw", plastic, 0.01)
        law = _umat("PlaneStrain2D", "umat_von_mises", ["YOUNG_MODULUS", "POISSON_RATIO", "YIELD_STRESS", "ISOTROPIC_HARDENING_MODULUS"], number_of_state_variables="1")
        displacements, reactions = _stretch_strip("SmallDisplacementElement2D4N", law, plastic, 0.01)
        np.testing.assert_allclose(displacements, reference[0], atol=1.0e-9)
        np.testing.assert_allclose(reactions, reference[1], atol=1.0)

        # With a small strain the finite strain law gives the same results, in the two configurations
        for element in ("TotalLagrangianElement2D4N", "UpdatedLagrangianElement2D4N"):
            law = _umat("PlaneStrain2D", "umat_record", ["YOUNG_MODULUS", "POISSON_RATIO"], finite_strain="true")
            reference = _stretch_strip("SmallDisplacementElement2D4N", "LinearElasticPlaneStrain2DLaw", elastic, 1.0e-6)
            displacements, reactions = _stretch_strip(element, law, elastic, 1.0e-6)
            np.testing.assert_allclose(displacements, reference[0], atol=1.0e-11, err_msg=element)
            np.testing.assert_allclose(reactions, reference[1], atol=5.0, err_msg=element) # The largest ones are of 1e5

    def test_initial_stress(self):
        initial_stress = [1.0e7, 2.0e7, 3.0e7, 4.0e6, 5.0e6, 6.0e6]
        results = []
        for law in ("SmallStrainImplicitVonMises3DLaw", _umat("3D", "umat_von_mises", ["YOUNG_MODULUS", "POISSON_RATIO", "YIELD_STRESS", "ISOTROPIC_HARDENING_MODULUS"], number_of_state_variables="1")):
            analysis = MaterialPointAnalysis(_analysis(law, plastic, controls_3d))
            analysis.driver.SetInitialState(KM.Vector(6, 0.0), KM.Vector(initial_stress))
            results.append(np.array(analysis.Run()["CAUCHY_STRESS_VECTOR"]))
        np.testing.assert_allclose(results[1], results[0], atol=10.0)

    def test_smaller_step(self):
        """The subroutine rejects the step with PNEWDT."""
        law = _umat("3D", "umat_von_mises", [200.0e9, 0.3, 200.0e6, 0.0, 0.1], number_of_state_variables="1")
        point = _Point(law)
        point.process_info[KM.DELTA_TIME] = 0.05
        strain = [1.0e-4, 0.0, 0.0, 0.0, 0.0, 0.0]
        stress, tangent = point.Call(strain=strain)
        self.assertFalse(point.law.GetValue(CLA.LOCAL_INTEGRATION_FAILED))
        point.process_info[KM.DELTA_TIME] = 0.2
        with self.assertRaisesRegex(Exception, "smaller steps"):
            point.Call(strain=strain)

        # If the strategy can repeat the step, the law gives the last stress and the elastic tangent, and its history does not change
        point.process_info[CLA.LOCAL_INTEGRATION_FAILURE_ALLOWED] = True
        failed_stress, failed_tangent = point.Call(strain=strain)
        self.assertTrue(point.law.GetValue(CLA.LOCAL_INTEGRATION_FAILED))
        np.testing.assert_allclose(failed_stress, np.zeros(6))
        np.testing.assert_allclose(failed_tangent, tangent)
        point.Call(strain=strain, function="FinalizeMaterialResponseCauchy")
        point.process_info[KM.DELTA_TIME] = 0.05
        np.testing.assert_allclose(point.Call(strain=strain)[0], stress)
        self.assertFalse(point.law.GetValue(CLA.LOCAL_INTEGRATION_FAILED))

    def test_rotations(self):
        """The hypoelastic law rotates its stress with the material."""
        law = _umat("3D", "umat_record", [200.0, 0.3], finite_strain="true")
        point = _Point(law)
        U = np.eye(3) + 1.0e-3 * np.array([[1.0, 2.0, 3.0], [2.0, -4.0, 5.0], [3.0, 5.0, 6.0]])
        for _ in range(2):
            stress, _ = point.Call(U)
            point.Call(U, function="FinalizeMaterialResponsePK2")
        angle = 0.4
        Q = np.array([[np.cos(angle), -np.sin(angle), 0.0], [np.sin(angle), np.cos(angle), 0.0], [0.0, 0.0, 1.0]])
        rotated_stress, _ = point.Call(Q @ U)
        np.testing.assert_allclose(rotated_stress, stress, atol=1.0e-12)
        doubles, _, _ = self._Record()
        rotation = doubles[30:39].reshape(3, 3).T
        np.testing.assert_allclose(rotation.T @ rotation, np.eye(3), atol=1.0e-12)
        np.testing.assert_allclose(rotation, Q, atol=1.0e-12)
        np.testing.assert_allclose(doubles[39:48].reshape(3, 3).T, U)
        np.testing.assert_allclose(doubles[48:57].reshape(3, 3).T, Q @ U)

    def test_simple_shear(self):
        """Hypoelastic law with the Jaumann rate: the shear stress is mu sin(gamma) and the normal one mu (1 - cos(gamma))."""
        young, poisson = 200.0, 0.3
        mu = 0.5 * young / (1.0 + poisson)
        gamma = 4.0
        solution = mu * np.array([1.0 - np.cos(gamma), np.cos(gamma) - 1.0, 0.0, np.sin(gamma), 0.0, 0.0])
        errors = []
        for steps in (200, 400):
            point = _Point(_umat("3D", "umat_record", [young, poisson], finite_strain="true"))
            for step in range(1, steps + 1):
                F = np.eye(3)
                F[0, 1] = gamma * step / steps
                point.Call(F, function="FinalizeMaterialResponsePK2")
            stress, _ = point.Call(F, function="CalculateMaterialResponseCauchy")
            errors.append(np.abs(stress - solution).max() / mu)
        self.assertLess(errors[1], 1.0e-2)
        self.assertGreater(errors[0] / errors[1], 1.9) # First order

    def test_finite_strain_tangent(self):
        """The tangent of the convention is the one of the rate, so it is exact only in the limit of small steps."""
        F0 = np.array([[1.2, 0.1, -0.05], [0.05, 0.9, 0.2], [0.1, -0.1, 1.1]])
        direction = np.array([[0.3, -0.2, 0.1], [0.4, 0.1, 0.3], [-0.2, 0.5, -0.1]])
        law = _umat("3D", "umat_record", [200.0, 0.3], finite_strain="true")
        point = _Point(law)
        for step in range(1, 101):
            point.Call(np.eye(3) + step / 100.0 * (F0 - np.eye(3)), function="FinalizeMaterialResponsePK2")
        errors = []
        for size in (1.0e-2, 1.0e-3):
            F1 = F0 + size * direction
            _, tangent = point.Call(F1)
            perturbation = 1.0e-6
            E = []
            S = []
            for sign in (1.0, -1.0):
                F = F1 + sign * perturbation * direction
                S.append(point.Call(F)[0])
                e = 0.5 * (F.T @ F - np.eye(3))
                E.append(np.array([e[0, 0], e[1, 1], e[2, 2], 2.0 * e[0, 1], 2.0 * e[1, 2], 2.0 * e[0, 2]]))
            numerical = (S[0] - S[1])
            errors.append(np.linalg.norm(tangent @ (E[0] - E[1]) - numerical) / np.linalg.norm(numerical))
        self.assertLess(errors[1], 1.0e-3)
        self.assertGreater(errors[0] / errors[1], 8.0)

    def test_errors(self):
        properties = KM.Parameters(elastic)
        for settings, message in (
            ({"library" : '"this_library_does_not_exist"'}, "can not be loaded"),
            ({"function" : '"other"'}, "does not have any of the functions"),
            ({"initial_state_variables" : "[1.0]"}, "must have 0 values")):
            law = _umat("3D", "umat_record", [1.0, 0.3])
            for key, value in settings.items():
                law.RemoveValue(key)
                law.AddValue(key, KM.Parameters(value))
            with self.assertRaisesRegex(Exception, message):
                CreateMaterial(law, properties)


@KratosUnittest.skipUnless(CLA.IsCompiledWithMGIS(), "Kratos is compiled without USE_MGIS")
@KratosUnittest.skipIf(_find_mfront_library() is None, "MFront is not installed, and KRATOS_MFRONT_TEST_LIBRARY is not defined")
class TestMGISLaw(KratosUnittest.TestCase):

    def test_information(self):
        information = CLA.GetMFrontBehaviourInformation(_find_mfront_library(), "KratosChaboche")
        names = lambda key: [item["name"].GetString() for item in information[key].values()]
        sizes = lambda key: [item["size"].GetInt() for item in information[key].values()]
        self.assertListEqual(names("material_properties"), ["YoungModulus", "PoissonRatio"])
        self.assertListEqual(names("internal_state_variables"), ["ElasticStrain", "khr_BackStrain_0", "EquivalentPlasticStrain"])
        self.assertListEqual(sizes("internal_state_variables"), [6, 6, 1])
        self.assertListEqual(names("external_state_variables"), ["Temperature"])
        self.assertAlmostEqual(information["parameters"]["ihr_R0_"].GetDouble(), 200.0e6)
        self.assertFalse(information["is_finite_strain"].GetBool())
        self.assertTrue(CLA.GetMFrontBehaviourInformation(_find_mfront_library(), "KratosLogarithmicPlasticity", "PlaneStrain2D")["is_finite_strain"].GetBool())

    def test_elasticity(self):
        for name, controls in all_controls.items():
            reference = _run(elastic_laws[name], elastic, controls)
            stress = _run(_mfront(name, "KratosThermoElasticity"), elastic, controls, temperature='{"value" : 293.15}')
            np.testing.assert_allclose(stress, reference, atol=1.0, err_msg=name)

    def test_plasticity(self):
        for name in ("3D", "PlaneStrain2D", "Axisymmetric2D"):
            # The law of Kratos integrates the exponential functions exactly, and the behaviour with the backward Euler method
            errors = []
            for steps in (40, 80, 160):
                reference = _run("SmallStrainImplicitChaboche" + name + "Law", chaboche, all_controls[name], steps)
                errors.append(np.abs(_run(_mfront(name, "KratosChaboche"), elastic, all_controls[name], steps) - reference).max())
            self.assertLess(errors[-1], 1.0e6)
            self.assertGreater(errors[0] / errors[1], 1.8)
            self.assertGreater(errors[1] / errors[2], 1.8)

    def test_robustness(self):
        for name in ("3D", "PlaneStrain2D", "Axisymmetric2D"):
            settings = KM.Parameters("""{"analysis" : {}, "checks" : ["tangent", "rotation", "step_size", "restart", "clone", "repeat_call", "missing_data"]}""")
            # The check of repeat_call has large steps, and the behaviour needs more iterations
            settings["analysis"] = _analysis(_mfront(name, "KratosChaboche", parameters='{"iterMax" : 1000}'), elastic, all_controls[name], 40)
            for result in RunLawRobustnessSuite(settings).values():
                with self.subTest(law=name, check=result.name):
                    self.assertTrue(result.passed, msg=str(result))

    def test_finite_strain(self):
        controls = {name : value.replace("0.00", "0.0") for name, value in all_controls.items()}
        for name in ("3D", "PlaneStrain2D", "Axisymmetric2D"):
            base_law = KM.Parameters("""{"name" : "", "base_law" : {"name" : "SmallStrainImplicitVonMises3DLaw"}}""")
            base_law["name"].SetString("LogarithmicStrain" + name + "Law")
            reference = _run(base_law, exponential, controls[name], strain_measure='"deformation_gradient"')
            law = _mfront(name, "KratosLogarithmicPlasticity")
            np.testing.assert_allclose(_run(law, elastic, controls[name], strain_measure='"deformation_gradient"'), reference, atol=1.0e3, err_msg=name)

            settings = KM.Parameters("""{"analysis" : {}, "checks" : ["tangent", "restart", "clone", "repeat_call"]}""")
            law.AddValue("parameters", KM.Parameters("""{"iterMax" : 1000}""")) # The check of repeat_call has large steps
            settings["analysis"] = _analysis(law, elastic, all_controls[name], 20, strain_measure='"deformation_gradient"')
            for result in RunLawRobustnessSuite(settings).values():
                with self.subTest(law=name, check=result.name):
                    self.assertTrue(result.passed, msg=str(result))

    def test_elements(self):
        base_law = KM.Parameters("""{"name" : "LogarithmicStrainPlaneStrain2DLaw", "base_law" : {"name" : "SmallStrainImplicitVonMises3DLaw"}}""")
        for element in ("TotalLagrangianElement2D4N", "UpdatedLagrangianElement2D4N"):
            reference = _stretch_strip(element, base_law, exponential, 0.1, 20)
            displacements, reactions = _stretch_strip(element, _mfront("PlaneStrain2D", "KratosLogarithmicPlasticity"), elastic, 0.1, 20)
            np.testing.assert_allclose(displacements, reference[0], atol=1.0e-7, err_msg=element)
            np.testing.assert_allclose(reactions, reference[1], atol=1.0e3, err_msg=element)

    def test_temperature_and_outputs(self):
        law = _mfront("3D", "KratosThermoElasticity", material_properties='{"YoungModulus" : 200.0e9, "PoissonRatio" : "POISSON_RATIO"}',
            initial_state_variables='{"Steps" : 3.0}', output_variables='{"ACCUMULATED_PLASTIC_STRAIN" : "Steps"}')
        point = _Point(law)
        for node in point.nodes:
            node.SetSolutionStepValue(KM.TEMPERATURE, 393.15)
        stress, _ = point.Call(strain=[0.0] * 6)
        np.testing.assert_allclose(stress, [-200.0e9 / (1.0 - 2.0 * 0.3) * 1.0e-5 * 100.0] * 3 + [0.0] * 3, atol=1.0)
        point.Call(strain=[0.0] * 6, function="FinalizeMaterialResponseCauchy")
        self.assertAlmostEqual(point.law.GetValue(CLA.ACCUMULATED_PLASTIC_STRAIN), 4.0)

        law = _mfront("3D", "KratosChaboche", output_variables='{"GREEN_LAGRANGE_STRAIN_VECTOR" : "ElasticStrain"}')
        point = _Point(law)
        strain = [1.0e-4, 2.0e-4, 3.0e-4, 4.0e-4, 5.0e-4, 6.0e-4]
        point.Call(strain=strain)
        point.Call(strain=strain, function="FinalizeMaterialResponseCauchy")
        np.testing.assert_allclose(np.array(point.law.GetValue(KM.GREEN_LAGRANGE_STRAIN_VECTOR)), strain)
        internal_variables = np.array(point.law.GetValue(KM.INTERNAL_VARIABLES))
        np.testing.assert_allclose(internal_variables[3:6], np.array([4.0e-4, 6.0e-4, 5.0e-4]) / np.sqrt(2.0))

    def test_errors(self):
        for settings, message in (
            ({"behaviour" : '"Other"'}, "Other"),
            ({"material_properties" : '{"Other" : 1.0}'}, "does not have \"Other\""),
            ({"material_properties" : '{"YoungModulus" : "OTHER"}'}, "is not a scalar variable"),
            ({"parameters" : '{"Other" : 1.0}'}, "does not have the parameter"),
            ({"output_variables" : '{"ACCUMULATED_PLASTIC_STRAIN" : "ElasticStrain"}'}, "must be a vector variable"),
            ({"initial_state_variables" : '{"ElasticStrain" : [1.0]}'}, "has 6 components")):
            law = _mfront("3D", "KratosChaboche")
            for key, value in settings.items():
                law.RemoveValue(key)
                law.AddValue(key, KM.Parameters(value))
            with self.subTest(message), self.assertRaisesRegex(Exception, message):
                CreateMaterial(law, KM.Parameters(elastic))

    def test_common_parameters(self):
        """The parameters of a library are the same ones for all the materials."""
        other = CreateMaterial(_mfront("3D", "KratosThermoElasticity"), KM.Parameters(elastic))
        with self.assertRaisesRegex(Exception, "common to all the materials"):
            CreateMaterial(_mfront("PlaneStrain2D", "KratosThermoElasticity", parameters='{"ExpansionReferenceTemperature" : 300.0}'), KM.Parameters(elastic))

        # When the other material does not exist, its values do not remain
        del other
        for settings, temperature in (({"parameters" : '{"ExpansionReferenceTemperature" : 300.0}'}, 300.0), ({}, 293.15)):
            point = _Point(_mfront("3D", "KratosThermoElasticity", **settings), temperature=temperature)
            np.testing.assert_allclose(point.Call(strain=[0.0] * 6)[0], np.zeros(6), atol=1.0e-3)
            del point


if __name__ == "__main__":
    KratosUnittest.main()
