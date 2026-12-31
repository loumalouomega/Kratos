from math import cos, sin

import KratosMultiphysics
import KratosMultiphysics.StructuralMechanicsApplication as StructuralMechanicsApplication
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics import set_initial_state_process
from KratosMultiphysics.kratos_utilities import CheckIfApplicationsAvailable

if CheckIfApplicationsAvailable("ConstitutiveLawsApplication"):
    from KratosMultiphysics import ConstitutiveLawsApplication


class TestShellInitialStrain(KratosUnittest.TestCase):
    """Free expansion and bending of a plate, supported only to avoid the rigid body motions.

    With a uniform initial strain the plate has that strain and it has no stresses, for any material.
    """

    def _create_model_part(self, model, element_name, law, angle):
        model_part = model.CreateModelPart("plate")
        for variable in (KratosMultiphysics.DISPLACEMENT, KratosMultiphysics.ROTATION, KratosMultiphysics.REACTION,
                         KratosMultiphysics.REACTION_MOMENT, KratosMultiphysics.VOLUME_ACCELERATION):
            model_part.AddNodalSolutionStepVariable(variable)

        properties = model_part.CreateNewProperties(1)
        properties.SetValue(KratosMultiphysics.THICKNESS, 0.1)
        properties.SetValue(KratosMultiphysics.DENSITY, 1.0)
        if law == "elastic":
            self._set_elastic_constants(properties)
            properties.SetValue(KratosMultiphysics.CONSTITUTIVE_LAW, StructuralMechanicsApplication.ReissnerMindlinShellElasticConstitutiveLaw())
        else:
            parameters = {
                "isotropic": """{"thickness_integration_points" : 5}""",
                "composite": """{"z_layer_coordinate_vector" : [-0.02, 0.03], "Euler_angle_layer_vector" : [0.0, 30.0], "thickness_layer_vector" : [0.06, 0.04]}"""
            }[law]
            name = "ThicknessIntegrated" + law.capitalize() + "ConstitutiveLaw"
            for i in range(2 if law == "composite" else 1):
                sub_properties = model_part.CreateNewProperties(10 + i)
                self._set_elastic_constants(sub_properties)
                sub_properties.SetValue(KratosMultiphysics.YOUNG_MODULUS, 1000.0 * (1 + 2 * i))
                sub_properties.SetValue(KratosMultiphysics.CONSTITUTIVE_LAW, StructuralMechanicsApplication.LinearElasticPlaneStress2DLaw())
                properties.AddSubProperties(sub_properties)
            parameters = KratosMultiphysics.Parameters(parameters)
            parameters.AddString("name", name)
            properties.SetValue(KratosMultiphysics.CONSTITUTIVE_LAW, KratosMultiphysics.KratosGlobals.GetConstitutiveLaw(name).Create(parameters, properties))

        # Distorted mesh, the plate is supported in the node 5
        coordinates = [(-0.5, -0.45), (0.7, -0.5), (0.55, 0.6), (-0.48, 0.65), (0.0, 0.0), (-0.03, -0.5), (0.51, 0.02), (-0.01, 0.52), (-0.49, -0.05)]
        if element_name.endswith("4N"):
            connectivities = [[1, 6, 5, 9], [6, 2, 7, 5], [5, 7, 3, 8], [9, 5, 8, 4]]
        else:
            coordinates = coordinates[:5]
            connectivities = [[1, 2, 5], [2, 3, 5], [3, 4, 5], [4, 1, 5]]
        for i, (x, y) in enumerate(coordinates):
            model_part.CreateNewNode(i + 1, x, y, 0.0)
        for i, ids in enumerate(connectivities):
            element = model_part.CreateNewElement(element_name, i + 1, ids, properties)
            if angle != 0.0: # The default material axis is the global X in a horizontal plate
                element.SetValue(StructuralMechanicsApplication.LOCAL_MATERIAL_AXIS_1, [cos(angle), sin(angle), 0.0])

        for variable, reaction in (("DISPLACEMENT", "REACTION"), ("ROTATION", "REACTION_MOMENT")):
            for component in ("_X", "_Y", "_Z"):
                dof = KratosMultiphysics.KratosGlobals.GetVariable(variable + component)
                KratosMultiphysics.VariableUtils().AddDof(dof, KratosMultiphysics.KratosGlobals.GetVariable(reaction + component), model_part)
                model_part.GetNode(5).Fix(dof)
        return model_part

    def _set_elastic_constants(self, properties):
        properties.SetValue(KratosMultiphysics.YOUNG_MODULUS, 1000.0)
        properties.SetValue(KratosMultiphysics.POISSON_RATIO, 0.3)

    def _solve(self, model_part, initial_strain):
        # Only the strain is given, as the initial stress is optional
        settings = KratosMultiphysics.Parameters("""{"Parameters" : {"model_part_name" : "plate"}}""")
        settings["Parameters"].AddVector("imposed_strain", KratosMultiphysics.Vector(initial_strain))
        process = set_initial_state_process.Factory(settings, model_part.GetModel())

        builder_and_solver = KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(KratosMultiphysics.SkylineLUFactorizationSolver())
        strategy = KratosMultiphysics.ResidualBasedNewtonRaphsonStrategy(
            model_part, KratosMultiphysics.ResidualBasedIncrementalUpdateStaticScheme(),
            KratosMultiphysics.DisplacementCriteria(1.0e-6, 1.0e-13), builder_and_solver, 10, False, False, True)
        strategy.SetEchoLevel(0)
        model_part.CloneTimeStep(1.0)
        strategy.Initialize()
        strategy.Check()
        process.ExecuteInitializeSolutionStep()
        strategy.InitializeSolutionStep()
        strategy.Predict()
        self.assertTrue(strategy.SolveSolutionStep())
        strategy.FinalizeSolutionStep()

    def _check(self, model_part, initial_strain, angle):
        # Strain (or curvature) in the global axes
        def rotate(exx, eyy, gxy):
            c, s = cos(angle), sin(angle)
            return c * c * exx + s * s * eyy - c * s * gxy, s * s * exx + c * c * eyy + c * s * gxy, 2.0 * c * s * (exx - eyy) + (c * c - s * s) * gxy
        ex, ey, gxy = rotate(*initial_strain[:3])
        kx, ky, kxy = rotate(*initial_strain[3:6]) if len(initial_strain) == 8 else (0.0, 0.0, 0.0)

        scale = max(map(abs, initial_strain))
        for node in model_part.Nodes:
            x, y = node.X0, node.Y0
            displacement = [ex * x + 0.5 * gxy * y, 0.5 * gxy * x + ey * y, -0.5 * (kx * x * x + ky * y * y + kxy * x * y)]
            rotation = [-(ky * y + 0.5 * kxy * x), kx * x + 0.5 * kxy * y, 0.0]
            self.assertVectorAlmostEqual(node.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT), displacement, delta=1.0e-4 * scale)
            self.assertVectorAlmostEqual(node.GetSolutionStepValue(KratosMultiphysics.ROTATION), rotation, delta=1.0e-4 * scale)

        # The section stiffnesses are about 1.0e2 (membrane) and 1.0e-1 (bending)
        for name, stiffness in (("SHELL_FORCE", 1.0e2), ("SHELL_MOMENT", 1.0e-1)):
            variable = KratosMultiphysics.KratosGlobals.GetVariable(name)
            for element in model_part.Elements:
                for value in element.CalculateOnIntegrationPoints(variable, model_part.ProcessInfo):
                    for i in range(3):
                        for j in range(3):
                            self.assertAlmostEqual(value[i, j], 0.0, delta=1.0e-4 * scale * stiffness)

    def _run_test(self, element_names, law):
        if law != "elastic":
            self.skipTestIfApplicationsNotAvailable("ConstitutiveLawsApplication")
        membrane = [1.0e-6, -2.0e-6, 3.0e-6]
        curvature = [2.0e-6, 1.0e-6, -1.5e-6]
        for element_name in element_names:
            for angle in (0.0, 0.5):
                for initial_strain in (membrane, [0.0] * 3 + curvature + [0.0] * 2, membrane + curvature + [0.0] * 2):
                    with self.subTest(element=element_name, angle=angle, initial_strain=initial_strain):
                        model = KratosMultiphysics.Model()
                        model_part = self._create_model_part(model, element_name, law, angle)
                        self._solve(model_part, initial_strain)
                        self._check(model_part, initial_strain, angle)

    quadrilaterals = ("MITCThickShellElement3D4N", "MITCThickShellCorotationalElement3D4N")
    triangles = ("CSDSG3ThickShellLinearElement3D3N", "CSDSG3ThickShellCorotationalElement3D3N")

    def test_mitc_elastic(self):
        self._run_test(self.quadrilaterals, "elastic")

    def test_mitc_isotropic(self):
        self._run_test(self.quadrilaterals, "isotropic")

    def test_mitc_composite(self):
        self._run_test(self.quadrilaterals, "composite")

    def test_csdsg3_elastic(self):
        self._run_test(self.triangles, "elastic")

    def test_csdsg3_isotropic(self):
        self._run_test(self.triangles, "isotropic")

    def test_csdsg3_composite(self):
        self._run_test(self.triangles, "composite")


if __name__ == '__main__':
    KratosUnittest.main()
