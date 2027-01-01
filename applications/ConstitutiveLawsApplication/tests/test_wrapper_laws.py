import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA

from KratosMultiphysics.ConstitutiveLawsApplication.material_point_analysis import MaterialPointAnalysis, CreateMaterial
from KratosMultiphysics.ConstitutiveLawsApplication.law_robustness_suite import RunLawRobustnessSuite


plastic_parameters = """{
    "YOUNG_MODULUS"                       : 200.0e9,
    "POISSON_RATIO"                       : 0.3,
    "YIELD_STRESS"                        : 200.0e6,
    "ISOTROPIC_HARDENING_MODULUS"         : 2.0e9,
    "EXPONENTIAL_SATURATION_YIELD_STRESS" : 300.0e6,
    "HARDENING_EXPONENT"                  : 20.0
}"""


def _settings(law, base_law, controls, parameters=plastic_parameters, number_of_steps=20, finite_strain=False):
    settings = KM.Parameters("""{"constitutive_law" : {"name" : ""}, "time_steps" : {"end_time" : 1.0, "number_of_steps" : 1}}""")
    settings["constitutive_law"]["name"].SetString(law)
    if base_law != "":
        settings["constitutive_law"].AddString("base_law", base_law)
    settings["time_steps"]["number_of_steps"].SetInt(number_of_steps)
    settings.AddValue("controls", KM.Parameters(controls))
    settings.AddValue("material_parameters", KM.Parameters(parameters))
    if finite_strain:
        settings.AddString("strain_measure", "deformation_gradient")
    return settings


def _newton_residuals(strategy, model_part, maximum_iterations=15, tolerance=0.0):
    """Solves a step with a strategy that does one iteration in each call, and returns the residual of each one."""
    residuals = []
    for _ in range(maximum_iterations):
        strategy.SolveSolutionStep()
        residual = strategy.GetSystemVector()
        residuals.append(math.sqrt(sum(residual[node.GetDof(variable).EquationId]**2 for node in model_part.Nodes
            for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z) if node.HasDofFor(variable) and not node.IsFixed(variable))))
        if residuals[-1] < max(tolerance, 1.0e-11 * max(residuals)): break
    return residuals


def _quadratic_constant(residuals):
    """Constant C of r_(k+1) = C r_k^2 in the last iteration before the rounding errors, with the residuals relative to the first one."""
    relative = [r / residuals[0] for r in residuals if r > 1.0e-10 * residuals[0]]
    return relative[-1] / relative[-2]**2


def _create_strategy(model_part):
    scheme = KM.ResidualBasedIncrementalUpdateStaticScheme()
    builder_and_solver = KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver())
    strategy = KM.ResidualBasedNewtonRaphsonStrategy(model_part, scheme, KM.ResidualCriteria(1.0e-30, 1.0e-30), builder_and_solver, 1, True, False, True)
    strategy.SetEchoLevel(0)
    strategy.Initialize()
    return strategy


class TestLogarithmicStrainLaw(KratosUnittest.TestCase):

    def test_elastic_uniaxial_tension(self):
        """The Kirchhoff stress is E ln(lambda)."""
        settings = _settings("LogarithmicStrain3DLaw", "LinearElastic3DLaw",
            """{"XX" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.8]]}}""",
            """{"YOUNG_MODULUS" : 10.0e6, "POISSON_RATIO" : 0.3}""", 10, True)
        results = MaterialPointAnalysis(settings).Run()
        for strain, stress in zip(results["STRAIN"][1:], results["CAUCHY_STRESS_VECTOR"][1:]):
            logarithmic_strain = [math.log(1.0 + strain[i]) for i in range(3)]
            self.assertAlmostEqual(logarithmic_strain[1] / logarithmic_strain[0], -0.3, 9)
            jacobian = math.exp(sum(logarithmic_strain))
            self.assertAlmostEqual(stress[0] * jacobian / (10.0e6 * logarithmic_strain[0]), 1.0, 9)

    def test_plastic_uniaxial_tension(self):
        """Closed form with linear hardening: tau = sigma_y + H E / (H + E) (ln(lambda) - sigma_y / E)."""
        settings = _settings("LogarithmicStrain3DLaw", "SmallStrainImplicitVonMises3DLaw",
            """{"XX" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.5]]}}""",
            """{"YOUNG_MODULUS" : 200.0e9, "POISSON_RATIO" : 0.3, "YIELD_STRESS" : 200.0e6, "ISOTROPIC_HARDENING_MODULUS" : 1.0e9}""", 10, True)
        results = MaterialPointAnalysis(settings).Run()
        for strain, stress in zip(results["STRAIN"][1:], results["CAUCHY_STRESS_VECTOR"][1:]):
            jacobian = (1.0 + strain[0]) * (1.0 + strain[1]) * (1.0 + strain[2])
            tangent_modulus = 1.0e9 * 200.0e9 / (1.0e9 + 200.0e9)
            kirchhoff_stress = 200.0e6 + tangent_modulus * (math.log(1.0 + strain[0]) - 200.0e6 / 200.0e9)
            self.assertAlmostEqual(stress[0] * jacobian / kirchhoff_stress, 1.0, 8)

    def test_robustness(self):
        controls = """{
            "XX" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, 0.3], [1.0, 0.1]]},
            "XY" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, 0.1], [1.0, 0.5]]}
        }"""
        for name in ("3D", "PlaneStrain2D"):
            for base_law in ("SmallStrainImplicitVonMises3DLaw", "SmallStrainJ2Plasticity3DLaw"):
                settings = KM.Parameters("""{"analysis" : {}, "optional_parameters" : ["ISOTROPIC_HARDENING_MODULUS"]}""")
                settings["analysis"] = _settings("LogarithmicStrain" + name + "Law", base_law, controls, plastic_parameters, 200, True)
                for result in RunLawRobustnessSuite(settings).values():
                    with self.subTest(law=name, base_law=base_law, check=result.name):
                        self.assertTrue(result.passed, msg=str(result))

    def test_base_law_is_required(self):
        law, properties = CreateMaterial("LogarithmicStrain3DLaw", KM.Parameters("""{"YOUNG_MODULUS" : 1.0, "POISSON_RATIO" : 0.3}"""))
        with self.assertRaisesRegex(Exception, "base_law"):
            law.Check(properties, KM.Line3D2(KM.Node(1, 0.0, 0.0, 0.0), KM.Node(2, 1.0, 0.0, 0.0)), KM.ProcessInfo())

    def _run_block(self, element_name, law, rotation, number_of_steps=4):
        """A block of 2 x 1 x 1 hexahedra that is stretched, sheared and rotated. Returns the stresses without the rotation and the constant of the quadratic convergence of each step."""
        model = KM.Model()
        model_part = model.CreateModelPart("Block")
        model_part.ProcessInfo[KM.DOMAIN_SIZE] = 3
        model_part.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
        model_part.AddNodalSolutionStepVariable(KM.REACTION)
        model_part.SetBufferSize(2)
        constitutive_law, properties = CreateMaterial(law, KM.Parameters(plastic_parameters))
        properties[KM.CONSTITUTIVE_LAW] = constitutive_law
        model_part.AddProperties(properties)
        coordinates = [(x, y, z) for x in (0.0, 1.0, 2.0) for y in (0.0, 1.0) for z in (0.0, 1.0)]
        for i, (x, y, z) in enumerate(coordinates):
            model_part.CreateNewNode(i + 1, x, y, z)
        for i in range(2):
            o = 4 * i
            model_part.CreateNewElement(element_name, i + 1, [o + 1, o + 5, o + 7, o + 3, o + 2, o + 6, o + 8, o + 4], properties)
        for variable, reaction in ((KM.DISPLACEMENT_X, KM.REACTION_X), (KM.DISPLACEMENT_Y, KM.REACTION_Y), (KM.DISPLACEMENT_Z, KM.REACTION_Z)):
            KM.VariableUtils().AddDof(variable, reaction, model_part)
        ends = [node for node in model_part.Nodes if node.X0 in (0.0, 2.0)]
        for node in ends:
            for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z): node.Fix(variable)
        strategy = _create_strategy(model_part)

        constants = []
        for step in range(1, number_of_steps + 1):
            model_part.CloneTimeStep(float(step))
            t = step / number_of_steps
            angle = rotation * t
            R = np.array([[math.cos(angle), -math.sin(angle), 0.0], [math.sin(angle), math.cos(angle), 0.0], [0.0, 0.0, 1.0]])
            for node in model_part.Nodes:
                X = np.array([node.X0, node.Y0, node.Z0])
                # The homogeneous deformation is also the initial guess of the nodes in the middle. With the previous
                # position, the first element would be exactly on the yield surface and the rounding errors would choose its tangent
                x = R @ (X + np.array([0.15 * t * X[0], 0.1 * t * X[0], 0.0]))
                node.SetSolutionStepValue(KM.DISPLACEMENT, (x - X).tolist())
                node.X, node.Y, node.Z = x
            strategy.InitializeSolutionStep()
            residuals = _newton_residuals(strategy, model_part)
            self.assertLess(residuals[-1], 1.0e-8 * max(residuals), msg=str(residuals))
            constants.append(_quadratic_constant(residuals))
            strategy.FinalizeSolutionStep()

        stresses = []
        for element in model_part.Elements:
            for stress in element.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_TENSOR, model_part.ProcessInfo):
                stress = np.array([[stress[i, j] for j in range(3)] for i in range(3)])
                stresses.append(R.T @ stress @ R)
        return np.array(stresses), constants

    def test_rotated_block(self):
        law = KM.Parameters("""{"law" : {"name" : "LogarithmicStrain3DLaw", "base_law" : "SmallStrainImplicitVonMises3DLaw"}}""")["law"]
        reference, _ = self._run_block("TotalLagrangianElement3D8N", law, 0.0)
        self.assertGreater(np.abs(reference).max(), 200.0e6)
        for element_name in ("TotalLagrangianElement3D8N", "UpdatedLagrangianElement3D8N"):
            for rotation in (0.0, 1.5):
                with self.subTest(element=element_name, rotation=rotation):
                    stresses, constants = self._run_block(element_name, law, rotation)
                    np.testing.assert_allclose(stresses, reference, atol=1.0e-6 * np.abs(reference).max())
                    self.assertLess(max(constants), 2.0, msg=str(constants))


    def test_same_as_constrained_3d_law(self):
        """Plane strain and axisymmetry are the 3D law with the strains that are zero."""
        controls = KM.Parameters("""{
            "XX" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.3]]},
            "YY" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, -0.2]]},
            "XY" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.4]]}
        }""")
        for name, components in (("PlaneStrain2D", [0, 1, 3]), ("Axisymmetric2D", [0, 1, 2, 3])):
            with self.subTest(name=name):
                if len(components) == 4:
                    controls.AddValue("ZZ", KM.Parameters("""{"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.1]]}"""))
                controls_3d = controls.Clone()
                for component in ("ZZ", "YZ", "XZ"):
                    if not controls_3d.Has(component): controls_3d.AddValue(component, KM.Parameters("""{"type" : "strain", "value" : 0.0}"""))
                base_law = "SmallStrainImplicitVonMises3DLaw"
                analysis = MaterialPointAnalysis(_settings("LogarithmicStrain" + name + "Law", base_law, controls.WriteJsonString(), finite_strain=True))
                analysis_3d = MaterialPointAnalysis(_settings("LogarithmicStrain3DLaw", base_law, controls_3d.WriteJsonString(), finite_strain=True))
                stresses = np.array(analysis.Run()["CAUCHY_STRESS_VECTOR"])
                stresses_3d = np.array(analysis_3d.Run()["CAUCHY_STRESS_VECTOR"])
                np.testing.assert_allclose(stresses, stresses_3d[:, components], atol=1.0e-9 * np.abs(stresses_3d).max())

    def test_necking_bar(self):
        """Round bar with a small imperfection. The maximum load is the one of the Considere criterion, and the neck grows after it."""
        length, radius, n_length, n_radius = 26.667, 6.413, 20, 5 # Half of the bar
        young_modulus, yield_stress, saturation_stress, exponent, hardening = 206.9e3, 450.0, 715.0, 16.93, 129.24
        model = KM.Model()
        model_part = model.CreateModelPart("Bar")
        model_part.ProcessInfo[KM.DOMAIN_SIZE] = 2
        model_part.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
        model_part.AddNodalSolutionStepVariable(KM.REACTION)
        model_part.AddNodalSolutionStepVariable(KM.VOLUME_ACCELERATION)
        model_part.SetBufferSize(2)
        law = KM.Parameters("""{"law" : {"name" : "LogarithmicStrainAxisymmetric2DLaw", "base_law" : "SmallStrainImplicitVonMises3DLaw"}}""")["law"]
        parameters = KM.Parameters("""{"POISSON_RATIO" : 0.29}""")
        for name, value in (("YOUNG_MODULUS", young_modulus), ("YIELD_STRESS", yield_stress), ("ISOTROPIC_HARDENING_MODULUS", hardening),
                ("EXPONENTIAL_SATURATION_YIELD_STRESS", saturation_stress), ("HARDENING_EXPONENT", exponent)):
            parameters.AddDouble(name, value)
        constitutive_law, properties = CreateMaterial(law, parameters)
        properties[KM.CONSTITUTIVE_LAW] = constitutive_law
        model_part.AddProperties(properties)
        index = lambda i, j: j * (n_radius + 1) + i + 1
        for j in range(n_length + 1):
            y = length * (j / n_length)**1.5 # Smaller elements in the neck
            for i in range(n_radius + 1):
                model_part.CreateNewNode(index(i, j), radius * i / n_radius * (1.0 - 0.002 * (1.0 - y / length)), y, 0.0)
        for j in range(n_length):
            for i in range(n_radius):
                model_part.CreateNewElement("AxisymTotalLagrangianElement2D4N", j * n_radius + i + 1,
                    [index(i, j), index(i + 1, j), index(i + 1, j + 1), index(i, j + 1)], properties)
        KM.VariableUtils().AddDof(KM.DISPLACEMENT_X, KM.REACTION_X, model_part)
        KM.VariableUtils().AddDof(KM.DISPLACEMENT_Y, KM.REACTION_Y, model_part)
        for i in range(n_radius + 1):
            model_part.GetNode(index(i, 0)).Fix(KM.DISPLACEMENT_Y)
            model_part.GetNode(index(i, n_length)).Fix(KM.DISPLACEMENT_Y)
        for j in range(n_length + 1):
            model_part.GetNode(index(0, j)).Fix(KM.DISPLACEMENT_X)

        strategy = _create_strategy(model_part)
        elongations = [0.1 * (i + 1) for i in range(80)]
        forces, neck_radii, end_radii, increments = [], [], [], {}
        for elongation in elongations:
            model_part.CloneTimeStep(elongation)
            for node in model_part.Nodes: # The increment of the last step, or a homogeneous one, is the initial guess
                displacement = np.array(node.GetSolutionStepValue(KM.DISPLACEMENT))
                if node.Y0 == length:
                    displacement[1] = elongation
                elif node.Id in increments:
                    displacement += increments[node.Id]
                else:
                    displacement[1] = elongation * node.Y0 / length
                node.SetSolutionStepValue(KM.DISPLACEMENT, displacement.tolist())
                node.X, node.Y = node.X0 + displacement[0], node.Y0 + displacement[1]
            strategy.InitializeSolutionStep()
            residuals = _newton_residuals(strategy, model_part, 15, 1.0e-5)
            self.assertLess(residuals[-1], 1.0e-5, msg=str(residuals))
            strategy.FinalizeSolutionStep()
            increments = {node.Id : np.array(node.GetSolutionStepValue(KM.DISPLACEMENT)) - np.array(node.GetSolutionStepValue(KM.DISPLACEMENT, 1)) for node in model_part.Nodes}
            forces.append(sum(model_part.GetNode(index(i, n_length)).GetSolutionStepValue(KM.REACTION_Y) for i in range(n_radius + 1)))
            neck_radii.append(model_part.GetNode(index(n_radius, 0)).X)
            end_radii.append(model_part.GetNode(index(n_radius, n_length)).X)
        forces = np.abs(forces)

        plastic_strain = np.linspace(0.0, 0.5, 50001)
        stress = yield_stress + hardening * plastic_strain + (saturation_stress - yield_stress) * (1.0 - np.exp(-exponent * plastic_strain))
        neck_area, end_area = (math.pi * (radius * factor)**2 for factor in (0.998, 1.0))
        nominal_stress = (stress * np.exp(-plastic_strain - stress / young_modulus)).max()
        self.assertGreater(forces.max(), 0.998 * neck_area * nominal_stress)
        self.assertLess(forces.max(), 1.002 * end_area * nominal_stress)
        # The element with full integration is too stiff once the strains localize, so the size of the neck is not compared with the published ones
        self.assertLess(forces[-1], 0.93 * forces.max())
        maximum = int(forces.argmax())
        # When the strains localize the end unloads, and its radius does not change
        self.assertLess(abs(end_radii[-1] / end_radii[-20] - 1.0), 1.0e-3)
        self.assertLess(neck_radii[-1], 0.9 * neck_radii[maximum])


class TestDimensionReductionLaw(KratosUnittest.TestCase):

    controls = """{
        "XX" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, 0.004], [1.0, 0.002]]},
        "YY" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, -0.001], [1.0, 0.001]]},
        "XY" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, 0.003], [1.0, 0.006]]}
    }"""

    damage_parameters = """{
        "YOUNG_MODULUS"    : 30.0e9,
        "POISSON_RATIO"    : 0.2,
        "YIELD_STRESS"     : 3.0e6,
        "FRACTURE_ENERGY"  : 1.0e6,
        "SOFTENING_TYPE"   : 1
    }"""

    viscous_parameters = """{
        "YOUNG_MODULUS"     : 30.0e9,
        "POISSON_RATIO"     : 0.2,
        "VISCOUS_PARAMETER" : 0.15,
        "DELAY_TIME"        : 1.0
    }"""

    @staticmethod
    def _characteristic_length(dimension):
        """Largest distance from the center to the vertices of the element of the driver with size 1."""
        center = 1.0 / (dimension + 1)
        return math.sqrt((1.0 - center)**2 + (dimension - 1) * center**2)

    def test_same_as_3d_law(self):
        """Stress and tangent are the ones of the 3D law with the same strain."""
        laws = (("SmallStrainJ2Plasticity3DLaw", plastic_parameters), ("SmallStrainIsotropicDamage3DVonMises", self.damage_parameters),
            ("ViscousGeneralizedMaxwell3D", self.viscous_parameters))
        for base_law, parameters in laws:
            for reduction, components in (("PlaneStrainReduction2DLaw", [0, 1, 3]), ("AxisymmetricReduction2DLaw", [0, 1, 2, 3])):
                with self.subTest(base_law=base_law, reduction=reduction):
                    controls = KM.Parameters(self.controls)
                    if len(components) == 4:
                        controls.AddValue("ZZ", KM.Parameters("""{"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.003]]}"""))
                    settings = _settings(reduction, base_law, controls.WriteJsonString(), parameters)
                    controls_3d = controls.Clone()
                    for name in ("ZZ", "YZ", "XZ"):
                        if not controls_3d.Has(name): controls_3d.AddValue(name, KM.Parameters("""{"type" : "strain", "value" : 0.0}"""))
                    settings_3d = _settings(base_law, "", controls_3d.WriteJsonString(), parameters)
                    # The same characteristic length, which is the distance from the center to the vertices, for a triangle and a tetrahedron
                    settings_3d.AddEmptyValue("driver_settings").AddDouble("element_size", self._characteristic_length(2) / self._characteristic_length(3))

                    analysis, analysis_3d = MaterialPointAnalysis(settings), MaterialPointAnalysis(settings_3d)
                    stresses = np.array(analysis.Run()["CAUCHY_STRESS_VECTOR"])
                    stresses_3d = np.array(analysis_3d.Run()["CAUCHY_STRESS_VECTOR"])
                    scale = np.abs(stresses_3d).max()
                    np.testing.assert_allclose(stresses, stresses_3d[:, components], atol=1.0e-12 * scale)
                    out_of_plane_stress = analysis.driver.GetConstitutiveLaw().GetValue(CLA.OUT_OF_PLANE_STRESS)
                    self.assertAlmostEqual(out_of_plane_stress / scale, stresses_3d[-1, 2] / scale, 12)

                    strain_3d = np.array([0.0045, 0.002, 0.0, 0.007, 0.0, 0.0])
                    for driver in (analysis.driver, analysis_3d.driver): driver.SetTime(1.1)
                    tangent = np.array(analysis.driver.CalculateTangent(KM.Vector(strain_3d[components].tolist())))
                    tangent_3d = np.array(analysis_3d.driver.CalculateTangent(KM.Vector(strain_3d.tolist())))
                    np.testing.assert_allclose(tangent, tangent_3d[np.ix_(components, components)], atol=1.0e-12 * np.abs(tangent_3d).max())

    def test_plane_strain_tension(self):
        """The limit stress of perfect plasticity is 2 / sqrt(3) times the yield stress."""
        settings = _settings("PlaneStrainReduction2DLaw", "SmallStrainIsotropicPlasticity3DVonMisesVonMises",
            """{"XX" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.02]]}}""",
            """{"YOUNG_MODULUS" : 200.0e9, "POISSON_RATIO" : 0.3, "YIELD_STRESS" : 200.0e6, "FRACTURE_ENERGY" : 1.0e10, "SOFTENING_TYPE" : 1, "HARDENING_CURVE" : 3}""", 100)
        stress = MaterialPointAnalysis(settings).Run()["CAUCHY_STRESS_VECTOR"][-1]
        self.assertAlmostEqual(stress[0] / 200.0e6, 2.0 / math.sqrt(3.0), 3)

    perfect_plasticity_parameters = """{
        "YOUNG_MODULUS"   : 200.0e9,
        "POISSON_RATIO"   : 0.3,
        "YIELD_STRESS"    : 200.0e6,
        "FRACTURE_ENERGY" : 1.0e10,
        "SOFTENING_TYPE"  : 1,
        "HARDENING_CURVE" : 3
    }"""

    def test_registered_plane_strain_laws(self):
        """The plane strain names use the 3D law. The ones before neglected the out of plane stress, and remain with other names."""
        controls = """{"XX" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.02]]}}"""
        limits = {}
        for name in ("SmallStrainIsotropicPlasticityPlaneStrainVonMisesVonMises", "LegacySmallStrainIsotropicPlasticityPlaneStrainVonMisesVonMises"):
            settings = _settings(name, "", controls, self.perfect_plasticity_parameters, 100)
            limits[name[:6]] = MaterialPointAnalysis(settings).Run()["CAUCHY_STRESS_VECTOR"][-1][0]
        self.assertAlmostEqual(limits["SmallS"] / 200.0e6, 2.0 / math.sqrt(3.0), 3)
        self.assertAlmostEqual(limits["Legacy"] / 200.0e6, 1.0, 3)

    def test_registered_names(self):
        number_of_laws = 0
        plastic_surfaces = ("VonMises", "ModifiedMohrCoulomb", "DruckerPrager", "Tresca", "MohrCoulomb")
        for family in ("SmallStrainIsotropicPlasticity", "SmallStrainKinematicPlasticity", "SmallStrainIsotropicDamage", "SmallStrainThermalIsotropicDamage"):
            if "Plasticity" in family:
                surfaces = [surface + potential for surface in plastic_surfaces for potential in plastic_surfaces
                    if {surface, potential} != {"MohrCoulomb", "ModifiedMohrCoulomb"}]
            else:
                surfaces = plastic_surfaces + ("Rankine", "SimoJu")
            for surface in surfaces:
                self.assertEqual(getattr(CLA, family + "PlaneStrain" + surface)().GetStrainSize(), 3)
                self.assertEqual(getattr(CLA, family + "Axisymmetric" + surface)().GetStrainSize(), 4)
                number_of_laws += 1
        self.assertEqual(number_of_laws, 60)
        # The name that had a mistake
        law = KM.KratosGlobals.GetConstitutiveLaw("SmallStrainKinematicPlasticitypePlaneStrainVonMisesVonMises").Clone()
        self.assertEqual(law.GetStrainSize(), 3)
        with self.assertRaisesRegex(Exception, "is not registered"):
            KM.KratosGlobals.GetConstitutiveLaw("NotALaw")

    def test_axisymmetric_patch(self):
        """Distorted elements with a homogeneous strain have the stress of the 3D law, in plasticity and damage."""
        # The softening depends on the size of each element. With a large fracture energy it is very small, and the strain is homogeneous
        damage_parameters = self.damage_parameters.replace("1.0e6", "1.0e14")
        cases = (("SmallStrainIsotropicPlasticity", "VonMisesVonMises", self.perfect_plasticity_parameters, 0.01),
            ("SmallStrainIsotropicDamage", "VonMises", damage_parameters, 0.0003))
        for family, surfaces, parameters, axial_strain in cases:
            with self.subTest(family=family):
                model = KM.Model()
                model_part = model.CreateModelPart("Patch")
                model_part.ProcessInfo[KM.DOMAIN_SIZE] = 2
                model_part.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
                model_part.AddNodalSolutionStepVariable(KM.REACTION)
                model_part.SetBufferSize(2)
                constitutive_law, properties = CreateMaterial(family + "Axisymmetric" + surfaces, KM.Parameters(parameters))
                properties[KM.CONSTITUTIVE_LAW] = constitutive_law
                model_part.AddProperties(properties)
                radial_strain = -0.3 * axial_strain
                coordinates = ((1.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.0), (1.3, 0.2), (1.7, 0.3), (1.8, 0.7), (1.2, 0.8))
                for i, (r, z) in enumerate(coordinates):
                    model_part.CreateNewNode(i + 1, r, z, 0.0)
                for i, nodes in enumerate(([1, 2, 6, 5], [2, 3, 7, 6], [3, 4, 8, 7], [4, 1, 5, 8], [5, 6, 7, 8])):
                    model_part.CreateNewElement("AxisymSmallDisplacementElement2D4N", i + 1, nodes, properties)
                KM.VariableUtils().AddDof(KM.DISPLACEMENT_X, KM.REACTION_X, model_part)
                KM.VariableUtils().AddDof(KM.DISPLACEMENT_Y, KM.REACTION_Y, model_part)
                strategy = _create_strategy(model_part)
                model_part.CloneTimeStep(1.0)
                # A uniform hoop and radial strain with the same value are a homogeneous deformation
                for node in model_part.Nodes:
                    node.Fix(KM.DISPLACEMENT_X)
                    node.Fix(KM.DISPLACEMENT_Y)
                    node.SetSolutionStepValue(KM.DISPLACEMENT, [radial_strain * node.X0, axial_strain * node.Y0, 0.0])
                for node_id in range(5, 9): # The equilibrium is checked with a free axial displacement in the middle
                    model_part.GetNode(node_id).Free(KM.DISPLACEMENT_X)
                    model_part.GetNode(node_id).Free(KM.DISPLACEMENT_Y)
                strategy.InitializeSolutionStep()
                _newton_residuals(strategy, model_part, 30, 1.0e-4)
                for node_id in range(5, 9):
                    node = model_part.GetNode(node_id)
                    self.assertAlmostEqual(node.GetSolutionStepValue(KM.DISPLACEMENT_X) / (radial_strain * node.X0), 1.0, 8)
                    self.assertAlmostEqual(node.GetSolutionStepValue(KM.DISPLACEMENT_Y) / (axial_strain * node.Y0), 1.0, 8)

    def test_plane_strain_damage_has_out_of_plane_stress(self):
        """The von Mises stress with uniaxial strain is E eps / (1 + nu), so the strain at the beginning of the damage is known."""
        young_modulus, poisson_ratio, yield_stress = 30.0e9, 0.2, 3.0e6
        limit_strain = yield_stress * (1.0 + poisson_ratio) / young_modulus
        for factor, damaged in ((0.99, False), (1.01, True)):
            controls = KM.Parameters("""{"XX" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.0]]}, "YY" : {"type" : "strain", "value" : 0.0}, "XY" : {"type" : "strain", "value" : 0.0}}""")
            controls["XX"]["table"][1][1].SetDouble(factor * limit_strain)
            analysis = MaterialPointAnalysis(_settings("SmallStrainIsotropicDamagePlaneStrainVonMises", "", controls.WriteJsonString(), self.damage_parameters, 1))
            analysis.Run()
            self.assertEqual(analysis.driver.GetConstitutiveLaw().GetValue(CLA.DAMAGE) > 0.0, damaged)

    def _solve_cylinder(self, axisymmetric, law, pressure_factor):
        """Thick cylinder with inner radius 1 and outer 2, and perfect plasticity. Returns the inner displacement or None if it does not converge."""
        model = KM.Model()
        model_part = model.CreateModelPart("Cylinder")
        model_part.ProcessInfo[KM.DOMAIN_SIZE] = 2
        model_part.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
        model_part.AddNodalSolutionStepVariable(KM.REACTION)
        model_part.AddNodalSolutionStepVariable(SMA.POINT_LOAD)
        model_part.SetBufferSize(2)
        parameters = KM.Parameters("""{"YOUNG_MODULUS" : 200.0e9, "POISSON_RATIO" : 0.3, "YIELD_STRESS" : 200.0e6}""")
        constitutive_law, properties = CreateMaterial(law, parameters)
        properties[KM.CONSTITUTIVE_LAW] = constitutive_law
        properties[KM.THICKNESS] = 1.0
        model_part.AddProperties(properties)
        n_radius = 16
        n_angle = 1 if axisymmetric else 12
        height = 0.1
        index = lambda i, j: j * (n_radius + 1) + i + 1
        for j in range(n_angle + 1):
            for i in range(n_radius + 1):
                r = 1.0 + i / n_radius
                if axisymmetric:
                    model_part.CreateNewNode(index(i, j), r, height * j, 0.0)
                else:
                    angle = 0.5 * math.pi * j / n_angle
                    model_part.CreateNewNode(index(i, j), r * math.cos(angle), r * math.sin(angle), 0.0)
        name = "AxisymSmallDisplacementElement2D4N" if axisymmetric else "SmallDisplacementElement2D4N"
        for j in range(n_angle):
            for i in range(n_radius):
                model_part.CreateNewElement(name, j * n_radius + i + 1, [index(i, j), index(i + 1, j), index(i + 1, j + 1), index(i, j + 1)], properties)
        KM.VariableUtils().AddDof(KM.DISPLACEMENT_X, KM.REACTION_X, model_part)
        KM.VariableUtils().AddDof(KM.DISPLACEMENT_Y, KM.REACTION_Y, model_part)
        loaded_nodes = []
        for j in range(n_angle + 1):
            weight = 0.5 if j in (0, n_angle) else 1.0
            node = model_part.GetNode(index(0, j))
            if axisymmetric:
                force, direction = 2.0 * math.pi * height * weight, (1.0, 0.0)
            else:
                angle = 0.5 * math.pi * j / n_angle
                direction = (math.cos(angle), math.sin(angle))
                force = 0.5 * math.pi / n_angle * weight
            loaded_nodes.append((node, force, direction))
            model_part.CreateNewCondition("PointLoadCondition2D1N", j + 1, [node.Id], properties)
        for node in model_part.Nodes:
            if axisymmetric:
                node.Fix(KM.DISPLACEMENT_Y)
            else:
                if abs(node.X0) < 1.0e-9: node.Fix(KM.DISPLACEMENT_X)
                if abs(node.Y0) < 1.0e-9: node.Fix(KM.DISPLACEMENT_Y)
        strategy = _create_strategy(model_part)
        limit_pressure = 2.0 / math.sqrt(3.0) * 200.0e6 * math.log(2.0)
        for step in range(1, 11):
            model_part.CloneTimeStep(float(step))
            pressure = pressure_factor * limit_pressure * step / 10
            for node, force, direction in loaded_nodes:
                node.SetSolutionStepValue(SMA.POINT_LOAD, [pressure * force * direction[0], pressure * force * direction[1], 0.0])
            strategy.InitializeSolutionStep()
            try:
                residuals = _newton_residuals(strategy, model_part, 25)
            except RuntimeError: # Singular stiffness
                return None
            if not residuals[-1] < 1.0e-8 * pressure: return None
            strategy.FinalizeSolutionStep()
        return model_part.GetNode(1).GetSolutionStepValue(KM.DISPLACEMENT_X)

    def test_thick_cylinder(self):
        """Limit pressure: 2 / sqrt(3) sigma_y ln(b / a). The displacement is elastic below the first yield."""
        for axisymmetric, reduction in ((True, "AxisymmetricReduction2DLaw"), (False, "PlaneStrainReduction2DLaw")):
            law = KM.Parameters("""{"law" : {"name" : "", "base_law" : "SmallStrainImplicitVonMises3DLaw"}}""")["law"]
            law["name"].SetString(reduction)
            with self.subTest(axisymmetric=axisymmetric):
                elastic = self._solve_cylinder(axisymmetric, law, 0.3)
                pressure = 0.3 * 2.0 / math.sqrt(3.0) * 200.0e6 * math.log(2.0)
                exact = pressure * 1.3 / 200.0e9 * (1.0 / 3.0) * (0.4 + 4.0)
                self.assertAlmostEqual(elastic / exact, 1.0, 2)
                self.assertIsNotNone(self._solve_cylinder(axisymmetric, law, 0.99))
                # Above the limit there is not a solution, or the displacement is very large because the element locks slightly
                collapsed = self._solve_cylinder(axisymmetric, law, 1.02)
                self.assertTrue(collapsed is None or collapsed > 100.0 * elastic)


class TestStressStateReductionLaw(KratosUnittest.TestCase):

    controls = """{
        "XX" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, 0.004], [1.0, 0.002]]},
        "YY" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, -0.001], [1.0, 0.003]]},
        "XY" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, 0.003], [1.0, 0.006]]}
    }"""
    perfect_plasticity_parameters = """{"YOUNG_MODULUS" : 200.0e9, "POISSON_RATIO" : 0.3, "YIELD_STRESS" : 200.0e6}"""

    def test_elastic_matrix(self):
        parameters = """{"YOUNG_MODULUS" : 200.0e9, "POISSON_RATIO" : 0.3}"""
        controls = """{"XX" : {"type" : "strain", "value" : 0.001}}"""
        analysis = MaterialPointAnalysis(_settings("PlaneStressReduction2DLaw", "LinearElastic3DLaw", controls, parameters))
        tangent = np.array(analysis.driver.CalculateTangent(KM.Vector([0.001, 0.0005, 0.0003])))
        factor = 200.0e9 / (1.0 - 0.3**2)
        reference = factor * np.array([[1.0, 0.3, 0.0], [0.3, 1.0, 0.0], [0.0, 0.0, 0.35]])
        np.testing.assert_allclose(tangent / factor, reference / factor, atol=1.0e-13)
        analysis = MaterialPointAnalysis(_settings("UniaxialReduction1DLaw", "LinearElastic3DLaw", controls, parameters))
        self.assertAlmostEqual(analysis.driver.CalculateTangent(KM.Vector([0.001]))[0, 0] / 200.0e9, 1.0, 13)

    def test_same_as_3d_law_with_zero_stress(self):
        """The driver gives the same path with the 3D law and zero stress in the other components."""
        laws = (("SmallStrainJ2Plasticity3DLaw", plastic_parameters), ("SmallStrainImplicitVonMises3DLaw", plastic_parameters),
            ("SmallStrainIsotropicDamage3DVonMises", TestDimensionReductionLaw.damage_parameters),
            ("ViscousGeneralizedMaxwell3D", TestDimensionReductionLaw.viscous_parameters))
        for base_law, parameters in laws:
            for reduction, components in (("PlaneStressReduction2DLaw", [0, 1, 3]), ("UniaxialReduction1DLaw", [0])):
                with self.subTest(base_law=base_law, reduction=reduction):
                    controls = KM.Parameters(self.controls)
                    if len(components) == 1:
                        controls.RemoveValue("YY")
                        controls.RemoveValue("XY")
                    analysis = MaterialPointAnalysis(_settings(reduction, base_law, controls.WriteJsonString(), parameters))
                    settings_3d = _settings(base_law, "", controls.WriteJsonString(), parameters)
                    dimension = analysis.driver.GetConstitutiveLaw().WorkingSpaceDimension()
                    settings_3d.AddEmptyValue("driver_settings").AddDouble("element_size",
                        TestDimensionReductionLaw._characteristic_length(dimension) / TestDimensionReductionLaw._characteristic_length(3))
                    analysis_3d = MaterialPointAnalysis(settings_3d)
                    stresses = np.array(analysis.Run()["CAUCHY_STRESS_VECTOR"])
                    results_3d = analysis_3d.Run()
                    stresses_3d = np.array(results_3d["CAUCHY_STRESS_VECTOR"])
                    np.testing.assert_allclose(stresses, stresses_3d[:, components], atol=1.0e-6 * np.abs(stresses_3d).max())
                    thickness_strain = analysis.driver.GetConstitutiveLaw().GetValue(CLA.OUT_OF_PLANE_STRAIN)
                    self.assertAlmostEqual(thickness_strain / results_3d["STRAIN"][-1][2], 1.0, 6)

    def test_yield_stresses(self):
        """Von Mises in plane stress: sigma_y in equibiaxial tension, sigma_y / sqrt(3) in shear and 2 / sqrt(3) sigma_y with a ratio of 1/2."""
        cases = {
            "equibiaxial" : ("""{"XX" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.01]]}, "YY" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.01]]}}""", 0, 1.0),
            "shear"       : ("""{"XY" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.02]]}}""", 2, 1.0 / math.sqrt(3.0)),
            # The plastic flow with this ratio does not have strain in the second direction
            "half"        : ("""{"XX" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.1]]}, "YY" : {"type" : "strain", "value" : 0.0}}""", 0, 2.0 / math.sqrt(3.0))
        }
        for name, (controls, component, factor) in cases.items():
            with self.subTest(case=name):
                stress = MaterialPointAnalysis(_settings("PlaneStressReduction2DLaw", "SmallStrainImplicitVonMises3DLaw", controls,
                    self.perfect_plasticity_parameters, 50)).Run()["CAUCHY_STRESS_VECTOR"][-1]
                self.assertAlmostEqual(stress[component] / 200.0e6, factor, 6)
                if name == "half": self.assertAlmostEqual(stress[1] / stress[0], 0.5, 3)

    def test_plane_stress_plasticity(self):
        """The same as the plane stress law along a path that is not proportional. They use different integrators, so the steps are small."""
        parameters = TestDimensionReductionLaw.perfect_plasticity_parameters
        reference = np.array(MaterialPointAnalysis(_settings("SmallStrainIsotropicPlasticityPlaneStressVonMisesVonMises", "", self.controls, parameters, 1000)).Run()["CAUCHY_STRESS_VECTOR"])
        stresses = np.array(MaterialPointAnalysis(_settings("PlaneStressReduction2DLaw", "SmallStrainImplicitVonMises3DLaw", self.controls, self.perfect_plasticity_parameters, 1000)).Run()["CAUCHY_STRESS_VECTOR"])
        self.assertLess(np.abs(stresses - reference).max(), 2.0e-3 * 200.0e6)

    def test_robustness(self):
        for reduction in ("PlaneStressReduction2DLaw", "UniaxialReduction1DLaw"):
            controls = KM.Parameters(self.controls)
            if reduction.startswith("Uniaxial"):
                controls.RemoveValue("YY")
                controls.RemoveValue("XY")
            for base_law in ("SmallStrainImplicitVonMises3DLaw", "SmallStrainJ2Plasticity3DLaw"):
                settings = KM.Parameters("""{"analysis" : {}, "optional_parameters" : ["ISOTROPIC_HARDENING_MODULUS"]}""")
                settings["analysis"] = _settings(reduction, base_law, controls.WriteJsonString(), plastic_parameters, 190) # No step ends exactly in the yield stress
                for result in RunLawRobustnessSuite(settings).values():
                    with self.subTest(law=reduction, base_law=base_law, check=result.name):
                        self.assertTrue(result.passed, msg=str(result))

    def test_failure_is_reported(self):
        """With an incompressible material there is not a tangent, and the law does not have a solution. There is an error, or a flag if the strategy can use smaller steps."""
        driver = MaterialPointAnalysis(_settings("PlaneStressReduction2DLaw", "LinearElastic3DLaw", self.controls, """{"YOUNG_MODULUS" : 200.0e9, "POISSON_RATIO" : 0.5}""")).driver
        strain = KM.Vector([0.001, 0.001, 0.0])
        with self.assertRaisesRegex(Exception, "zero stress in the other directions"):
            driver.CalculateStress(strain)
        driver.GetProcessInfo()[CLA.LOCAL_INTEGRATION_FAILURE_ALLOWED] = True
        driver.CalculateStress(strain)
        self.assertTrue(driver.GetConstitutiveLaw().GetValue(CLA.LOCAL_INTEGRATION_FAILED))

    def test_truss(self):
        """Truss with an imposed displacement. The force is the one of the uniaxial path of the 3D law."""
        model_part = KM.Model().CreateModelPart("Truss")
        model_part.ProcessInfo[KM.DOMAIN_SIZE] = 3
        model_part.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
        model_part.AddNodalSolutionStepVariable(KM.REACTION)
        model_part.SetBufferSize(2)
        law = KM.Parameters("""{"constitutive_law" : {"name" : "UniaxialReduction1DLaw", "base_law" : "SmallStrainImplicitVonMises3DLaw"}}""")["constitutive_law"]
        constitutive_law, properties = CreateMaterial(law, KM.Parameters(plastic_parameters))
        properties[KM.CONSTITUTIVE_LAW] = constitutive_law
        properties[SMA.CROSS_AREA] = 0.01
        model_part.AddProperties(properties)
        # Two bars with a free node between them
        for i in range(3): model_part.CreateNewNode(i + 1, float(i), 0.0, 0.0)
        for i in range(2): model_part.CreateNewElement("TrussElement3D2N", i + 1, [i + 1, i + 2], properties)
        for variable, reaction in ((KM.DISPLACEMENT_X, KM.REACTION_X), (KM.DISPLACEMENT_Y, KM.REACTION_Y), (KM.DISPLACEMENT_Z, KM.REACTION_Z)):
            KM.VariableUtils().AddDof(variable, reaction, model_part)
            for node in model_part.Nodes:
                if node.Id != 2 or variable != KM.DISPLACEMENT_X: node.Fix(variable)
        strategy = _create_strategy(model_part)
        for step in range(1, 11):
            model_part.CloneTimeStep(float(step))
            model_part.GetNode(3).SetSolutionStepValue(KM.DISPLACEMENT_X, 0.001 * step)
            strategy.InitializeSolutionStep()
            residuals = _newton_residuals(strategy, model_part)
            self.assertLess(residuals[-1], 1.0e-3)
            strategy.FinalizeSolutionStep()
        stretch = 1.005
        self.assertAlmostEqual(model_part.GetNode(2).GetSolutionStepValue(KM.DISPLACEMENT_X), 0.005, 9)
        settings = _settings("SmallStrainImplicitVonMises3DLaw", "", """{"XX" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, %.16f]]}}""" % (0.5 * (stretch**2 - 1.0)), plastic_parameters, 10)
        stress = MaterialPointAnalysis(settings).Run()["CAUCHY_STRESS_VECTOR"][-1][0]
        self.assertGreater(stress, 200.0e6)
        self.assertAlmostEqual(model_part.GetNode(3).GetSolutionStepValue(KM.REACTION_X) / (stress * 0.01 * stretch), 1.0, 4)

    def _solve_cantilever_plate(self, is_shell):
        """Plastic bending of a plate with a displacement in the end. Returns the force of each step."""
        length, width, thickness = 10.0, 2.0, 0.5
        model_part = KM.Model().CreateModelPart("Plate")
        model_part.ProcessInfo[KM.DOMAIN_SIZE] = 3
        for variable in (KM.DISPLACEMENT, KM.REACTION) + ((KM.ROTATION, KM.REACTION_MOMENT) if is_shell else ()):
            model_part.AddNodalSolutionStepVariable(variable)
        model_part.SetBufferSize(2)
        law = KM.Parameters("""{
            "shell" : {"name" : "ThicknessIntegratedIsotropicConstitutiveLaw", "thickness_integration_points" : 7},
            "layer" : {"name" : "PlaneStressReduction2DLaw", "base_law" : "SmallStrainImplicitVonMises3DLaw"},
            "solid" : {"name" : "SmallStrainImplicitVonMises3DLaw"}
        }""")
        constitutive_law, properties = CreateMaterial(law["shell" if is_shell else "solid"], KM.Parameters(plastic_parameters))
        properties[KM.CONSTITUTIVE_LAW] = constitutive_law
        if is_shell:
            properties[KM.THICKNESS] = thickness
            layer_law, layer_properties = CreateMaterial(law["layer"], KM.Parameters(plastic_parameters))
            layer_properties[KM.CONSTITUTIVE_LAW] = layer_law
            for p in (properties, layer_properties): p[KM.DENSITY] = 0.0
            properties.AddSubProperties(layer_properties)
        model_part.AddProperties(properties)

        nodes = {}
        def node_id(x, y, z):
            key = (round(x, 9), round(y, 9), round(z, 9))
            if key not in nodes:
                nodes[key] = len(nodes) + 1
                model_part.CreateNewNode(nodes[key], *key)
            return nodes[key]
        if is_shell:
            n_x, n_y = 20, 4
            points = ((0, 0), (1, 0), (1, 1), (0, 1))
            for i in range(n_x):
                for j in range(n_y):
                    ids = [node_id((i + a) * length / n_x, (j + b) * width / n_y, 0.0) for a, b in points]
                    model_part.CreateNewElement("ShellThickElement3D4N", len(model_part.Elements) + 1, ids, properties)
        else:
            n_x, n_y, n_z = 10, 2, 2
            points = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
            edges = ((0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 5), (2, 6), (3, 7), (4, 5), (5, 6), (6, 7), (7, 4))
            points += [tuple(0.5 * (p + q) for p, q in zip(points[a], points[b])) for a, b in edges]
            for i in range(n_x):
                for j in range(n_y):
                    for k in range(n_z):
                        ids = [node_id((i + a) * length / n_x, (j + b) * width / n_y, (k + c) * thickness / n_z) for a, b, c in points]
                        model_part.CreateNewElement("SmallDisplacementElement3D20N", len(model_part.Elements) + 1, ids, properties)

        dofs = [(KM.DISPLACEMENT_X, KM.REACTION_X), (KM.DISPLACEMENT_Y, KM.REACTION_Y), (KM.DISPLACEMENT_Z, KM.REACTION_Z)]
        if is_shell:
            dofs += [(KM.ROTATION_X, KM.REACTION_MOMENT_X), (KM.ROTATION_Y, KM.REACTION_MOMENT_Y), (KM.ROTATION_Z, KM.REACTION_MOMENT_Z)]
        for variable, reaction in dofs:
            KM.VariableUtils().AddDof(variable, reaction, model_part)
        end = [node for node in model_part.Nodes if abs(node.X0 - length) < 1.0e-6]
        for node in model_part.Nodes:
            if is_shell: node.Fix(KM.ROTATION_Z)
            # Section without rotation, which can contract in the width. With all the displacements fixed the solids have a
            # triaxial stress in the support, which the shells cannot represent
            if node.X0 < 1.0e-6:
                node.Fix(KM.DISPLACEMENT_X)
                if is_shell: node.Fix(KM.ROTATION_Y)
                if is_shell or abs(node.Z0 - 0.5 * thickness) < 1.0e-6:
                    node.Fix(KM.DISPLACEMENT_Z)
                    if abs(node.Y0 - 0.5 * width) < 1.0e-6: node.Fix(KM.DISPLACEMENT_Y)
        for node in end: node.Fix(KM.DISPLACEMENT_Z)

        strategy = _create_strategy(model_part)
        forces, previous, increments = [], {}, {}
        for step in range(1, 9):
            model_part.CloneTimeStep(float(step))
            # Initial guess: the elastic beam, and after the last increment. Otherwise the solids in the end have a large plastic strain
            for node in model_part.Nodes:
                x, u = node.X0 / length, np.array(node.GetSolutionStepValue(KM.DISPLACEMENT))
                if step == 1:
                    slope = 0.05 * (3.0 * x - 1.5 * x**2) / length
                    increment = np.array([-slope * (node.Z0 - (0.0 if is_shell else 0.5 * thickness)), 0.0, 0.05 * (1.5 * x**2 - 0.5 * x**3)])
                else:
                    increment = increments[node.Id]
                previous[node.Id] = u
                node.SetSolutionStepValue(KM.DISPLACEMENT, (u + increment).tolist())
            for node in end: node.SetSolutionStepValue(KM.DISPLACEMENT_Z, 0.05 * step)
            strategy.InitializeSolutionStep()
            for _ in range(25):
                strategy.SolveSolutionStep()
                residual = strategy.GetSystemVector()
                norm = math.sqrt(sum(residual[node.GetDof(variable).EquationId]**2 for node in model_part.Nodes for variable, _ in dofs if not node.IsFixed(variable)))
                if norm < 1.0e-3: break # The forces are larger than 1.0e5
            self.assertLess(norm, 1.0e-3)
            strategy.FinalizeSolutionStep()
            forces.append(sum(node.GetSolutionStepValue(KM.REACTION_Z) for node in end))
            for node in model_part.Nodes: increments[node.Id] = np.array(node.GetSolutionStepValue(KM.DISPLACEMENT)) - previous[node.Id]
        return np.array(forces)

    def test_layered_shell(self):
        """Plastic bending of a cantilever plate, compared with quadratic hexahedra with the 3D law."""
        shell_forces, solid_forces = self._solve_cantilever_plate(True), self._solve_cantilever_plate(False)
        self.assertGreater(solid_forces[0], 1.0e5)
        elastic_force = solid_forces[0] * 8.0
        self.assertLess(solid_forces[-1], 0.6 * elastic_force)
        np.testing.assert_allclose(shell_forces, solid_forces, rtol=0.02)


class TestFiniteStrainPlasticity(KratosUnittest.TestCase):
    """The finite strain laws of plasticity are the small strain ones in the logarithmic space."""

    parameters = """{
        "YOUNG_MODULUS"   : 200.0e9,
        "POISSON_RATIO"   : 0.3,
        "YIELD_STRESS"    : 200.0e6,
        "FRACTURE_ENERGY" : 1.0e10,
        "SOFTENING_TYPE"  : 1,
        "HARDENING_CURVE" : 3
    }"""
    kinematic_parameters = """{
        "KINEMATIC_HARDENING_TYPE"        : 0,
        "KINEMATIC_PLASTICITY_PARAMETERS" : [1.0e9]
    }"""

    def _rotation_error(self, name, parameters):
        """Stretch and shear in the plastic range, and then a rotation of 90 degrees in ten steps. Returns the largest change of R^T sigma R relative to the yield stress."""
        law, properties = CreateMaterial(name, parameters)
        dimension, strain_size = law.WorkingSpaceDimension(), law.GetStrainSize()
        components = {3 : [(0, 0), (1, 1), (0, 1)], 6 : [(0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2)]}[strain_size]
        model_part = KM.Model().CreateModelPart("Point")
        nodes = [model_part.CreateNewNode(i + 1, *x) for i, x in enumerate([(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)][:dimension + 1])]
        geometry = KM.Tetrahedra3D4(*nodes) if dimension == 3 else KM.Triangle2D3(*nodes)
        N = KM.Vector(len(nodes), 1.0 / len(nodes))
        law.InitializeMaterial(properties, geometry, N)
        options = KM.Flags()
        options.Set(KM.ConstitutiveLaw.COMPUTE_STRESS, True)
        options.Set(KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR, True)

        def call(function, F):
            deformation_gradient = KM.Matrix(F.tolist())
            strain, stress, tangent = KM.Vector(strain_size, 0.0), KM.Vector(strain_size, 0.0), KM.Matrix(strain_size, strain_size, 0.0)
            values = KM.ConstitutiveLawParameters()
            values.SetOptions(options)
            values.SetElementGeometry(geometry)
            values.SetMaterialProperties(properties)
            values.SetProcessInfo(model_part.ProcessInfo)
            values.SetShapeFunctionsValues(N)
            values.SetDeformationGradientF(deformation_gradient)
            values.SetDeterminantF(float(np.linalg.det(F)))
            values.SetStrainVector(strain)
            values.SetStressVector(stress)
            values.SetConstitutiveMatrix(tangent)
            function(values)
            tensor = np.zeros((dimension, dimension))
            for (i, j), value in zip(components, stress): tensor[i, j] = tensor[j, i] = value
            return tensor

        error = 0.0
        for step in range(1, 21):
            model_part.ProcessInfo[KM.STEP] = step
            model_part.ProcessInfo[KM.NL_ITERATION_NUMBER] = 2
            stretch = np.eye(dimension)
            stretch[0, 0] += 0.05 * min(step, 10) / 10
            stretch[0, 1] += 0.02 * min(step, 10) / 10
            stretch[1, 1] = 1.0 / stretch[0, 0]
            angle = 0.5 * math.pi * max(0, step - 10) / 10
            rotation = np.eye(dimension)
            rotation[:2, :2] = [[math.cos(angle), -math.sin(angle)], [math.sin(angle), math.cos(angle)]]
            stress = rotation.T @ call(law.CalculateMaterialResponseCauchy, rotation @ stretch) @ rotation
            call(law.FinalizeMaterialResponseCauchy, rotation @ stretch)
            if step == 10: reference = stress
            if step > 10: error = max(error, np.abs(stress - reference).max() / 200.0e6)
        self.assertGreater(np.abs(reference).max(), 100.0e6)
        return error

    def test_rigid_rotation(self):
        for name in ("IsotropicPlasticity3DVonMisesVonMises", "IsotropicPlasticityPlaneStrainVonMisesVonMises",
                     "IsotropicPlasticityPlaneStressVonMisesVonMises", "KinematicPlasticity3DVonMisesVonMises"):
            with self.subTest(law=name):
                parameters = KM.Parameters(self.parameters)
                if name.startswith("Kinematic"): parameters.AddMissingParameters(KM.Parameters(self.kinematic_parameters))
                self.assertLess(self._rotation_error("FiniteStrain" + name, parameters), 1.0e-10)
        # The previous law keeps the plastic strain in fixed axes
        self.assertGreater(self._rotation_error("LegacyFiniteStrainIsotropicPlasticity3DVonMisesVonMises", KM.Parameters(self.parameters)), 0.5)

    def test_uniaxial_tension(self):
        """The Kirchhoff stress is the yield stress up to a stretch of 1.5, and the plastic flow does not change the volume."""
        settings = _settings("FiniteStrainIsotropicPlasticity3DVonMisesVonMises", "",
            """{"XX" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 0.5]]}}""", self.parameters, 50, True)
        results = MaterialPointAnalysis(settings).Run()
        for strain, stress in zip(results["STRAIN"][1:], results["CAUCHY_STRESS_VECTOR"][1:]):
            jacobian = (1.0 + strain[0]) * (1.0 + strain[1]) * (1.0 + strain[2])
            self.assertAlmostEqual(math.log(jacobian) / ((1.0 - 2.0 * 0.3) * 200.0e6 / 200.0e9), 1.0, 2)
            self.assertAlmostEqual(stress[0] * jacobian / 200.0e6, 1.0, 3)

    def test_pure_shear(self):
        """Stretches with constant axes and volume: the Kirchhoff stress is sigma_y / sqrt(3). It does not depend on the number of steps."""
        # F = exp([[0, e], [e, 0]]), up to the stretches 2 and 1/2
        controls = KM.Parameters("""{"ZZ" : {"type" : "strain", "value" : 0.0}}""")
        for name, function in (("XX", lambda e: math.cosh(e) - 1.0), ("YY", lambda e: math.cosh(e) - 1.0), ("XY", lambda e: 2.0 * math.sinh(e))):
            controls.AddEmptyValue(name).AddString("type", "strain")
            controls[name].AddMatrix("table", KM.Matrix([[i / 200.0, function(math.log(2.0) * i / 200.0)] for i in range(201)]))
        controls = controls.WriteJsonString()
        stresses = []
        for number_of_steps in (200, 2000):
            settings = _settings("FiniteStrainIsotropicPlasticity3DVonMisesVonMises", "", controls, self.parameters, number_of_steps, True)
            stresses.append(np.array(MaterialPointAnalysis(settings).Run()["CAUCHY_STRESS_VECTOR"][-1]))
        # The final stretches are 2 and 1/2
        for stress in stresses: self.assertAlmostEqual(stress[3] / (200.0e6 / math.sqrt(3.0)), 1.0, 3)
        np.testing.assert_allclose(stresses[0], stresses[1], atol=2.0e-3 * 200.0e6)

    def test_small_strains(self):
        """With small strains the result is the one of the previous law."""
        controls = """{
            "XX" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 2.0e-5]]},
            "YY" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, -1.0e-5]]},
            "ZZ" : {"type" : "strain", "value" : 0.0},
            "XY" : {"type" : "strain", "table" : [[0.0, 0.0], [1.0, 3.0e-5]]},
            "YZ" : {"type" : "strain", "value" : 0.0},
            "XZ" : {"type" : "strain", "value" : 0.0}
        }"""
        parameters = KM.Parameters(self.parameters)
        parameters["YIELD_STRESS"].SetDouble(2.0e6)
        for name in ("IsotropicPlasticity3DVonMisesVonMises", "IsotropicPlasticity3DDruckerPragerVonMises"):
            if "DruckerPrager" in name: parameters.AddDouble("FRICTION_ANGLE", 30.0)
            stresses = [np.array(MaterialPointAnalysis(_settings(prefix + "FiniteStrain" + name, "", controls, parameters.WriteJsonString(), 20, True)).Run()["CAUCHY_STRESS_VECTOR"])
                for prefix in ("", "Legacy")]
            np.testing.assert_allclose(stresses[0], stresses[1], atol=1.0e-3 * np.abs(stresses[1]).max())

    def test_robustness(self):
        controls = """{
            "XX" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, 0.3], [1.0, 0.1]]},
            "XY" : {"type" : "strain", "table" : [[0.0, 0.0], [0.5, 0.1], [1.0, 0.5]]}
        }"""
        for name in ("3D", "PlaneStrain", "PlaneStress"):
            settings = KM.Parameters("""{"analysis" : {}, "optional_parameters" : ["SOFTENING_TYPE", "HARDENING_CURVE"]}""")
            settings["analysis"] = _settings("FiniteStrainIsotropicPlasticity" + name + "VonMisesVonMises", "", controls, self.parameters, 800, True) # With less steps the small strain law is not in the range of linear convergence
            for result in RunLawRobustnessSuite(settings).values():
                with self.subTest(law=name, check=result.name):
                    self.assertTrue(result.passed, msg=str(result))


if __name__ == "__main__":
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
