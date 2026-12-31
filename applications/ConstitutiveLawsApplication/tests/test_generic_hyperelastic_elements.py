import math

import KratosMultiphysics
import KratosMultiphysics.ConstitutiveLawsApplication
import KratosMultiphysics.StructuralMechanicsApplication as StructuralMechanicsApplication
import KratosMultiphysics.KratosUnittest as KratosUnittest

# Two divisions of the unit cube (or square) in each direction
DIVISIONS = 2

# Division of an hexahedron in tetrahedra
TETRAHEDRA = [(0, 1, 2, 6), (0, 2, 3, 6), (0, 3, 7, 6), (0, 7, 4, 6), (0, 4, 5, 6), (0, 5, 1, 6)]


class TestGenericHyperelasticElements(KratosUnittest.TestCase):
    """Large strain problems with the generic hyperelastic laws. The convergence of Newton-Raphson must be quadratic"""

    PARAMETERS = {
        "NeoHookeanDecoupled": '{"C10": 30.0, "BULK_MODULUS": 400.0}',
        "MooneyRivlin": '{"C10": 30.0, "C01": 8.0, "BULK_MODULUS": 400.0}',
        "Yeoh": '{"C10": 30.0, "C20": 4.0, "C30": 1.5, "BULK_MODULUS": 400.0}',
        "HGO": '''{"C10": 30.0, "HGO_K1": 25.0, "HGO_K2": 0.6, "BULK_MODULUS": 400.0,
                   "FIBER_DIRECTION_1": [0.8, 0.6, 0.0], "FIBER_DIRECTION_2": [0.8, -0.6, 0.0]}''',
        "Ogden": '{"OGDEN_MU": [50.0, 8.0, 12.0], "OGDEN_ALPHA": [1.3, 5.0, -2.0], "BULK_MODULUS": 400.0}',
    }

    def _create_model_part(self, element_name, dimension, law_parameters, material_variables, inner_radius=0.0):
        self.model = KratosMultiphysics.Model()
        model_part = self.model.CreateModelPart("Main", 2)
        model_part.ProcessInfo[KratosMultiphysics.DOMAIN_SIZE] = dimension
        for variable in (KratosMultiphysics.DISPLACEMENT, KratosMultiphysics.REACTION, KratosMultiphysics.VOLUME_ACCELERATION, KratosMultiphysics.TEMPERATURE):
            model_part.AddNodalSolutionStepVariable(variable)
        is_mixed = "Mixed" in element_name
        if is_mixed:
            model_part.AddNodalSolutionStepVariable(KratosMultiphysics.VOLUMETRIC_STRAIN)
            model_part.AddNodalSolutionStepVariable(StructuralMechanicsApplication.REACTION_STRAIN)

        # The material is given as in the materials file of an analysis
        KratosMultiphysics.ReadMaterialsUtility(self.model).ReadMaterials(KratosMultiphysics.Parameters('''{
            "properties" : [{
                "model_part_name" : "Main",
                "properties_id"   : 1,
                "Material"        : {
                    "constitutive_law" : ''' + law_parameters + ''',
                    "Variables"        : ''' + material_variables + ''',
                    "Tables"           : {}
                }
            }]
        }'''))
        properties = model_part.GetProperties(1)
        if dimension == 2:
            properties.SetValue(KratosMultiphysics.THICKNESS, 1.0)

        # Structured mesh
        n = DIVISIONS + 1
        layers = n if dimension == 3 else 1
        def node_id(i, j, k):
            return 1 + i + n * (j + n * k)
        for k in range(layers):
            for j in range(n):
                for i in range(n):
                    model_part.CreateNewNode(node_id(i, j, k), inner_radius + i / DIVISIONS, j / DIVISIONS, k / DIVISIONS)
        for k in range(max(layers - 1, 1)):
            for j in range(DIVISIONS):
                for i in range(DIVISIONS):
                    face = [node_id(i, j, k), node_id(i + 1, j, k), node_id(i + 1, j + 1, k), node_id(i, j + 1, k)]
                    cell = face + [node + n * n for node in face] if dimension == 3 else face
                    connectivities = [cell]
                    if element_name.endswith("3D4N"):
                        connectivities = [[cell[node] for node in tetrahedron] for tetrahedron in TETRAHEDRA]
                    for nodes in connectivities:
                        model_part.CreateNewElement(element_name, model_part.NumberOfElements() + 1, nodes, properties)

        # One side is clamped, and the opposite one is displaced
        utility = KratosMultiphysics.VariableUtils()
        components = [KratosMultiphysics.DISPLACEMENT_X, KratosMultiphysics.DISPLACEMENT_Y, KratosMultiphysics.DISPLACEMENT_Z]
        reactions = [KratosMultiphysics.REACTION_X, KratosMultiphysics.REACTION_Y, KratosMultiphysics.REACTION_Z]
        for component, reaction in zip(components, reactions):
            utility.AddDof(component, reaction, model_part)
        if is_mixed:
            utility.AddDof(KratosMultiphysics.VOLUMETRIC_STRAIN, StructuralMechanicsApplication.REACTION_STRAIN, model_part)
        for node in model_part.Nodes:
            if node.X0 == inner_radius or node.X0 == inner_radius + 1.0:
                for component in components:
                    node.Fix(component)
            elif dimension == 2:
                node.Fix(KratosMultiphysics.DISPLACEMENT_Z)
        return model_part

    def _create_strategy(self, model_part):
        strategy = KratosMultiphysics.ResidualBasedNewtonRaphsonStrategy(
            model_part,
            KratosMultiphysics.ResidualBasedIncrementalUpdateStaticScheme(),
            KratosMultiphysics.ResidualCriteria(1.0e-30, 1.0e-30),
            KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(KratosMultiphysics.SkylineLUFactorizationSolver()),
            1,      # One iteration in each call, to get the residuals
            False,  # Compute reactions
            True,   # Reform the DOFs in each step
            True)   # Move the mesh
        strategy.SetEchoLevel(0)
        strategy.Check()
        strategy.Initialize()
        return strategy

    def _solve(self, model_part, displacement, step=1):
        """Solves one step and returns the norm of the residual in each iteration"""
        if step == 1:
            self.strategy = self._create_strategy(model_part)
        strategy = self.strategy
        model_part.CloneTimeStep(float(step))
        model_part.ProcessInfo[KratosMultiphysics.STEP] = step
        max_x = max(node.X0 for node in model_part.Nodes)
        for node in model_part.Nodes:
            if displacement is not None and node.X0 == max_x:
                node.SetSolutionStepValue(KratosMultiphysics.DISPLACEMENT, displacement)
        strategy.InitializeSolutionStep()
        strategy.Predict()
        norms = []
        while len(norms) < 15 and (not norms or norms[-1] > 1.0e-11 * norms[0]):
            strategy.SolveSolutionStep()
            norms.append(KratosMultiphysics.UblasSparseSpace().TwoNorm(strategy.GetSystemVector()))
        strategy.FinalizeSolutionStep()
        self.assertLess(norms[-1], 1.0e-11 * norms[0], msg=f"No convergence: {norms}")
        return norms

    def _check_quadratic_convergence(self, norms):
        """The slope of log(r_k+1 / r_k) with respect to log(r_k / r_k-1) must be 2 in the last iterations"""
        self.assertGreaterEqual(len(norms), 4, msg=f"{norms}")
        slopes = [math.log(norms[k + 1] / norms[k]) / math.log(norms[k] / norms[k - 1]) for k in (-3, -2)]
        # The last residual may be affected by the round-off, which only reduces the slope
        self.assertGreater(max(slopes), 1.7, msg=f"{norms}")

    def _displacements(self, model_part):
        return [value for node in model_part.Nodes for value in node.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT)]

    def _check_lagrangian_elements(self, geometry, dimension, law_type, displacement):
        for potential, material_variables in self.PARAMETERS.items():
            solutions = []
            for formulation in ("TotalLagrangian", "UpdatedLagrangian"):
                with self.subTest(potential=potential, formulation=formulation):
                    model_part = self._create_model_part(
                        formulation + "Element" + geometry, dimension,
                        f'{{"name" : "GenericHyperElastic{potential}{law_type}Law"}}', material_variables)
                    self._check_quadratic_convergence(self._solve(model_part, displacement))
                    solutions.append(self._displacements(model_part))
            # Both formulations are equivalent
            self.assertVectorAlmostEqual(solutions[0], solutions[1], 9)

    def test_hexahedra(self):
        self._check_lagrangian_elements("3D8N", 3, "3D", [0.3, 0.1, 0.05])

    def test_plane_strain(self):
        self._check_lagrangian_elements("2D4N", 2, "PlaneStrain2D", [0.3, 0.1, 0.0])

    def test_plane_stress(self):
        self._check_lagrangian_elements("2D4N", 2, "PlaneStress2D", [0.3, 0.1, 0.0])

    def test_axisymmetric(self):
        """In two steps, as the reference configuration of the updated Lagrangian elements is the previous step"""
        for potential in ("NeoHookeanDecoupled", "Yeoh"):
            solutions = []
            for formulation in ("TotalLagrangian", "UpdatedLagrangian"):
                with self.subTest(potential=potential, formulation=formulation):
                    model_part = self._create_model_part(
                        f"Axisym{formulation}Element2D4N", 2,
                        f'{{"name" : "GenericHyperElastic{potential}Axisymmetric2DLaw"}}', self.PARAMETERS[potential], inner_radius=0.5)
                    for step in (1, 2):
                        self._check_quadratic_convergence(self._solve(model_part, [0.15 * step, 0.05 * step, 0.0], step))
                    solutions.append(self._displacements(model_part))
            self.assertVectorAlmostEqual(solutions[0], solutions[1], 9)

    def test_simo_taylor(self):
        """The updated Lagrangian elements use the Kirchhoff or Cauchy response"""
        for geometry, dimension, law_type in (("3D8N", 3, "3D"), ("2D4N", 2, "PlaneStrain2D")):
            solutions = []
            for formulation in ("TotalLagrangian", "UpdatedLagrangian"):
                with self.subTest(law_type=law_type, formulation=formulation):
                    model_part = self._create_model_part(
                        formulation + "Element" + geometry, dimension,
                        f'{{"name" : "HyperElasticSimoTaylorNeoHookean{law_type}Law"}}', '{"YOUNG_MODULUS" : 170.0, "POISSON_RATIO" : 0.4}')
                    self._check_quadratic_convergence(self._solve(model_part, [0.3, 0.1, 0.05 if dimension == 3 else 0.0]))
                    solutions.append(self._displacements(model_part))
            self.assertVectorAlmostEqual(solutions[0], solutions[1], 9)

    def test_q1p0_mixed(self):
        """In two steps, to check that the pressure does not depend on the displacement increment of the step"""
        young_modulus, poisson_ratio = 170.0, 0.49
        bulk_modulus = young_modulus / (3.0 * (1.0 - 2.0 * poisson_ratio))
        model_part = self._create_model_part(
            "TotalLagrangianQ1P0MixedElement3D8N", 3, '{"name" : "HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D"}',
            f'{{"YOUNG_MODULUS" : {young_modulus}, "POISSON_RATIO" : {poisson_ratio}, "DENSITY" : 1.0}}')
        for step in (1, 2):
            self._check_quadratic_convergence(self._solve(model_part, [0.1 * step, 0.05 * step, 0.0], step))
            for element in model_part.Elements:
                geometry = element.GetGeometry()
                initial_volume = 1.0 / DIVISIONS**3
                pressure = -bulk_modulus * (geometry.Volume() / initial_volume - 1.0)
                self.assertAlmostEqual(element.GetValue(KratosMultiphysics.PRESSURE), pressure, delta=1.0e-6 * bulk_modulus)

    def _set_temperature(self, model_part, function):
        for node in model_part.Nodes:
            node.SetSolutionStepValue(KratosMultiphysics.TEMPERATURE, function(node))

    def _thermal_parameters(self, potential):
        return self.PARAMETERS[potential].rstrip()[:-1] + ', "THERMAL_EXPANSION_COEFFICIENT": 4.0e-4, "REFERENCE_TEMPERATURE": 20.0}'

    def test_thermal_free_expansion(self):
        """With a uniform temperature all the lengths are multiplied by the thermal stretch, without stresses"""
        for element, dimension, law_type, inner_radius in (
                ("LagrangianElement3D8N", 3, "3D", 0.0),
                ("LagrangianElement2D4N", 2, "PlaneStress2D", 0.0),
                ("LagrangianElement2D4N", 2, "Axisymmetric2D", 0.5)):
            for formulation in ("Total", "Updated"):
                for potential in self.PARAMETERS:
                    with self.subTest(law_type=law_type, formulation=formulation, potential=potential):
                        model_part = self._create_model_part(
                            ("Axisym" if law_type == "Axisymmetric2D" else "") + formulation + element, dimension,
                            f'{{"name" : "GenericThermalHyperElastic{potential}{law_type}Law"}}', self._thermal_parameters(potential), inner_radius)

                        # Only the symmetry conditions. The axisymmetric domain is free in the radial direction
                        for node in model_part.Nodes:
                            node.Free(KratosMultiphysics.DISPLACEMENT_X)
                            node.Free(KratosMultiphysics.DISPLACEMENT_Y)
                            if node.X0 == 0.0:
                                node.Fix(KratosMultiphysics.DISPLACEMENT_X)
                            if node.Y0 == 0.0:
                                node.Fix(KratosMultiphysics.DISPLACEMENT_Y)
                            if dimension == 3 and node.Z0 != 0.0:
                                node.Free(KratosMultiphysics.DISPLACEMENT_Z)
                            else:
                                node.Fix(KratosMultiphysics.DISPLACEMENT_Z)

                        for step, temperature in enumerate((270.0, 520.0), 1):
                            self._set_temperature(model_part, lambda node: temperature)
                            self._solve(model_part, None, step)
                            stretch = math.exp(4.0e-4 * (temperature - 20.0))
                            for node in model_part.Nodes:
                                displacement = node.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT)
                                self.assertVectorAlmostEqual(displacement, [(stretch - 1.0) * x for x in (node.X0, node.Y0, node.Z0)], 9)
                            for element_i in model_part.Elements:
                                for stress in element_i.CalculateOnIntegrationPoints(KratosMultiphysics.PK2_STRESS_VECTOR, model_part.ProcessInfo):
                                    self.assertLess(max(abs(component) for component in stress), 1.0e-6)

    def test_thermal_clamped(self):
        """Non-uniform temperature with imposed displacements, in two steps"""
        for element, dimension, law_type, inner_radius in (
                ("LagrangianElement3D8N", 3, "3D", 0.0),
                ("LagrangianElement2D4N", 2, "PlaneStrain2D", 0.0),
                ("LagrangianElement2D4N", 2, "PlaneStress2D", 0.0),
                ("LagrangianElement2D4N", 2, "Axisymmetric2D", 0.5)):
            for potential in self.PARAMETERS:
                solutions = []
                for formulation in ("Total", "Updated"):
                    with self.subTest(law_type=law_type, formulation=formulation, potential=potential):
                        model_part = self._create_model_part(
                            ("Axisym" if law_type == "Axisymmetric2D" else "") + formulation + element, dimension,
                            f'{{"name" : "HyperElasticFactory", "potential" : "{potential}", "law_type" : "{law_type}", "thermal" : true}}',
                            self._thermal_parameters(potential), inner_radius)
                        for step in (1, 2):
                            self._set_temperature(model_part, lambda node: 20.0 + step * (100.0 + 100.0 * node.X0 - 150.0 * node.Y0))
                            self._check_quadratic_convergence(self._solve(model_part, [0.1 * step, 0.05 * step, 0.0], step))
                        solutions.append(self._displacements(model_part))
                self.assertVectorAlmostEqual(solutions[0], solutions[1], 9)

    def test_factory(self):
        """The law can be also created with the factory"""
        solutions = []
        for law_parameters in ('{"name" : "GenericHyperElasticYeoh3DLaw"}', '{"name" : "HyperElasticFactory", "potential" : "Yeoh", "law_type" : "3D"}'):
            model_part = self._create_model_part("TotalLagrangianElement3D8N", 3, law_parameters, self.PARAMETERS["Yeoh"])
            self._solve(model_part, [0.3, 0.1, 0.05])
            solutions.append(self._displacements(model_part))
        self.assertVectorAlmostEqual(solutions[0], solutions[1], 12)

    def test_mixed_volumetric_strain_tetrahedra(self):
        """The stabilization of this element depends on the constitutive matrix, so the convergence is not strictly
        quadratic. It is compared with the one of the existing law with the same strain energy"""
        def solve(law_name, material_variables):
            model_part = self._create_model_part(
                "TotalLagrangianMixedVolumetricStrainElement3D4N", 3, f'{{"name" : "{law_name}"}}', material_variables)
            norms = self._solve(model_part, [0.1, 0.03, 0.02])
            return len(norms), self._displacements(model_part)

        # C10 = mu / 2
        poisson_ratio = (3.0 * 400.0 - 2.0 * 60.0) / (2.0 * (3.0 * 400.0 + 60.0))
        young_modulus = 2.0 * 60.0 * (1.0 + poisson_ratio)
        reference_iterations, reference_solution = solve(
            "HyperElasticSimoTaylorNeoHookean3DLaw", f'{{"YOUNG_MODULUS" : {young_modulus}, "POISSON_RATIO" : {poisson_ratio}}}')

        iterations, solution = solve("GenericHyperElasticNeoHookeanDecoupled3DLaw", self.PARAMETERS["NeoHookeanDecoupled"])
        self.assertLessEqual(iterations, reference_iterations)
        self.assertVectorAlmostEqual(solution, reference_solution, 9)

        for potential in ("MooneyRivlin", "Yeoh"):
            with self.subTest(potential=potential):
                iterations, _ = solve(f"GenericHyperElastic{potential}3DLaw", self.PARAMETERS[potential])
                self.assertLessEqual(iterations, reference_iterations)


if __name__ == "__main__":
    KratosUnittest.main()
