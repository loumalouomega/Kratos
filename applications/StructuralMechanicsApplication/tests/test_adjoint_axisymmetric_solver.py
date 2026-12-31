import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication import structural_mechanics_adjoint_static_solver


class TestAdjointAxisymmetricSolver(KratosUnittest.TestCase):
    """Compares the shape sensitivities of the adjoint static solver with finite differences of the primal solution"""

    traced_node_id = 6 # It is also the last node of an element

    @classmethod
    def _FillModelPart(cls, model_part, load_variable, model_type, perturbation=None):
        """Annular plate of 2x2 elements, clamped at the inner radius and loaded at the outer one. Without symmetry it is a plane strain cantilever"""
        if model_type == "3D":
            cls._Fill3DModelPart(model_part, load_variable, perturbation)
            return

        axisymmetric = model_type == "axisymmetric"
        for i in range(3):
            for j in range(3):
                position = [1.0 + 0.5 * i, 0.2 * j]
                node_id = 3 * i + j + 1
                if perturbation is not None and perturbation[0] == node_id:
                    position[perturbation[1]] += perturbation[2]
                model_part.CreateNewNode(node_id, position[0], position[1], 0.0)

        properties = model_part.CreateNewProperties(1)
        properties[KM.YOUNG_MODULUS] = 1.0e6
        properties[KM.POISSON_RATIO] = 0.3
        properties[KM.DENSITY] = 1000.0
        properties[KM.VOLUME_ACCELERATION] = [0.0, -5.0, 0.0]
        properties[KM.CONSTITUTIVE_LAW] = SMA.LinearElasticAxisym2DLaw() if axisymmetric else SMA.LinearElasticPlaneStrain2DLaw()
        prefix = "Axisym" if axisymmetric else ""

        for i in range(2):
            for j in range(2):
                n = 3 * i + j + 1
                model_part.CreateNewElement(prefix + "TotalLagrangianElement2D4N", 2 * i + j + 1, [n, n + 3, n + 4, n + 1], properties)

        if load_variable == SMA.POINT_LOAD:
            model_part.CreateNewCondition(prefix + "PointLoadCondition2D1N", 1, [9], properties).SetValue(load_variable, [300.0, -500.0, 0.0])
        elif load_variable is not None:
            load = 5.0e3 if load_variable == KM.PRESSURE else [2.0e3, -2.0e3, 0.0]
            for i, nodes in enumerate([[7, 8], [8, 9], [9, 6]]): # The last one is not in the outer radius
                model_part.CreateNewCondition(prefix + "LineLoadCondition2D2N", i + 1, nodes, properties).SetValue(load_variable, load)

        traced_part = model_part.CreateSubModelPart("traced_node")
        traced_part.AddNodes([cls.traced_node_id])
        clamped_part = model_part.CreateSubModelPart("clamped")
        clamped_part.AddNodes([1, 2, 3])

    @classmethod
    def _Fill3DModelPart(cls, model_part, load_variable, perturbation):
        """Cantilever of 2 elements, loaded at the upper face"""
        for i in range(3):
            for j, (y, z) in enumerate([(0.0, 0.0), (0.4, 0.0), (0.4, 0.3), (0.0, 0.3)]):
                position = [0.5 * i, y, z]
                node_id = 4 * i + j + 1
                if perturbation is not None and perturbation[0] == node_id:
                    position[perturbation[1]] += perturbation[2]
                model_part.CreateNewNode(node_id, *position)

        properties = model_part.CreateNewProperties(1)
        properties[KM.YOUNG_MODULUS] = 1.0e6
        properties[KM.POISSON_RATIO] = 0.3
        properties[KM.DENSITY] = 0.0
        properties[KM.CONSTITUTIVE_LAW] = SMA.LinearElastic3DLaw()

        load = 5.0e3 if load_variable == KM.PRESSURE else [2.0e3, 1.0e3, -5.0e3]
        for i in range(2):
            n = 4 * i
            model_part.CreateNewElement("TotalLagrangianElement3D8N", i + 1, [n + 1, n + 2, n + 3, n + 4, n + 5, n + 6, n + 7, n + 8], properties)
            model_part.CreateNewCondition("SurfaceLoadCondition3D4N", i + 1, [n + 3, n + 4, n + 8, n + 7], properties).SetValue(load_variable, load)

        traced_part = model_part.CreateSubModelPart("traced_node")
        traced_part.AddNodes([cls.traced_node_id])
        clamped_part = model_part.CreateSubModelPart("clamped")
        clamped_part.AddNodes([1, 2, 3, 4])

    @classmethod
    def _SolvePrimal(cls, load_variable, model_type, perturbation=None):
        model = KM.Model()
        model_part = model.CreateModelPart("Structure", 2)
        model_part.ProcessInfo[KM.DOMAIN_SIZE] = 3 if model_type == "3D" else 2
        model_part.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
        model_part.AddNodalSolutionStepVariable(KM.REACTION)
        model_part.AddNodalSolutionStepVariable(KM.VOLUME_ACCELERATION)
        cls._FillModelPart(model_part, load_variable, model_type, perturbation)
        KM.VariableUtils().AddDof(KM.DISPLACEMENT_X, KM.REACTION_X, model_part)
        KM.VariableUtils().AddDof(KM.DISPLACEMENT_Y, KM.REACTION_Y, model_part)
        KM.VariableUtils().AddDof(KM.DISPLACEMENT_Z, KM.REACTION_Z, model_part)
        for node in model_part.GetSubModelPart("clamped").Nodes:
            node.Fix(KM.DISPLACEMENT_X)
            node.Fix(KM.DISPLACEMENT_Y)
            node.Fix(KM.DISPLACEMENT_Z)

        strategy = KM.ResidualBasedNewtonRaphsonStrategy(
            model_part,
            KM.ResidualBasedIncrementalUpdateStaticScheme(),
            KM.ResidualCriteria(1.0e-11, 1.0e-9),
            KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver()),
            50, False, False, True)
        strategy.SetEchoLevel(0)
        strategy.Initialize()
        strategy.Solve()
        return [list(node.GetSolutionStepValue(KM.DISPLACEMENT)) for node in model_part.Nodes]

    def test_shape_sensitivities(self):
        self._CheckShapeSensitivities(None)

    def test_shape_sensitivities_pressure(self):
        self._CheckShapeSensitivities(KM.PRESSURE)

    def test_shape_sensitivities_line_load(self):
        self._CheckShapeSensitivities(SMA.LINE_LOAD)

    def test_shape_sensitivities_point_load(self):
        self._CheckShapeSensitivities(SMA.POINT_LOAD)

    def test_shape_sensitivities_plane_strain_pressure(self):
        self._CheckShapeSensitivities(KM.PRESSURE, "plane_strain")

    def test_shape_sensitivities_3D_pressure(self):
        self._CheckShapeSensitivities(KM.PRESSURE, "3D")

    def test_shape_sensitivities_3D_surface_load(self):
        self._CheckShapeSensitivities(SMA.SURFACE_LOAD, "3D")

    def _CheckShapeSensitivities(self, load_variable, model_type="axisymmetric"):
        dimension = 3 if model_type == "3D" else 2
        displacements = self._SolvePrimal(load_variable, model_type)

        settings = KM.Parameters("""{
            "solver_type"                : "adjoint_static",
            "analysis_type"              : "linear",
            "model_part_name"            : "Structure",
            "domain_size"                : 2,
            "echo_level"                 : 0,
            "compute_reactions"          : false,
            "move_mesh_flag"             : false,
            "rotation_dofs"              : false,
            "time_stepping"              : { "time_step" : 1.0 },
            "model_import_settings"      : { "input_type" : "use_input_model_part" },
            "linear_solver_settings"     : { "solver_type" : "skyline_lu_factorization" },
            "response_function_settings" : {
                "response_type"      : "adjoint_nodal_displacement",
                "gradient_mode"      : "semi_analytic",
                "step_size"          : 1.0e-6,
                "response_part_name" : "traced_node",
                "direction"          : [0.0, 1.0, 0.0],
                "traced_dof"         : "DISPLACEMENT"
            },
            "sensitivity_settings"       : {
                "nodal_solution_step_sensitivity_variables" : ["SHAPE_SENSITIVITY"],
                "build_mode"                               : "static"
            }
        }""")
        settings["domain_size"].SetInt(dimension)
        model = KM.Model()
        model_part = model.CreateModelPart("Structure", 2)
        model_part.ProcessInfo[KM.DOMAIN_SIZE] = dimension
        solver = structural_mechanics_adjoint_static_solver.CreateSolver(model, settings)
        solver.AddVariables()
        self._FillModelPart(model_part, load_variable, model_type)
        solver.ImportModelPart()
        solver.PrepareModelPart()
        solver.AddDofs()
        for node in model_part.GetSubModelPart("clamped").Nodes:
            node.Fix(SMA.ADJOINT_DISPLACEMENT_X)
            node.Fix(SMA.ADJOINT_DISPLACEMENT_Y)
            if dimension == 3:
                node.Fix(SMA.ADJOINT_DISPLACEMENT_Z)
        for node, displacement in zip(model_part.Nodes, displacements):
            node.SetSolutionStepValue(KM.DISPLACEMENT, displacement)
            node.X += displacement[0]
            node.Y += displacement[1]
            node.Z += displacement[2]
        solver.Initialize()
        solver.InitializeSolutionStep()
        solver.Predict()
        solver.SolveSolutionStep()
        solver.FinalizeSolutionStep()

        delta = 1.0e-5
        for node in model_part.Nodes:
            sensitivity = node.GetSolutionStepValue(KM.SHAPE_SENSITIVITY)
            for direction in range(dimension):
                response = [self._SolvePrimal(load_variable, model_type, (node.Id, direction, sign * delta))[self.traced_node_id - 1][1] for sign in (1.0, -1.0)]
                finite_difference = (response[0] - response[1]) / (2.0 * delta)
                self.assertAlmostEqual(sensitivity[direction], finite_difference, delta=1.0e-5 + 1.0e-4 * abs(finite_difference))


if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
