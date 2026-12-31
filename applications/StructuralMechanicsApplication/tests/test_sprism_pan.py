import json

import KratosMultiphysics
import KratosMultiphysics.StructuralMechanicsApplication as StructuralMechanicsApplication
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as kratos_utilities

if kratos_utilities.CheckIfApplicationsAvailable("LinearSolversApplication"):
    import KratosMultiphysics.LinearSolversApplication as LinearSolversApplication

@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestSprismPan(KratosUnittest.TestCase):

    def _create_model_part(self, model):
        """Hinged cylindrical panel with a central point load (F.G. Flores, CMAME 266, 2013, section 4.7, thickness 12.7 mm)"""
        with KratosUnittest.WorkFolderScope(".", __file__):
            with open("sprism_test/pan_test_results.json") as reference_file:
                reference = json.load(reference_file)

            model_part = model.CreateModelPart("Structure", 2)
            model_part.ProcessInfo[KratosMultiphysics.DOMAIN_SIZE] = 3
            model_part.AddNodalSolutionStepVariable(KratosMultiphysics.DISPLACEMENT)
            model_part.AddNodalSolutionStepVariable(KratosMultiphysics.REACTION)
            model_part.AddNodalSolutionStepVariable(StructuralMechanicsApplication.POINT_LOAD)
            KratosMultiphysics.ModelPartIO("sprism_test/pan_test", KratosMultiphysics.IO.READ | KratosMultiphysics.IO.SKIP_TIMER).ReadModelPart(model_part)

        for properties in model_part.Properties:
            properties[KratosMultiphysics.YOUNG_MODULUS] = 3.10275e9
            properties[KratosMultiphysics.POISSON_RATIO] = 0.3
            properties[KratosMultiphysics.DENSITY] = 1.0
            properties[KratosMultiphysics.CONSTITUTIVE_LAW] = StructuralMechanicsApplication.LinearElastic3DLaw()

        # A quarter of the panel: two symmetry planes and the hinge in the middle surface
        for component, sub_model_part_name in zip("XYZ", ("DISPLACEMENT_Displacement_Auto1", "DISPLACEMENT_Displacement_Auto2", "DISPLACEMENT_Displacement_Auto3")):
            displacement = KratosMultiphysics.KratosGlobals.GetVariable("DISPLACEMENT_" + component)
            reaction = KratosMultiphysics.KratosGlobals.GetVariable("REACTION_" + component)
            KratosMultiphysics.VariableUtils().AddDof(displacement, reaction, model_part)
            KratosMultiphysics.VariableUtils().ApplyFixity(displacement, True, model_part.GetSubModelPart(sub_model_part_name).Nodes)

        StructuralMechanicsApplication.PrismNeighboursProcess(model_part).Execute()

        return model_part, reference

    def test_hinged_cylindrical_panel(self):
        """The load has a limit point and a snap-through, so the deflection of the loaded nodes is prescribed. The
        reactions must be the loads of the reference curve, which was calculated applying the loads.
        """
        model = KratosMultiphysics.Model()
        model_part, reference = self._create_model_part(model)
        loaded_nodes = model_part.GetSubModelPart("POINTLOAD_PointLoad_Auto4").Nodes
        KratosMultiphysics.VariableUtils().ApplyFixity(KratosMultiphysics.DISPLACEMENT_Z, True, loaded_nodes)

        max_iterations = 15
        compute_reactions = True
        reform_dofs = False
        move_mesh = True
        strategy = KratosMultiphysics.ResidualBasedNewtonRaphsonStrategy(
            model_part,
            KratosMultiphysics.ResidualBasedIncrementalUpdateStaticScheme(),
            KratosMultiphysics.ResidualCriteria(1.0e-8, 1.0e-6),
            KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(LinearSolversApplication.SparseLUSolver()),
            max_iterations, compute_reactions, reform_dofs, move_mesh)
        strategy.SetEchoLevel(0)
        strategy.Initialize()

        for step, time in enumerate(reference["TIME"]):
            model_part.CloneTimeStep(time)
            strategy.InitializeSolutionStep()
            for node in loaded_nodes:
                deflection = reference["NODE_" + str(node.Id)]["DISPLACEMENT_Z"][step]
                node.SetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_Z, deflection)
                node.Z = node.Z0 + deflection
            self.assertTrue(strategy.SolveSolutionStep(), msg="Time {} did not converge".format(time))
            strategy.FinalizeSolutionStep()

            for node in loaded_nodes:
                load = reference["NODE_" + str(node.Id)]["POINT_LOAD_Z"][step]
                reaction = node.GetSolutionStepValue(KratosMultiphysics.REACTION_Z)
                self.assertAlmostEqual(reaction, load, delta=1.0e-5 * abs(load), msg="Node {} at time {}".format(node.Id, time))

    def test_hinged_cylindrical_panel_arc_length(self):
        """The same curve applying the loads, so the arc-length strategy must pass the limit points"""
        model = KratosMultiphysics.Model()
        model_part, reference = self._create_model_part(model)

        # The arc-length strategy scales the loads of the conditions
        load_model_part = model_part.GetSubModelPart("POINTLOAD_PointLoad_Auto4")
        load_model_part.AddConditions([1, 2, 3])
        reference_load = -14.0
        middle_node = model_part.GetNode(82)
        middle_condition = next(condition for condition in load_model_part.Conditions if condition.GetNodes()[0].Id == middle_node.Id)

        strategy = KratosMultiphysics.ArcLengthStrategy(
            model_part,
            KratosMultiphysics.ResidualBasedIncrementalUpdateStaticScheme(),
            KratosMultiphysics.ResidualCriteria(1.0e-6, 1.0e-6),
            KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(LinearSolversApplication.SparseLUSolver()),
            KratosMultiphysics.Parameters("""{
                "max_iteration"             : 30,
                "compute_reactions"         : true,
                "reform_dofs_at_each_step"  : false,
                "move_mesh_flag"            : true,
                "desired_iterations"        : 4,
                "max_radius_factor"         : 2.0,
                "min_radius_factor"         : 0.01,
                "loads_sub_model_part_list" : ["POINTLOAD_PointLoad_Auto4"],
                "loads_variable_list"       : ["POINT_LOAD"]
            }"""))
        strategy.SetEchoLevel(0)
        strategy.Initialize()

        # Reference load as a function of the deflection, which increases along the whole curve
        reference_curve = KratosMultiphysics.PiecewiseLinearTable()
        reference_curve.AddRow(0.0, 0.0)
        for deflection, load in zip(reference["NODE_82"]["DISPLACEMENT_Z"], reference["NODE_82"]["POINT_LOAD_Z"]):
            reference_curve.AddRow(-deflection, load)
        final_deflection = -reference["NODE_82"]["DISPLACEMENT_Z"][-1]

        for step in range(1, 101):
            model_part.CloneTimeStep(float(step))
            for condition in load_model_part.Conditions:
                condition.SetValue(StructuralMechanicsApplication.POINT_LOAD, KratosMultiphysics.Array3([0.0, 0.0, reference_load]))
            strategy.InitializeSolutionStep()
            strategy.Predict()
            self.assertTrue(strategy.SolveSolutionStep(), msg="Step {} did not converge".format(step))
            strategy.FinalizeSolutionStep()

            deflection = -middle_node.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_Z)
            if deflection > final_deflection:
                break
            load = middle_condition.GetValue(StructuralMechanicsApplication.POINT_LOAD)[2]
            self.assertAlmostEqual(load, reference_curve.GetValue(deflection), delta=0.1, msg="Deflection {}".format(deflection))

        # The limit points are at deflections of 10.8 and 19.6 mm
        self.assertGreater(deflection, final_deflection)

if __name__ == '__main__':
    KratosUnittest.main()
