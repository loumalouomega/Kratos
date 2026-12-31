import json

import KratosMultiphysics
import KratosMultiphysics.StructuralMechanicsApplication as StructuralMechanicsApplication
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as kratos_utilities

if kratos_utilities.CheckIfApplicationsAvailable("LinearSolversApplication"):
    import KratosMultiphysics.LinearSolversApplication as LinearSolversApplication

@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestSprismPan(KratosUnittest.TestCase):

    def test_hinged_cylindrical_panel(self):
        """Hinged cylindrical panel with a central point load (F.G. Flores, CMAME 266, 2013, section 4.7, thickness 12.7 mm)

        The load has a limit point and a snap-through, so the deflection of the loaded nodes is prescribed. The
        reactions must be the loads of the reference curve, which was calculated applying the loads.
        """
        with KratosUnittest.WorkFolderScope(".", __file__):
            with open("sprism_test/pan_test_results.json") as reference_file:
                reference = json.load(reference_file)

            model = KratosMultiphysics.Model()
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

        loaded_nodes = model_part.GetSubModelPart("POINTLOAD_PointLoad_Auto4").Nodes
        KratosMultiphysics.VariableUtils().ApplyFixity(KratosMultiphysics.DISPLACEMENT_Z, True, loaded_nodes)

        StructuralMechanicsApplication.PrismNeighboursProcess(model_part).Execute()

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

if __name__ == '__main__':
    KratosUnittest.main()
