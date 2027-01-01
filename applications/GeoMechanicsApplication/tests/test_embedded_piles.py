import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.StructuralMechanicsApplication import embedded_beam_process

import test_solid_law_adapter
from test_solid_law_adapter import has_laws


@KratosUnittest.skipUnless(has_laws, "Missing ConstitutiveLawsApplication or LinearSolversApplication")
class TestEmbeddedPiles(KratosUnittest.TestCase):

    def _run(self, with_piles):
        """Raft of 8 x 1 m in plane strain, in a saturated ground with consolidation. The piles are installed after the first load, and then the load is doubled. The symmetric half of the model. kPa, m, s"""
        xs, ys = np.concatenate([np.linspace(0.0, 6.0, 7), [8.0, 11.0, 15.0, 20.0]]), np.concatenate([[-20.0, -17.0, -14.0], np.linspace(-12.0, 1.0, 14)])
        model = KM.Model()
        elastic = {"YOUNG_MODULUS" : 1.0e4, "POISSON_RATIO" : 0.3}
        model_part, nodes = test_solid_law_adapter._create_model(model, xs, ys, elastic, "LinearElastic3DLaw", "{}", [0.0] * 4, 1.0e-11, variables=(KM.ROTATION, KM.REACTION_MOMENT, KM.ANGULAR_VELOCITY, KM.ANGULAR_ACCELERATION))
        # The raft is the first row, up to x = 4. The other elements over the ground do not exist
        raft_properties = model_part.CreateNewProperties(2)
        ground_properties = model_part.GetProperties(1)
        for name in ("DENSITY_SOLID", "DENSITY_WATER", "POROSITY", "BULK_MODULUS_SOLID", "BULK_MODULUS_FLUID", "DYNAMIC_VISCOSITY", "BIOT_COEFFICIENT", "PERMEABILITY_XX", "PERMEABILITY_YY", "PERMEABILITY_XY", "SATURATED_SATURATION", "RETENTION_LAW", "GEO_DRAINAGE_TYPE", "POISSON_RATIO"):
            variable = KM.KratosGlobals.GetVariable(name)
            raft_properties[variable] = ground_properties[variable]
        raft_properties[KM.YOUNG_MODULUS] = 3.0e7
        raft_properties[KM.CONSTITUTIVE_LAW] = ground_properties[KM.CONSTITUTIVE_LAW]
        raft, ground = model_part.CreateSubModelPart("Raft"), model_part.CreateSubModelPart("Ground")
        for element in model_part.Elements:
            centre = element.GetGeometry().Center()
            if centre.Y < 0.0: part = ground
            elif centre.X < 4.0:
                part = raft
                element.Properties = raft_properties
            else:
                element.Set(KM.TO_ERASE, True)
                continue
            part.AddNodes([node.Id for node in element.GetNodes()])
            part.AddElements([element.Id])
        model_part.RemoveElementsFromAllLevels(KM.TO_ERASE)
        used = {node.Id for part in (raft, ground) for node in part.Nodes}
        for node in model_part.Nodes:
            if node.Id not in used: node.Set(KM.TO_ERASE, True)
        model_part.RemoveNodesFromAllLevels(KM.TO_ERASE)
        for node in model_part.Nodes:
            if node.X in (0.0, 20.0): node.Fix(KM.DISPLACEMENT_X)
            if node.Y == -20.0: node.Fix(KM.DISPLACEMENT_Y)
            node.Fix(KM.DISPLACEMENT_Z)
            if node.Y >= 0.0: node.Fix(KM.WATER_PRESSURE)
        top = sorted((node for node in raft.Nodes if node.Y == 1.0), key=lambda node: node.X)
        weights = [1.0 / 6.0] + [4.0 / 6.0, 2.0 / 6.0] * (len(top) // 2)
        weights[-1] = 1.0 / 6.0
        for node in top: model_part.CreateNewCondition("PointLoadCondition2D1N", node.Id, [node.Id], ground_properties)

        processes = []
        if with_piles:
            for i, x in enumerate((1.3, 3.1)):
                parameters = KM.Parameters("""{
                    "host_model_part_name" : "soil.Ground",
                    "cap_model_part_name"  : "soil.Raft",
                    "number_of_elements"   : 22,
                    "installation_time"    : 2.0,
                    "material" : {"constitutive_law" : {"name" : "TimoshenkoBeamElasticConstitutiveLaw"},
                                  "Variables" : {"YOUNG_MODULUS" : 3.0e7, "POISSON_RATIO" : 0.0, "DENSITY" : 0.0, "CROSS_AREA" : 0.2, "I33" : 0.005, "AREA_EFFECTIVE_Y" : 0.18}},
                    "shaft"    : {"constitutive_law" : {"name" : "PileShaftInterface2DLaw"}, "Variables" : {"PILE_SHAFT_AXIAL_STIFFNESS" : 2.0e4, "PILE_SHAFT_LATERAL_STIFFNESS" : 2.0e4, "PILE_SHAFT_AXIAL_STRENGTH" : 20.0}},
                    "tip"      : {"constitutive_law" : {"name" : "PileTipInterface2DLaw"}, "Variables" : {"PILE_TIP_STIFFNESS" : 2.0e4, "PILE_TIP_STRENGTH" : 100.0}}
                }""")
                parameters.AddString("beam_model_part_name", "soil.Pile" + str(i + 1))
                parameters.AddValue("points", KM.Parameters('{"points" : [[%g, 0.5], [%g, -10.5]]}' % (x, x))["points"])
                process = embedded_beam_process.EmbeddedBeamProcess(model, parameters)
                process.ExecuteInitialize()
                processes.append(process)

        strategy = test_solid_law_adapter._create_strategy(model_part)
        # The installation changes the constraints
        strategy.SetReformDofSetAtEachStepFlag(True)
        results = []
        time = 0.0
        for load, duration in ((50.0, 1.0), (50.0, 1.0), (100.0, 1.0), (100.0, 1.0e7)):
            time += duration
            def update():
                for node, weight in zip(top, weights): node.SetSolutionStepValue(SMA.POINT_LOAD_Y, -load * weight)
                for process in processes: process.ExecuteInitializeSolutionStep()
            self.assertTrue(test_solid_law_adapter._solve(model_part, strategy, time, update))
            results.append((top[0].GetSolutionStepValue(KM.DISPLACEMENT_Y), [process.GetShaftForces()[:, 0].sum() * 0.5 - process.GetTipForce() for process in processes], [process.GetShaftForces()[:, 0] for process in processes]))
        return results

    def test_piled_raft(self):
        raft, piled = self._run(False), self._run(True)
        # Without piles, and with them until the installation, it is the same
        for i in range(2): self.assertAlmostEqual(piled[i][0] / raft[i][0], 1.0, 7)
        for forces in piled[1][2]: np.testing.assert_allclose(forces, 0.0)
        # Then the piles take a part of the load and reduce the settlement
        increments = [results[3][0] - results[1][0] for results in (raft, piled)]
        loads = -np.array(piled[3][1])
        self.assertLess(increments[1] / increments[0], 0.6)
        self.assertGreater(min(loads), 0.0)
        # The total load of this half is 400 kN. The ground under the raft consolidates, so the load goes to the piles with time
        self.assertLess(loads.sum(), 400.0)
        self.assertGreater(loads.sum(), 1.3 * -sum(piled[2][1]))
        for forces in piled[3][2]:
            self.assertLess(np.abs(forces).max(), 20.0 * (1.0 + 1.0e-9))
            self.assertAlmostEqual(forces[-1] / -20.0, 1.0, 9)


if __name__ == '__main__':
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    KratosUnittest.main()
