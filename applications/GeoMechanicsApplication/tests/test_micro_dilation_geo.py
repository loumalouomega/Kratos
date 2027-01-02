import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.GeoMechanicsApplication.geomechanics_U_Pw_solver import UPwSolver
from KratosMultiphysics.StructuralMechanicsApplication.micro_dilation_process import MicroDilationProcess
from KratosMultiphysics.kratos_utilities import CheckIfApplicationsAvailable
from test_thermo_hydro_mechanics import _Problem


class _Solver(UPwSolver):
    """With a model part that is already built"""
    def import_constitutive_laws(self):
        return True


@KratosUnittest.skipUnless(CheckIfApplicationsAvailable("LinearSolversApplication"), "Missing LinearSolversApplication")
class TestMicroDilationWithWater(KratosUnittest.TestCase):
    """MicroDilationElement with the U-Pw elements, which have their own law and the pressure of the water"""
    length, coefficient, edge = 2.0, 4.0e6, 1.0e-3

    def _create(self, divisions, mapping, coefficient):
        variables = [f"{prefix}NONLOCAL_{name}" for name in ("VARIABLE", "MULTIPLIER") for prefix in ("", "REACTION_")]
        problem = _Problem(divisions, mapping, "SmallStrainUPwDiffOrderElement",
            {"solver_type" : "U_Pw", "compute_reactions" : True, "auxiliary_variables_list" : variables, "linear_solver_settings" : {"solver_type" : "LinearSolversApplication.sparse_lu"}}, _Solver, PERMEABILITY_XX=1.0e-30, PERMEABILITY_YY=1.0e-30)
        problem.solver.PrepareModelPart()
        problem.solver.AddDofs()
        settings = KM.Parameters("""{"model_part_name" : "soil.domain", "penalty" : 1.0e6, "reset_displacements" : true}""")
        settings.AddDouble("gradient_coefficient", coefficient)
        MicroDilationProcess(problem.model, settings.Clone()).ExecuteInitialize()
        problem.solver.Initialize()
        return problem, settings

    def _solve_layer(self, stages):
        """Without lateral strain and drained. The volumetric strain is fixed in its faces"""
        problem, settings = self._create((1, 20), lambda x, y: (0.1 * x, self.length * y), self.coefficient)
        problem.Fix(KM.DISPLACEMENT_X)
        problem.Fix(KM.DISPLACEMENT_Y, lambda i, j: j == 0)
        problem.Fix(KM.WATER_PRESSURE)
        corners = lambda i, j: j in (0, 40) and i != 1
        problem.Fix(SMA.NONLOCAL_VARIABLE, corners)
        for stage in range(stages):
            if stage > 0:
                # As a new stage of the analysis: the displacements start from zero, and the elements keep their stresses
                KM.VariableUtils().SetHistoricalVariableToZero(KM.DISPLACEMENT, problem.model_part.Nodes)
                MicroDilationProcess(problem.model, settings.Clone()).ExecuteInitialize()
                problem.solver.Initialize()
            problem.Step(1.0, lambda: problem.Fix(SMA.NONLOCAL_VARIABLE, corners, self.edge / stages))
        return problem

    def test_drained_layer(self):
        """M chi - c chi'' = 0 with chi fixed in the faces: chi = edge cosh(k s) / cosh(k L / 2), and the same with the load in two stages"""
        modulus = 50.0e6 * 0.75 / (1.25 * 0.5)
        k = math.sqrt(modulus / self.coefficient)
        for stages in (1, 2):
            problem = self._solve_layer(stages)
            self.assertTrue(all(element.Id in [e.Id for e in problem.solver.GetComputingModelPart().Elements] for element in problem.model_part.Elements))
            for index, node in problem.nodes.items():
                if node.HasDofFor(SMA.NONLOCAL_VARIABLE):
                    exact = self.edge * math.cosh(k * (node.Y - 0.5 * self.length)) / math.cosh(0.5 * k * self.length)
                    self.assertLess(abs(node.GetSolutionStepValue(SMA.NONLOCAL_VARIABLE) + node.GetValue(SMA.NONLOCAL_VARIABLE) - exact), 5.0e-3 * self.edge)

    def _solve_footing(self, is_drained, coefficient):
        """Force of a rigid strip that goes down 1 mm in a square of ground"""
        problem, _ = self._create((8, 8), lambda x, y: (x, y), coefficient)
        problem.Fix(KM.DISPLACEMENT_X, lambda i, j: i in (0, 16) or j == 0)
        problem.Fix(KM.DISPLACEMENT_Y, lambda i, j: j == 0 or (j == 16 and i <= 8))
        if is_drained: problem.Fix(KM.WATER_PRESSURE)
        problem.Step(1.0, lambda: problem.Fix(KM.DISPLACEMENT_Y, lambda i, j: j == 16 and i <= 8, -1.0e-3))
        return sum(problem.Get(KM.REACTION_Y, i, 16) for i in range(9))

    def test_undrained(self):
        """The water does not let the volume change, so the regularisation does not act"""
        changes = [self._solve_footing(is_drained, self.coefficient) / self._solve_footing(is_drained, 0.0) - 1.0 for is_drained in (True, False)]

        self.assertGreater(changes[0], 0.05)
        self.assertLess(abs(changes[1]), 0.1 * changes[0])


if __name__ == "__main__":
    KratosUnittest.main()
