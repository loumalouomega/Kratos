"""Tests for SandboxAnalysis / SandboxSolver (ProjectParameters.json) and SandboxBatchEvaluator."""

import json
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.SandboxApplication as Sandbox
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.problem import create_unit_square_mesh
from KratosMultiphysics.SandboxApplication.sandbox_analysis import SandboxAnalysis


def _has_fenicsx():
    try:
        import basix.ufl  # noqa: F401
        import ffcx  # noqa: F401
        import ufl  # noqa: F401
        return True
    except ImportError:
        return False


class TestSandboxAnalysisAndBatch(KratosUnittest.TestCase):

    @KratosUnittest.skipUnless(_has_fenicsx(), "FEniCSx packages not installed")
    def test_project_parameters_sandbox_analysis_stage(self):
        import basix.ufl
        import ufl

        # Steady Poisson with exact linear solution u(x, y) = 2x + 3y + 1 driven via ProjectParameters.json
        mesh = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
        V = ufl.FunctionSpace(mesh, basix.ufl.element("Lagrange", "triangle", 1))
        u, v = ufl.Coefficient(V), ufl.TestFunction(V)
        k_c = ufl.Constant(mesh)
        F = k_c * ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx

        form = SandboxForm(
            F,
            unknown=u,
            variables={u: KM.TEMPERATURE},
            constants={k_c: ("Properties", KM.CONDUCTIVITY)},
            name="analysis_stage_poisson",
        )
        form.compile()

        params_dict = {
            "problem_data": {
                "problem_name": "sandbox_stage_test",
                "parallel_type": "OpenMP",
                "echo_level": 0,
                "start_time": 0.0,
                "end_time": 1.0,
            },
            "solver_settings": {
                "solver_type": "sandbox",
                "model_part_name": "ThermalDomain",
                "domain_size": 2,
                "echo_level": 0,
                "buffer_size": 2,
                "time_stepping": {"time_step": 1.0},
                "model_import_settings": {"input_type": "use_input_model_part"},
                "variables": ["TEMPERATURE"],
                "dofs": ["TEMPERATURE"],
                "max_iteration": 5,
            },
            "processes": {
                "constraints_process_list": [
                    {
                        "python_module": "assign_scalar_variable_process",
                        "kratos_module": "KratosMultiphysics",
                        "Parameters": {
                            "model_part_name": "ThermalDomain.Boundary",
                            "variable_name": "TEMPERATURE",
                            "constrained": True,
                            "value": "2.0*x + 3.0*y + 1.0",
                        },
                    }
                ],
                "loads_process_list": [],
                "list_other_processes": [],
            },
            "output_processes": {},
        }

        model = KM.Model()
        params = KM.Parameters(json.dumps(params_dict))

        class _PrebuiltMeshAnalysis(SandboxAnalysis):
            def _PrepareModelPart(self):
                mp = self.model["ThermalDomain"]
                props = mp.GetProperties()[1]
                props.SetValue(KM.CONDUCTIVITY, 2.0)
                create_unit_square_mesh(mp, 5, 5, "Triangle2D3", form.element_name, props)
                bdry = mp.CreateSubModelPart("Boundary")
                for n in mp.Nodes:
                    if (
                        abs(n.X0) < 1e-12
                        or abs(n.X0 - 1.0) < 1e-12
                        or abs(n.Y0) < 1e-12
                        or abs(n.Y0 - 1.0) < 1e-12
                    ):
                        bdry.AddNode(n, 0)
                super()._PrepareModelPart()

        analysis = _PrebuiltMeshAnalysis(model, params, sandbox_form=form)
        analysis.Run()

        mp = model["ThermalDomain"]
        for node in mp.Nodes:
            u_ex = 2.0 * node.X0 + 3.0 * node.Y0 + 1.0
            self.assertAlmostEqual(node.GetSolutionStepValue(KM.TEMPERATURE), u_ex, places=10)

        # Also verify Python-bound SandboxBatchEvaluator matches single-element CalculateLocalSystem
        count, lhs_flat, rhs_flat = Sandbox.evaluate_cell_batch(mp, form.bundle, 16)
        self.assertEqual(count, len(mp.Elements))
        ndof = form.bundle.num_dofs
        lhs_arr = np.array(lhs_flat).reshape(count, ndof, ndof)
        rhs_arr = np.array(rhs_flat).reshape(count, ndof)
        lhs_m = KM.Matrix()
        rhs_v = KM.Vector()
        for idx, elem in enumerate(mp.Elements):
            elem.CalculateLocalSystem(lhs_m, rhs_v, mp.ProcessInfo)
            np.testing.assert_allclose(lhs_arr[idx], np.array(lhs_m), atol=1e-12)
            np.testing.assert_allclose(rhs_arr[idx], np.array(rhs_v), atol=1e-12)


if __name__ == "__main__":
    KratosUnittest.main()
