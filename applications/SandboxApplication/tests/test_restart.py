"""Phase 6 tests: serialization / restart of ModelPart with SandboxElement and SandboxCondition."""

import os
import tempfile

import KratosMultiphysics as KM
import KratosMultiphysics.SandboxApplication as Sandbox
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.geometry_maps import GEOMETRY_SPECS
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
    create_unit_square_mesh,
)
from test_neumann_robin import _create_boundary_conditions_on_plane


def _has_fenicsx():
    try:
        import basix.ufl  # noqa: F401
        import ffcx  # noqa: F401
        import ufl  # noqa: F401
        return True
    except ImportError:
        return False


class TestSerializationAndRestart(KratosUnittest.TestCase):

    @KratosUnittest.skipUnless(_has_fenicsx(), "FEniCSx packages not installed")
    def test_file_serializer_restart_with_elements_and_conditions(self):
        import basix.ufl
        import ufl

        spec = GEOMETRY_SPECS["Triangle2D3"]
        mesh = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
        V = ufl.FunctionSpace(mesh, basix.ufl.element("Lagrange", "triangle", 1))
        u = ufl.Coefficient(V)
        v = ufl.TestFunction(V)
        g_c = ufl.Constant(mesh)
        F = ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx - g_c * v * ufl.ds(1)

        # 1. Build and solve original problem: u(x,y) = 2x + 1, du/dn = 2 on x=1
        model1 = KM.Model()
        mp1 = model1.CreateModelPart("RestartOrig")
        mp1.AddNodalSolutionStepVariable(KM.TEMPERATURE)
        props1 = mp1.GetProperties()[1]
        props1.SetValue(KM.HEAT_FLUX, 2.0)

        form1 = SandboxForm(
            F,
            unknown=u,
            variables={u: KM.TEMPERATURE},
            constants={g_c: ("Properties", KM.HEAT_FLUX)},
            name="restart_poisson_neumann",
        )
        form1.compile()
        create_unit_square_mesh(mp1, 4, 4, "Triangle2D3", form1.element_name, props1)
        sub_neu = _create_boundary_conditions_on_plane(
            mp1, "NeumannRight", spec, props1, lambda n: abs(n.X0 - 1.0) < 1e-12
        )
        form1.register(mp1, properties=props1, boundary_sub_model_parts={1: sub_neu})

        KM.VariableUtils().AddDof(KM.TEMPERATURE, mp1)
        for node in mp1.Nodes:
            if abs(node.X0) < 1e-12:
                node.Fix(KM.TEMPERATURE)
                node.SetSolutionStepValue(KM.TEMPERATURE, 1.0)

        create_newton_raphson_strategy(mp1, max_iterations=5).Solve()
        ref_vals = {n.Id: n.GetSolutionStepValue(KM.TEMPERATURE) for n in mp1.Nodes}

        # 2. Save ModelPart to disk via FileSerializer
        with tempfile.TemporaryDirectory() as tmpdir:
            rest_base = os.path.join(tmpdir, "sandbox_restart")
            serializer_save = KM.FileSerializer(rest_base, KM.SerializerTraceType.SERIALIZER_NO_TRACE)
            serializer_save.Save("ModelPart", mp1)
            del serializer_save

            # 3. Simulate a fresh process: clear KernelRegistry, then re-register a dummy
            #    bundle first so our re-compiled form gets a DIFFERENT kernel_id, proving
            #    that load() resolves via SANDBOX_KERNEL_KEY!
            old_id = form1.kernel_id
            old_key = form1.bundle.key
            Sandbox.KernelRegistry.clear()

            dummy = Sandbox.SandboxKernelBundle()
            dummy.key = "dummy_offset_bundle"
            dummy.geometry_name = "Triangle2D3"
            dummy.num_nodes = 3
            dummy.num_dofs = 3
            Sandbox.KernelRegistry.register(dummy)

            form2 = SandboxForm(
                F,
                unknown=u,
                variables={u: KM.TEMPERATURE},
                constants={g_c: ("Properties", KM.HEAT_FLUX)},
                name="restart_poisson_neumann",
            )
            new_id = form2.compile()
            self.assertEqual(form2.bundle.key, old_key)
            self.assertNotEqual(new_id, old_id)

            # 4. Load ModelPart into a brand new Model
            model2 = KM.Model()
            mp2 = model2.CreateModelPart("RestartOrig")
            serializer_load = KM.FileSerializer(rest_base, KM.SerializerTraceType.SERIALIZER_NO_TRACE)
            serializer_load.Load("ModelPart", mp2)
            del serializer_load

            self.assertEqual(len(mp2.Elements), len(mp1.Elements))
            self.assertEqual(len(mp2.Conditions), len(mp1.Conditions))

            # Reset interior solution and re-solve on the loaded ModelPart
            for node in mp2.Nodes:
                if not node.IsFixed(KM.TEMPERATURE):
                    node.SetSolutionStepValue(KM.TEMPERATURE, 0.0)

            create_newton_raphson_strategy(mp2, max_iterations=5).Solve()
            for node in mp2.Nodes:
                self.assertAlmostEqual(
                    node.GetSolutionStepValue(KM.TEMPERATURE), ref_vals[node.Id], places=10
                )


if __name__ == "__main__":
    KratosUnittest.main()
