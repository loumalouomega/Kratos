import KratosMultiphysics as KM
import KratosMultiphysics.SandboxApplication as Sandbox
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as KratosUtils

if KratosUtils.CheckIfApplicationsAvailable("ConvectionDiffusionApplication"):
    import KratosMultiphysics.ConvectionDiffusionApplication as ConvDiff


def _build_unit_square_tri_mesh(model_part, nx, ny, element_name, properties):
    node_id = 1
    grid = {}
    for j in range(ny + 1):
        y = j / ny
        for i in range(nx + 1):
            x = i / nx
            model_part.CreateNewNode(node_id, x, y, 0.0)
            grid[(i, j)] = node_id
            node_id += 1

    elem_id = 1
    for j in range(ny):
        for i in range(nx):
            n00 = grid[(i, j)]
            n10 = grid[(i + 1, j)]
            n11 = grid[(i + 1, j + 1)]
            n01 = grid[(i, j + 1)]
            model_part.CreateNewElement(element_name, elem_id, [n00, n10, n11], properties)
            elem_id += 1
            model_part.CreateNewElement(element_name, elem_id, [n00, n11, n01], properties)
            elem_id += 1


def _solve_static(model_part):
    linear_solver = KM.SkylineLUFactorizationSolver()
    builder_and_solver = KM.ResidualBasedBlockBuilderAndSolver(linear_solver)
    scheme = KM.ResidualBasedIncrementalUpdateStaticScheme()
    convergence_criteria = KM.ResidualCriteria(1e-12, 1e-14)
    convergence_criteria.SetEchoLevel(0)
    strategy = KM.ResidualBasedNewtonRaphsonStrategy(
        model_part, scheme, convergence_criteria, builder_and_solver,
        10, False, True, False
    )
    strategy.SetEchoLevel(0)
    strategy.Initialize()
    strategy.Check()
    strategy.Solve()


class TestCompareLaplacian(KratosUnittest.TestCase):

    @KratosUnittest.skipIfApplicationsNotAvailable("ConvectionDiffusionApplication")
    def test_sandbox_poisson_matches_laplacian_element(self):
        nx, ny = 8, 8
        k_val = 2.5
        f_val = 7.0

        # 1. Reference solve with ConvectionDiffusionApplication's LaplacianElement2D3N
        ref_model = KM.Model()
        ref_mp = ref_model.CreateModelPart("RefLaplacian")
        ref_mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
        ref_mp.AddNodalSolutionStepVariable(KM.CONDUCTIVITY)
        ref_mp.AddNodalSolutionStepVariable(KM.HEAT_FLUX)

        settings = KM.ConvectionDiffusionSettings()
        settings.SetUnknownVariable(KM.TEMPERATURE)
        settings.SetDiffusionVariable(KM.CONDUCTIVITY)
        settings.SetVolumeSourceVariable(KM.HEAT_FLUX)
        ref_mp.ProcessInfo[KM.CONVECTION_DIFFUSION_SETTINGS] = settings

        ref_props = ref_mp.GetProperties()[1]
        _build_unit_square_tri_mesh(ref_mp, nx, ny, "LaplacianElement2D3N", ref_props)
        KM.VariableUtils().AddDof(KM.TEMPERATURE, ref_mp)
        for node in ref_mp.Nodes:
            node.SetSolutionStepValue(KM.CONDUCTIVITY, k_val)
            node.SetSolutionStepValue(KM.HEAT_FLUX, f_val)
            if node.X in (0.0, 1.0) or node.Y in (0.0, 1.0):
                node.Fix(KM.TEMPERATURE)
                node.SetSolutionStepValue(KM.TEMPERATURE, node.X + 2.0 * node.Y)
        _solve_static(ref_mp)

        # 2. SandboxElement2D3N with built-in hand-written C P1 Poisson kernel (no FEniCS!)
        sb_model = KM.Model()
        sb_mp = sb_model.CreateModelPart("SandboxPoisson")
        sb_mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)

        bundle = Sandbox.SandboxKernelBundle()
        bundle.key = "py_test_builtin_poisson_2d3n"
        bundle.geometry_name = "Triangle2D3"
        bundle.num_nodes = 3
        bundle.num_dofs = 3
        bundle.add_dof_variable(KM.TEMPERATURE)
        bundle.geom_basix_to_kratos = [0, 1, 2]
        bundle.ufc_to_kratos_dof = [0, 1, 2]
        import KratosSandboxApplication
        bundle.set_cell_residual_ptr(KratosSandboxApplication._builtin_poisson_2d3n_residual_ptr())
        bundle.set_cell_jacobian_ptr(KratosSandboxApplication._builtin_poisson_2d3n_jacobian_ptr())

        u_block = Sandbox.SandboxCoeffBlock()
        u_block.add_variable(KM.TEMPERATURE)
        u_block.basix_to_kratos = [0, 1, 2]
        u_bind = Sandbox.SandboxCoeffBinding()
        u_bind.source = Sandbox.SandboxCoeffSource.NodalHistorical
        u_bind.buffer_step = 0
        u_bind.w_offset = 0
        u_bind.add_block(u_block)

        k_bind = Sandbox.SandboxConstBinding()
        k_bind.source = Sandbox.SandboxConstSource.Properties
        k_bind.set_double_variable(KM.CONDUCTIVITY)
        k_bind.c_offset = 0

        f_bind = Sandbox.SandboxConstBinding()
        f_bind.source = Sandbox.SandboxConstSource.Properties
        f_bind.set_double_variable(KM.HEAT_FLUX)
        f_bind.c_offset = 1

        res_spec = Sandbox.SandboxKernelInputSpec()
        res_spec.num_w = 3
        res_spec.num_c = 2
        res_spec.add_coeff(u_bind)
        res_spec.add_const(k_bind)
        res_spec.add_const(f_bind)
        bundle.cell_residual_inputs = res_spec

        jac_spec = Sandbox.SandboxKernelInputSpec()
        jac_spec.num_w = 0
        jac_spec.num_c = 1
        jac_spec.add_const(k_bind)
        bundle.cell_jacobian_inputs = jac_spec

        kernel_id = Sandbox.KernelRegistry.register(bundle)

        sb_props = sb_mp.GetProperties()[1]
        sb_props.SetValue(Sandbox.SANDBOX_KERNEL_ID, kernel_id)
        sb_props.SetValue(Sandbox.SANDBOX_KERNEL_KEY, bundle.key)
        sb_props.SetValue(KM.CONDUCTIVITY, k_val)
        sb_props.SetValue(KM.HEAT_FLUX, f_val)

        _build_unit_square_tri_mesh(sb_mp, nx, ny, "SandboxElement2D3N", sb_props)
        KM.VariableUtils().AddDof(KM.TEMPERATURE, sb_mp)
        for node in sb_mp.Nodes:
            if node.X in (0.0, 1.0) or node.Y in (0.0, 1.0):
                node.Fix(KM.TEMPERATURE)
                node.SetSolutionStepValue(KM.TEMPERATURE, node.X + 2.0 * node.Y)
        _solve_static(sb_mp)

        max_diff = 0.0
        for ref_node, sb_node in zip(ref_mp.Nodes, sb_mp.Nodes):
            diff = abs(
                ref_node.GetSolutionStepValue(KM.TEMPERATURE)
                - sb_node.GetSolutionStepValue(KM.TEMPERATURE)
            )
            max_diff = max(max_diff, diff)
        self.assertLess(max_diff, 1e-10)


if __name__ == "__main__":
    KratosUnittest.main()
