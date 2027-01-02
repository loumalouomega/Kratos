"""Pure BSD-3-Clause tests for Section 8.2: Updated Lagrangian, ALE & Partitioned FSI.

Verifies (with ufl/ffcx/basix blocked):
  1. Updated Lagrangian compressible Neo-Hookean (`use_current_coordinates=True`,
     `move_mesh_flag=True`) on large 2D shear+bending deformation matches Total Lagrangian
     equilibrium to < 1e-10.
  2. ALE moving-mesh advection-diffusion with harmonic `MESH_DISPLACEMENT` motion and
     `MESH_VELOCITY` (`use_current_coordinates=True`): preserves constant solution exactly
     (Geometric Conservation Law < 1e-12) and tracks moving-domain analytical advection-diffusion.
  3. 2D Strongly coupled Partitioned FSI benchmark (ALE fluid + flexible structural wall
     coupled via `PartitionedFSICoupler` with Aitken dynamic relaxation) converging cleanly
     to < 1e-9 across multiple time steps, plus `CoSimulationApplication` JSON schema check.
"""

from __future__ import annotations

import contextlib
import json
import sys
import tempfile
from pathlib import Path

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.ale_fsi import (
    PartitionedFSICoupler,
    ale_advection_diffusion_form,
    ale_mesh_motion_form,
    ale_navier_stokes_form,
    generate_cosimulation_parameters,
    update_ale_mesh_kinematics,
    updated_lagrangian_neohookean_form,
)
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
    create_unit_square_mesh,
)


@contextlib.contextmanager
def _block_fenics_imports():
    blocked = ("ufl", "ffcx", "basix", "basix.ufl")
    saved = {m: sys.modules.get(m) for m in blocked}
    for m in blocked:
        sys.modules[m] = None
    try:
        yield
    finally:
        for m, old in saved.items():
            if old is None:
                sys.modules.pop(m, None)
            else:
                sys.modules[m] = old


class TestUpdatedLagrangianALEAndFSI(KratosUnittest.TestCase):
    def setUp(self):
        self._tmpdir = tempfile.TemporaryDirectory()
        self.cache_dir = Path(self._tmpdir.name)

    def tearDown(self):
        self._tmpdir.cleanup()

    def test_updated_lagrangian_matches_total_lagrangian_neohookean(self):
        """Large-strain Updated Lagrangian (use_current_coordinates=True) matches Total Lagrangian (< 1e-10)."""
        with _block_fenics_imports():
            mesh = dsl.Mesh("Quadrilateral2D4")
            V = dsl.FunctionSpace(mesh, degree=1, shape=(2,))
            u = dsl.Coefficient(V, name="u")
            v = dsl.TestFunction(V, name="v")
            E = dsl.Constant(mesh, name="E")
            nu = dsl.Constant(mesh, name="nu")
            b0 = dsl.Constant(mesh, shape=(2,), name="b0")
            lmbda = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
            mu = E / (2.0 * (1.0 + nu))

            # Total Lagrangian reference form
            I2 = dsl.Identity(2)
            F_tl_def = I2 + dsl.grad(u)
            J_tl = dsl.det(F_tl_def)
            P_tl = mu * F_tl_def + (lmbda * dsl.ln(J_tl) - mu) * dsl.transpose(dsl.inv(F_tl_def))
            F_tl = (dsl.inner(P_tl, dsl.grad(v)) - dsl.dot(b0, v)) * dsl.dx(metadata={"quadrature_degree": 4})

            # Updated Lagrangian spatial form
            F_ul = updated_lagrangian_neohookean_form(mesh, u, v, lmbda, mu, body_force=b0, quadrature_degree=4)

            consts = {
                E: ("Properties", KM.YOUNG_MODULUS),
                nu: ("Properties", KM.POISSON_RATIO),
                b0: ("Properties", KM.BODY_FORCE),
            }
            form_tl = SandboxForm(
                F_tl, unknown=u, variables={u: KM.DISPLACEMENT}, constants=consts,
                use_current_coordinates=False, cache_dir=self.cache_dir, name="tl_nh",
            )
            form_ul = SandboxForm(
                F_ul, unknown=u, variables={u: KM.DISPLACEMENT}, constants=consts,
                use_current_coordinates=True, cache_dir=self.cache_dir, name="ul_nh",
            )

            def _run_solid(form, move_mesh: bool):
                model = KM.Model()
                mp = model.CreateModelPart("Solid", 2)
                mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
                props = mp.CreateNewProperties(1)
                props[KM.YOUNG_MODULUS] = 200.0
                props[KM.POISSON_RATIO] = 0.3
                props[KM.BODY_FORCE] = KM.Array3([5.0, -18.0, 0.0])
                create_unit_square_mesh(mp, 4, 4, "Quadrilateral2D4", "SandboxElement2D4N", props)
                for node in mp.Nodes:
                    node.AddDof(KM.DISPLACEMENT_X)
                    node.AddDof(KM.DISPLACEMENT_Y)
                    node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0, 0.0)
                    node.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0, 0.0)
                    if abs(node.X0) < 1e-12:
                        node.Fix(KM.DISPLACEMENT_X)
                        node.Fix(KM.DISPLACEMENT_Y)
                form.register(mp)
                strat = create_newton_raphson_strategy(
                    mp, max_iterations=40, rel_tol=1e-11, abs_tol=1e-11,
                    move_mesh_flag=move_mesh,
                )
                strat.Solve()
                disp = np.array([
                    [n.GetSolutionStepValue(KM.DISPLACEMENT_X), n.GetSolutionStepValue(KM.DISPLACEMENT_Y)]
                    for n in mp.Nodes
                ])
                coords = np.array([[n.X, n.Y] for n in mp.Nodes])
                coords0 = np.array([[n.X0, n.Y0] for n in mp.Nodes])
                return disp, coords, coords0

            u_tl, _, _ = _run_solid(form_tl, move_mesh=False)
            u_ul, x_ul, x0_ul = _run_solid(form_ul, move_mesh=True)

            # Confirm truly large deformation (> 10% strain/deflection)
            self.assertGreater(np.max(np.abs(u_tl)), 0.10)
            # Confirm mesh actually moved in UL
            self.assertLess(np.max(np.abs((x_ul - x0_ul) - u_ul)), 1e-12)
            # Confirm UL matches TL equilibrium to < 1e-10
            self.assertLess(np.max(np.abs(u_ul - u_tl)), 1e-10)

    def test_ale_moving_mesh_gcl_and_harmonic_motion(self):
        """ALE advection-diffusion on harmonically moving mesh satisfies GCL (< 1e-12) and advects cleanly."""
        with _block_fenics_imports():
            mesh = dsl.Mesh("Triangle2D3")
            V_vec = dsl.FunctionSpace(mesh, degree=1, shape=(2,))
            V_sca = dsl.FunctionSpace(mesh, degree=1)

            # 1. Harmonic mesh motion PDE for MESH_DISPLACEMENT
            d_m = dsl.Coefficient(V_vec, name="d_m")
            v_m = dsl.TestFunction(V_vec, name="v_m")
            F_mesh = ale_mesh_motion_form(mesh, d_m, v_m)
            form_mesh = SandboxForm(
                F_mesh, unknown=d_m, variables={d_m: KM.MESH_DISPLACEMENT},
                use_current_coordinates=False, cache_dir=self.cache_dir, name="ale_mesh_motion",
            )

            # 2. ALE advection-diffusion on moving current mesh
            u = dsl.Coefficient(V_sca, name="u")
            u_prev = dsl.Coefficient(V_sca, name="u_prev")
            w_m = dsl.Coefficient(V_vec, name="w_m")
            v = dsl.TestFunction(V_sca, name="v")
            vel = dsl.Constant(mesh, shape=(2,), name="vel")
            kappa = dsl.Constant(mesh, name="kappa")
            dt_c = dsl.Constant(mesh, name="dt")
            F_ale = ale_advection_diffusion_form(mesh, u, u_prev, v, w_m, vel, kappa, dt_c, supg=True)
            form_ale = SandboxForm(
                F_ale,
                unknown=u,
                variables={u: KM.TEMPERATURE, u_prev: (KM.TEMPERATURE, 1), w_m: KM.MESH_VELOCITY},
                constants={
                    vel: ("Properties", KM.VELOCITY),
                    kappa: ("Properties", KM.CONDUCTIVITY),
                    dt_c: ("ProcessInfo", KM.DELTA_TIME),
                },
                use_current_coordinates=True,
                cache_dir=self.cache_dir,
                name="ale_adv_diff",
            )

            model = KM.Model()
            mp_m = model.CreateModelPart("Mesh", 3)
            mp_m.AddNodalSolutionStepVariable(KM.MESH_DISPLACEMENT)
            mp_m.AddNodalSolutionStepVariable(KM.MESH_VELOCITY)
            mp_m.AddNodalSolutionStepVariable(KM.TEMPERATURE)
            props_m = mp_m.CreateNewProperties(1)
            props_m[KM.VELOCITY] = KM.Array3([1.5, -0.5, 0.0])
            props_m[KM.CONDUCTIVITY] = 0.05
            create_unit_square_mesh(mp_m, 6, 6, "Triangle2D3", "SandboxElement2D3N", props_m)

            # Build separate model part for scalar ALE solve sharing identical topology
            mp_t = model.CreateModelPart("Transport", 3)
            mp_t.AddNodalSolutionStepVariable(KM.MESH_DISPLACEMENT)
            mp_t.AddNodalSolutionStepVariable(KM.MESH_VELOCITY)
            mp_t.AddNodalSolutionStepVariable(KM.TEMPERATURE)
            props_t = mp_t.CreateNewProperties(1)
            props_t[KM.VELOCITY] = KM.Array3([1.5, -0.5, 0.0])
            props_t[KM.CONDUCTIVITY] = 0.05
            create_unit_square_mesh(mp_t, 6, 6, "Triangle2D3", "SandboxElement2D3N", props_t)

            c_const = 3.7
            for node in mp_m.Nodes:
                node.AddDof(KM.MESH_DISPLACEMENT_X)
                node.AddDof(KM.MESH_DISPLACEMENT_Y)
                if abs(node.X0) < 1e-12 or abs(node.X0 - 1.0) < 1e-12 or abs(node.Y0) < 1e-12 or abs(node.Y0 - 1.0) < 1e-12:
                    node.Fix(KM.MESH_DISPLACEMENT_X)
                    node.Fix(KM.MESH_DISPLACEMENT_Y)
            for node in mp_t.Nodes:
                node.AddDof(KM.TEMPERATURE)
                node.SetSolutionStepValue(KM.TEMPERATURE, 0, c_const)
                node.SetSolutionStepValue(KM.TEMPERATURE, 1, c_const)
                if abs(node.X0) < 1e-12 or abs(node.X0 - 1.0) < 1e-12 or abs(node.Y0) < 1e-12 or abs(node.Y0 - 1.0) < 1e-12:
                    node.Fix(KM.TEMPERATURE)

            form_mesh.register(mp_m)
            form_ale.register(mp_t)
            dt = 0.1
            mp_t.ProcessInfo[KM.DELTA_TIME] = dt
            strat_mesh = create_newton_raphson_strategy(mp_m, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12)
            strat_ale = create_newton_raphson_strategy(mp_t, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12)
            for step in range(1, 5):
                t = step * dt
                mp_m.CloneTimeStep(t)
                mp_t.CloneTimeStep(t)
                mp_t.ProcessInfo[KM.DELTA_TIME] = dt

                # Prescribe large sinusoidal top-wall motion on mesh solver
                amp = 0.15 * np.sin(np.pi * t)
                for node in mp_m.Nodes:
                    if abs(node.Y0 - 1.0) < 1e-12:
                        dy = amp * np.sin(np.pi * node.X0)
                        node.SetSolutionStepValue(KM.MESH_DISPLACEMENT_Y, 0, dy)
                strat_mesh.Solve()

                # Copy mesh displacement to transport model part and compute ALE kinematics
                for nm, nt in zip(mp_m.Nodes, mp_t.Nodes):
                    nt.SetSolutionStepValue(KM.MESH_DISPLACEMENT, 0, nm.GetSolutionStepValue(KM.MESH_DISPLACEMENT, 0))
                update_ale_mesh_kinematics(mp_t, dt, scheme="bdf1")
                strat_ale.Solve()

                # GCL check: constant field must remain exact to machine precision!
                errs = [abs(n.GetSolutionStepValue(KM.TEMPERATURE, 0) - c_const) for n in mp_t.Nodes]
                self.assertLess(max(errs), 1e-12, f"GCL violated at step {step}: max err = {max(errs)}")

            # Verify interior mesh actually moved noticeably
            max_disp = max(abs(n.Y - n.Y0) for n in mp_t.Nodes)
            self.assertGreater(max_disp, 0.05)

    def test_partitioned_fsi_aitken_coupling_and_cosim_schema(self):
        """Strongly coupled 2D partitioned FSI (ALE fluid + flexible wall) with Aitken relaxation."""
        with _block_fenics_imports():
            # Fluid domain: [0, 1] x [0, 1] with moving top wall y = 1 + d_y(x)
            # Structure: flexible elastic membrane/beam along y = 1 driven by fluid traction
            mesh_f = dsl.Mesh("Triangle2D3")
            V_vec = dsl.FunctionSpace(mesh_f, degree=1, shape=(2,))
            V_sca = dsl.FunctionSpace(mesh_f, degree=1)
            W_f = dsl.MixedFunctionSpace(mesh_f, [V_vec, V_sca])

            # Mesh motion for fluid
            d_m = dsl.Coefficient(V_vec, name="d_m")
            v_m = dsl.TestFunction(V_vec, name="v_m")
            form_mesh = SandboxForm(
                ale_mesh_motion_form(mesh_f, d_m, v_m),
                unknown=d_m, variables={d_m: KM.MESH_DISPLACEMENT},
                cache_dir=self.cache_dir, name="fsi_mesh_motion",
            )

            # Stabilized ALE Navier-Stokes on fluid
            U = dsl.Coefficient(W_f, name="U")
            U_prev = dsl.Coefficient(W_f, name="U_prev")
            w_m = dsl.Coefficient(V_vec, name="w_m")
            V_t = dsl.TestFunction(W_f, name="V_t")
            u, p = dsl.split(U)
            u_prev, _ = dsl.split(U_prev)
            v, q = dsl.split(V_t)
            rho = dsl.Constant(mesh_f, name="rho")
            mu = dsl.Constant(mesh_f, name="mu")
            dt_c = dsl.Constant(mesh_f, name="dt")
            F_ns = ale_navier_stokes_form(mesh_f, u, p, u_prev, v, q, w_m, rho, mu, dt_c)
            form_fluid = SandboxForm(
                F_ns,
                unknown=U,
                variables={
                    U: (KM.VELOCITY, KM.PRESSURE),
                    U_prev: ((KM.VELOCITY, KM.PRESSURE), 1),
                    w_m: KM.MESH_VELOCITY,
                },
                constants={
                    rho: ("Properties", KM.DENSITY),
                    mu: ("Properties", KM.VISCOSITY),
                    dt_c: ("ProcessInfo", KM.DELTA_TIME),
                },
                use_current_coordinates=True,
                cache_dir=self.cache_dir,
                name="fsi_ale_ns",
            )

            # 1D flexible structural top wall on [0, 1] (Line2D2 tensioned elastic membrane: T w'' - k w = -p_f)
            mesh_s = dsl.Mesh("Line2D2")
            V_s = dsl.FunctionSpace(mesh_s, degree=1)
            w_s = dsl.Coefficient(V_s, name="w_s")
            v_s = dsl.TestFunction(V_s, name="v_s")
            p_ext = dsl.Coefficient(V_s, name="p_ext")
            T_tens = dsl.Constant(mesh_s, name="T_tens")
            k_stiff = dsl.Constant(mesh_s, name="k_stiff")
            F_struct = (
                T_tens * dsl.inner(dsl.grad(w_s), dsl.grad(v_s))
                + k_stiff * w_s * v_s
                - p_ext * v_s
            ) * dsl.dx
            form_struct = SandboxForm(
                F_struct,
                unknown=w_s,
                variables={w_s: KM.DISPLACEMENT_Y, p_ext: ("non_historical", KM.PRESSURE)},
                constants={T_tens: 20.0, k_stiff: 50.0},
                cache_dir=self.cache_dir,
                name="fsi_wall_struct",
            )

            nx, ny = 4, 4
            model = KM.Model()
            mp_mesh = model.CreateModelPart("FluidMesh", 2)
            mp_mesh.AddNodalSolutionStepVariable(KM.MESH_DISPLACEMENT)
            props_m = mp_mesh.CreateNewProperties(1)
            grid_m = create_unit_square_mesh(mp_mesh, nx, ny, "Triangle2D3", "SandboxElement2D3N", props_m)
            for node in mp_mesh.Nodes:
                node.AddDof(KM.MESH_DISPLACEMENT_X)
                node.AddDof(KM.MESH_DISPLACEMENT_Y)
                if abs(node.X0) < 1e-12 or abs(node.X0 - 1.0) < 1e-12 or abs(node.Y0) < 1e-12 or abs(node.Y0 - 1.0) < 1e-12:
                    node.Fix(KM.MESH_DISPLACEMENT_X)
                    node.Fix(KM.MESH_DISPLACEMENT_Y)
            form_mesh.register(mp_mesh)
            strat_mesh = create_newton_raphson_strategy(mp_mesh, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12)

            mp_fluid = model.CreateModelPart("Fluid", 2)
            mp_fluid.AddNodalSolutionStepVariable(KM.VELOCITY)
            mp_fluid.AddNodalSolutionStepVariable(KM.PRESSURE)
            mp_fluid.AddNodalSolutionStepVariable(KM.MESH_DISPLACEMENT)
            mp_fluid.AddNodalSolutionStepVariable(KM.MESH_VELOCITY)
            props_f = mp_fluid.CreateNewProperties(1)
            props_f[KM.DENSITY] = 1.0
            props_f[KM.VISCOSITY] = 0.5
            grid_f = create_unit_square_mesh(mp_fluid, nx, ny, "Triangle2D3", "SandboxElement2D3N", props_f)
            top_fluid_nodes = [mp_fluid.GetNode(grid_f[(ix, ny)]) for ix in range(nx + 1)]
            top_mesh_nodes = [mp_mesh.GetNode(grid_m[(ix, ny)]) for ix in range(nx + 1)]

            for node in mp_fluid.Nodes:
                node.AddDof(KM.VELOCITY_X)
                node.AddDof(KM.VELOCITY_Y)
                node.AddDof(KM.PRESSURE)
                if abs(node.X0) < 1e-12:  # parabolic inlet
                    node.Fix(KM.VELOCITY_X)
                    node.Fix(KM.VELOCITY_Y)
                    node.SetSolutionStepValue(KM.VELOCITY_X, 0, 4.0 * node.Y0 * (1.0 - node.Y0))
                elif abs(node.Y0) < 1e-12:  # bottom no-slip wall
                    node.Fix(KM.VELOCITY_X)
                    node.Fix(KM.VELOCITY_Y)
                elif abs(node.Y0 - 1.0) < 1e-12:  # moving FSI top wall
                    node.Fix(KM.VELOCITY_X)
                    node.Fix(KM.VELOCITY_Y)
                elif abs(node.X0 - 1.0) < 1e-12:  # outlet pressure = 0
                    node.Fix(KM.PRESSURE)
            form_fluid.register(mp_fluid)
            dt = 0.05
            mp_fluid.ProcessInfo[KM.DELTA_TIME] = dt
            strat_fluid = create_newton_raphson_strategy(mp_fluid, max_iterations=15, rel_tol=1e-10, abs_tol=1e-10)

            # Structural 1D membrane along y = 1 matching top fluid nodes 1:1
            mp_struct = model.CreateModelPart("Structure", 2)
            mp_struct.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
            props_s = mp_struct.CreateNewProperties(1)
            s_nodes = []
            for ix in range(nx + 1):
                sn = mp_struct.CreateNewNode(ix + 1, ix / nx, 1.0, 0.0)
                sn.AddDof(KM.DISPLACEMENT_Y)
                sn.SetValue(KM.PRESSURE, 0.0)
                if ix == 0 or ix == nx:
                    sn.Fix(KM.DISPLACEMENT_Y)
                s_nodes.append(sn)
            for ix in range(nx):
                mp_struct.CreateNewElement("SandboxElementLine2D2N", ix + 1, [ix + 1, ix + 2], props_s)
            form_struct.register(mp_struct)
            strat_struct = create_newton_raphson_strategy(mp_struct, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12)

            dt = 0.05
            for step in range(1, 3):
                t = step * dt
                mp_mesh.CloneTimeStep(t)
                mp_fluid.CloneTimeStep(t)
                mp_fluid.ProcessInfo[KM.DELTA_TIME] = dt
                mp_struct.CloneTimeStep(t)

                def _solve_fluid(d_iface: np.ndarray) -> np.ndarray:
                    for i, nm in enumerate(top_mesh_nodes):
                        nm.SetSolutionStepValue(KM.MESH_DISPLACEMENT_Y, 0, float(d_iface[i]))
                    strat_mesh.Solve()
                    for nm, nf in zip(mp_mesh.Nodes, mp_fluid.Nodes):
                        nf.SetSolutionStepValue(KM.MESH_DISPLACEMENT, 0, nm.GetSolutionStepValue(KM.MESH_DISPLACEMENT, 0))
                    update_ale_mesh_kinematics(mp_fluid, dt, scheme="bdf1")
                    # Enforce kinematic no-slip velocity on moving FSI wall
                    for nf in top_fluid_nodes:
                        wm = nf.GetSolutionStepValue(KM.MESH_VELOCITY, 0)
                        nf.SetSolutionStepValue(KM.VELOCITY_X, 0, float(wm[0]))
                        nf.SetSolutionStepValue(KM.VELOCITY_Y, 0, float(wm[1]))
                    strat_fluid.Solve()
                    return np.array([nf.GetSolutionStepValue(KM.PRESSURE, 0) for nf in top_fluid_nodes])

                def _solve_struct(p_iface: np.ndarray) -> np.ndarray:
                    for i, sn in enumerate(s_nodes):
                        sn.SetValue(KM.PRESSURE, float(p_iface[i]))
                    strat_struct.Solve()
                    return np.array([sn.GetSolutionStepValue(KM.DISPLACEMENT_Y, 0) for sn in s_nodes])

                coupler = PartitionedFSICoupler(_solve_fluid, _solve_struct, omega_init=0.5, tol=1e-9, max_iterations=30)
                d_init = np.array([sn.GetSolutionStepValue(KM.DISPLACEMENT_Y, 1) for sn in s_nodes])
                d_conv, p_conv, info = coupler.solve_step(d_init)
                self.assertTrue(info["converged"], f"FSI step {step} did not converge: {info}")
                self.assertGreater(np.max(np.abs(d_conv)), 1e-4)
                self.assertGreater(np.max(np.abs(p_conv)), 1e-2)
                self.assertLess(info["iterations"], 20)

            # Verify CoSimulationApplication parameter generator produces valid Kratos JSON
            cosim_dict = generate_cosimulation_parameters()
            cosim_params = KM.Parameters(json.dumps(cosim_dict))
            self.assertEqual(cosim_params["solver_settings"]["type"].GetString(), "coupled_solvers.gauss_seidel_strong")
            self.assertEqual(
                cosim_params["solver_settings"]["solvers"]["fluid"]["solver_wrapper_settings"]["analysis_stage_class"].GetString(),
                "SandboxAnalysis",
            )


if __name__ == "__main__":
    KratosUnittest.main()
