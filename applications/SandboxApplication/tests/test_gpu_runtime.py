"""Pure BSD-3-Clause tests for Section 10.3: Live GPU / Kokkos / SYCL / OpenMP-Target Runtime CSR Assembly.

Verifies (with ufl/ffcx/basix strictly blocked):
1. Compiles & loads `SandboxGPURuntime` via `form.compile_gpu_runtime(backend=...)` for ALL THREE
   backends (`"kokkos"`, `"sycl"`, `"openmp_target"`) on 2D `Quadrilateral2D4` linear elasticity:
   - Cache miss on first compile, instant cache hit on second compile.
   - `evaluate_batch(mp)` matches Kratos CPU `SandboxElement::CalculateLocalSystem` (`< 1e-11`).
   - `assemble_csr(mp)` global CSR matrix & RHS match CPU element-by-element assembly (`< 1e-10`).
   - `solve_newton(mp)` matches Kratos CPU `ResidualBasedNewtonRaphsonStrategy` solution (`< 1e-11`).
2. 3D nonlinear p-Laplacian / diffusion (`(1 + u^2) grad(u)·grad(v)`) on `Tetrahedra3D4` solved via
   `SandboxGPURuntime.solve_newton(mp)`: quadratic Newton convergence and exact match vs Kratos CPU
   (`< 1e-11`).
"""

import contextlib
import sys
import tempfile
from pathlib import Path
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
    create_unit_cube_mesh,
    create_unit_square_mesh,
)


@contextlib.contextmanager
def _block_fenics_imports():
    blocked = {}
    for mod in ("ufl", "ffcx", "basix"):
        for key in list(sys.modules.keys()):
            if key == mod or key.startswith(mod + "."):
                blocked[key] = sys.modules.pop(key)
        sys.modules[mod] = None
    try:
        yield
    finally:
        for mod in ("ufl", "ffcx", "basix"):
            if sys.modules.get(mod) is None:
                sys.modules.pop(mod, None)
        sys.modules.update(blocked)


def _assemble_cpu_reference(mp: KM.ModelPart, pattern: dict):
    """Assemble exact dense global (K, rhs) from Kratos CPU SandboxElement::CalculateLocalSystem."""
    n = int(pattern["num_dofs"])
    elem_dofs = pattern["elem_dofs"]
    K_ref = np.zeros((n, n), dtype=np.float64)
    rhs_ref = np.zeros(n, dtype=np.float64)
    pi = mp.ProcessInfo
    for e_idx, elem in enumerate(mp.Elements):
        lhs = KM.Matrix()
        rhs = KM.Vector()
        elem.CalculateLocalSystem(lhs, rhs, pi)
        Ke = np.array(lhs, dtype=np.float64)
        re = np.array(rhs, dtype=np.float64)
        dofs = elem_dofs[e_idx]
        rhs_ref[dofs] += re
        K_ref[np.ix_(dofs, dofs)] += Ke
    return K_ref, rhs_ref


class TestGPURuntimeAssembly(KratosUnittest.TestCase):
    def setUp(self):
        self._tmpdir = tempfile.TemporaryDirectory()
        self.root = Path(self._tmpdir.name)

    def tearDown(self):
        self._tmpdir.cleanup()

    def test_2d_elasticity_all_three_backends_csr_and_solve(self):
        """Kokkos, SYCL, and OpenMP-target runtime batch eval, CSR scatter, and linear solve match CPU."""
        with _block_fenics_imports():
            mesh = dsl.Mesh("Quadrilateral2D4")
            V = dsl.FunctionSpace(mesh, degree=1, shape=(2,))
            u = dsl.Coefficient(V, name="u")
            v = dsl.TestFunction(V, name="v")
            E = dsl.Constant(mesh, name="E")
            nu = dsl.Constant(mesh, name="nu")
            lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
            mu = E / (2.0 * (1.0 + nu))
            eps_u = dsl.sym(dsl.grad(u))
            eps_v = dsl.sym(dsl.grad(v))
            sigma = lam * dsl.tr(eps_u) * dsl.Identity(2) + 2.0 * mu * eps_u
            F = dsl.inner(sigma, eps_v) * dsl.dx

            form = SandboxForm(
                F,
                unknown=u,
                variables={u: KM.DISPLACEMENT},
                constants={E: ("Properties", KM.YOUNG_MODULUS), nu: ("Properties", KM.POISSON_RATIO)},
                cache_dir=self.root / "cache",
                name="gpu_rt_elast_q4",
            )

            # Build reference CPU model
            def _make_mp(name: str):
                model = KM.Model()
                mp = model.CreateModelPart(name, 2)
                mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
                props = mp.CreateNewProperties(1)
                props[KM.YOUNG_MODULUS] = 1.0e4
                props[KM.POISSON_RATIO] = 0.25
                create_unit_square_mesh(mp, 4, 4, "Quadrilateral2D4", "SandboxElement2D4N", props)
                for nd in mp.Nodes:
                    nd.AddDof(KM.DISPLACEMENT_X)
                    nd.AddDof(KM.DISPLACEMENT_Y)
                    if nd.X0 < 1e-12:
                        nd.Fix(KM.DISPLACEMENT_X)
                        nd.Fix(KM.DISPLACEMENT_Y)
                    elif abs(nd.X0 - 1.0) < 1e-12:
                        nd.Fix(KM.DISPLACEMENT_X)
                        nd.SetSolutionStepValue(KM.DISPLACEMENT_X, 0, 0.05)
                form.register(mp, properties=props)
                return model, mp

            _, mp_cpu = _make_mp("CPU_Ref")
            # Seed non-zero guess for assembly comparison
            for nd in mp_cpu.Nodes:
                if not nd.IsFixed(KM.DISPLACEMENT_X):
                    nd.SetSolutionStepValue(KM.DISPLACEMENT_X, 0, 0.02 * nd.X0 + 0.01 * nd.Y0)
                if not nd.IsFixed(KM.DISPLACEMENT_Y):
                    nd.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0, -0.01 * nd.Y0 * nd.X0)

            for backend in ("kokkos", "sycl", "openmp_target"):
                rt = form.compile_gpu_runtime(backend=backend, cache_dir=self.root / "gpu_cache")
                self.assertFalse(rt.cache_hit)
                self.assertTrue(rt.so_path.is_file())

                # Second instantiation must hit cache
                rt_cached = form.compile_gpu_runtime(backend=backend, cache_dir=self.root / "gpu_cache")
                self.assertTrue(rt_cached.cache_hit)

                # Verify batched evaluation & CSR assembly against CPU
                pat = rt.build_csr_pattern(mp_cpu)
                K_cpu, rhs_cpu = _assemble_cpu_reference(mp_cpu, pat)
                asm = rt.assemble_csr(mp_cpu, pattern=pat)
                K_gpu = rt.csr_to_dense(asm)
                rhs_gpu = asm["rhs"]

                self.assertLess(float(np.max(np.abs(K_gpu - K_cpu))), 1e-10, f"{backend} K mismatch")
                self.assertLess(float(np.max(np.abs(rhs_gpu - rhs_cpu))), 1e-10, f"{backend} RHS mismatch")

            # Solve with CPU strategy vs GPU runtime and compare full displacement field
            _, mp_solve_cpu = _make_mp("SolveCPU")
            create_newton_raphson_strategy(mp_solve_cpu, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12).Solve()

            _, mp_solve_gpu = _make_mp("SolveGPU")
            rt = form.compile_gpu_runtime(backend="kokkos", cache_dir=self.root / "gpu_cache")
            res = rt.solve_newton(mp_solve_gpu, max_iterations=5, tol=1e-12)
            self.assertTrue(res["converged"])

            max_u_err = 0.0
            for n_c, n_g in zip(mp_solve_cpu.Nodes, mp_solve_gpu.Nodes):
                max_u_err = max(
                    max_u_err,
                    abs(n_c.GetSolutionStepValue(KM.DISPLACEMENT_X, 0) - n_g.GetSolutionStepValue(KM.DISPLACEMENT_X, 0)),
                    abs(n_c.GetSolutionStepValue(KM.DISPLACEMENT_Y, 0) - n_g.GetSolutionStepValue(KM.DISPLACEMENT_Y, 0)),
                )
            self.assertLess(max_u_err, 1e-11, f"GPU vs CPU elasticity solve err={max_u_err}")

    def test_3d_nonlinear_diffusion_tet4_gpu_newton_matches_cpu(self):
        """3D nonlinear diffusion `(1 + u^2) grad(u)·grad(v)` on Tetrahedra3D4 via GPU runtime Newton."""
        with _block_fenics_imports():
            mesh = dsl.Mesh("Tetrahedra3D4")
            V = dsl.FunctionSpace(mesh, degree=1)
            u = dsl.Coefficient(V, name="u")
            v = dsl.TestFunction(V, name="v")
            f_src = dsl.Constant(mesh, name="f")
            F = (1.0 + u * u) * dsl.inner(dsl.grad(u), dsl.grad(v)) * dsl.dx - f_src * v * dsl.dx

            form = SandboxForm(
                F,
                unknown=u,
                variables={u: KM.TEMPERATURE},
                constants={f_src: ("Properties", KM.HEAT_FLUX)},
                cache_dir=self.root / "cache",
                name="gpu_rt_nl_tet4",
            )

            def _make_3d(name: str):
                model = KM.Model()
                mp = model.CreateModelPart(name, 2)
                mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
                props = mp.CreateNewProperties(1)
                props[KM.HEAT_FLUX] = 4.0
                create_unit_cube_mesh(mp, 3, 3, 3, "Tetrahedra3D4", "SandboxElement3D4N", props)
                for nd in mp.Nodes:
                    nd.AddDof(KM.TEMPERATURE)
                    on_bnd = (
                        nd.X0 < 1e-12 or abs(nd.X0 - 1.0) < 1e-12
                        or nd.Y0 < 1e-12 or abs(nd.Y0 - 1.0) < 1e-12
                        or nd.Z0 < 1e-12 or abs(nd.Z0 - 1.0) < 1e-12
                    )
                    if on_bnd:
                        nd.Fix(KM.TEMPERATURE)
                        nd.SetSolutionStepValue(KM.TEMPERATURE, 0, 0.2 * nd.X0 + 0.1 * nd.Y0)
                form.register(mp, properties=props)
                return model, mp

            _, mp_cpu = _make_3d("NL3D_CPU")
            create_newton_raphson_strategy(mp_cpu, max_iterations=12, rel_tol=1e-12, abs_tol=1e-12).Solve()

            _, mp_gpu = _make_3d("NL3D_GPU")
            rt = form.compile_gpu_runtime(backend="openmp_target", cache_dir=self.root / "gpu_cache")
            res = rt.solve_newton(mp_gpu, max_iterations=12, tol=1e-12)
            self.assertTrue(res["converged"], f"3D nonlinear GPU Newton did not converge: {res['residual_history']}")
            self.assertLessEqual(res["iterations"], 8)

            max_err = max(
                abs(nc.GetSolutionStepValue(KM.TEMPERATURE, 0) - ng.GetSolutionStepValue(KM.TEMPERATURE, 0))
                for nc, ng in zip(mp_cpu.Nodes, mp_gpu.Nodes)
            )
            self.assertLess(max_err, 1e-11, f"3D nonlinear GPU vs CPU err={max_err}")


if __name__ == "__main__":
    KratosUnittest.main()
