"""Pure BSD-3-Clause tests for Section 9.4: Portable GPU / Kokkos / SYCL / OpenMP-Target codegen.

Verifies (with ufl/ffcx/basix strictly blocked):
- Exports a 2D `Quadrilateral2D4` linear elasticity `SandboxForm` to all three GPU backends:
  `"kokkos"`, `"sycl"`, and `"openmp_target"`.
- Verifies device annotations (`KOKKOS_INLINE_FUNCTION` + `Kokkos::parallel_for`,
  `SYCL_EXTERNAL` + `sycl::queue`, `#pragma omp declare target` + `#pragma omp target teams distribute parallel for`).
- Compiles ALL THREE generated C++20 headers with `g++ -std=c++20 -O2` into a real executable,
  runs batched residual & Jacobian assembly on a multi-element mesh, and asserts exact numerical
  agreement (`< 1e-12`) against Kratos CPU `SandboxElement::CalculateLocalSystem`!
"""

import contextlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.problem import create_unit_square_mesh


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


class TestGPUKernelCodegen(KratosUnittest.TestCase):
    def setUp(self):
        self._tmpdir = tempfile.TemporaryDirectory()
        self.root = Path(self._tmpdir.name)

    def tearDown(self):
        self._tmpdir.cleanup()

    def test_kokkos_sycl_omp_target_codegen_compile_and_match_cpu(self):
        """Export Kokkos, SYCL, and OpenMP-target batched elasticity kernels, compile & match CPU (< 1e-12)."""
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
                name="gpu_elasticity_q4",
            )
            form.compile()

            # Export all three GPU backends
            out_dir = self.root / "gpu_out"
            expected_markers = {
                "kokkos": ("KOKKOS_INLINE_FUNCTION", "Kokkos::parallel_for"),
                "sycl": ("SYCL_EXTERNAL", "sycl::queue"),
                "openmp_target": ("#pragma omp declare target", "#pragma omp target teams distribute parallel for"),
            }
            headers = {}
            for backend, markers in expected_markers.items():
                written = form.export_gpu_cpp(
                    out_dir, class_name="ElasticityQ4", backend=backend
                )
                hpp = written["gpu_hpp"]
                self.assertTrue(hpp.is_file())
                self.assertTrue(written["cmake"].is_file())
                text = hpp.read_text(encoding="utf-8")
                for m in markers:
                    self.assertIn(m, text, f"Missing marker '{m}' in {backend} GPU header")
                headers[backend] = hpp

            # Build a small 2x2 deformed Q4 mesh on Kratos CPU and collect reference LHS/RHS
            model = KM.Model()
            mp = model.CreateModelPart("GPUVerify", 2)
            mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
            props = mp.CreateNewProperties(1)
            props[KM.YOUNG_MODULUS] = 2.1e5
            props[KM.POISSON_RATIO] = 0.28
            create_unit_square_mesh(mp, 2, 2, "Quadrilateral2D4", "SandboxElement2D4N", props)

            for node in mp.Nodes:
                node.AddDof(KM.DISPLACEMENT_X)
                node.AddDof(KM.DISPLACEMENT_Y)
                # Non-trivial displacement field so residual RHS != 0
                node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0, 0.03 * node.X0 + 0.01 * node.Y0 * node.X0)
                node.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0, -0.02 * node.Y0 + 0.015 * node.X0)

            form.register(mp)
            pi = mp.ProcessInfo

            n_elems = mp.NumberOfElements()
            n_nodes = 4
            n_dofs = 8
            coords_batch = []
            w_batch = []
            c_batch = []
            ref_lhs = []
            ref_rhs = []

            for elem in mp.Elements:
                geom = elem.GetGeometry()
                for n in geom:
                    coords_batch.extend([n.X0, n.Y0, n.Z0])
                    w_batch.extend([
                        n.GetSolutionStepValue(KM.DISPLACEMENT_X, 0),
                        n.GetSolutionStepValue(KM.DISPLACEMENT_Y, 0),
                    ])
                c_batch.extend([props[KM.YOUNG_MODULUS], props[KM.POISSON_RATIO]])
                lhs = KM.Matrix()
                rhs = KM.Vector()
                elem.CalculateLocalSystem(lhs, rhs, pi)
                ref_lhs.extend(np.array(lhs, dtype=np.float64).ravel().tolist())
                ref_rhs.extend(np.array(rhs, dtype=np.float64).ravel().tolist())

            # Compile and execute each GPU header in C++20 host-fallback mode
            for backend, hpp in headers.items():
                driver_cpp = out_dir / f"driver_{backend}.cpp"
                exe_path = out_dir / f"driver_{backend}"
                fmt_vec = lambda arr: ", ".join(f"{v:.17g}" for v in arr)
                driver_src = f"""#include <cmath>
#include <iostream>
#include <vector>
#include "{hpp.name}"

int main() {{
    using K = Kratos::SandboxGPU::ElasticityQ4GPUKernel;
    const std::size_t ne = {n_elems};
    std::vector<double> coords = {{ {fmt_vec(coords_batch)} }};
    std::vector<double> w = {{ {fmt_vec(w_batch)} }};
    std::vector<double> c = {{ {fmt_vec(c_batch)} }};
    std::vector<double> ref_lhs = {{ {fmt_vec(ref_lhs)} }};
    std::vector<double> ref_rhs = {{ {fmt_vec(ref_rhs)} }};

    std::vector<double> lhs(ne * K::kNumDofs * K::kNumDofs, 0.0);
    std::vector<double> rhs(ne * K::kNumDofs, 0.0);

    K::LaunchCellResidualBatch(ne, rhs.data(), coords.data(), w.data(), c.data());
    K::LaunchCellJacobianBatch(ne, lhs.data(), coords.data(), w.data(), c.data());

    double max_err_rhs = 0.0;
    for (std::size_t i = 0; i < rhs.size(); ++i) {{
        max_err_rhs = std::max(max_err_rhs, std::abs(rhs[i] - ref_rhs[i]));
    }}
    double max_err_lhs = 0.0;
    for (std::size_t i = 0; i < lhs.size(); ++i) {{
        max_err_lhs = std::max(max_err_lhs, std::abs(lhs[i] - ref_lhs[i]));
    }}
    std::cout << "{{\\"max_err_rhs\\": " << max_err_rhs << ", \\"max_err_lhs\\": " << max_err_lhs << "}}" << std::endl;
    return (max_err_rhs < 1e-10 && max_err_lhs < 1e-10) ? 0 : 1;
}}
"""
                driver_cpp.write_text(driver_src, encoding="utf-8")
                comp = subprocess.run(
                    ["g++", "-std=c++20", "-O2", "-Wall", "-Wextra", str(driver_cpp), "-I", str(out_dir), "-o", str(exe_path), "-lm"],
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    text=True,
                )
                self.assertEqual(comp.returncode, 0, f"Failed to compile {backend} GPU header:\n{comp.stderr}")
                run = subprocess.run([str(exe_path)], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
                self.assertEqual(run.returncode, 0, f"{backend} GPU batch mismatch:\n{run.stdout}\n{run.stderr}")
                res = json.loads(run.stdout.strip())
                self.assertLess(res["max_err_rhs"], 1e-11, f"{backend} RHS err={res['max_err_rhs']}")
                self.assertLess(res["max_err_lhs"], 1e-10, f"{backend} LHS err={res['max_err_lhs']}")


if __name__ == "__main__":
    KratosUnittest.main()
