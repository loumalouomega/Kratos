#    |  /           |
#    ' /   __| _` | __|  _ \   __|
#    . \  |   (   | |   (   |\__ `
#   _|\_\_|  \__,_|\__|\___/ ____/
#                   Multi-Physics
#
#  License:         BSD License
#                   Kratos default license: kratos/license.txt
#
#  Main authors:    SandboxApplication contributors

"""Pure BSD-3-Clause live GPU / Kokkos / SYCL / OpenMP-Target runtime assembly & CSR scatter.

Takes any compiled `SandboxForm` (pure-BSD `dsl` or optional UFL/FFCx), exports its device-callable
batched C++20 kernel header via `export_gpu_kernel(backend="kokkos"|"sycl"|"openmp_target")`,
wraps it with an `extern "C"` fused parallel evaluation + atomic CSR scatter driver, compiles it
into a content-hashed cached shared library, and executes batched element evaluation or global CSR
matrix/vector assembly directly on a Kratos `ModelPart` without touching Python inside the assembly
loop.

Environment variables for real device offload toolchains (optional; defaults to C++20 + OpenMP):
- `KRATOS_SANDBOX_GPU_CXX`: C++ compiler (e.g. `g++`, `clang++`, `icpx`, `nvcc_wrapper`, `hipcc`)
- `KRATOS_SANDBOX_GPU_FLAGS`: extra compiler/device flags (e.g. `-DSANDBOX_ENABLE_KOKKOS ...`,
  `-fsycl -DSANDBOX_ENABLE_SYCL`, or `-fopenmp -foffload=nvptx-none -DSANDBOX_ENABLE_OMP_TARGET`)
"""

from __future__ import annotations

import ctypes
import hashlib
import os
import platform
import shlex
import shutil
import subprocess
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

import KratosMultiphysics as KM

from .compile_cache import get_default_cache_dir
from .cpp_exporter import _camel_to_snake, export_gpu_kernel

_BACKEND_CODES = {"kokkos": 1, "sycl": 2, "openmp_target": 3}


def _shared_lib_ext() -> str:
    sys_name = platform.system()
    if sys_name == "Darwin":
        return ".dylib"
    if sys_name == "Windows":
        return ".dll"
    return ".so"


def _resolve_gpu_compiler() -> Tuple[str, List[str]]:
    cxx = os.environ.get("KRATOS_SANDBOX_GPU_CXX")
    if not cxx:
        for cand in ("g++", "clang++", "c++"):
            if shutil.which(cand):
                cxx = cand
                break
    if not cxx:
        raise RuntimeError(
            "No C++20 compiler found for SandboxGPURuntime (tried g++, clang++, c++). "
            "Set KRATOS_SANDBOX_GPU_CXX."
        )

    extra_env = os.environ.get("KRATOS_SANDBOX_GPU_FLAGS", "").strip()
    if extra_env:
        flags = shlex.split(extra_env)
    else:
        flags = ["-std=c++20", "-O3", "-fopenmp"]
    return cxx, flags


def _emit_runtime_driver_cpp(
    header_name: str,
    class_name: str,
    namespace: str,
    backend: str,
) -> str:
    """Emit C++20 extern-C runtime driver with batched evaluation + atomic CSR scatter."""
    backend_code = _BACKEND_CODES[backend]
    kernel_type = f"{namespace}::{class_name}GPUKernel"

    if backend == "kokkos":
        scatter_body = """
#ifdef SANDBOX_ENABLE_KOKKOS
    Kokkos::parallel_for(
        "SandboxGPU_AssembleCSR",
        ne,
        KOKKOS_LAMBDA(const std::size_t e) {
            double rhs_e[K::kNumDofs];
            double lhs_e[K::kNumDofs * K::kNumDofs];
            const double* xyz_e = coords_batch + e * K::kCoordStride;
            const double* w_res_e = (K::kNumW > 0 && w_res_batch != nullptr) ? (w_res_batch + e * K::kNumW) : nullptr;
            const double* c_res_e = (K::kNumC > 0 && c_res_batch != nullptr) ? (c_res_batch + e * K::kNumC) : nullptr;
            const double* w_jac_e = (K::kNumW > 0 && w_jac_batch != nullptr) ? (w_jac_batch + e * K::kNumW) : nullptr;
            const double* c_jac_e = (K::kNumC > 0 && c_jac_batch != nullptr) ? (c_jac_batch + e * K::kNumC) : nullptr;
            if (rhs_global != nullptr) {
                K::EvaluateCellResidualDevice(0, rhs_e, xyz_e, w_res_e, c_res_e);
            }
            if (csr_vals != nullptr) {
                K::EvaluateCellJacobianDevice(0, lhs_e, xyz_e, w_jac_e, c_jac_e);
            }
            const std::int64_t* dofs_e = elem_dofs + e * K::kNumDofs;
            for (std::size_t i = 0; i < K::kNumDofs; ++i) {
                const std::int64_t row = dofs_e[i];
                if (rhs_global != nullptr) {
                    Kokkos::atomic_add(&rhs_global[row], rhs_e[i]);
                }
                if (csr_vals != nullptr) {
                    const std::int64_t rbeg = row_ptr[row];
                    const std::int64_t rend = row_ptr[row + 1];
                    for (std::size_t j = 0; j < K::kNumDofs; ++j) {
                        const std::int64_t col = dofs_e[j];
                        const std::int64_t pos = sandbox_csr_find(col_idx, rbeg, rend, col);
                        if (pos >= 0) {
                            Kokkos::atomic_add(&csr_vals[pos], lhs_e[i * K::kNumDofs + j]);
                        }
                    }
                }
            }
        });
    Kokkos::fence();
#else
    sandbox_host_assemble_csr(
        ne, elem_dofs, row_ptr, col_idx, csr_vals, rhs_global,
        coords_batch, w_res_batch, c_res_batch, w_jac_batch, c_jac_batch);
#endif
"""
        device_enabled_expr = """
#ifdef SANDBOX_ENABLE_KOKKOS
    *out_device_enabled = 1;
#else
    *out_device_enabled = 0;
#endif
"""
    elif backend == "sycl":
        scatter_body = """
#ifdef SANDBOX_ENABLE_SYCL
    sycl::queue q;
    q.parallel_for(sycl::range<1>(ne), [=](sycl::id<1> idx) {
        const std::size_t e = idx[0];
        double rhs_e[K::kNumDofs];
        double lhs_e[K::kNumDofs * K::kNumDofs];
        const double* xyz_e = coords_batch + e * K::kCoordStride;
        const double* w_res_e = (K::kNumW > 0 && w_res_batch != nullptr) ? (w_res_batch + e * K::kNumW) : nullptr;
        const double* c_res_e = (K::kNumC > 0 && c_res_batch != nullptr) ? (c_res_batch + e * K::kNumC) : nullptr;
        const double* w_jac_e = (K::kNumW > 0 && w_jac_batch != nullptr) ? (w_jac_batch + e * K::kNumW) : nullptr;
        const double* c_jac_e = (K::kNumC > 0 && c_jac_batch != nullptr) ? (c_jac_batch + e * K::kNumC) : nullptr;
        if (rhs_global != nullptr) {
            K::EvaluateCellResidualDevice(0, rhs_e, xyz_e, w_res_e, c_res_e);
        }
        if (csr_vals != nullptr) {
            K::EvaluateCellJacobianDevice(0, lhs_e, xyz_e, w_jac_e, c_jac_e);
        }
        const std::int64_t* dofs_e = elem_dofs + e * K::kNumDofs;
        for (std::size_t i = 0; i < K::kNumDofs; ++i) {
            const std::int64_t row = dofs_e[i];
            if (rhs_global != nullptr) {
                sycl::atomic_ref<
                    double,
                    sycl::memory_order::relaxed,
                    sycl::memory_scope::device,
                    sycl::access::address_space::global_space> a_rhs(rhs_global[row]);
                a_rhs.fetch_add(rhs_e[i]);
            }
            if (csr_vals != nullptr) {
                const std::int64_t rbeg = row_ptr[row];
                const std::int64_t rend = row_ptr[row + 1];
                for (std::size_t j = 0; j < K::kNumDofs; ++j) {
                    const std::int64_t col = dofs_e[j];
                    const std::int64_t pos = sandbox_csr_find(col_idx, rbeg, rend, col);
                    if (pos >= 0) {
                        sycl::atomic_ref<
                            double,
                            sycl::memory_order::relaxed,
                            sycl::memory_scope::device,
                            sycl::access::address_space::global_space> a_lhs(csr_vals[pos]);
                        a_lhs.fetch_add(lhs_e[i * K::kNumDofs + j]);
                    }
                }
            }
        }
    }).wait();
#else
    sandbox_host_assemble_csr(
        ne, elem_dofs, row_ptr, col_idx, csr_vals, rhs_global,
        coords_batch, w_res_batch, c_res_batch, w_jac_batch, c_jac_batch);
#endif
"""
        device_enabled_expr = """
#ifdef SANDBOX_ENABLE_SYCL
    *out_device_enabled = 1;
#else
    *out_device_enabled = 0;
#endif
"""
    else:  # openmp_target
        scatter_body = """
#ifdef SANDBOX_ENABLE_OMP_TARGET
    const std::size_t nnz = static_cast<std::size_t>(row_ptr[n_dofs_total]);
    const std::size_t n_xyz = ne * K::kCoordStride;
    const std::size_t n_w = ne * (K::kNumW > 0 ? K::kNumW : 1);
    const std::size_t n_c = ne * (K::kNumC > 0 ? K::kNumC : 1);
    const std::size_t n_ed = ne * K::kNumDofs;
    #pragma omp target teams distribute parallel for \\
        map(to: coords_batch[0:n_xyz], w_res_batch[0:n_w], c_res_batch[0:n_c], \\
                w_jac_batch[0:n_w], c_jac_batch[0:n_c], elem_dofs[0:n_ed], \\
                row_ptr[0:n_dofs_total + 1], col_idx[0:nnz]) \\
        map(tofrom: csr_vals[0:nnz], rhs_global[0:n_dofs_total])
    for (std::size_t e = 0; e < ne; ++e) {
        double rhs_e[K::kNumDofs];
        double lhs_e[K::kNumDofs * K::kNumDofs];
        const double* xyz_e = coords_batch + e * K::kCoordStride;
        const double* w_res_e = (K::kNumW > 0 && w_res_batch != nullptr) ? (w_res_batch + e * K::kNumW) : nullptr;
        const double* c_res_e = (K::kNumC > 0 && c_res_batch != nullptr) ? (c_res_batch + e * K::kNumC) : nullptr;
        const double* w_jac_e = (K::kNumW > 0 && w_jac_batch != nullptr) ? (w_jac_batch + e * K::kNumW) : nullptr;
        const double* c_jac_e = (K::kNumC > 0 && c_jac_batch != nullptr) ? (c_jac_batch + e * K::kNumC) : nullptr;
        K::EvaluateCellResidualDevice(0, rhs_e, xyz_e, w_res_e, c_res_e);
        K::EvaluateCellJacobianDevice(0, lhs_e, xyz_e, w_jac_e, c_jac_e);
        const std::int64_t* dofs_e = elem_dofs + e * K::kNumDofs;
        for (std::size_t i = 0; i < K::kNumDofs; ++i) {
            const std::int64_t row = dofs_e[i];
            #pragma omp atomic update
            rhs_global[row] += rhs_e[i];
            const std::int64_t rbeg = row_ptr[row];
            const std::int64_t rend = row_ptr[row + 1];
            for (std::size_t j = 0; j < K::kNumDofs; ++j) {
                const std::int64_t col = dofs_e[j];
                const std::int64_t pos = sandbox_csr_find(col_idx, rbeg, rend, col);
                if (pos >= 0) {
                    #pragma omp atomic update
                    csr_vals[pos] += lhs_e[i * K::kNumDofs + j];
                }
            }
        }
    }
#else
    (void)n_dofs_total;
    sandbox_host_assemble_csr(
        ne, elem_dofs, row_ptr, col_idx, csr_vals, rhs_global,
        coords_batch, w_res_batch, c_res_batch, w_jac_batch, c_jac_batch);
#endif
"""
        device_enabled_expr = """
#ifdef SANDBOX_ENABLE_OMP_TARGET
    *out_device_enabled = 1;
#else
    *out_device_enabled = 0;
#endif
"""

    return f"""// Auto-generated SandboxGPURuntime C++20 shared-library driver ({backend}).
#include <cstddef>
#include <cstdint>
#include <cstring>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "{header_name}"

namespace {{

using K = {kernel_type};

SANDBOX_GPU_FUNC std::int64_t sandbox_csr_find(
    const std::int64_t* col_idx,
    std::int64_t lo,
    std::int64_t hi,
    std::int64_t target)
{{
    while (lo < hi) {{
        const std::int64_t mid = lo + ((hi - lo) >> 1);
        const std::int64_t v = col_idx[mid];
        if (v == target) {{
            return mid;
        }}
        if (v < target) {{
            lo = mid + 1;
        }} else {{
            hi = mid;
        }}
    }}
    return -1;
}}

static void sandbox_host_assemble_csr(
    std::size_t ne,
    const std::int64_t* elem_dofs,
    const std::int64_t* row_ptr,
    const std::int64_t* col_idx,
    double* csr_vals,
    double* rhs_global,
    const double* coords_batch,
    const double* w_res_batch,
    const double* c_res_batch,
    const double* w_jac_batch,
    const double* c_jac_batch)
{{
    #ifdef _OPENMP
    #pragma omp parallel for schedule(static)
    #endif
    for (std::ptrdiff_t e_signed = 0; e_signed < static_cast<std::ptrdiff_t>(ne); ++e_signed) {{
        const std::size_t e = static_cast<std::size_t>(e_signed);
        double rhs_e[K::kNumDofs];
        double lhs_e[K::kNumDofs * K::kNumDofs];
        const double* xyz_e = coords_batch + e * K::kCoordStride;
        const double* w_res_e = (K::kNumW > 0 && w_res_batch != nullptr) ? (w_res_batch + e * K::kNumW) : nullptr;
        const double* c_res_e = (K::kNumC > 0 && c_res_batch != nullptr) ? (c_res_batch + e * K::kNumC) : nullptr;
        const double* w_jac_e = (K::kNumW > 0 && w_jac_batch != nullptr) ? (w_jac_batch + e * K::kNumW) : nullptr;
        const double* c_jac_e = (K::kNumC > 0 && c_jac_batch != nullptr) ? (c_jac_batch + e * K::kNumC) : nullptr;

        // Evaluate into per-thread stack buffers using element 0 offset convention
        if (rhs_global != nullptr) {{
            K::EvaluateCellResidualDevice(0, rhs_e, xyz_e, w_res_e, c_res_e);
        }}
        if (csr_vals != nullptr) {{
            K::EvaluateCellJacobianDevice(0, lhs_e, xyz_e, w_jac_e, c_jac_e);
        }}

        const std::int64_t* dofs_e = elem_dofs + e * K::kNumDofs;
        for (std::size_t i = 0; i < K::kNumDofs; ++i) {{
            const std::int64_t row = dofs_e[i];
            if (rhs_global != nullptr) {{
                #ifdef _OPENMP
                #pragma omp atomic update
                #endif
                rhs_global[row] += rhs_e[i];
            }}
            if (csr_vals != nullptr) {{
                const std::int64_t rbeg = row_ptr[row];
                const std::int64_t rend = row_ptr[row + 1];
                for (std::size_t j = 0; j < K::kNumDofs; ++j) {{
                    const std::int64_t col = dofs_e[j];
                    const std::int64_t pos = sandbox_csr_find(col_idx, rbeg, rend, col);
                    if (pos >= 0) {{
                        #ifdef _OPENMP
                        #pragma omp atomic update
                        #endif
                        csr_vals[pos] += lhs_e[i * K::kNumDofs + j];
                    }}
                }}
            }}
        }}
    }}
}}

}} // anonymous namespace

extern "C" {{

void sandbox_gpu_backend_info(
    int* out_backend_code,
    int* out_device_enabled,
    int* out_omp_threads)
{{
    if (out_backend_code != nullptr) {{
        *out_backend_code = {backend_code};
    }}
    if (out_device_enabled != nullptr) {{
{device_enabled_expr}
    }}
    if (out_omp_threads != nullptr) {{
#ifdef _OPENMP
        *out_omp_threads = omp_get_max_threads();
#else
        *out_omp_threads = 1;
#endif
    }}
}}

void sandbox_gpu_eval_batch(
    std::size_t ne,
    double* lhs_batch,
    double* rhs_batch,
    const double* coords_batch,
    const double* w_res_batch,
    const double* c_res_batch,
    const double* w_jac_batch,
    const double* c_jac_batch)
{{
    if (rhs_batch != nullptr) {{
        K::LaunchCellResidualBatch(ne, rhs_batch, coords_batch, w_res_batch, c_res_batch);
    }}
    if (lhs_batch != nullptr) {{
        K::LaunchCellJacobianBatch(ne, lhs_batch, coords_batch, w_jac_batch, c_jac_batch);
    }}
}}

void sandbox_gpu_assemble_csr(
    std::size_t ne,
    std::size_t n_dofs_total,
    std::size_t nnz,
    int zero_first,
    const std::int64_t* elem_dofs,
    const std::int64_t* row_ptr,
    const std::int64_t* col_idx,
    double* csr_vals,
    double* rhs_global,
    const double* coords_batch,
    const double* w_res_batch,
    const double* c_res_batch,
    const double* w_jac_batch,
    const double* c_jac_batch)
{{
    if (zero_first) {{
        if (csr_vals != nullptr && nnz > 0) {{
            std::memset(csr_vals, 0, nnz * sizeof(double));
        }}
        if (rhs_global != nullptr && n_dofs_total > 0) {{
            std::memset(rhs_global, 0, n_dofs_total * sizeof(double));
        }}
    }}
    if (ne == 0) {{
        return;
    }}
    (void)n_dofs_total;
{scatter_body}
}}

}} // extern "C"
"""


class SandboxGPURuntime:
    """Compiled live GPU / Kokkos / SYCL / OpenMP-Target batched kernel & CSR assembler."""

    def __init__(
        self,
        form,
        backend: str = "kokkos",
        cache_dir: Optional[Path] = None,
        class_name: Optional[str] = None,
        namespace: str = "Kratos::SandboxGPU",
    ) -> None:
        self.backend = backend.lower().strip()
        if self.backend not in _BACKEND_CODES:
            raise ValueError(
                f"Unsupported GPU runtime backend '{backend}'. Choose 'kokkos', 'sycl', or 'openmp_target'."
            )
        self.form = form
        if form.bundle is None or "export_meta" not in form.compile_stats:
            form.compile()
        self.export_meta: Dict[str, Any] = form.compile_stats["export_meta"]
        self.namespace = namespace
        raw_name = class_name or (form.name or "SandboxForm")
        # Make valid C++ identifier
        cleaned = "".join(ch if ch.isalnum() else "_" for ch in raw_name)
        if not cleaned or cleaned[0].isdigit():
            cleaned = "F_" + cleaned
        self.class_name = cleaned

        self.cache_dir = Path(cache_dir) if cache_dir is not None else (get_default_cache_dir() / "gpu_runtime")
        self.cache_dir.mkdir(parents=True, exist_ok=True)

        self.num_nodes = int(self.export_meta["num_nodes"])
        self.num_dofs = int(self.export_meta["num_dofs"])
        self.b2k = [int(i) for i in self.export_meta["geom_basix_to_kratos"]]
        self.use_current_coords = bool(self.export_meta.get("use_current_coordinates", False))
        self.res_in = self.export_meta.get("cell_residual_inputs") or {"num_w": 0, "num_c": 0, "coeffs": [], "constants": []}
        self.jac_in = self.export_meta.get("cell_jacobian_inputs") or self.res_in
        self.stride_w = max(int(self.res_in.get("num_w", 0)), int(self.jac_in.get("num_w", 0)))
        self.stride_c = max(int(self.res_in.get("num_c", 0)), int(self.jac_in.get("num_c", 0)))

        # Compile or load cached shared library
        self.so_path, self.hpp_path, self.driver_cpp_path, self.compile_time_s, self.cache_hit = self._compile_or_load()
        self._lib = ctypes.CDLL(str(self.so_path))
        self._configure_ctypes()

        # Query backend info
        b_code = ctypes.c_int(0)
        dev_en = ctypes.c_int(0)
        omp_th = ctypes.c_int(1)
        self._lib.sandbox_gpu_backend_info(ctypes.byref(b_code), ctypes.byref(dev_en), ctypes.byref(omp_th))
        self.device_enabled = bool(dev_en.value)
        self.omp_threads = int(omp_th.value)

    def _compile_or_load(self) -> Tuple[Path, Path, Path, float, bool]:
        cxx, flags = _resolve_gpu_compiler()
        snake = _camel_to_snake(self.class_name)

        # Generate GPU header into a temporary staging dir to compute exact content hash
        c_src = Path(self.export_meta["c_path"]).read_text(encoding="utf-8")
        key_hasher = hashlib.sha256()
        key_hasher.update(b"sandbox_gpu_runtime_v1\0")
        key_hasher.update(self.backend.encode("utf-8") + b"\0")
        key_hasher.update(self.class_name.encode("utf-8") + b"\0")
        key_hasher.update(cxx.encode("utf-8") + b"\0")
        key_hasher.update(" ".join(flags).encode("utf-8") + b"\0")
        key_hasher.update(c_src.encode("utf-8"))
        cache_key = key_hasher.hexdigest()[:24]

        work_dir = self.cache_dir / f"{snake}_{self.backend}_{cache_key}"
        work_dir.mkdir(parents=True, exist_ok=True)
        so_path = work_dir / f"libsandbox_gpu_{cache_key}{_shared_lib_ext()}"
        hpp_path = work_dir / f"{snake}_gpu_{self.backend}.hpp"
        driver_cpp = work_dir / f"{snake}_gpu_runtime_{self.backend}.cpp"

        if so_path.is_file() and hpp_path.is_file():
            return so_path, hpp_path, driver_cpp, 0.0, True

        t0 = time.perf_counter()
        written = export_gpu_kernel(
            export_meta=self.export_meta,
            output_dir=work_dir,
            class_name=self.class_name,
            backend=self.backend,
            namespace=self.namespace,
            generate_cmake=False,
        )
        hpp_path = written["gpu_hpp"]
        driver_src = _emit_runtime_driver_cpp(hpp_path.name, self.class_name, self.namespace, self.backend)
        driver_cpp.write_text(driver_src, encoding="utf-8")

        tmp_so = work_dir / f".tmp_{os.getpid()}_{so_path.name}"
        cmd = [cxx, *flags, "-fPIC", "-shared", str(driver_cpp), "-I", str(work_dir), "-o", str(tmp_so), "-lm"]
        proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if proc.returncode != 0:
            raise RuntimeError(
                f"Failed to compile SandboxGPURuntime ({self.backend}) with {' '.join(cmd)}:\n{proc.stderr}"
            )
        os.replace(tmp_so, so_path)
        return so_path, hpp_path, driver_cpp, time.perf_counter() - t0, False

    def _configure_ctypes(self) -> None:
        c_dbl_p = ctypes.POINTER(ctypes.c_double)
        c_i64_p = ctypes.POINTER(ctypes.c_int64)
        c_int_p = ctypes.POINTER(ctypes.c_int)

        self._lib.sandbox_gpu_backend_info.argtypes = [c_int_p, c_int_p, c_int_p]
        self._lib.sandbox_gpu_backend_info.restype = None

        self._lib.sandbox_gpu_eval_batch.argtypes = [
            ctypes.c_size_t,
            c_dbl_p,
            c_dbl_p,
            c_dbl_p,
            c_dbl_p,
            c_dbl_p,
            c_dbl_p,
            c_dbl_p,
        ]
        self._lib.sandbox_gpu_eval_batch.restype = None

        self._lib.sandbox_gpu_assemble_csr.argtypes = [
            ctypes.c_size_t,
            ctypes.c_size_t,
            ctypes.c_size_t,
            ctypes.c_int,
            c_i64_p,
            c_i64_p,
            c_i64_p,
            c_dbl_p,
            c_dbl_p,
            c_dbl_p,
            c_dbl_p,
            c_dbl_p,
            c_dbl_p,
            c_dbl_p,
        ]
        self._lib.sandbox_gpu_assemble_csr.restype = None

    @staticmethod
    def _ptr_f64(arr: Optional[np.ndarray]):
        if arr is None or arr.size == 0:
            return ctypes.POINTER(ctypes.c_double)()
        return arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double))

    @staticmethod
    def _ptr_i64(arr: np.ndarray):
        return arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int64))

    def _element_dof_descriptors(self) -> List[Tuple[int, str]]:
        """Return `(kratos_node_local_idx, kratos_scalar_var_name)` in element local DOF order."""
        entries = self.export_meta.get("dof_entries") or []
        if entries:
            return [(int(k_node), str(vname)) for k_node, vname in entries]
        dof_vars = [str(v) for v in self.export_meta.get("dof_vars", [])]
        out: List[Tuple[int, str]] = []
        for k_node in range(self.num_nodes):
            for vname in dof_vars:
                out.append((k_node, vname))
        return out

    def build_csr_pattern(self, model_part: KM.ModelPart) -> Dict[str, Any]:
        """Build sorted CSR sparsity pattern `(row_ptr, col_idx)` and element DOF map for `model_part`."""
        dof_desc = self._element_dof_descriptors()
        var_cache = {vname: KM.KratosGlobals.GetVariable(vname) for _, vname in dof_desc}

        key_to_idx: Dict[Tuple[int, str], int] = {}
        dof_refs: List[Tuple[Any, Any, str]] = []
        free_ids: List[int] = []
        fixed_ids: List[int] = []

        elements = list(model_part.Elements)
        ne = len(elements)
        elem_dofs = np.empty((ne, self.num_dofs), dtype=np.int64)

        for e_idx, elem in enumerate(elements):
            geom = elem.GetGeometry()
            for loc_i, (k_node, vname) in enumerate(dof_desc):
                nd = geom[k_node]
                key = (int(nd.Id), vname)
                g_idx = key_to_idx.get(key)
                if g_idx is None:
                    g_idx = len(dof_refs)
                    key_to_idx[key] = g_idx
                    kvar = var_cache[vname]
                    dof_refs.append((nd, kvar, vname))
                    if nd.IsFixed(kvar):
                        fixed_ids.append(g_idx)
                    else:
                        free_ids.append(g_idx)
                elem_dofs[e_idx, loc_i] = g_idx

        n_total = len(dof_refs)
        adj: List[set] = [set() for _ in range(n_total)]
        for e_idx in range(ne):
            row_dofs = elem_dofs[e_idx]
            for r in row_dofs:
                adj[int(r)].update(int(c) for c in row_dofs)

        row_ptr = np.zeros(n_total + 1, dtype=np.int64)
        for i in range(n_total):
            row_ptr[i + 1] = row_ptr[i] + len(adj[i])
        nnz = int(row_ptr[-1])
        col_idx = np.empty(nnz, dtype=np.int64)
        for i in range(n_total):
            cols = sorted(adj[i])
            col_idx[row_ptr[i] : row_ptr[i + 1]] = cols

        return {
            "num_elements": ne,
            "num_dofs": n_total,
            "nnz": nnz,
            "elem_dofs": elem_dofs,
            "row_ptr": row_ptr,
            "col_idx": col_idx,
            "free_ids": np.array(free_ids, dtype=np.int64),
            "fixed_ids": np.array(fixed_ids, dtype=np.int64),
            "dof_refs": dof_refs,
        }

    def _pack_inputs(self, model_part: KM.ModelPart) -> Tuple[int, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        elements = list(model_part.Elements)
        ne = len(elements)
        pi = model_part.ProcessInfo

        coords = np.zeros((ne, self.num_nodes * 3), dtype=np.float64)
        sw = max(1, self.stride_w)
        sc = max(1, self.stride_c)
        w_res = np.zeros((ne, sw), dtype=np.float64)
        c_res = np.zeros((ne, sc), dtype=np.float64)
        w_jac = np.zeros((ne, sw), dtype=np.float64)
        c_jac = np.zeros((ne, sc), dtype=np.float64)

        var_cache: Dict[str, Any] = {}

        def _get_var(name: str):
            v = var_cache.get(name)
            if v is None:
                v = KM.KratosGlobals.GetVariable(name)
                var_cache[name] = v
            return v

        def _pack_w(in_meta: Dict[str, Any], geom, dst_row: np.ndarray) -> None:
            for coeff in in_meta.get("coeffs", []):
                offset = int(coeff["w_offset"])
                src = coeff["source"]
                step = int(coeff["buffer_step"])
                for blk in coeff["blocks"]:
                    b2k = blk["basix_to_kratos"]
                    svars = [_get_var(vn) for vn in blk["scalar_vars"]]
                    for k_node in b2k:
                        nd = geom[k_node]
                        for kv in svars:
                            if src == "NodalHistorical":
                                dst_row[offset] = nd.GetSolutionStepValue(kv, step)
                            else:
                                dst_row[offset] = nd.GetValue(kv)
                            offset += 1

        def _pack_c(in_meta: Dict[str, Any], props, dst_row: np.ndarray) -> None:
            for cst in in_meta.get("constants", []):
                offset = int(cst["c_offset"])
                src = cst["source"]
                size = int(cst["size"])
                if src == "Literal":
                    for i, val in enumerate(cst["literal_values"]):
                        dst_row[offset + i] = float(val)
                    continue
                container = props if src == "Properties" else pi
                kv = _get_var(cst["var_name"])
                if cst["value_type"] == "Double":
                    dst_row[offset] = float(container[kv])
                else:
                    val_vec = container[kv]
                    for i in range(size):
                        dst_row[offset + i] = float(val_vec[i])

        same_w = (self.res_in.get("coeffs") == self.jac_in.get("coeffs"))
        same_c = (self.res_in.get("constants") == self.jac_in.get("constants"))

        for e_idx, elem in enumerate(elements):
            geom = elem.GetGeometry()
            props = elem.Properties
            c_row = coords[e_idx]
            for b_i, k_i in enumerate(self.b2k):
                nd = geom[k_i]
                if self.use_current_coords:
                    c_row[3 * b_i + 0] = nd.X
                    c_row[3 * b_i + 1] = nd.Y
                    c_row[3 * b_i + 2] = nd.Z
                else:
                    c_row[3 * b_i + 0] = nd.X0
                    c_row[3 * b_i + 1] = nd.Y0
                    c_row[3 * b_i + 2] = nd.Z0

            if self.stride_w > 0:
                _pack_w(self.res_in, geom, w_res[e_idx])
                if not same_w:
                    _pack_w(self.jac_in, geom, w_jac[e_idx])
            if self.stride_c > 0:
                _pack_c(self.res_in, props, c_res[e_idx])
                if not same_c:
                    _pack_c(self.jac_in, props, c_jac[e_idx])

        if same_w:
            w_jac = w_res
        if same_c:
            c_jac = c_res

        return ne, np.ascontiguousarray(coords), np.ascontiguousarray(w_res), np.ascontiguousarray(c_res), np.ascontiguousarray(w_jac), np.ascontiguousarray(c_jac)

    def evaluate_batch(self, model_part: KM.ModelPart) -> Tuple[np.ndarray, np.ndarray]:
        """Evaluate batched local `(lhs_batch, rhs_batch)` via the compiled GPU runtime kernel."""
        ne, coords, w_res, c_res, w_jac, c_jac = self._pack_inputs(model_part)
        lhs = np.zeros((ne, self.num_dofs, self.num_dofs), dtype=np.float64)
        rhs = np.zeros((ne, self.num_dofs), dtype=np.float64)
        self._lib.sandbox_gpu_eval_batch(
            ne,
            self._ptr_f64(lhs),
            self._ptr_f64(rhs),
            self._ptr_f64(coords),
            self._ptr_f64(w_res),
            self._ptr_f64(c_res),
            self._ptr_f64(w_jac),
            self._ptr_f64(c_jac),
        )
        return lhs, rhs

    def assemble_csr(
        self,
        model_part: KM.ModelPart,
        pattern: Optional[Dict[str, Any]] = None,
    ) -> Dict[str, Any]:
        """Run fused parallel GPU/OpenMP cell evaluation + atomic CSR matrix & RHS scatter."""
        if pattern is None:
            pattern = self.build_csr_pattern(model_part)
        ne, coords, w_res, c_res, w_jac, c_jac = self._pack_inputs(model_part)
        n_total = int(pattern["num_dofs"])
        nnz = int(pattern["nnz"])

        csr_vals = np.zeros(nnz, dtype=np.float64)
        rhs_global = np.zeros(n_total, dtype=np.float64)

        t0 = time.perf_counter()
        self._lib.sandbox_gpu_assemble_csr(
            ne,
            n_total,
            nnz,
            1,
            self._ptr_i64(pattern["elem_dofs"]),
            self._ptr_i64(pattern["row_ptr"]),
            self._ptr_i64(pattern["col_idx"]),
            self._ptr_f64(csr_vals),
            self._ptr_f64(rhs_global),
            self._ptr_f64(coords),
            self._ptr_f64(w_res),
            self._ptr_f64(c_res),
            self._ptr_f64(w_jac),
            self._ptr_f64(c_jac),
        )
        t_asm = time.perf_counter() - t0

        return {
            "row_ptr": pattern["row_ptr"],
            "col_idx": pattern["col_idx"],
            "values": csr_vals,
            "rhs": rhs_global,
            "num_dofs": n_total,
            "nnz": nnz,
            "free_ids": pattern["free_ids"],
            "fixed_ids": pattern["fixed_ids"],
            "dof_refs": pattern["dof_refs"],
            "elem_dofs": pattern["elem_dofs"],
            "assemble_time_s": t_asm,
            "backend": self.backend,
            "device_enabled": self.device_enabled,
            "omp_threads": self.omp_threads,
        }

    @staticmethod
    def csr_to_dense(assembled: Dict[str, Any]) -> np.ndarray:
        """Convert assembled CSR dict into a dense `(N, N)` float64 NumPy matrix."""
        n = int(assembled["num_dofs"])
        row_ptr = assembled["row_ptr"]
        col_idx = assembled["col_idx"]
        vals = assembled["values"]
        mat = np.zeros((n, n), dtype=np.float64)
        for i in range(n):
            rbeg, rend = int(row_ptr[i]), int(row_ptr[i + 1])
            mat[i, col_idx[rbeg:rend]] = vals[rbeg:rend]
        return mat

    def solve_newton(
        self,
        model_part: KM.ModelPart,
        max_iterations: int = 10,
        tol: float = 1e-11,
        pattern: Optional[Dict[str, Any]] = None,
    ) -> Dict[str, Any]:
        """Solve a linear or nonlinear PDE directly using the compiled GPU runtime CSR assembler."""
        if pattern is None:
            pattern = self.build_csr_pattern(model_part)
        free = pattern["free_ids"]
        dof_refs = pattern["dof_refs"]
        history: List[float] = []
        last_asm: Dict[str, Any] = {}

        for it in range(max_iterations):
            last_asm = self.assemble_csr(model_part, pattern=pattern)
            rhs_free = last_asm["rhs"][free]
            res_norm = float(np.linalg.norm(rhs_free))
            history.append(res_norm)
            if res_norm < tol:
                break

            # Solve K_ff * du_f = rhs_f (optional scipy.sparse fast path, pure-NumPy dense fallback)
            try:
                import scipy.sparse as sp  # type: ignore
                import scipy.sparse.linalg as spla  # type: ignore

                n = int(last_asm["num_dofs"])
                A_csr = sp.csr_matrix((last_asm["values"], last_asm["col_idx"], last_asm["row_ptr"]), shape=(n, n))
                A_ff = A_csr[free, :][:, free].tocsc()
                du_free = spla.spsolve(A_ff, rhs_free)
            except Exception:
                A_dense = self.csr_to_dense(last_asm)
                A_ff = A_dense[np.ix_(free, free)]
                du_free = np.linalg.solve(A_ff, rhs_free)

            for loc_k, g_idx in enumerate(free):
                nd, kvar, _ = dof_refs[int(g_idx)]
                cur = float(nd.GetSolutionStepValue(kvar, 0))
                nd.SetSolutionStepValue(kvar, 0, cur + float(du_free[loc_k]))

            if float(np.linalg.norm(du_free)) < tol:
                # Recompute final residual for clean convergence history
                last_asm = self.assemble_csr(model_part, pattern=pattern)
                history.append(float(np.linalg.norm(last_asm["rhs"][free])))
                break

        return {
            "iterations": len(history),
            "residual_history": history,
            "converged": bool(history and history[-1] < max(tol * 10.0, 1e-10)),
            "assembled": last_asm,
        }
