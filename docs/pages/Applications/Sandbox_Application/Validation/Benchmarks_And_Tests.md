---
title: Benchmarks and Test Suite Reference
keywords: benchmarks, performance, mms, convergence, verification, tests, gtest, unittest
tags: [sandbox, validation, benchmarks, tests, SandboxApplication]
sidebar: sandbox_application
summary: Verification matrix (5 C++ GTests + 23 Python tests) and performance benchmarks comparing SandboxElement against native Kratos elements.
---

## 1. Performance Benchmarks

Measured on a 40×40 unit square (`3,200` `Triangle2D3` elements, Release build, GCC 13.3, 10 repetitions of `CalculateLocalSystem` over all elements):

| Formulation | `SandboxElement2D3N` (µs/elem) | Native Kratos Element (µs/elem) | Ratio (Sandbox / Native) | Cold Compile (FFCx + GCC) | Warm Cache Hit |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 2D Poisson (`TEMPERATURE`) | 1.451 | 1.626 (`LaplacianElement2D3N`) | 0.89× | 0.324 s | 3.09 ms |
| 2D Plane-Strain Elasticity (`DISPLACEMENT`) | 1.485 | 2.921 (`SmallDisplacementElement2D3N`) | 0.51× | 0.407 s | 1.48 ms |

Because FFCx emits unrolled `-O3 -march=native` C99 kernels and `SandboxElement` uses stack buffers with zero Python/mutex overhead, per-element assembly matches or exceeds hand-written native Kratos elements.

## 2. Verification Matrix

### C++ Google Test Suite (`KratosSandboxCoreTest` — 5 tests, FEniCS-free)

| Test | Verifies |
| :--- | :--- |
| `SandboxElement_Poisson2D3NAnalyticStiffness` | Exact analytic P1 triangle stiffness matrix and residual (`1e-12`). |
| `SandboxElement_Poisson3D4NAnalyticStiffness` | Exact analytic P1 tetrahedron stiffness matrix and residual (`1e-12`). |
| `SandboxCondition_Neumann2D2N` | Exterior facet `SandboxCondition2D2N` Neumann load vector on parent triangle (`1e-12`). |
| `SandboxElement_OpenMPThreadSafety` | Parallel OpenMP assembly over 200 elements with zero race conditions. |
| `SandboxElement_SerializerRoundTrip` | `StreamSerializer` save/load round-trip via `SANDBOX_KERNEL_KEY`. |

### Python `KratosUnittest` Suite (`test_SandboxApplication.py` — 23 tests)

| Module | Verification Criteria |
| :--- | :--- |
| `generalTests.py` | Application import and `SANDBOX_KERNEL_ID` / `SANDBOX_KERNEL_KEY` registration. |
| `test_compare_laplacian.py` | Built-in C kernel `SandboxElement2D3N` matches `LaplacianElement2D3N` (`< 1e-10`). |
| `test_permutations.py` | Two-way reference coordinate mapping, perturbed-geometry shape functions, and Basix facet tables on all 8 geometries (`1e-12`). |
| `test_poisson_mms.py` | Single-element tensors vs NumPy/Basix reference (`1e-12`) + 2D & 3D MMS ($L^2$ order $p+1 \pm 0.1$, $H^1$ order $p \pm 0.1$) on all 8 geometries. |
| `test_elasticity.py` | 2D/3D linear patch tests (`1e-10`) + exact match vs `SmallDisplacementElement2D3N` (`< 1e-10`). |
| `test_nonlinear_tangent.py` | Nonlinear diffusion & 2D/3D neo-Hookean hyperelasticity: central FD tangent (`< 1e-6`) + quadratic Newton convergence (`order > 1.7`). |
| `test_neumann_robin.py` | Tagged `ds(1)`/`ds(2)` Neumann/Robin (2D tri/quad) & `FacetNormal` (3D tet/hex) exact recovery (`1e-10`). |
| `test_transient_heat.py` | Transient heat MMS: BDF1 order `1.0 ± 0.1`, BDF2 order `2.0 ± 0.1`, plus non-historical nodal coefficient (`1e-10`). |
| `test_restart.py` | `FileSerializer` save/load with `SandboxElement` + `SandboxCondition`, cleared registry, new `kernel_id`, `SANDBOX_KERNEL_KEY` recovery (`1e-10`). |
| `test_mpi_cache.py` | Cache hit speedup, `0700` dir mode, SHA-256 tamper rejection, `SandboxCompileError` diagnostics, 4-process `flock` race, MPI rank-0 + `Barrier()`. |
| `test_stokes_ns.py` | P1–P1 PSPG Stokes lid-driven cavity vs `SymbolicStokes2D3N` (`< 5%` L2 vel diff) + Re=100 SUPG/PSPG Navier-Stokes cavity. |
| `test_sympy_backend.py` | BSD-only SymPy backend matches `LaplacianElement2D3N` and `SmallDisplacementElement2D3N` (`< 1e-10`). |
