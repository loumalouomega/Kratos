---
title: Benchmarks and Test Suite Reference
keywords: benchmarks, performance, mms, convergence, verification, tests, gtest, unittest, native, bsd, cpp_exporter
tags: [sandbox, validation, benchmarks, tests, SandboxApplication]
sidebar: sandbox_application
summary: Verification matrix (13 C++ GTests + 93 Python tests across 31 modules) and performance benchmarks comparing Native BSD, FFCx, and native Kratos elements.
---

## 1. Performance Benchmarks

Measured on a 40×40 unit square (`3,200` `Triangle2D3` elements, Release build, GCC 13.3, 10 repetitions of `CalculateLocalSystem` over all elements):

| Formulation | `SandboxElement2D3N` (µs/elem) | Native Kratos Element (µs/elem) | Ratio | Cold Compile | Warm Cache Hit |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 2D Poisson (`TEMPERATURE`, FFCx C++ loop) | 1.451 | 1.626 (`LaplacianElement2D3N`) | 0.89× vs Native | 0.324 s | 3.09 ms |
| 2D Plane-Strain Elasticity (`DISPLACEMENT`, FFCx C++ loop) | 1.485 | 2.921 (`SmallDisplacementElement2D3N`) | 0.51× vs Native | 0.407 s | 1.48 ms |
| 2D Poisson (`TEMPERATURE`, Python loop: Native BSD vs FFCx) | **6.058** (Native BSD) vs 7.866 (FFCx) | — | **0.77×** (Native / FFCx) | ~0.25 s | ~2 ms |

Because both the pure-BSD pointwise C99 compiler and the optional FFCx backend emit optimized `-O3` C99 kernels and `SandboxElement` uses stack buffers with zero Python/mutex overhead (with identity node/DOF permutations in the native backend), per-element assembly matches or exceeds hand-written native Kratos elements. Nightly automated tracking is provided by `python_scripts/benchmark_runner.py` and `.github/workflows/sandbox_application.yml`.

## 2. Verification Matrix

### C++ Google Test Suite (`KratosSandboxCoreTest` — 13 tests, FEniCS-free & Python-free)

| Test | Verifies |
| :--- | :--- |
| `SandboxApplication_VariablesRegistered` | `SANDBOX_KERNEL_ID` & `SANDBOX_KERNEL_KEY` variable registration. |
| `SandboxElement_Poisson2D3NAnalyticStiffnessAndResidual` | Exact analytic P1 triangle stiffness, residual, and Neumann `SandboxCondition2D2N` (`1e-12`). |
| `SandboxElement_Poisson3D4NAnalyticStiffness` | Exact analytic P1 tetrahedron stiffness matrix and residual (`1e-12`). |
| `SandboxElement_OpenMPThreadSafety` | Parallel OpenMP assembly over 200 elements with zero race conditions. |
| `SandboxElement_SerializerRoundTrip` | `StreamSerializer` save/load round-trip via `SANDBOX_KERNEL_KEY`. |
| `SandboxBatchEvaluator_MatchesSingleElement` | OpenMP batched chunk assembly matches single-element `CalculateLocalSystem` (`1e-12`). |
| `SandboxElement_GaussPointStateLifecycleAndSerialization` | `SandboxElementState` trial/commit lifecycle and `StreamSerializer` persistence. |
| `SandboxElement_DofTransformSignAndPerm` | `SetDofTransform` sign & permutation scattering for $H(\mathrm{div})$ / $H(\mathrm{curl})$ DOFs (`1e-12`). |
| `SandboxElement_MassDampingLumpedAndDerivatives` | Separate consistent `CalculateMassMatrix`, `CalculateDampingMatrix`, row-sum `CalculateLumpedMassVector`, `GetFirstDerivativesVector`, `GetSecondDerivativesVector`, and `SandboxCondition` damping + delegated derivative vectors (`1e-12`). |
| `SandboxElement_PostprocessOnIntegrationPointsAndCalculate` | `GetIntegrationMethod()`, `CalculateOnIntegrationPoints` (`double`, zero-padded `array_1d<double, 3>`, `Vector`, `Matrix`, `INTEGRATION_WEIGHT`), `ElementalIntegral` & GP-average `Calculate()`, and dynamic `GetSpecifications()` output listing (`1e-12`). |
| `SandboxElement_ConstitutiveLawCallbackAndHistoryCommit` | `SandboxConstitutiveLawEvalFn` callback evaluation, missing `CONSTITUTIVE_LAW` rejection in `Check()`, stateful `InitializeSolutionStep` / `FinalizeSolutionStep` forwarding (`InitializeMaterialResponse` / `FinalizeMaterialResponse`), irreversible history commit, and secant unloading (`1e-12`). |
| `SandboxElement_AdjointTransposeAndSensitivityMatrix` | `CalculateFirstDerivativesLHS` ($-\mathbf{K}^T$), `assemble_transposed_lhs`, and both `CalculateSensitivityMatrix` overloads (`Variable<double>` and `Variable<array_1d<double, 3>>` with Basix↔Kratos row mapping, `1e-12`). |
| `SandboxBlockBuilderAndSolver_MatchesStandardBuilder` | SIMD batched `SandboxBlockBuilderAndSolver::Build`/`BuildLHS`/`BuildRHS` matches `ResidualBasedBlockBuilderAndSolver` (`1e-12`). |

### Python `KratosUnittest` Suite (`test_SandboxApplication.py` — 93 tests across 31 modules)

| Module | Count | Verification Criteria |
| :--- | :---: | :--- |
| `generalTests.py` | 1 | Application import and `SANDBOX_KERNEL_ID` / `SANDBOX_KERNEL_KEY` registration. |
| `test_compare_laplacian.py` | 1 | Built-in C kernel `SandboxElement2D3N` matches `LaplacianElement2D3N` (`< 1e-10`). |
| `test_permutations.py` | 1 | Two-way reference coordinate mapping, perturbed-geometry shape functions, and Basix facet tables on all 8 geometries (`1e-12`). |
| `test_poisson_mms.py` | 3 | Single-element tensors vs pure-BSD NumPy reference (`1e-12`) + 2D & 3D MMS ($L^2$ order $p+1 \pm 0.1$, $H^1$ order $p \pm 0.1$) on all 8 geometries. |
| `test_elasticity.py` | 2 | 2D/3D linear patch tests (`1e-10`) + exact match vs `SmallDisplacementElement2D3N` (`< 1e-10`). |
| `test_nonlinear_tangent.py` | 2 | Nonlinear diffusion & 2D/3D neo-Hookean hyperelasticity: central FD tangent (`< 1e-6`) + quadratic Newton convergence (`order > 1.7`). |
| `test_neumann_robin.py` | 2 | Tagged `ds(1)`/`ds(2)` Neumann/Robin (2D tri/quad) & `FacetNormal` (3D tet/hex) exact recovery (`1e-10`). |
| `test_transient_heat.py` | 2 | Transient heat MMS: BDF1 order `1.0 ± 0.1`, BDF2 order `2.0 ± 0.1`, plus non-historical nodal coefficient (`1e-10`). |
| `test_restart.py` | 1 | `FileSerializer` save/load with `SandboxElement` + `SandboxCondition`, cleared registry, new `kernel_id`, `SANDBOX_KERNEL_KEY` recovery (`1e-10`). |
| `test_mpi_cache.py` | 6 | Cache hit speedup, `0700` dir mode, SHA-256 tamper rejection, `SandboxCompileError` diagnostics, 4-process `flock` race, cross-platform Linux/macOS/MSVC compile specs, MPI rank-0 + `Barrier()`, and real `mpirun -np 2` shared/node-local cache runs (`test_mpi_distributed.py`). |
| `test_stokes_ns.py` | 2 | P1–P1 PSPG Stokes lid-driven cavity vs `SymbolicStokes2D3N` (`< 5%` L2 vel diff) + Re=100 SUPG/PSPG Navier-Stokes cavity. |
| `test_sympy_backend.py` | 2 | Pure BSD `SymPyFormSpec` backend matches `LaplacianElement2D3N` and `SmallDisplacementElement2D3N` (`< 1e-10`). |
| `test_sandbox_analysis.py` | 1 | `SandboxAnalysis` (`AnalysisStage`) + `SandboxSolver` driven by `ProjectParameters.json`. |
| `test_extended_spaces.py` | 6 | Mixed-order Taylor–Hood P2–P1 & Q2–Q1 Stokes, Gauss-point `SandboxElementState` & `ConstitutiveLaw` hook, DG2 SIPG interior facets (`dS`), $H(\mathrm{div})$ `RT1` & $H(\mathrm{curl})$ `N1curl` orientation transforms, and `complex128` Helmholtz with absorbing Robin BC. |
| `test_cpp_exporter.py` | 4 | Standalone C++20 compilation & execution against `KratosCore` for `export_cpp(mode="kernel")`, `export_cpp(mode="sympy_gauss")` (both `SymPyFormSpec` and `dsl.Form`), and `export_templated_cpp<TDim, TNumNodes>` (`< 1e-12` match vs runtime `SandboxElement`/`SandboxCondition`). |
| `test_native_dsl.py` | 13 | Pure BSD-3-Clause `dsl` + `native_backend` (blocking `ufl`/`ffcx`/`basix`): zero-FEniCSx guard, all 8 core geometries (`1e-12`), 3D Neo-Hookean `Tetrahedra3D10`, BDF2 + `ds(tag)` Robin, PSPG & Taylor–Hood P2–P1 Stokes, DG2 SIPG `dS` (`< 1e-10`), `complex128` Helmholtz (`< 1e-11`), `RT1` & `N1curl` mixed-orientation (`< 1e-11`), and all 12 extended geometries (1D curves, 3D prisms & pyramids, 3D embedded surface Laplace–Beltrami to `< 1e-10`). |
| `test_stabilization.py` | 4 | Pure BSD-3-Clause stabilization & VMS suite (blocking `ufl`/`ffcx`/`basix`): `MetricTensor`/streamline length (`1e-10`), curved `Triangle2D6` Hessians & `laplacian` (`1e-11`) + FD Jacobian (`1e-7`), `FacetArea`/`FacetDiameter` (`1e-11`), `stop_grad` (`1e-12`), high-Péclet ($Pe \approx 10^3$) skew advection (Galerkin vs SUPG vs GLS vs YZβ+Codina DC vs CIP `dS`), Cook's membrane ($\nu = 0.4999$, locking Q1 vs FIC Q1–Q1, Q1–P0 & `SmallDisplacementMixedVolumetricStrainElement2D4N`), undrained Biot, Helmholtz GLS, and cavity ASGS (vs `QSVMS2D3N`), OSS (`L2ProjectionProcess`), and transient DSS (`GaussPointState` + `FileSerializer` restart). |
| `test_dynamics_future.py` | 5 | Pure BSD-3-Clause dynamics & `Kratos::Future` suite (blocking `ufl`/`ffcx`/`basix`): 2D elastodynamics with Bossak (`< 1e-10` vs `SmallDisplacementElement2D3N`) & BDF2, undamped energy conservation (`< 1e-10`) vs Rayleigh + boundary Lysmer–Kuhlemeyer `ds(1)` damper dissipation, 1D quadratic `Line2D3` rod modal frequencies (`< 5e-4`) + lumped mass row-sum (`< 1e-12`), `Kratos::Future::BDFScheme` assembly contract (`< 1e-12`), and standalone C++20 dynamic `export_cpp(mode="kernel")` verification (`< 1e-12`). |
| `test_postprocessing.py` | 5 | Pure BSD-3-Clause post-processing & VTK suite (blocking `ufl`/`ffcx`/`basix`): 2D `Quadrilateral2D4` & 3D `Tetrahedra3D4` stress/strain/von Mises vs `SmallDisplacementElement` (`< 1e-10`), `VtkOutput` GP & extrapolated `.vtk` fields (`< 1e-5`), elemental Dirichlet energy (`< 1e-11`) & P2 `Triangle2D6` residual a posteriori error estimator ($O(h^2)$), 3D Neo-Hookean `Hexahedra3D8` with `GI_GAUSS_3` (27 GPs) & `GaussPointState`, and standalone C++20 post-processing `export_cpp(mode="kernel")` verification (`< 1e-12`). |
| `test_constitutive_law_bridge.py` | 4 | Pure BSD-3-Clause `dsl.constitutive_law` bridge suite (blocking `ufl`/`ffcx`/`basix`): 2D plane-strain/plane-stress, 3D isotropic & 2D anisotropic (`UserProvidedLinearElastic2DLaw`) elasticity vs `SmallDisplacementElement` (`< 1e-10`), coupled 2D thermo-elasticity & finite-strain Total Lagrangian PK2 (`< 1e-6` central-FD tangent), stateful 2D isotropic damage cyclic loading/unloading with quadratic Newton & irreversible `FinalizeSolutionStep` commit, and standalone C++20 `export_cpp(mode="kernel")` against `KratosCore` + `KratosStructuralMechanicsCore` (`< 1e-10`). |
| `test_sensitivities.py` | 3 | Pure BSD-3-Clause discrete adjoint & parameter/shape sensitivity suite (blocking `ufl`/`ffcx`/`basix`): non-symmetric advection–diffusion, nonlinear diffusion, and 2D Q4 elasticity compliance (`dC/dE = -C/E < 1e-10`, nodal `SHAPE_SENSITIVITY` vs central FD `< 1e-6`). |
| `test_batched_builder.py` | 3 | Pure BSD-3-Clause `SandboxBlockBuilderAndSolver` SIMD batched assembly (blocking `ufl`/`ffcx`/`basix`): Q4 Poisson + Neumann, nonlinear Newton diffusion, and 2D elasticity matching standard `ResidualBasedBlockBuilderAndSolver` (`< 1e-12`) + dynamic fallback safety. |
| `test_ale_fsi.py` | 3 | Pure BSD-3-Clause Updated Lagrangian / ALE & FSI suite (blocking `ufl`/`ffcx`/`basix`): UL vs TL Neo-Hookean (`< 1e-10`), ALE GCL (`< 1e-12`), and Aitken partitioned FSI (`< 1e-9`) + `CoSimulationApplication` JSON schema. |
| `test_cutfem_mortar.py` | 2 | Pure BSD-3-Clause 2D Cut-FEM & non-matching Mortar suite (blocking `ufl`/`ffcx`/`basix`): tilted level-set Cut-FEM Nitsche (`< 1e-11` + $O(h^2)$) and non-matching `3×3` vs `5×5` Tri3/Quad4 Mortar (`< 1e-11`). |
| `test_field_split.py` | 2 | Pure BSD-3-Clause field-split DOF index sets & Schur GMRES (blocking `ufl`/`ffcx`/`basix`): Taylor–Hood P2–P1 & stabilized P1–P1 Stokes disjoint `EquationId` splits, Schur GMRES vs monolithic (`< 1e-10`), and `LinearSolversApplication`/`TrilinosApplication` JSON validation. |
| `test_aot_cache.py` | 2 | Pure BSD-3-Clause HPC AOT & cache management (blocking `ufl`/`ffcx`/`basix`): `inspect_cache`, LRU `enforce_cache_quota`, `clear_cache`, `aot_cli precompile/verify/inspect`, and relocatable read-only (`0500`) compiler-free `KRATOS_SANDBOX_AOT_ONLY=1` solve (`< 1e-12`). |
| `test_benchmark_and_ci.py` | 2 | Pure BSD-3-Clause benchmark runner (`run_benchmarks`, Markdown/JSON reports, baseline regression gate) & `.github/workflows/sandbox_application.yml` CI matrix schema validation. |
| `test_gpu_codegen.py` | 1 | Pure BSD-3-Clause GPU codegen (blocking `ufl`/`ffcx`/`basix`): Kokkos, SYCL, and OpenMP-target batched Q4 elasticity kernels compiled with `g++ -std=c++20 -O2 -Wall -Wextra` and verified against CPU `SandboxElement` (`< 1e-10`). |
| `test_higher_order_serendipity_nurbs.py` | 4 | Pure BSD-3-Clause higher-order ($p \ge 3$), Serendipity Q8/H20 & IGA NURBS suite (blocking `ufl`/`ffcx`/`basix`): Kronecker/POU/FD-grad/Hessians across all 7 new geometries (`Line2D4/5`, `Triangle2D10/15`, `Quadrilateral2D8/3D8`, `Hexahedra3D20`), exact cubic/quartic/serendipity recovery (`< 1e-11`), and exact NURBS circular arcs (`< 1e-14`) with $O(h^3)$ convergence. |
| `test_cutfem_mortar_3d.py` | 2 | Pure BSD-3-Clause 3D Marching-Tetrahedra Cut-FEM & 3D non-matching surface Mortar suite (blocking `ufl`/`ffcx`/`basix`): tilted-plane 3D Cut-FEM Nitsche (`< 1e-11`) on `Tetrahedra3D4` & `Hexahedra3D8`, and `2×2×2` vs `3×3×3` 3D planar Mortar (`< 1e-11`) on `Hexahedra3D8` & `Tetrahedra3D4`. |
| `test_gpu_runtime.py` | 2 | Pure BSD-3-Clause live GPU runtime CSR assembly suite (blocking `ufl`/`ffcx`/`basix`): live compile + cache-hit + parallel atomic CSR assembly (`< 1e-10`) & linear solve (`< 1e-11`) across Kokkos/SYCL/OpenMP-target on 2D `Quadrilateral2D4` elasticity, plus 3D nonlinear `Tetrahedra3D4` Newton matching CPU (`< 1e-11`). |
