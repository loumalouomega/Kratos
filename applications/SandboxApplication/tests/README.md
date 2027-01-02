# Tests

Automated C++ (Google Test) and Python (`KratosUnittest`) verification suite for `SandboxApplication`.

## Running the Tests

```sh
# C++ GTests (no FEniCSx or SymPy required)
LD_LIBRARY_PATH=bin/Release/libs bin/Release/test/KratosSandboxCoreTest

# Python suite (direct)
PYTHONPATH=bin/Release LD_LIBRARY_PATH=bin/Release/libs python3 applications/SandboxApplication/tests/test_SandboxApplication.py

# Python suite (via Kratos test runner)
PYTHONPATH=bin/Release LD_LIBRARY_PATH=bin/Release/libs python3 kratos/python_scripts/testing/run_python_tests.py -a SandboxApplication
```

## Test Inventory

### C++ Google Tests (`KratosSandboxCoreTest` — 13 tests, zero Python/FEniCSx)

| File | Scope | Count |
| :--- | :--- | :---: |
| `cpp_tests/test_sandbox_application.cpp` | `SANDBOX_KERNEL_ID` & `SANDBOX_KERNEL_KEY` registration. | 1 |
| `cpp_tests/test_sandbox_element.cpp` | Analytic P1 2D3N & 3D4N stiffness/residual + Neumann `SandboxCondition`, OpenMP parallel assembly (200 elements), `StreamSerializer` round-trip, `SandboxBatchEvaluator` vs single-element assembly, `SandboxElementState` GP-history lifecycle & serialization, `SetDofTransform` sign/permutation scattering, separate mass/damping/lumped-mass/derivative-vector overrides, `CalculateOnIntegrationPoints`/`Calculate`/`GetIntegrationMethod` post-processing, `SandboxConstitutiveLawEvalFn` callback + stateful `InitializeSolutionStep`/`FinalizeSolutionStep` commit lifecycle, adjoint transpose (`CalculateFirstDerivativesLHS`) & `CalculateSensitivityMatrix`, and `SandboxBlockBuilderAndSolver` batched assembly vs standard `ResidualBasedBlockBuilderAndSolver`. | 12 |

### Python `KratosUnittest` Suite (`test_SandboxApplication.py` — 93 tests across 31 modules)

| File | Scope | Count |
| :--- | :--- | :---: |
| `generalTests.py` | Application import and `SANDBOX_KERNEL_ID`/`SANDBOX_KERNEL_KEY` registration. | 1 |
| `test_compare_laplacian.py` | Built-in C kernel `SandboxElement2D3N` vs `LaplacianElement2D3N` (`< 1e-10`). | 1 |
| `test_permutations.py` | Two-way coordinate mapping, perturbed-geometry shape functions, and Basix facet tables across all 8 geometries. | 1 (8 subtests) |
| `test_poisson_mms.py` | Single-element tensors vs pure-BSD reference backend (`1e-12`) + 2D & 3D Poisson MMS ($L^2$ order $p+1$, $H^1$ order $p$, `±0.1`) across all 8 geometries. | 3 |
| `test_elasticity.py` | 2D/3D elasticity patch tests + comparison vs `SmallDisplacementElement2D3N` (`< 1e-10`). | 2 |
| `test_nonlinear_tangent.py` | Nonlinear diffusion & 2D/3D neo-Hookean hyperelasticity: central FD tangent (`< 1e-6`) + quadratic Newton convergence. | 2 |
| `test_neumann_robin.py` | 2D Neumann/Robin tagged `ds(1)`/`ds(2)` (`Triangle2D3`, `Quadrilateral2D4`) + 3D `FacetNormal` (`Tetrahedra3D4`, `Hexahedra3D8`). | 2 |
| `test_transient_heat.py` | Transient heat MMS (BDF1 order `1.0 ± 0.1`, BDF2 order `2.0 ± 0.1`) + nodal non-historical coefficient. | 2 |
| `test_restart.py` | `FileSerializer` save/load of `SandboxElement` + `SandboxCondition` with `SANDBOX_KERNEL_KEY` fallback resolution. | 1 |
| `test_mpi_cache.py` | Cache hit, `0700` permissions, SHA-256 tamper rejection, compiler diagnostics, 4-process `flock` race, cross-platform Linux/macOS/MSVC command builders, MPI rank-0 + `Barrier()` protocol, and `mpirun -np 2` shared & node-local cache tests (helper: `test_mpi_distributed.py`). | 6 |
| `test_stokes_ns.py` | Equal-order P1–P1 PSPG Stokes vs `SymbolicStokes2D3N` + Re=100 SUPG/PSPG Navier-Stokes cavity. | 2 |
| `test_sympy_backend.py` | BSD-only `SymPyFormSpec` backend vs `LaplacianElement2D3N` and `SmallDisplacementElement2D3N` (`< 1e-10`). | 2 |
| `test_sandbox_analysis.py` | End-to-end `SandboxAnalysis` (`AnalysisStage`) + `SandboxSolver` driven by `ProjectParameters.json`. | 1 |
| `test_extended_spaces.py` | Mixed-order Taylor–Hood P2–P1 & Q2–Q1 Stokes, Gauss-point `SandboxElementState` & `ConstitutiveLaw` hook, DG2 SIPG interior facets (`dS`), $H(\mathrm{div})$ `RT1` & $H(\mathrm{curl})$ `N1curl` mixed-orientation transforms, and `complex128` Helmholtz with absorbing Robin BC. | 6 |
| `test_cpp_exporter.py` | Standalone C++20 compilation & execution against `KratosCore` for `export_cpp(mode="kernel")`, `export_cpp(mode="sympy_gauss")` (both `SymPyFormSpec` and `dsl.Form`), and `export_templated_cpp<TDim, TNumNodes>`. | 4 |
| `test_native_dsl.py` | Pure BSD-3-Clause `dsl` + `native_backend` (all blocking `ufl`/`ffcx`/`basix`): zero-FEniCSx guard, all 8 core geometries, 3D Neo-Hookean `Tetrahedra3D10`, BDF2 + `ds(tag)` Robin, PSPG & Taylor–Hood P2–P1 Stokes, DG2 SIPG `dS`, `complex128` Helmholtz, `RT1` & `N1curl` mixed-orientation, and all 12 extended geometries (1D curves, 3D prisms & pyramids, 3D embedded surface Laplace–Beltrami). | 13 |
| `test_stabilization.py` | Pure BSD-3-Clause stabilization & VMS suite (blocking `ufl`/`ffcx`/`basix`): `MetricTensor`/streamline length, curved `Triangle2D6` Hessians & `laplacian` + FD Jacobian, `FacetArea`/`FacetDiameter`, `stop_grad`, high-Péclet ($Pe \approx 10^3$) skew advection (Galerkin vs SUPG vs GLS vs YZβ+Codina DC vs CIP `dS`), Cook's membrane ($\nu = 0.4999$, locking Q1 vs FIC Q1–Q1, Q1–P0 & `SmallDisplacementMixedVolumetricStrainElement2D4N`), undrained Biot, Helmholtz GLS, and lid-driven cavity ASGS (vs `QSVMS2D3N`), OSS (`L2ProjectionProcess`), and transient DSS (`GaussPointState` + `FileSerializer` restart). | 4 |
| `test_dynamics_future.py` | Pure BSD-3-Clause dynamics & `Kratos::Future` suite (blocking `ufl`/`ffcx`/`basix`): 2D elastodynamics with Bossak (`< 1e-10` vs `SmallDisplacementElement2D3N`) & BDF2, undamped energy conservation (`< 1e-10`) vs Rayleigh + boundary Lysmer–Kuhlemeyer `ds(1)` damper dissipation, 1D quadratic `Line2D3` rod modal frequencies (`< 5e-4`) + lumped mass row-sum, `Kratos::Future::BDFScheme` assembly contract (`< 1e-12`), and standalone C++20 dynamic `export_cpp(mode="kernel")` verification (`< 1e-12`). | 5 |
| `test_postprocessing.py` | Pure BSD-3-Clause post-processing & VTK suite (blocking `ufl`/`ffcx`/`basix`): 2D `Quadrilateral2D4` & 3D `Tetrahedra3D4` stress/strain/von Mises vs `SmallDisplacementElement` (`< 1e-10`), `VtkOutput` GP & extrapolated fields (`< 1e-5`), elemental Dirichlet energy (`< 1e-11`) & P2 `Triangle2D6` residual a posteriori error estimator ($O(h^2)$), 3D Neo-Hookean `Hexahedra3D8` with `GI_GAUSS_3` (27 GPs) & `GaussPointState`, and standalone C++20 post-processing `export_cpp(mode="kernel")` verification (`< 1e-12`). | 5 |
| `test_constitutive_law_bridge.py` | Pure BSD-3-Clause `dsl.constitutive_law` bridge suite (blocking `ufl`/`ffcx`/`basix`): 2D plane-strain/plane-stress, 3D isotropic & 2D anisotropic (`UserProvidedLinearElastic2DLaw`) elasticity vs `SmallDisplacementElement` (`< 1e-10`), coupled 2D thermo-elasticity & finite-strain Total Lagrangian PK2 (`< 1e-6` central-FD tangent), stateful 2D isotropic damage cyclic loading/unloading with quadratic Newton & irreversible `FinalizeSolutionStep` commit, and standalone C++20 `export_cpp(mode="kernel")` against `KratosCore` + `KratosStructuralMechanicsCore` (`< 1e-10`). | 4 |
| `test_sensitivities.py` | Pure BSD-3-Clause automatic adjoint & parameter/shape sensitivities (blocking `ufl`/`ffcx`/`basix`): non-symmetric advection–diffusion, converged nonlinear Newton diffusion, and 2D Q4 elasticity compliance (`dC/dE = -C/E < 1e-10`, nodal `SHAPE_SENSITIVITY` vs full-solve central FD `< 1e-6`). | 3 |
| `test_batched_builder.py` | Pure BSD-3-Clause `SandboxBlockBuilderAndSolver` SIMD batched assembly (blocking `ufl`/`ffcx`/`basix`): Q4 Poisson + Neumann, nonlinear Newton diffusion, and 2D elasticity matching standard `ResidualBasedBlockBuilderAndSolver` (`< 1e-12`) + dynamic fallback safety. | 3 |
| `test_ale_fsi.py` | Pure BSD-3-Clause Updated Lagrangian / ALE & FSI workflows (blocking `ufl`/`ffcx`/`basix`): UL vs TL Neo-Hookean (`< 1e-10`), ALE moving-mesh GCL (`< 1e-12`), and partitioned FSI with Aitken relaxation (`< 1e-9`) + `CoSimulationApplication` JSON schema. | 3 |
| `test_cutfem_mortar.py` | Pure BSD-3-Clause 2D Cut-FEM & non-matching Mortar interfaces (blocking `ufl`/`ffcx`/`basix`): tilted level-set Cut-FEM Nitsche (`< 1e-11` + $O(h^2)$) and non-matching `3×3` vs `5×5` Tri3/Quad4 Mortar (`< 1e-11`). | 2 |
| `test_field_split.py` | Pure BSD-3-Clause field-split DOF index sets & Schur GMRES (blocking `ufl`/`ffcx`/`basix`): Taylor–Hood P2–P1 & stabilized P1–P1 Stokes disjoint `EquationId` splits, Schur GMRES vs monolithic (`< 1e-10`), and `LinearSolversApplication`/`TrilinosApplication` JSON validation. | 2 |
| `test_aot_cache.py` | Pure BSD-3-Clause HPC AOT & cache management (blocking `ufl`/`ffcx`/`basix`): `inspect_cache`, LRU `enforce_cache_quota`, `clear_cache`, `aot_cli precompile/verify/inspect`, and relocatable read-only (`0500`) compiler-free `KRATOS_SANDBOX_AOT_ONLY=1` execution (`< 1e-12`). | 2 |
| `test_benchmark_and_ci.py` | Pure BSD-3-Clause benchmark runner (`run_benchmarks`, Markdown/JSON reports, baseline regression gating) & `.github/workflows/sandbox_application.yml` CI matrix validation. | 2 |
| `test_gpu_codegen.py` | Pure BSD-3-Clause GPU codegen (blocking `ufl`/`ffcx`/`basix`): exports Kokkos, SYCL, and OpenMP-target batched Q4 elasticity kernels, compiles all three with `g++ -std=c++20 -O2 -Wall -Wextra`, and verifies batched LHS/RHS vs CPU `SandboxElement` (`< 1e-10`). | 1 |
| `test_higher_order_serendipity_nurbs.py` | Pure BSD-3-Clause higher-order ($p \ge 3$), Serendipity Q8/H20 & IGA NURBS suite (blocking `ufl`/`ffcx`/`basix`): Kronecker/POU/FD-grad/Hessians across all 7 new geometries (`Line2D4/5`, `Triangle2D10/15`, `Quadrilateral2D8/3D8`, `Hexahedra3D20`), exact cubic/quartic/serendipity polynomial recovery (`< 1e-11`), and exact NURBS circular arcs (`< 1e-14`) with $O(h^3)$ convergence. | 4 |
| `test_cutfem_mortar_3d.py` | Pure BSD-3-Clause 3D Marching-Tetrahedra Cut-FEM & 3D non-matching surface Mortar suite (blocking `ufl`/`ffcx`/`basix`): tilted-plane 3D Cut-FEM Nitsche (`< 1e-11`) on `Tetrahedra3D4` & `Hexahedra3D8`, and `2×2×2` vs `3×3×3` 3D planar Mortar (`< 1e-11`) on `Hexahedra3D8` & `Tetrahedra3D4`. | 2 |
| `test_gpu_runtime.py` | Pure BSD-3-Clause live GPU runtime CSR assembly suite (blocking `ufl`/`ffcx`/`basix`): live compile + cache-hit + parallel atomic CSR assembly (`< 1e-10`) & linear solve (`< 1e-11`) across Kokkos/SYCL/OpenMP-target on 2D `Quadrilateral2D4` elasticity, plus 3D nonlinear `Tetrahedra3D4` Newton matching CPU (`< 1e-11`). | 2 |

## Full Documentation

- [Benchmarks and Test Suite Reference](../../../docs/pages/Applications/Sandbox_Application/Validation/Benchmarks_And_Tests.md)
