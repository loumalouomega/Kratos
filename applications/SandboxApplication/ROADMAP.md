# SandboxApplication Roadmap

This document tracks planned work and future milestones for `SandboxApplication` beyond the completed v1 implementation (Phases 0–8).

---

## 1. Pure BSD-3-Clause Native Pipeline (FEniCSx Retained as Optional Fallback)

`SandboxApplication` now provides a **self-contained, pure BSD-3-Clause variational form compiler pipeline** with full v1 feature parity and zero dependency on `ufl`, `ffcx`, or `basix`, while retaining the `ffcx` backend intact as an optional fallback for legacy UFL scripts and FFCx-only extensions (`complex128`, `dS` DG, `RT1`/`N1curl`):

- [x] **Pure BSD pointwise variational compiler (`python_scripts/native_backend.py`) & upgraded `sympy_backend.py`**:
  - Supports all **8 Kratos geometries** (`Triangle2D3/2D6`, `Quadrilateral2D4/2D9`, `Tetrahedra3D4/3D10`, `Hexahedra3D8/3D27`).
  - Supports scalar, vector, equal-order mixed spaces (e.g. P1–P1 PSPG/SUPG Stokes), and mixed-order **Taylor–Hood** spaces (P2–P1, Q2–Q1).
  - Supports cell (`dx`) and tagged exterior facet (`ds`, `ds(tag)`) integrals with Nanson's formula for outward `FacetNormal` and exact `CellDiameter`.
  - Supports current and previous buffer steps (`(var, step)`), non-historical nodal coefficients, `Properties`/`ProcessInfo`/literal constants, `export_cpp(mode="kernel")`, and **pre-SymPy SHA-256 metadata caching** (warm cache hits in ~1–3 ms).
- [x] **Lightweight BSD-3-Clause Kratos Variational Form DSL (`python_scripts/dsl.py`) & native reference elements (`python_scripts/reference_elements.py`)**:
  - Concise UFL-like Python DSL (`Mesh`, `FunctionSpace`, `MixedFunctionSpace`, `Coefficient`, `TestFunction`, `TrialFunction`, `Constant`, `split`, `SpatialCoordinate`, `FacetNormal`, `CellDiameter`, `Identity`, `grad`, `div`, `sym`, `skew`, `inner`, `dot`, `outer`, `det`, `tr`, `inv`, `transpose`, `sqrt`, `ln`, `exp`, `sin`, `cos`, `conditional`, `derivative`, `dx`, `ds(tag)`).
  - Decoupled `reference_backend.py` from `basix` via pure BSD analytic Lagrange shape functions & Gauss quadrature rules in `reference_elements.py`.
- [x] **Auto-dispatch primary BSD backend with FEniCSx as optional fallback (`forms.py`)**:
  - `SandboxForm(..., backend="auto")` automatically compiles `dsl.Form` via the pure BSD `"native"` backend, `SymPyFormSpec` via `"sympy"`, and falls back to `"ffcx"` for `ufl.Form` (verified in `tests/test_native_dsl.py` including a zero-FEniCSx `sys.modules` guard test).

---

## 2. Export ("Bake") Runtime Forms into Standalone Kratos C++ Elements & Conditions

Allow users to graduate any prototyped `SandboxForm` into permanent, zero-dependency Kratos C++ source code (`.h`, `.cpp`, registration snippet, and GTest) — bridging runtime prototyping with Kratos's traditional `automatic_differentiation/` / `symbolic_generation/` workflow:

- [x] **`SandboxForm.export_cpp(...)` — `"kernel"` mode**:
  - Implemented in `python_scripts/cpp_exporter.py` (`extract_sanitized_c_kernels`, `export_element_kernel_mode`): inlines sanitized C++20 `tabulate_tensor_*` kernels inside an anonymous namespace (zero `ufcx.h`, zero `SandboxApplication`, zero `restrict` issues).
  - Emits idiomatic Kratos `Element` and optional `Condition` (for tagged `ds`/`ds(tag)` integrals) with `constexpr` Basix↔Kratos permutation arrays, direct Kratos variable packing, `Check()`, `GetSpecifications()`, and `save`/`load`.
  - Emits copy-pasteable `registration_snippet.inc` (`KRATOS_REGISTER_ELEMENT` / `KRATOS_REGISTER_CONDITION`), `CMakeLists.txt`, and standalone `test_*.cpp` Google Test (verified end-to-end by compiling and running against `KratosCore` in `test_cpp_exporter.py` to `< 1e-12`).
- [x] **`SandboxForm.export_cpp(...)` — `"sympy_gauss"` mode (Kratos-classic symbolic style)**:
  - Implemented in `export_element_sympy_gauss_mode`: pure BSD-3-Clause single-Gauss-point SymPy differentiation + CSE emitting human-readable `ComputeGaussPointLHSContribution` / `ComputeGaussPointRHSContribution` loops driven by Kratos's `ShapeFunctionsIntegrationPointsGradients` (compiled, executed, and verified to `< 1e-12` in `test_cpp_exporter.py`).
- [x] **Multi-geometry templated export**:
  - Implemented `SandboxForm.export_templated_cpp(forms, ...)` / `export_templated_element_cpp(...)` emitting a single templated `ClassName<TDim, TNumNodes>` with per-geometry `FormTraits<TDim, TNumNodes>` specializations and explicit template instantiations in both `"kernel"` and `"sympy_gauss"` modes (compiled, executed, and verified across `<2, 3>`, `<2, 4>`, and `<3, 4>` in `test_cpp_exporter.py`).

---

## 3. Extended Finite-Element Spaces, Integrals, and Material Models

- [x] **Mixed-order spaces**: Taylor–Hood (P2–P1, Q2–Q1, 3D P2–P1, Q2–Q1) and DG0 sub-elements supported via per-sub-element `basix_to_kratos` maps in `_extract_element_blocks` and explicit `SandboxDofEntry` tables (`dof_entries`) on `SandboxKernelBundle` / `SandboxElement` (verified on unstabilized P2–P1 `Triangle2D6` and Q2–Q1 `Quadrilateral2D9` Stokes in `test_extended_spaces.py` to `< 1e-10`).
- [x] **Gauss-point history variables & `ConstitutiveLaw` hooks**: added `SandboxElementState` (`custom_utilities/kernel_abi.h`) passed through `custom_data`, per-element `mCommittedState`/`mTrialState` buffers with `InitializeSolutionStep`/`FinalizeSolutionStep` commit lifecycle, automatic cloning and initialization of `Properties[CONSTITUTIVE_LAW]` per Gauss point, and `Serializer` round-trip persistence (verified in C++ GTest `SandboxElement_GaussPointStateLifecycleAndSerialization` and Python `test_gauss_point_state_and_constitutive_law_hook`).
- [x] **Discontinuous Galerkin (DG) & interior facet (`dS`) integrals**: added paired `cell+`/`cell-` support in `SandboxCondition::SetInteriorFacetParents` / `CalculateInteriorFacetAll`, `PackInteriorFacetCoefficients`, FFCx `offsets[2..3]` parsing, and coordinate-matched `link_interior_facet_conditions` computing Basix `quadrature_permutation[2]` for both CG and unshared-node DG meshes (verified on quadratic DG2 SIPG Poisson in `test_dg_sipg_poisson_interior_facets` to `< 1e-10`).
- [x] **$H(\mathrm{div})$ / $H(\mathrm{curl})$ & higher-order ($p \ge 3$) spaces**: added per-element `SandboxElement::SetDofTransform(signs, perm, cell_perm)` with selective `apply_dof_transform` coefficient handling, `needs_facet_permutations` forwarding, and `apply_edge_dof_orientations` for `RT1` and `N1curl` edge DOFs on `Triangle2D6` (verified in C++ GTest `SandboxElement_DofTransformSignAndPerm` and Python `test_hdiv_rt1_and_hcurl_n1curl_mixed_orientation` to `< 1e-11`).
- [x] **Complex-valued forms**: added `SandboxTabulateTensorComplex128` ABI, `scalar_type="complex128"` FFCx compilation, interleaved `(re_var, im_var)` variable/constant packing, and real $2 \times 2$ block assembly `[[Re J, -Im J], [Im J, Re J]]` / `[-Re F, -Im F]` in `SandboxElement` and `SandboxCondition` (verified on damped Helmholtz with complex absorbing Robin BC `ds(1)` in `test_complex128_helmholtz_with_absorbing_robin_bc` to `< 1e-11`).

---

## 4. Performance, Parallelism, and Platform Support

- [x] **Batched / SIMD assembly**: implemented `SandboxBatchEvaluator` (`custom_utilities/batch_evaluator.h/.cpp`) and optional `SandboxBatchTabulateTensorFloat64` ABI (`custom_utilities/kernel_abi.h`), evaluating OpenMP-parallel contiguous element chunks with zero per-element heap allocations (verified in C++ GTest `SandboxBatchEvaluator_MatchesSingleElement` and Python `evaluate_cell_batch`).
- [x] **Distributed MPI verification**: added `tests/test_mpi_distributed.py` and `test_mpirun_shared_and_node_local_cache` running `mpirun --oversubscribe -np 2` across both shared-filesystem and node-local cache directories, plus `DataCommunicator` rank-0 compile + `Barrier()` support for `-DUSE_MPI=ON` builds.
- [x] **Cross-platform support**: extended `compile_cache.py` with `shared_library_suffix`, `build_compile_command` (Linux GCC/Clang `-shared -lm`, macOS Apple Clang `-dynamiclib` `.dylib`, Windows MSVC `cl.exe /LD /Drestrict=__restrict /EXPORT:...` `.dll`), Windows `msvcrt` file locking, and DLL symbol export lists from both `ffcx_backend.py` and `sympy_backend.py` (unit-tested in `test_cross_platform_compile_commands`).
- [x] **Kratos `AnalysisStage` / `ProjectParameters.json` integration**: implemented `SandboxSolver` (`python_scripts/sandbox_solver.py`) and `SandboxAnalysis` (`python_scripts/sandbox_analysis.py`) compatible with standard Kratos `ProjectParameters.json`, `constraints_process_list`, `python_linear_solver_factory`, and `CoSimulationApplication` stage interfaces (verified in `tests/test_sandbox_analysis.py`).
