---
title: Architecture, Cache, Export, and Restart
keywords: architecture, kernel registry, kernel bundle, batch evaluator, compile cache, cpp exporter, mpi, openmp, serializer, restart
tags: [sandbox, implementation, architecture, cache, export, restart, SandboxApplication]
sidebar: sandbox_application
summary: C++ architecture of SandboxElement, SandboxCondition, SandboxBatchEvaluator, SandboxKernelBundle, and KernelRegistry; two-level cross-platform compile cache; standalone C++20 export; and Serializer restart.
---

## 1. C++ Core Components

### `SandboxKernelBundle` (`custom_utilities/kernel_bundle.h`)
An immutable runtime descriptor (once registered) storing:
- `key` (content hash), `geometry_name`, `num_nodes`, `num_dofs`, `use_current_coordinates`, `is_complex`
- `dof_variables` plus optional mixed-order `dof_node_indices` / `dof_var_indices` (and `dof_var_imag_indices` for `complex128`)
- `geom_basix_to_kratos` and `ufc_to_kratos_dof` permutation vectors (identity for the pure-BSD `native` backend)
- Cell residual & Jacobian function pointers (`SandboxTabulateTensorFloat64`, optional `SandboxTabulateTensorComplex128` / `SandboxTabulateBatchFloat64`) + optional cell `mass` / `damping` matrix pointers, explicit time-derivative variable lists (`dof_first_deriv_vars`, `dof_second_deriv_vars`), optional `integration_method` override + `postprocess_kernels` map (`variable_name -> SandboxPostprocessEntry`), and independent `SandboxKernelInputSpec` tables
- Exterior (`ds` / `ds(tag)`) and interior (`dS`) facet kernel maps (`subdomain_id -> SandboxFacetKernelPair`, including optional facet `mass` / `damping` pointers)
- Optional Gauss-point state layout (`num_gauss_points`, `state_stride`, auto-populated by `dsl.GaussPointState` / `gp_state_updates`) and `ConstitutiveLaw::Pointer` prototype
- `std::shared_ptr<SandboxDynamicLibrary>` keeping the `.so`/`.dylib`/`.dll` mapped for the lifetime of the bundle

### `KernelRegistry` (`custom_utilities/kernel_registry.h/.cpp`)
Process-wide singleton guarded by `std::shared_mutex`:
- `Register(bundle)` deduplicates by `bundle->key` and returns an integer `SANDBOX_KERNEL_ID`.
- `GetById(id)` and `GetByKey(key)` resolve bundles for elements and restart.
- `RegisterElementAlias(name, geometry)` and `RegisterConditionAlias(name, boundary_geometry)` register user-chosen prototype names into `KratosComponents<Element>` / `KratosComponents<Condition>`.
- `GetGeometryIntegrationPoints(geometry, method)` queries Kratos's exact reference Gauss points for any of the 27 geometries so post-processing kernels match `VtkOutput`/`GiD` point-for-point.

### `SandboxElement` (`custom_elements/sandbox_element.h/.cpp`)
Single non-templated `Element` class instantiated for all 27 geometries:
- `Initialize()` resolves and caches `mpBundle` so assembly never touches `KernelRegistry` or any mutex; initializes per-element `SandboxElementState` buffers and cloned `ConstitutiveLaw`s if configured.
- `CalculateLocalSystem` uses stack-allocated buffers (`constexpr std::size_t` fast path up to 27 nodes / 81 DOFs, heap fallback for larger mixed spaces) for zero-allocation OpenMP assembly.
- `CalculateMassMatrix`, `CalculateDampingMatrix`, `CalculateLumpedMassVector` (row-sum), `GetFirstDerivativesVector`, and `GetSecondDerivativesVector` evaluate optional mass/damping kernels (returning `(0, 0)` matrices when absent) and unlock legacy Kratos dynamic schemes (Bossak, BDF, Newmark, explicit) as well as `Kratos::Future::BDFScheme` / `ImplicitScheme`.
- `GetIntegrationMethod()`, `CalculateOnIntegrationPoints` (`double`, `array_1d<double, 3/4/6/9>`, `Vector`, `Matrix`, `ConstitutiveLaw::Pointer`, `INTEGRATION_WEIGHT`), and `Calculate` (`double`, `array_1d<double, 3/6>`, `Vector`, `Matrix`) evaluate optional post-processing kernels directly for `VtkOutput`, GiD, and a posteriori error estimators.
- `SetDofTransform(signs, perm)` applies $H(\mathrm{div})$ / $H(\mathrm{curl})$ edge/facet orientation transforms cleanly in C++.
- `InitializeSolutionStep()` / `FinalizeSolutionStep()` commit trial Gauss-point state (including Dynamic Subgrid-Scale VMS subscales) and automatically forward stateful lifecycle calls (`RequiresInitializeMaterialResponse` / `RequiresFinalizeMaterialResponse`) to cloned `ConstitutiveLaw`s using cached converged Gauss-point strains and optional `F`/`detF`.
- `Check()` validates all required DOF variables, historical/non-historical coefficient variables, buffer sizes, `Properties`/`ProcessInfo` constants (across residual, Jacobian, mass, damping, and post-processing inputs), and `Properties[CONSTITUTIVE_LAW]` (invoking `ConstitutiveLaw::Check`) when `use_constitutive_law` is active.

### `SandboxCondition` (`custom_conditions/sandbox_condition.h/.cpp`)
Single non-templated `Condition` class supporting both exterior (`ds` / `ds(tag)`) and paired interior (`dS`) facets across all 13 boundary geometries:
- For exterior facets, delegates `EquationIdVector`, `GetDofList`, `GetValuesVector`, `GetFirstDerivativesVector`, and `GetSecondDerivativesVector` to `mpParentElement`, and evaluates optional boundary `CalculateMassMatrix` / `CalculateDampingMatrix` kernels (e.g. Lysmer–Kuhlemeyer dampers).
- For interior facets (`SetInteriorFacetParents`), combines `(+)` and `(-)` adjacent elements' DOF lists, coordinates, and coefficients and calls the interior facet kernel with `entity_local_index = {facet_plus, facet_minus}` (used by DG SIPG and continuous-mesh CIP).

### `SandboxBatchEvaluator` & `SandboxBlockBuilderAndSolver` (`custom_utilities/batch_evaluator.h/.cpp`, `custom_strategies/sandbox_block_builder_and_solver.h`)
OpenMP-parallel contiguous chunk evaluator over homogeneous `SandboxElement` ranges using preallocated per-thread scratch workspaces and vectorized C99 `restrict` batch wrappers (`SandboxBatchTabulateTensorFloat64`). `SandboxBlockBuilderAndSolver` integrates batched evaluation directly into Kratos's `Build`/`BuildLHS`/`BuildRHS` pipeline with transparent fallback for heterogeneous, dynamic, complex, stateful, or custom-quadrature meshes.

### Adjoint Sensitivities & Custom Quadrature (`SandboxElement` / `SandboxCondition`)
- `SandboxElement::CalculateFirstDerivativesLHS` (returning $-\mathbf{K}^T$) and both `CalculateSensitivityMatrix` overloads (`Variable<double>` and `Variable<array_1d<double, 3>>` with Basix↔Kratos row mapping) power `python_scripts/sensitivities.py` (`SandboxAdjointSensitivity`).
- `SandboxElementState` carries optional runtime custom quadrature fields (`custom_num_qpts`, `custom_qpts_plus`, `custom_qpts_minus`, `custom_qwts`, `custom_normals`) populated by `SandboxElement::SetCustomQuadrature`, `SandboxCondition::SetImmersedBoundaryQuadrature`, and `SandboxCondition::SetNonMatchingInterfaceParents` for Cut-FEM and non-matching Mortar/Nitsche interfaces (`allow_custom_quadrature=True`).

## 2. Hardened Cross-Platform Compile Cache, HPC AOT & MPI Protocol

`python_scripts/compile_cache.py`, `aot_cli.py`, `native_backend.py`, and `ffcx_backend.py` implement a two-level content-addressed cache:

1. **Pre-compilation form-signature cache**:
   - Native backend hashes `(ABI version, F.signature(), J.signature(), M.signature(), D.signature(), gp_state_updates, postprocess, sensitivities, allow_custom_quadrature, metadata, sympy/numpy versions)` into relocatable `native_meta_<hash>.json` files (resolving `so_filename` relative to the active cache directory).
   - FFCx fallback hashes `(ABI version, F.signature(), J.signature(), metadata, ufl/ffcx/basix versions)` into `ffcx_meta_<hash>.json`.
   - On a warm hit, symbolic differentiation / FFCx codegen AND C compilation are skipped completely (~1–3 ms).
2. **Cross-platform C source compile cache**: hashes `(ABI version, backend, compiler, flags, platform, package versions, C source SHA-256)` into `<key>.so` (Linux GCC/Clang), `<key>.dylib` (macOS Apple Clang), or `<key>.dll` (Windows MSVC `cl.exe` with `/EXPORT`) plus `<key>.sha256`.
3. **HPC AOT & quota management**:
   - `KRATOS_SANDBOX_AOT_ONLY=1` enables strict compiler-free, read-only compute-node loading (zero writes or lock files; cache misses raise `SandboxCompileError`).
   - `inspect_cache()`, `clear_cache()`, `enforce_cache_quota()` (`KRATOS_SANDBOX_CACHE_MAX_MB` LRU eviction), `export_aot_manifest()`, `verify_aot_manifest()`, and CLI `python3 -m KratosMultiphysics.SandboxApplication.aot_cli`.
4. **Security & concurrency**:
   - Cache directory permissions enforced to `0700` on POSIX.
   - Cross-process file lock (`fcntl.flock` on POSIX, `msvcrt.locking` on Windows) prevents concurrent write races.
   - SHA-256 verification before every dynamic library load; mismatches raise `SandboxCompileError`.
   - In distributed MPI runs (`data_communicator.IsDistributed()`), only **rank 0** compiles and atomically publishes the shared library; other ranks wait at `data_communicator.Barrier()` (verified with `mpirun -np 2` on both shared and node-local caches).

## 3. Standalone C++20 & Portable GPU Export ("Baking")

`python_scripts/cpp_exporter.py` converts any prototyped `SandboxForm` into self-contained C++20 source files with **zero runtime dependency on `SandboxApplication`, `ufcx.h`, `KernelRegistry`, or Python**:
- `form.export_cpp(out_dir, "MyElement", mode="kernel")`: embeds sanitized C99 kernels in an anonymous namespace inside a clean `MyElement.h/.cpp` (including dynamic mass/damping/derivative methods, `GetIntegrationMethod`/`CalculateOnIntegrationPoints`/`Calculate` post-processing, standalone Kratos `ConstitutiveLaw` callback & stateful lifecycle, and `MyElementCondition.h/.cpp` for `ds` integrals), `registration_snippet.inc`, `CMakeLists.txt`, and a standalone GTest.
- `form.export_cpp(out_dir, "MyElement", mode="sympy_gauss")`: emits pure BSD Kratos-classic symbolic Gauss-point loops (`ComputeGaussPointLHSContribution` / `ComputeGaussPointRHSContribution`) from both `dsl.Form` and `SymPyFormSpec`.
- `SandboxForm.export_templated_cpp(forms, out_dir, "MyElement", ...)`: emits a single templated `MyElement<TDim, TNumNodes>` class with explicit instantiations across geometries.
- `form.export_gpu_cpp(out_dir, "MyKernel", backend="kokkos"|"sycl"|"openmp_target")`: emits device-callable header-only batched GPU kernels (`KOKKOS_INLINE_FUNCTION`, `SYCL_EXTERNAL`, `#pragma omp declare target`) with automatic OpenMP/CPU host fallback and CMake interface targets.

## 4. `SandboxSolver` / `SandboxAnalysis`, OSS / DSS, Field-Split & Restart

- `python_scripts/sandbox_solver.py` (`SandboxSolver`) and `sandbox_analysis.py` (`SandboxAnalysis`, subclassing `AnalysisStage`) enable standard Kratos `ProjectParameters.json` and `CoSimulationApplication` workflows.
- `python_scripts/field_split.py` (`SandboxForm.get_field_split_indices`, `generate_block_solver_parameters`, `solve_schur_preconditioned_gmres`) exports disjoint per-subspace `EquationId` ranges for AMG and Schur-complement preconditioning.
- `python_scripts/stabilization.py` provides `L2ProjectionProcess` (OSS) and `navier_stokes_dss` (DSS on `SandboxElementState`).
- `SandboxElement::save/load` and `SandboxCondition::save/load` persist `Properties` (`SANDBOX_KERNEL_ID`, `SANDBOX_KERNEL_KEY`), DOF transforms, Gauss-point state (including DSS subscales), and parent element(s)/facet indices. On restart in a new process, calling `form.compile()` (millisecond cache hit) before `FileSerializer.Load(...)` allows `ResolveBundle()` to reconnect via `SANDBOX_KERNEL_KEY` even if integer IDs change.
