# SandboxApplication Roadmap

This document tracks planned work and future milestones for `SandboxApplication` beyond the completed v1 implementation (Phases 0–8).

---

## 1. Pure BSD-3-Clause Native Pipeline (FEniCSx Retained as Optional Fallback)

`SandboxApplication` now provides a **self-contained, pure BSD-3-Clause variational form compiler pipeline** with **100% feature parity** across all v1 and Section 3 features and **20 Kratos geometries** — zero dependency on `ufl`, `ffcx`, or `basix` — while retaining the `ffcx` backend intact as an optional fallback for legacy UFL scripts:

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

---

## 5. Closing Remaining Pure-BSD Native Parity Gaps & Additional Geometries

All Section 3 features now run natively in `dsl.py` + `native_backend.py` + `reference_elements.py` with zero FEniCSx dependency, geometric coverage has been expanded from 8 to **20 Kratos geometries**, and `dsl.Form` exports directly in Kratos-classic `"sympy_gauss"` mode:

- [x] **Native BSD DG & interior facets (`dS`)**: added `family="DG"` (including `DG0`), `restrict`, `avg`, `jump`, `dS`, `u('+')` / `u('-')`, `InteriorFacetQuadratureTable` (`reference_elements.py`), and paired `interior_facet` C99 codegen in `native_backend.py` (verified on pure-BSD DG2 SIPG Poisson in `test_native_dg_sipg_interior_facets_dS` to `< 1e-10` with `ufl`/`ffcx`/`basix` blocked).
- [x] **Native BSD `complex128` forms**: added complex literals, `conj`, sesquilinear `inner`, interleaved `(re, im)` variable/constant packing, and real/imaginary split C99 codegen (without `<complex.h>`) in `dsl.py` and `native_backend.py` (verified on complex Helmholtz with absorbing Robin `ds(1)` in `test_native_complex128_helmholtz_absorbing_robin` to `< 1e-11`).
- [x] **Native BSD $H(\mathrm{div})$ (`RT1`) & $H(\mathrm{curl})$ (`N1curl`)**: added `family="RT"|"N1curl"`, `curl`, contravariant/covariant Piola reference bases in `reference_elements.py`, and physical Piola mapping + automatic edge orientation transforms in `native_backend.py` (verified in `test_native_hdiv_rt1_and_hcurl_n1curl_mixed_orientation` to `< 1e-11`).
- [x] **Additional Kratos geometries (12 new geometries → 20 total)**:
  - Registered C++ prototypes (`sandbox_application.h/.cpp`, `kernel_registry.cpp`) and pure-BSD reference bases/quadratures (`geometry_maps.py`, `reference_elements.py`) for 1D curves (`Line2D2`, `Line2D3`, `Line3D2`, `Line3D3` + `Point2D1N`/`Point3D1N` conditions), 3D prisms (`Prism3D6`, `Prism3D15`), 3D pyramids (`Pyramid3D5`, `Pyramid3D13`), and 3D embedded manifolds (`Triangle3D3`, `Triangle3D6`, `Quadrilateral3D4`, `Quadrilateral3D9` + `Line3D2N`/`Line3D3N` conditions).
  - Generalized `native_backend.py` with unified first-fundamental-form manifold Jacobians ($\mathbf{g} = \mathbf{J}^T \mathbf{J}$, $d\Omega = \sqrt{\det\mathbf{g}}$, tangential gradients $\mathbf{J}\mathbf{g}^{-1}$, and universal Nanson co-normal boundary integrals for $1 \le t_{\text{dim}} \le g_{\text{dim}} \le 3$), verified across all 12 geometries in `test_native_dsl.py` (1D curves + Neumann, 3D prisms & 6-pyramid cube meshes, and 3D tilted-surface Laplace–Beltrami + Neumann to `< 1e-10`).
- [x] **Direct `dsl.Form` export in `"sympy_gauss"` mode**: added `_generate_dsl_gauss_point_bodies` in `cpp_exporter.py` and wired `dsl.Form` into both `form.export_cpp(..., mode="sympy_gauss")` and `SandboxForm.export_templated_cpp(..., mode="sympy_gauss")` (compiled against `KratosCore` and verified to `< 1e-12` against runtime `SandboxElement` for single nonlinear `Quadrilateral2D4` and templated 2D/3D elasticity in `test_cpp_exporter.py`).

---

## 6. Stabilized Formulations, VMS Subscales & Discontinuity Capturing

Provide first-class variational primitives and reusable Kratos-consistent stabilization building blocks so users can prototype advection-dominated, incompressible, locking-prone, and coupled multiphysics formulations cleanly:

- [ ] **DSL stabilization & metric primitives (`dsl.py` + `native_backend.py`)**:
  - **Covariant metric tensor $\mathbf{G} = \mathbf{J}^{-T}\mathbf{J}^{-1}$** (`dsl.MetricTensor(mesh)`) and anisotropic streamline element length $h_{\mathbf{a}} = 2 / \sqrt{\mathbf{a}^T \mathbf{G} \mathbf{a}}$ for stretched boundary-layer and curved P2/Q2 meshes (beyond isotropic `CellDiameter`).
  - **Second-order spatial derivatives** (`dsl.hessian(u)`, `dsl.laplacian(u)`) so strong-form element residuals $R(u)$ remain variationally consistent on P2/Q2 and bilinear/trilinear Q1/Q2 elements where $\Delta u \neq 0$.
  - **Facet metric primitives** (`FacetArea(mesh)`, `FacetDiameter(mesh)`, normal element length $h_n$) for Nitsche weak Dirichlet enforcement, Ghost-Penalty stabilization, and Continuous Interior Penalty (CIP) edge-gradient jumps $\gamma h_F^2 \int_{\mathcal{F}_I} \llbracket \nabla u \rrbracket \cdot \llbracket \nabla v \rrbracket\,dS$.
  - **Differentiation control (`dsl.stop_grad(expr)`) & smooth regularization helpers**: freeze stabilization parameters $\tau$, shock-capturing viscosities $\nu_{\text{sc}}$, or lagged convective velocities during automatic Gateaux linearization `dsl.derivative(F, u)` — preserving residual consistency while preventing noisy second derivatives from degrading Newton convergence.
- [ ] **Composable stabilization library (`python_scripts/stabilization.py`)**:
  - **Advection–diffusion–reaction**: SUPG, GLS, and nonlinear shock / discontinuity capturing (YZβ, Codina crosswind DC, entropy viscosity) for high-Péclet ($Pe \gg 1$) flows and sharp internal layers.
  - **Incompressible Stokes & Navier–Stokes**: ASGS / PSPG / SUPG / grad-div stabilization with Shakib–Hughes / Codina $\tau_1, \tau_2$ definitions (including time-step term $c_t/\Delta t$ and metric-tensor scaling).
  - **Nearly incompressible & locking-prone solids**: mixed $\mathbf{u}$–$p$ pressure stabilization (FIC / Barbosa–Hughes / polynomial pressure projection) and $\bar{F}$ / $\bar{B}$ volumetric-locking-free formulations ($\nu \to 0.5$, Cook's membrane benchmark).
  - **Poromechanics & coupled fields**: Biot consolidation undrained-limit stabilization (pressure-jump / OSGS) and Darcy–Brinkman / Helmholtz GLS stabilization.
- [ ] **Orthogonal Subgrid Scales (OSS) & Dynamic Subgrid Scales (DSS)**:
  - **OSS**: provide a lightweight nodal $L^2$-projection process storing $\Pi_h(R(u))$ as non-historical nodal variables (`("non_historical", PROJ_VAR)`) for quasi-static OSS formulations.
  - **DSS**: wire time-dependent Gauss-point subscales $\tilde{\mathbf{u}}_n$ directly onto `SandboxElementState` per-Gauss-point history buffers for space–time dynamic VMS (matching `FluidDynamicsApplication`'s dynamic subgrid-scale elements).
- [ ] **Stabilization verification suite**: high-Péclet skew advection & shock-capturing tests, nearly incompressible ($\nu = 0.4999$) Cook's membrane vs `StructuralMechanicsApplication`, and high-Re cavity / vortex-shedding ASGS/OSS/DSS comparisons against `FluidDynamicsApplication`.

---

## 7. Deep Kratos Physics, Post-Processing & Sensitivity Integration

- [ ] **Elemental post-processing & `CalculateOnIntegrationPoints`**: allow `SandboxForm(..., postprocess={KM.CAUCHY_STRESS_VECTOR: sigma, KM.VON_MISES_STRESS: vm})` to compile lightweight Gauss-point evaluation kernels hooked into `SandboxElement::CalculateOnIntegrationPoints` (enabling direct GiD / VTK / HDF5 output and a posteriori error estimators).
- [ ] **Separate Mass & Damping kernels & `Kratos::Future` scheme/strategy compatibility**:
  - Accept optional `mass_form` and `damping_form` (bilinear or residual forms, including boundary `ds` damper/added-mass terms) in `SandboxForm` and store optional mass/damping kernel pointers on `SandboxKernelBundle`.
  - Override `CalculateMassMatrix`, `CalculateDampingMatrix`, `GetFirstDerivativesVector`, and `GetSecondDerivativesVector` (via `Variable::GetTimeDerivative()`) on both `SandboxElement` and `SandboxCondition` (as well as in `cpp_exporter.py` exported classes).
  - Directly unlocks **`Kratos::Future::BDFScheme`** (`kratos/future/solving_strategies/schemes/bdf_scheme.h`: `LHS = K + c0^2*M + c0*D`, `RHS = (f - K*u) - M*a - D*v`), **`Kratos::Future::ImplicitScheme::BuildMassMatrix` / `BuildDampingMatrix`** (`kratos/future/solving_strategies/schemes/implicit_scheme.h`), `Kratos::Future::StaticScheme` / `ImplicitStrategy` / `BlockBuilder` / `EliminationBuilder`, legacy dynamic schemes (`ResidualBasedBossakDisplacementScheme`, `ResidualBasedNewmarkScheme`, explicit central-difference), and generalized eigenvalue solvers (`EigenSolversApplication`).
- [ ] **High-level `dsl.ConstitutiveLaw` bridge**: expose a DSL operator (e.g. `sigma, D = dsl.constitutive_law(eps)`) that emits direct C++ calls to `SandboxElementState::constitutive_laws[gp]->CalculateMaterialResponseCauchy(...)`, letting users couple arbitrary Kratos or MFront/MGIS plasticity and damage laws inside variational forms without writing custom C kernels.
- [ ] **Automatic Adjoint & Shape/Parameter Sensitivities**: auto-differentiate $F$ with respect to `Properties` parameters or nodal coordinates ($\partial F / \partial \mathbf{X}$) and assemble the discrete adjoint Jacobian $\mathbf{J}^T$ for `OptimizationApplication` and `ShapeOptimizationApplication`.

---

## 8. Assembly Throughput, Multiphysics Coupling & Advanced Methods

- [ ] **SIMD batched assembly wired into Kratos `BuilderAndSolver` / `Scheme`**: emit vectorized `SandboxBatchTabulateTensorFloat64` kernels from `native_backend.py` and wire `SandboxBatchEvaluator` into a dedicated `SandboxBlockBuilderAndSolver` for batched SIMD throughput during `strategy.Solve()`.
- [ ] **Updated Lagrangian / ALE & FSI workflows**: expose `use_current_coordinates=True` with ALE mesh-velocity convective terms and add verified `CoSimulationApplication` FSI coupling benchmarks.
- [ ] **Non-matching interfaces (Mortar / Nitsche) & Cut-FEM**: support dual-parent interface conditions across non-matching meshes and runtime custom quadrature weights/points passed via `custom_data` for cut cells (`ModifiedShapeFunctions` / level-set immersed boundaries).
- [ ] **Field-split DOF index sets for block / Schur preconditioners**: export per-subspace equation ID ranges from `SandboxForm` to automate AMG and Schur-complement preconditioning (`TrilinosApplication` / `LinearSolversApplication`) on large mixed systems.

---

## 9. Production Hardening, HPC Operations & Ecosystem

- [ ] **HPC ahead-of-time (AOT) pre-compilation & cache management**: add `inspect_cache()`, `clear_cache()`, LRU cache size quotas, and an AOT manifest CLI so forms can be pre-compiled on login nodes and loaded read-only on compiler-free compute nodes.
- [ ] **CI/CD matrix & nightly performance tracking**: add GitHub Actions workflows covering Linux (GCC/Clang), macOS (Apple Clang), Windows (MSVC), MPI (`mpirun`), and a strict **FEniCSx-free pure-BSD** test job.
- [ ] **Pure-BSD `dsl` demos in `Examples`**: add pure-BSD `dsl` versions (and `export_cpp` workflows) alongside the 8 multiphysics demos in the `KratosMultiphysics/Examples` repository.
- [ ] **Long-term GPU / Kokkos / SYCL codegen**: emit device-callable kernels from `native_backend.py` / `cpp_exporter.py` for massively parallel batched assembly on GPUs.

