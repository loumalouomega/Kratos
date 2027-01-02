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

First-class pure-BSD variational stabilization primitives, reusable Kratos-consistent stabilized builders, and OSS/DSS subgrid-scale support are now implemented and verified (zero FEniCSx dependency, zero core changes):

- [x] **DSL stabilization & metric primitives (`dsl.py` + `reference_elements.py` + `native_backend.py`)**:
  - **Covariant metric tensor $\mathbf{G} = \mathbf{J}^{-T}\mathbf{J}^{-1}$** (`dsl.MetricTensor(mesh)`) and anisotropic streamline / normal / cell lengths (`streamline_length`, `normal_element_length`, `metric_cell_length` in `stabilization.py`) for stretched boundary-layer and curved P2/Q2 meshes (verified to `< 1e-10`).
  - **Second-order spatial derivatives** (`dsl.hessian(u)`, `dsl.laplacian(u)`) with `evaluate_shape_function_hessians` across all 20 geometries and exact isoparametric curved-element chain-rule Hessians (`-J^{-T}(\partial^2 \mathbf{x}/\partial\boldsymbol{\xi}^2)`) + zero-overhead sparse Jacobian contractions in `native_backend.py` (verified on curved `Triangle2D6` to `< 1e-11` and central-FD Jacobian to `< 1e-7`).
  - **Facet metric primitives** (`dsl.FacetArea(mesh)`, `dsl.FacetDiameter(mesh)`) emitted for both `ds(tag)` and `dS` integrals across 2D edges and 3D triangular/quadrilateral faces (verified to `< 1e-11`).
  - **Differentiation control (`dsl.stop_grad(expr)`) & smooth regularization helpers** (`smooth_abs`, `smooth_norm`, `smooth_max`, `smooth_min`, `pos_part`): freezes stabilization parameters $\tau$ and shock-capturing viscosities during `dsl.derivative` while unwrapping before CSE so residuals remain exact to `< 1e-12`.
- [x] **Composable stabilization library (`python_scripts/stabilization.py`)**:
  - **Advection–diffusion–reaction**: `tau_adr` (Codina / Shakib), `advection_diffusion_residual`, `advection_diffusion_supg`, `advection_diffusion_gls` (including `-kappa*laplacian` on P2/Q2), `yzbeta_shock_capturing`, `codina_crosswind_dc`, and `cip_gradient_jump` (`dS` Continuous Interior Penalty on CG meshes).
  - **Incompressible Stokes & Navier–Stokes**: `tau_vms_fluid` (matching Kratos `QSVMS`/`DVMS` $c_1=8, c_2=2$), `navier_stokes_asgs` (ASGS/PSPG/SUPG/grad-div/OSS), and `navier_stokes_dss`.
  - **Nearly incompressible & locking-prone solids**: `mixed_up_elasticity_stabilized` (`method="fic"|"ppp"|"bbar"` including Q1–P0 `DG0` pressure).
  - **Poromechanics & coupled fields**: `biot_consolidation_stabilized` (undrained-limit $k \to 0$ pressure-gradient stabilization) and `helmholtz_gls`.
- [x] **Orthogonal Subgrid Scales (OSS) & Dynamic Subgrid Scales (DSS)**:
  - **OSS**: `L2ProjectionProcess` (`stabilization.py`) compiles two pure-BSD C99 lumped-mass projection kernels via `SandboxForm` and writes $\Pi_h(R(u))$ into non-historical nodal Kratos variables (`("non_historical", PROJ_VAR)`).
  - **DSS**: `dsl.GaussPointState(mesh, shape, offset)` + `SandboxForm(..., gp_state_updates={u_ss_old: u_ss_new})` wired directly onto `SandboxElementState` `committed_state`/`trial_state` buffers in `native_backend.py` (with `FinalizeSolutionStep()` commits and `FileSerializer` persistence, zero C++ changes).
- [x] **Stabilization verification suite (`tests/test_stabilization.py`)**: 4 pure-BSD tests (blocking `ufl`/`ffcx`/`basix`) covering metric/Hessian/facet/stop_grad checks, high-Péclet ($Pe \approx 10^3$) skew advection (Galerkin vs SUPG vs GLS vs YZβ+Codina DC vs CIP `dS`), Cook's membrane at $\nu = 0.4999$ (locking Q1 vs FIC Q1–Q1, Q1–P0, and `SmallDisplacementMixedVolumetricStrainElement2D4N`) + undrained Biot + Helmholtz GLS, and lid-driven cavity ASGS (vs `QSVMS2D3N`), OSS (`L2ProjectionProcess`), and transient DSS + `FileSerializer` restart (`< 1e-15` committed state, `< 1e-11` continued velocity).

---

## 7. Deep Kratos Physics, Post-Processing & Sensitivity Integration

- [x] **Elemental post-processing & `CalculateOnIntegrationPoints`**:
  - Added pure-BSD `dsl.voigt_stress`, `dsl.voigt_strain`, and `dsl.von_mises` (`dsl.py`), plus optional `postprocess` and `postprocess_integration_method` (`"GI_GAUSS_1"`..`"GI_GAUSS_5"`) on `SandboxForm` (`forms.py`) and `native_backend.py` (`native_bsd_v6` cache key).
  - Pointwise DSL expressions (`dsl.Expr` / vectors / tensors) compile to lightweight C99 kernels evaluated at **Kratos's exact reference integration points** (queried via `KernelRegistry::GetGeometryIntegrationPoints`, ensuring 100% alignment with `VtkOutput`, `GiD`, and `Element::GetIntegrationPoints()` across all 20 geometries), while `dsl.Form` (`* dsl.dx`) entries compile to elemental integral kernels.
  - Added `SandboxPostprocessEntry` / `integration_method` on `SandboxKernelBundle` (`custom_utilities/kernel_bundle.h`), and overrode `GetIntegrationMethod()`, `CalculateOnIntegrationPoints` (`double`, `array_1d<double, 3/4/6/9>`, `Vector`, `Matrix`, `ConstitutiveLaw::Pointer`, and built-in `INTEGRATION_WEIGHT`), `Calculate` (`double`, `array_1d<double, 3/6>`, `Vector`, `Matrix`), `Check()`, and dynamic `GetSpecifications()` output listing on `SandboxElement` — plus standalone `export_cpp(mode="kernel")` generation in `cpp_exporter.py`.
  - Verified in C++ GTest `SandboxElement_PostprocessOnIntegrationPointsAndCalculate` and 5 pure-BSD tests in `tests/test_postprocessing.py` (blocking `ufl`/`ffcx`/`basix`): 2D `Quadrilateral2D4` & 3D `Tetrahedra3D4` stress/strain/von Mises vs `SmallDisplacementElement` (`< 1e-10`), real `KratosMultiphysics.VtkOutput` (`gauss_point_variables_in_elements` & `gauss_point_variables_extrapolated_to_nodes` parsed back from `.vtk` to `< 1e-5`), elemental strain energy (`< 1e-11` vs `0.5*u^T*K*u`) & P2 `Triangle2D6` residual a posteriori error estimator ($O(h^2)$), 3D Neo-Hookean `Hexahedra3D8` with `GI_GAUSS_3` (27 GPs) & `GaussPointState`, and standalone C++20 `export_cpp(mode="kernel")` compilation & verification (`< 1e-12`).
- [x] **Separate Mass & Damping kernels & `Kratos::Future` scheme/strategy compatibility**:
  - Accepted optional `mass_form`, `damping_form`, `first_derivative_variables`, and `second_derivative_variables` (supporting both bilinear `TrialFunction` and residual-style forms, plus boundary `ds(tag)` / interior `dS` damper & added-mass terms) in `SandboxForm` (`forms.py`) and pure-BSD `native_backend.py` (auto-inferring standard Kratos time-derivative variables `DISPLACEMENT → VELOCITY → ACCELERATION`, `ROTATION → ANGULAR_VELOCITY → ANGULAR_ACCELERATION`, `<VAR>_DT` / `<VAR>_DT2`).
  - Added optional cell/facet mass & damping kernel pointers and explicit derivative variable lists to `SandboxKernelBundle` (`custom_utilities/kernel_bundle.h`), and overrode `CalculateMassMatrix`, `CalculateDampingMatrix`, `CalculateLumpedMassVector` (row-sum), `GetFirstDerivativesVector`, and `GetSecondDerivativesVector` on `SandboxElement` and `SandboxCondition` (plus `"explicit"` in `GetSpecifications()`, `Check()` validation, and dynamic export in `cpp_exporter.py` `mode="kernel"`).
  - Unlocks **`Kratos::Future::BDFScheme`** (`LHS = K + c0^2*M + c0*D`, `RHS = (f - K*u) - M*a - D*v`), **`Kratos::Future::ImplicitScheme::BuildMassMatrix` / `BuildDampingMatrix`**, legacy Kratos dynamic schemes (`ResidualBasedBossakDisplacementScheme`, `ResidualBasedBDFDisplacementScheme`, `ResidualBasedNewmarkDisplacementScheme`), explicit lumped-mass schemes, and generalized modal/eigenvalue solvers (`M`, `K`).
  - Verified in C++ GTest `SandboxElement_MassDampingLumpedAndDerivatives` and 5 pure-BSD tests in `tests/test_dynamics_future.py` (blocking `ufl`/`ffcx`/`basix`): elastodynamics with Bossak (`< 1e-10` vs `SmallDisplacementElement2D3N`) & BDF2, undamped energy conservation (`< 1e-10`) vs Rayleigh + boundary Lysmer–Kuhlemeyer `ds(1)` damper dissipation, 1D quadratic `Line2D3` rod modal frequencies (`< 5e-4`) + lumped mass row-sum, `Kratos::Future::BDFScheme` assembly contract (`< 1e-12`), and standalone C++20 dynamic `export_cpp(mode="kernel")` compilation & verification (`< 1e-12`).
- [x] **High-level `dsl.ConstitutiveLaw` bridge**:
  - Extended `SandboxElementState` (`custom_utilities/kernel_abi.h`) with a plain-C `SandboxConstitutiveLawEvalFn` callback (`eval_constitutive_law` + `constitutive_law_context`, keeping `SANDBOX_KERNEL_ABI_VERSION = 1`), and wired `SandboxElement` (`custom_elements/sandbox_element.h/.cpp`) with lazy per-Gauss-point law cloning, `Check()` validation of `Properties[CONSTITUTIVE_LAW]`, `CalculateAll` & `EvaluatePostprocessKernel` callback invocation, and automatic stateful `InitializeSolutionStep` / `FinalizeSolutionStep` forwarding (`RequiresInitializeMaterialResponse` / `RequiresFinalizeMaterialResponse` with cached converged Gauss-point strain and optional `F`/`detF`).
  - Added pure-BSD `dsl.constitutive_law(strain, *, deformation_gradient=None, stress_measure="Cauchy", strain_size=None, voigt_output=False)` and `_ConstitutiveStressComp` with custom SymPy `fdiff` in `dsl.py` so `sp.diff` automatically produces exact material, geometric (Total Lagrangian PK2), algorithmic damage/plasticity, and coupled multi-field (e.g. thermo-elastic) tangent blocks without hand-written B-matrices; added C99 callback emission, canonical CL signature hashing (`native_bsd_v7`), and auto-detection of `use_constitutive_law` / `num_gauss_points` in `native_backend.py`; and added standalone zero-`SandboxApplication` CL callback & lifecycle export in `cpp_exporter.py` (`export_cpp(mode="kernel")`).
  - Verified in C++ GTest `SandboxElement_ConstitutiveLawCallbackAndHistoryCommit` (11/11 GTests) and 4 pure-BSD tests in `tests/test_constitutive_law_bridge.py` (blocking `ufl`/`ffcx`/`basix`): 2D plane-strain, 2D plane-stress, 3D isotropic, and 2D anisotropic (`UserProvidedLinearElastic2DLaw`) elasticity matching `SmallDisplacementElement` (`< 1e-10`), coupled 2D thermo-elasticity & finite-strain Total Lagrangian PK2 (`< 1e-6` central-FD tangent), stateful 2D isotropic damage cyclic loading/unloading with quadratic Newton convergence & irreversible `FinalizeSolutionStep` history commit, and standalone C++20 `export_cpp(mode="kernel")` compiled against `KratosCore` + `KratosStructuralMechanicsCore` (`< 1e-10`).
- [x] **Automatic Adjoint & Shape/Parameter Sensitivities**:
  - Extended `SandboxKernelBundle` (`custom_utilities/kernel_bundle.h`) with `SandboxSensitivityEntry`, `sensitivity_kernels`, and `assemble_transposed_lhs`, and overrode `Element::CalculateFirstDerivativesLHS` (returning $\partial \mathbf{r}/\partial \mathbf{u}^T = -\mathbf{K}^T$) and both `Element::CalculateSensitivityMatrix` overloads (`Variable<double>` and `Variable<array_1d<double, 3>>`, returning $\mathbf{S}_s = -(\partial F / \partial s)^T$ with automatic Basix↔Kratos node row mapping for `SHAPE_SENSITIVITY`) on `SandboxElement` (`custom_elements/sandbox_element.h/.cpp`, plus Python bindings in `add_custom_utilities_to_python.cpp`).
  - Added pure-BSD `parameter_sensitivities`, `shape_sensitivity`, and `assemble_transposed_lhs` support on `SandboxForm` (`forms.py`) and `native_backend.py` (`native_bsd_v8`): differentiates scalar `Constant` parameters symbolically and emits exact 4-term analytical shape-sensitivity C99 kernels ($\partial |\det\mathbf{J}|/\partial \mathbf{X}$, $\partial \nabla v/\partial \mathbf{X}$, $\partial \mathbf{x}/\partial \mathbf{X}$, and $\partial \nabla c/\partial \mathbf{X}$) plus scalar objective shape derivatives.
  - Implemented pure-BSD `SandboxAdjointSensitivity` (`python_scripts/sensitivities.py`) solving the discrete adjoint system $(-\mathbf{K}^T)\boldsymbol{\lambda} = -(\partial J/\partial \mathbf{u})^T$ via `CalculateFirstDerivativesLHS` and assembling total parameter and nodal `SHAPE_SENSITIVITY` gradients via `CalculateSensitivityMatrix`.
  - Verified in C++ GTest `SandboxElement_AdjointTransposeAndSensitivityMatrix` (12/12 GTests) and 3 pure-BSD tests in `tests/test_sensitivities.py` (blocking `ufl`/`ffcx`/`basix`): non-symmetric 2D advection–diffusion ($\mathbf{K}^T \ne \mathbf{K}$), converged Newton nonlinear diffusion, and 2D plane-strain `Quadrilateral2D4` compliance (`dC/dE = -C/E` to `< 1e-10`, all parameter & nodal shape gradients vs full-solve central FD `< 1e-6`).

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

