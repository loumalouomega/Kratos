---
title: Overview
keywords: sandbox, dsl, native, ufl, ffcx, basix, sympy, jit, variational form, cpp export, Kratos
tags: [sandbox, dsl, ufl, jit, overview, SandboxApplication]
sidebar: sandbox_application
summary: What the SandboxApplication is, how it compiles pure-BSD DSL, SymPy, and optional UFL variational forms at runtime into native Kratos Elements and Conditions (or exports them to standalone C++20), its capability matrix, and its BSD licensing boundary.
---

The **SandboxApplication** enables **online, form-language finite-element prototyping** inside Kratos Multiphysics. Instead of writing C++ element classes or running offline SymPy code generators and recompiling Kratos, users express a PDE weak form in Python using the **pure BSD-3-Clause Kratos variational DSL (`dsl`)** — or optionally **UFL** (the Unified Form Language of FEniCSx) via the `ffcx` fallback backend — and obtain native Kratos `Element` and `Condition` instances at runtime.

Once compiled and registered, `SandboxElement` and `SandboxCondition` behave identically to hand-written C++ elements: they assemble into standard Kratos `ModelPart`s, `ResidualBasedBlockBuilderAndSolver`, `ResidualBasedNewtonRaphsonStrategy`, `SandboxAnalysis` (`ProjectParameters.json`), time-integration schemes, OpenMP parallel loops, MPI runs, and `Serializer` restarts — with **zero Python calls during assembly**. Prototyped forms can also be exported ("baked") into zero-dependency standalone Kratos C++20 `Element`/`Condition` classes via `SandboxForm.export_cpp(...)` and `SandboxForm.export_templated_cpp(...)`.

## Pipeline Overview

```mermaid
flowchart LR
    DSL["Python dsl.Form / SymPyFormSpec / UFL Form"] --> CG["Native Pointwise C99 Compiler (or FFCx fallback)"]
    CG --> CC["SHA-256 Compile Cache (flock/msvcrt + MPI rank-0)"]
    CC --> DL["SandboxDynamicLibrary (dlopen/LoadLibrary + SHA-256 verify)"]
    DL --> REG["KernelRegistry (SANDBOX_KERNEL_ID / KEY)"]
    REG --> EL["SandboxElement / SandboxCondition / BatchEvaluator (C++, OpenMP, no GIL)"]
    EL --> KR["Kratos BuilderAndSolver / Strategy / SandboxAnalysis"]
    CG -. "export_cpp(...)" .-> CPP["Standalone C++20 Element/Condition (zero Sandbox dependency)"]
```

## Capability Matrix

| Capability | Status |
| :--- | :--- |
| **Cell geometries (20)** | 1D curves: `Line2D2`, `Line2D3`, `Line3D2`, `Line3D3`; 2D volumes: `Triangle2D3`, `Triangle2D6`, `Quadrilateral2D4`, `Quadrilateral2D9`; 3D embedded surfaces: `Triangle3D3`, `Triangle3D6`, `Quadrilateral3D4`, `Quadrilateral3D9`; 3D volumes: `Tetrahedra3D4`, `Tetrahedra3D10`, `Prism3D6`, `Prism3D15`, `Pyramid3D5`, `Pyramid3D13`, `Hexahedra3D8`, `Hexahedra3D27` |
| **Boundary geometries (10)** | `Point2D`, `Point3D`, `Line2D2`, `Line2D3`, `Line3D2`, `Line3D3`, `Triangle3D3`, `Triangle3D6`, `Quadrilateral3D4`, `Quadrilateral3D9` |
| **Function spaces** | $H^1$ Lagrange P1/P2 & Q1/Q2 (scalar, vector, equal-order mixed, and **mixed-order Taylor–Hood** P2–P1 / Q2–Q1), DG (`DG0`–`DG2`), $H(\mathrm{div})$ `RT1`, $H(\mathrm{curl})$ `N1curl`, and `complex128` frequency-domain spaces — **all supported natively in pure BSD `dsl`** as well as via the optional `ffcx` fallback |
| **Integrals** | Cell (`dx`), tagged exterior facet (`ds`, `ds(tag)` with `FacetNormal`, `FacetArea`, `FacetDiameter`, Neumann, Robin, Nitsche, and co-normal fluxes on 1D/3D-surface manifolds), and paired interior facet (`dS`, DG / SIPG / CIP) |
| **Nonlinear forms** | Automatic consistent linearization via `dsl.derivative` / `ufl.derivative`, selective linearization control (`dsl.stop_grad`), and quadrature degree control (`metadata={"quadrature_degree": q}`) |
| **Stabilization & VMS** | Pure-BSD `dsl.MetricTensor`, exact curved isoparametric `dsl.hessian`/`dsl.laplacian`, `stabilization.py` (SUPG, GLS, YZβ, Codina crosswind DC, CIP `dS`, fluid ASGS / OSS via `L2ProjectionProcess` / DSS via `dsl.GaussPointState`, locking-free mixed $\mathbf{u}$–$p$ FIC/PPP/B-bar, undrained Biot, Helmholtz GLS) |
| **Dynamics & `Kratos::Future`** | Separate cell & facet (`ds`/`dS`) `mass_form` / `damping_form` kernels, `CalculateMassMatrix`, `CalculateDampingMatrix`, `CalculateLumpedMassVector`, `GetFirstDerivativesVector`, `GetSecondDerivativesVector` on `SandboxElement`, `SandboxCondition`, and `export_cpp(mode="kernel")` — compatible with Bossak, BDF, Newmark, explicit lumped-mass, modal solvers, and `Kratos::Future::BDFScheme` / `ImplicitScheme` |
| **Post-processing & VTK** | Pure-BSD `postprocess={VAR: expr_or_integral}` (`dsl.voigt_stress`, `dsl.voigt_strain`, `dsl.von_mises`) hooked into `SandboxElement::GetIntegrationMethod()`, `CalculateOnIntegrationPoints`, and `Calculate` (plus `export_cpp(mode="kernel")`), directly supporting `VtkOutput`, GiD, and residual-based a posteriori error estimators |
| **Material / `ConstitutiveLaw` bridge** | High-level pure-BSD `dsl.constitutive_law(eps, deformation_gradient=..., stress_measure=...)` calling any Kratos `Properties[CONSTITUTIVE_LAW]` via C99 callback (`SandboxConstitutiveLawEvalFn`) with automatic consistent tangent (`fdiff`), stateful `InitializeSolutionStep`/`FinalizeSolutionStep` commit lifecycle, standalone C++20 export, and per-element `SandboxElementState` trial/committed GP history buffers (`dsl.GaussPointState`) |
| **Adjoint & sensitivities** | Automatic discrete adjoint (`SandboxAdjointSensitivity`), `Element::CalculateFirstDerivativesLHS` ($-\mathbf{K}^T$), `Element::CalculateSensitivityMatrix` (`double` parameters & nodal `SHAPE_SENSITIVITY` via exact 4-term analytical differentiation) |
| **Updated Lagrangian, ALE & FSI** | Pure-BSD `ale_fsi.py`: Updated Lagrangian Neo-Hookean, GCL-preserving ALE advection–diffusion & ASGS Navier–Stokes, strongly coupled Aitken `PartitionedFSICoupler`, and Kratos `CoSimulationApplication` JSON generator |
| **Cut-FEM & non-matching Mortar** | Runtime custom quadrature (`allow_custom_quadrature=True`, `SetCustomQuadrature`, `SetImmersedBoundaryQuadrature`, `SetNonMatchingInterfaceParents`), Sutherland–Hodgman level-set Cut-FEM clipping (`apply_level_set_cut_quadrature`), and non-matching 1D Mortar/Nitsche pairing (`link_non_matching_interface`) |
| **Field-split & Schur solvers** | Disjoint per-subspace `EquationId` export (`SandboxForm.get_field_split_indices`), `LinearSolversApplication` / `TrilinosApplication` (`block_schur`) JSON generation, and right-preconditioned Schur-complement GMRES (`field_split.py`) |
| **Coefficients** | Historical nodal variables at current or previous buffer steps (`(var, step)`), and non-historical nodal data (`("non_historical", var)`) |
| **Constants** | `Properties`, `ProcessInfo` (e.g. `DELTA_TIME`, `TIME`), and real/complex scalar/vector Python literals |
| **Standalone C++ & GPU export** | `export_cpp(mode="kernel")`, Kratos-classic `export_cpp(mode="sympy_gauss")` (from both `dsl.Form` and `SymPyFormSpec`), multi-geometry `export_templated_cpp<TDim, TNumNodes>`, and portable GPU batched kernels (`export_gpu_cpp` for **Kokkos**, **SYCL**, and **OpenMP-target**) |
| **Parallelism, HPC AOT & CI** | Lock-free OpenMP assembly + `SandboxBatchEvaluator` + `SandboxBlockBuilderAndSolver` (vectorized C99 `restrict` batch wrappers); MPI rank-0 compilation with `DataCommunicator::Barrier()`; relocatable read-only `KRATOS_SANDBOX_AOT_ONLY=1` cache + `aot_cli.py` + LRU quotas (`KRATOS_SANDBOX_CACHE_MAX_MB`); cross-platform CI matrix (Linux GCC/Clang pure-BSD, MPI, macOS Apple Clang, Windows MSVC, nightly benchmarks) |
| **Serialization / restart** | `StreamSerializer` and `FileSerializer` via `SANDBOX_KERNEL_KEY` fallback lookup (including GP state, DOF transforms, and exterior/interior facets) |
| **Backends** | Primary: `native` (`dsl.py`, pure BSD, 100% parity across all 20 geometries) & `sympy` (`SymPyFormSpec`, pure BSD); Optional fallback: `ffcx` (UFL + FFCx + Basix); Reference: pure-BSD NumPy (`reference_elements.py`, tests) |

## Licensing Boundary

`SandboxApplication` itself is **100% BSD-3-Clause** (matching Kratos Multiphysics). No FEniCSx source code or `ufcx.h` header is vendored into the repository:

- The primary `native` (`dsl.py` + `native_backend.py` + `reference_elements.py`) and `sympy` backends depend **only** on BSD-3-Clause Python packages (`sympy`, `numpy`) and a system C99 compiler.
- The C++ kernel ABI (`custom_utilities/kernel_abi.h`) declares only BSD-clean C function-pointer typedefs (`SandboxTabulateTensorFloat64`, `SandboxTabulateTensorComplex128`, `SandboxTabulateBatchFloat64`).
- `fenics-ufl`, `fenics-ffcx`, and `fenics-basix` are **optional runtime Python dependencies** imported lazily inside `ffcx_backend.py` only when compiling `ufl.Form` objects (or selecting `backend="ffcx"`). FFCx's generated C code templates are public domain.
