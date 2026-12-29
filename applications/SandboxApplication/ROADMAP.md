# SandboxApplication Roadmap

This document tracks planned work and future milestones for `SandboxApplication` beyond the completed v1 implementation (Phases 0–8).

---

## 1. Remove Dependency on FEniCSx (`ufl` / `ffcx` / `basix`) — Pure BSD-3-Clause Native Pipeline

Today, `SandboxApplication` itself is 100% BSD-3-Clause, but its primary `ffcx` backend relies on optional user-installed `fenics-ufl` and `fenics-ffcx` (LGPL-3.0-or-later) plus `fenics-basix` (MIT). The long-term goal is a **self-contained, pure BSD-3-Clause compiler pipeline** with full feature parity so FEniCSx packages are no longer needed:

- [ ] **Expand the BSD-only `sympy_backend.py` to full v1 parity**:
  - Support all 8 geometries (add `Triangle2D6`, `Quadrilateral2D9`, `Tetrahedra3D10`, `Hexahedra3D27`).
  - Support equal-order mixed spaces (e.g. velocity–pressure P1–P1 / P2–P2, Cahn–Hilliard, Biot poroelasticity).
  - Support exterior facet (`ds`, `ds(tag)`) integrals and `FacetNormal`.
  - Support previous buffer steps (`(var, step)`), non-historical nodal coefficients, and `ProcessInfo` constants.
  - Add pre-SymPy form-signature caching so warm cache hits match the ~1–3 ms speed of the FFCx path.
- [ ] **Lightweight BSD-3-Clause Kratos Variational Form DSL**:
  - Provide a concise, UFL-like Python expression language (`TrialFunction`, `TestFunction`, `Coefficient`, `Constant`, `grad`, `div`, `sym`, `inner`, `dot`, `det`, `tr`, `derivative`, `dx`, `ds`, `FacetNormal`, `CellDiameter`) backed by Kratos's own reference geometries/quadrature rules and SymPy CSE (or an optional LLVM/C99 backend).
  - Decouple `geometry_maps.py` and `reference_backend.py` from `basix` by using Kratos's native `Geometry` shape functions and Gauss integration rules directly.
- [ ] **Deprecate FEniCSx as a required/primary path** once the native BSD pipeline matches FFCx in both feature coverage and generated-kernel performance.

---

## 2. Export ("Bake") Runtime Forms into Standalone Kratos C++ Elements & Conditions

Allow users to graduate any prototyped `SandboxForm` into permanent, zero-dependency Kratos C++ source code (`.h`, `.cpp`, registration snippet, and GTest) — bridging runtime prototyping with Kratos's traditional `automatic_differentiation/` / `symbolic_generation/` workflow:

- [ ] **`SandboxForm.export_cpp(...)` — `"kernel"` mode**:
  - Inline the sanitized C99 `tabulate_tensor_*` kernels inside an anonymous namespace (zero `ufcx.h` and zero `SandboxApplication` dependency).
  - Emit idiomatic Kratos `Element` and `Condition` classes with compile-time `constexpr` permutation arrays, direct variable packing, `Check()`, `GetSpecifications()`, and `save`/`load`.
  - Emit copy-pasteable `KRATOS_REGISTER_ELEMENT` / `KRATOS_REGISTER_CONDITION`, `CMakeLists.txt`, and standalone Google Test files.
- [ ] **`SandboxForm.export_cpp(...)` — `"sympy_gauss"` mode (Kratos-classic symbolic style)**:
  - Emit human-readable Gauss-point loops (`ComputeGaussPointLHSContribution` / `ComputeGaussPointRHSContribution`) matching `applications/*/automatic_differentiation/*_template.cpp` and `kratos/python_scripts/sympy_fe_utilities.py`.
- [ ] **Multi-geometry templated export**:
  - Accept a collection of forms (e.g. `[form_2d3n, form_3d4n]`) and emit a templated `MyElement<TDim, TNumNodes>` class.

---

## 3. Extended Finite-Element Spaces, Integrals, and Material Models

- [ ] **Mixed-order spaces**: Taylor–Hood (P2–P1, Q2–Q1) and mini-element formulations with per-sub-element node counts and DOF maps.
- [ ] **Gauss-point history variables & `ConstitutiveLaw` hooks**:
  - Pass per-integration-point state buffers (plastic strain, damage, internal variables) through `custom_data` so nonlinear history-dependent materials and existing Kratos `ConstitutiveLaw` instances can be called inside JIT forms.
- [ ] **Discontinuous Galerkin (DG) & interior facet (`dS`) integrals**:
  - Support jump/average operators across shared faces via paired element-face conditions.
- [ ] **$H(\mathrm{div})$ / $H(\mathrm{curl})$ & higher-order ($p \ge 3$) spaces**:
  - Support Piola mappings and edge/face orientation DOF transformations (`quadrature_permutation`).
- [ ] **Complex-valued forms**: support `complex128` kernels for frequency-domain acoustics, electromagnetics, and modal analysis.

---

## 4. Performance, Parallelism, and Platform Support

- [ ] **Batched / SIMD assembly**: evaluate chunks of elements per kernel call to improve auto-vectorization and amortize indirect call overhead on fine 3D meshes.
- [ ] **Distributed MPI CI verification**: automated `mpirun -np 2/4` tests with `TrilinosApplication` + `MetisApplication` covering both shared-filesystem and node-local cache directories.
- [ ] **Cross-platform CI**: verify MSVC (Windows `LoadLibrary` / `cl.exe`) and Apple Clang (macOS) compilation, caching, and dynamic loading.
- [ ] **Kratos `AnalysisStage` / `ProjectParameters.json` integration**: provide a standard `SandboxAnalysis` stage and JSON parameter schema so JIT forms can be driven from standard Kratos `ProjectParameters.json` workflows and coupled via `CoSimulationApplication`.
