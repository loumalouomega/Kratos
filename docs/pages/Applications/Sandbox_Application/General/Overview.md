---
title: Overview
keywords: sandbox, ufl, ffcx, basix, sympy, jit, variational form, fenicsx, Kratos
tags: [sandbox, ufl, jit, overview, SandboxApplication]
sidebar: sandbox_application
summary: What the SandboxApplication is, how it compiles UFL and SymPy variational forms at runtime into native Kratos Elements and Conditions, its capability matrix, and its BSD licensing boundary.
---

The **SandboxApplication** enables **online, form-language finite-element prototyping** inside Kratos Multiphysics. Instead of writing C++ element classes or running offline SymPy code generators and recompiling Kratos, users express a PDE weak form in Python using **UFL** (the Unified Form Language of FEniCSx) — or a **BSD-only SymPy** quadrature-point DSL — and obtain native Kratos `Element` and `Condition` instances at runtime.

Once compiled and registered, `SandboxElement` and `SandboxCondition` behave identically to hand-written C++ elements: they assemble into standard Kratos `ModelPart`s, `ResidualBasedBlockBuilderAndSolver`, `ResidualBasedNewtonRaphsonStrategy`, time-integration schemes, OpenMP parallel loops, MPI runs, and `Serializer` restarts — with **zero Python calls during assembly**.

## Pipeline Overview

```mermaid
flowchart LR
    UFL["Python UFL / SymPy Form"] --> CG["FFCx or SymPy C99 Codegen"]
    CG --> CC["SHA-256 Compile Cache (flock + MPI rank-0)"]
    CC --> DL["SandboxDynamicLibrary (dlopen + SHA-256 verify)"]
    DL --> REG["KernelRegistry (SANDBOX_KERNEL_ID / KEY)"]
    REG --> EL["SandboxElement / SandboxCondition (C++, OpenMP, no GIL)"]
    EL --> KR["Kratos BuilderAndSolver / Strategy / LinearSolver"]
```

## Capability Matrix

| Capability | Status (v1) |
| :--- | :--- |
| **Cell geometries** | `Triangle2D3`, `Triangle2D6`, `Tetrahedra3D4`, `Tetrahedra3D10`, `Quadrilateral2D4`, `Quadrilateral2D9`, `Hexahedra3D8`, `Hexahedra3D27` |
| **Boundary geometries** | `Line2D2`, `Line2D3`, `Triangle3D3`, `Triangle3D6`, `Quadrilateral3D4`, `Quadrilateral3D9` |
| **Function spaces** | $H^1$ Lagrange P1/P2 and Q1/Q2; scalar, vector, and equal-order mixed spaces (e.g. P1–P1 velocity–pressure) |
| **Integrals** | Cell (`dx`) and exterior facet (`ds`, `ds(tag)` with `FacetNormal`, Neumann, Robin) |
| **Nonlinear forms** | Automatic consistent linearization via `ufl.derivative(F, u)` and quadrature degree control (`metadata={"quadrature_degree": q}`) |
| **Coefficients** | Historical nodal variables at current or previous buffer steps (`(var, step)`), and non-historical nodal data (`("non_historical", var)`) |
| **Constants** | `Properties`, `ProcessInfo` (e.g. `DELTA_TIME`, `TIME`), and scalar/vector Python literals |
| **Parallelism** | Lock-free OpenMP assembly; MPI-safe rank-0 compilation with `DataCommunicator::Barrier()` |
| **Serialization / restart** | `StreamSerializer` and `FileSerializer` via `SANDBOX_KERNEL_KEY` fallback lookup |
| **Backends** | Primary: `ffcx` (UFL + FFCx + Basix); Fallback: `sympy` (strict BSD-only); Reference: NumPy/Basix (tests) |

### Out of Scope in v1

- Mixed-order spaces (e.g. Taylor–Hood P2–P1)
- $H(\mathrm{div})$ / $H(\mathrm{curl})$ elements and DG / interior facet (`dS`) integrals
- Polynomial order $p \ge 3$ requiring Basix DOF transformations
- Complex-valued scalars and GPU execution

## Licensing Boundary

`SandboxApplication` itself is **100% BSD-3-Clause** (matching Kratos Multiphysics). No FEniCSx source code or `ufcx.h` header is vendored into the repository:

- The C++ kernel ABI (`custom_utilities/kernel_abi.h`) declares only the C function-pointer typedef `SandboxTabulateTensorFloat64`.
- `fenics-ufl`, `fenics-ffcx`, and `fenics-basix` are **optional runtime Python dependencies** imported lazily inside `ffcx_backend.py`.
- FFCx's generated C code templates are public domain.
- For environments that cannot install LGPL Python packages, `backend="sympy"` provides a pure BSD-3-Clause path emitting the exact same C ABI.
