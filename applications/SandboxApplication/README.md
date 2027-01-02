# Sandbox Application

| **Application** | **Description** | **Status** | **Authors** |
| :---: | :---: | :---: | :---: |
| `SandboxApplication` | Runtime variational-form (pure BSD-3-Clause `dsl` / `native`, `sympy`, and optional UFL / FFCx / Basix) JIT element & condition generator and standalone C++ exporter for *Kratos Multiphysics*. | <img src="https://img.shields.io/badge/Status-%F0%9F%94%A7Maintained-blue" width="220px"> | Kratos Multiphysics contributors |

The **SandboxApplication** lets users write PDE weak forms in Python using a **pure BSD-3-Clause Kratos variational DSL (`dsl`)** — or optionally **UFL syntax** via the FEniCSx (`ffcx`) fallback backend — and obtain, at runtime and without rebuilding Kratos, native Kratos `Element` and `Condition` instances that assemble residuals and consistent tangent matrices directly into standard `ModelPart`s, builders-and-solvers, strategies, time-integration schemes, and linear solvers.

Traditionally, new formulations in Kratos are generated offline via SymPy scripts (`applications/*/symbolic_generation/`) and C++ templates, then committed and compiled into an application library. `SandboxApplication` provides the **online, form-language** counterpart: forms are compiled once to optimized C99 shared libraries (`-O3`), cached on disk, and invoked from C++ via raw function pointers with **zero Python calls during assembly** (fully OpenMP-safe, no GIL). Prototyped forms can also be baked into standalone, zero-dependency Kratos C++ classes via `SandboxForm.export_cpp(...)`.

---

## Features

- **Runtime JIT variational-form compilation (no Kratos rebuild)**
  - *Primary pure BSD-3-Clause backend (`native` + `dsl.py`)*: pointwise variational compiler with SymPy CSE + C99 quadrature-loop codegen covering **all 27 Kratos geometries** (1D P1–P4 curves, 2D P1–P4 / Q1–Q2 / Q8 serendipity, 3D volumes including H20 serendipity, prisms, pyramids, and 3D embedded surfaces), scalar/vector/mixed & Taylor–Hood spaces, DG interior facets (`dS`, `jump`/`avg`), `complex128` frequency-domain forms, $H(\mathrm{div})$ (`RT1`) & $H(\mathrm{curl})$ (`N1curl`) Piola spaces, nonlinear Gateaux `dsl.derivative`, `dx` + tagged `ds(tag)` + `FacetNormal` + `CellDiameter`, previous buffer steps, non-historical nodal data, `ProcessInfo`/`Properties` constants, and pre-SymPy SHA-256 caching — **zero dependency on FEniCSx**.
  - *Optional FEniCSx fallback backend (`ffcx`)*: compiles legacy **UFL** forms via **FFCx** and **Basix** across the 8 core volume geometries.
  - *Declarative BSD SymPy spec (`sympy`)*: `SymPyFormSpec` delegates to the pointwise native compiler and supports Kratos-classic `export_cpp(..., mode="sympy_gauss")`.
  - *Reference backend (`reference_backend.py`)*: pure BSD NumPy single-element evaluator (`reference_elements.py`, zero Basix dependency) for unit-test cross-verification.
- **27 Kratos cell geometries + 13 boundary condition geometries**
  - 1D curves in 2D/3D: `Line2D2`, `Line2D3`, `Line2D4` (P3), `Line2D5` (P4), `Line3D2`, `Line3D3` (tangent/arc-length metric, `Point2D1N`/`Point3D1N` boundary conditions)
  - 2D simplices, quads & serendipity: `Triangle2D3` (P1), `Triangle2D6` (P2), `Triangle2D10` (P3), `Triangle2D15` (P4), `Quadrilateral2D4` (Q1), `Quadrilateral2D8` (Q8 serendipity), `Quadrilateral2D9` (Q2)
  - 3D embedded surfaces / manifolds: `Triangle3D3`, `Triangle3D6`, `Quadrilateral3D4`, `Quadrilateral3D8` (Q8 serendipity), `Quadrilateral3D9` (first-fundamental-form metric $\mathbf{g} = \mathbf{J}^T\mathbf{J}$, tangential gradients, Laplace–Beltrami, co-normal `ds` via `Line3D2N`/`Line3D3N`)
  - 3D volumes & serendipity: `Tetrahedra3D4` (P1), `Tetrahedra3D10` (P2), `Hexahedra3D8` (Q1), `Hexahedra3D20` (H20 serendipity), `Hexahedra3D27` (Q2), `Prism3D6`, `Prism3D15`, `Pyramid3D5`, `Pyramid3D13`
  - Pure-BSD Isogeometric Analysis (**IGA NURBS**, `iga_nurbs.py`): Cox–de Boor rational B-splines, Boehm knot insertion, `NURBSPatch2D` Galerkin Poisson / Laplace–Beltrami, and exact rational quarter-annulus patches (`make_exact_quarter_annulus_nurbs`).
  - Verified two-way **Basix ↔ Kratos** node and facet permutation tables (`geometry_maps.py`, tested across all core and extended geometries to `1e-12`).
- **Spaces, integrals, and nonlinearities**
  - $H^1$ Lagrange (P1–P4, Q1–Q2), **Serendipity** (`family="Serendipity"`, Q8/Q3D8/H20), discontinuous Galerkin (`DG` / `DG0`–`DG2`), equal-order mixed spaces (P1–P1 with PSPG/SUPG), **mixed-order Taylor–Hood** spaces (P2–P1, Q2–Q1), **$H(\mathrm{div})$ (`RT1`) & $H(\mathrm{curl})$ (`N1curl`)** Piola spaces with automatic edge orientation transforms, and **`complex128` frequency-domain forms** mapped to Kratos's real $2 \times 2$ block system — all available natively in pure BSD-3-Clause `dsl` as well as in the optional FFCx fallback.
  - Automatic consistent tangent linearization (`dsl.derivative` / `ufl.derivative`) with configurable quadrature degree (`metadata={"quadrature_degree": q}`).
  - Cell (`dx`), tagged exterior facet (`ds`, `ds(tag)`), and paired **interior facet (`dS`)** integrals supporting Neumann, Robin, Nitsche, SIPG jump/average operators, and `FacetNormal`.
  - Per-element **Gauss-point history buffers (`SandboxElementState`)** and optional cloned Kratos **`ConstitutiveLaw`** hooks passed through `custom_data`, with `InitializeSolutionStep` / `FinalizeSolutionStep` commit lifecycle and restart serialization.
- **Native Kratos data bindings & `AnalysisStage` integration**
  - Historical nodal variables at current or previous buffer steps: `KM.TEMPERATURE`, `(KM.TEMPERATURE, 1)`, `(KM.TEMPERATURE, 2)` (e.g. BDF1/BDF2).
  - Non-historical nodal data: `("non_historical", KM.CONDUCTIVITY)`.
  - Constants from `Properties`, `ProcessInfo` (e.g. `DELTA_TIME`, `TIME`), or Python real/complex scalar/vector literals.
  - Dirichlet boundary conditions handled natively via `node.Fix(...)` — never baked into the form.
  - Ready-to-use `SandboxSolver` and `SandboxAnalysis` (`AnalysisStage`) for standard Kratos `ProjectParameters.json` workflows.
- **Zero-Python, OpenMP-safe C++ assembly & batch evaluation**
  - `SandboxElement` and `SandboxCondition` cache `SandboxKernelBundle` once in `Initialize()` and evaluate kernels with stack-allocated scratch buffers (no mutex, no Python, no GIL).
  - `SandboxBatchEvaluator` evaluates OpenMP-parallel contiguous element chunks with zero per-element heap allocations.
  - Runtime element/condition prototype aliasing via `KernelRegistry::RegisterElementAlias` / `RegisterConditionAlias`.
- **Hardened cross-platform compile cache, MPI safety, and restart**
  - Two-level SHA-256 cache (pre-SymPy / pre-FFCx form-signature metadata cache + C-source shared library cache): warm hits take **1–3 ms**.
  - Cross-platform compiler drivers for Linux (GCC/Clang `.so`), macOS (Apple Clang `.dylib`), and Windows (MSVC `cl.exe` `.dll` with symbol exports).
  - Enforced `0700` cache directory permissions on POSIX, cross-process locking (`fcntl.flock` / `msvcrt.locking`), and SHA-256 verification before dynamic loading.
  - Distributed MPI protocol: rank 0 compiles and atomically publishes the shared library; other ranks wait at `DataCommunicator::Barrier()` before verifying and loading (verified with `mpirun -np 2`).
  - Full Kratos `StreamSerializer` / `FileSerializer` restart via `SANDBOX_KERNEL_KEY` fallback resolution even when integer `SANDBOX_KERNEL_ID` changes across runs.
- **Standalone C++ export ("baking" to permanent Kratos code)**
  - `form.export_cpp(out_dir, "MyElement", mode="kernel")` emits zero-dependency Kratos C++20 `Element` & `Condition` `.h`/`.cpp` files (sanitized kernels in an anonymous namespace, zero `ufcx.h`, zero `SandboxApplication`), `registration_snippet.inc`, `CMakeLists.txt`, and a standalone Google Test.
  - `form.export_cpp(..., mode="sympy_gauss")` emits pure BSD Kratos-classic symbolic Gauss-point loops (`ComputeGaussPointLHSContribution` / `ComputeGaussPointRHSContribution`) directly from both `dsl.Form` and `SymPyFormSpec`.
  - `SandboxForm.export_templated_cpp(forms, ...)` emits a multi-geometry templated `MyElement<TDim, TNumNodes>` class with explicit instantiations in both `"kernel"` and `"sympy_gauss"` modes.
- **Stabilized formulations, VMS subscales & discontinuity capturing (`stabilization.py`, pure BSD-3-Clause)**
  - DSL metric & calculus primitives: `dsl.MetricTensor(mesh)`, `dsl.hessian(u)`, `dsl.laplacian(u)` (exact curved isoparametric chain rule), `dsl.FacetArea(mesh)`, `dsl.FacetDiameter(mesh)`, `dsl.stop_grad(expr)`, smooth regularization helpers, and `dsl.GaussPointState(mesh, shape, offset)` for dynamic subscales.
  - Composable builders: ADR (`tau_adr`, SUPG, GLS, YZβ, Codina crosswind DC, CIP `dS`), incompressible fluid VMS (`tau_vms_fluid`, `navier_stokes_asgs`, `navier_stokes_dss`), locking-free solids (`mixed_up_elasticity_stabilized` FIC/PPP/B-bar), `biot_consolidation_stabilized`, `helmholtz_gls`, and `L2ProjectionProcess` for Orthogonal Subgrid Scales (OSS).
- **Separate mass & damping kernels for dynamic & `Kratos::Future` schemes (pure BSD-3-Clause)**
  - Optional `mass_form`, `damping_form`, `first_derivative_variables`, and `second_derivative_variables` on `SandboxForm` compile cell (`dx`), exterior facet (`ds(tag)`), and interior facet (`dS`) mass/damping matrix kernels into the same cached shared library and auto-infer Kratos time-derivative variables (`DISPLACEMENT → VELOCITY → ACCELERATION`, `ROTATION → ANGULAR_VELOCITY → ANGULAR_ACCELERATION`, `<VAR>_DT`/`_DT2`).
  - `SandboxElement` and `SandboxCondition` override `CalculateMassMatrix`, `CalculateDampingMatrix`, `CalculateLumpedMassVector` (row-sum), `GetFirstDerivativesVector`, and `GetSecondDerivativesVector` (with dynamic support in `export_cpp(mode="kernel")`), unlocking `ResidualBasedBossakDisplacementScheme`, `ResidualBasedBDFDisplacementScheme`, `Kratos::Future::BDFScheme` / `ImplicitScheme`, explicit lumped-mass schemes, boundary Lysmer–Kuhlemeyer dampers, and modal eigenvalue solvers.
- **Elemental post-processing & `CalculateOnIntegrationPoints` / `VtkOutput` (pure BSD-3-Clause)**
  - Optional `postprocess={VAR: expr_or_integral}` and `postprocess_integration_method` (`"GI_GAUSS_1"`..`"GI_GAUSS_5"`) on `SandboxForm` (plus `dsl.voigt_stress`, `dsl.voigt_strain`, `dsl.von_mises`) compile lightweight C99 kernels evaluated at Kratos's exact `GetIntegrationMethod()` Gauss points (or integrated over each cell via `elem.Calculate(...)`), directly powering `VtkOutput` (`gauss_point_variables_in_elements` & `gauss_point_variables_extrapolated_to_nodes`), GiD, a posteriori error estimators, and standalone `export_cpp(mode="kernel")` elements.
- **High-level `dsl.constitutive_law` Kratos `ConstitutiveLaw` bridge (pure BSD-3-Clause)**
  - `sigma = dsl.constitutive_law(eps, deformation_gradient=F_def, stress_measure="Cauchy"|"PK2"|"PK1"|"Kirchhoff")` invokes any Kratos `ConstitutiveLaw` attached to `Properties[CONSTITUTIVE_LAW]` (isotropic, anisotropic, MFront/MGIS, plasticity, or stateful damage) directly from pure C99 JIT kernels via `SandboxConstitutiveLawEvalFn` — zero Python/GIL, automatic exact consistent tangent (material, geometric, algorithmic, and coupled multi-field blocks via SymPy `fdiff`), automatic stateful `InitializeSolutionStep` / `FinalizeSolutionStep` commit forwarding, and standalone `export_cpp(mode="kernel")` support.
- **Automatic discrete adjoint & parameter/shape sensitivities (pure BSD-3-Clause)**
  - `SandboxForm(..., parameter_sensitivities=[...], shape_sensitivity=True)` emits analytical parameter and 4-term shape-sensitivity C99 kernels wired to `SandboxElement::CalculateFirstDerivativesLHS` ($-\mathbf{K}^T$) and both `CalculateSensitivityMatrix` overloads (`double` parameters & nodal `SHAPE_SENSITIVITY`), driven by `SandboxAdjointSensitivity` (`python_scripts/sensitivities.py`).
- **SIMD batched assembly, Updated Lagrangian / ALE / FSI, 2D & 3D Cut-FEM / Mortar, & Field-Split Schur solvers (pure BSD-3-Clause)**
  - `SandboxBlockBuilderAndSolver` (`custom_strategies/sandbox_block_builder_and_solver.h`, `use_batched_builder=True`) dispatches OpenMP-parallel vectorized C99 `restrict` batch wrappers directly inside Kratos's `Build`/`BuildLHS`/`BuildRHS` loop with automatic fallback.
  - `ale_fsi.py` provides Updated Lagrangian Neo-Hookean, GCL-preserving ALE advection–diffusion & Navier–Stokes, strongly coupled Aitken `PartitionedFSICoupler`, and Kratos `CoSimulationApplication` JSON generation.
  - `immersed_mortar.py` + `allow_custom_quadrature=True` support 2D & 3D Marching-Tetrahedra level-set Cut-FEM (`apply_level_set_cut_quadrature`, `apply_level_set_cut_quadrature_3d`) and 2D & 3D non-matching planar Mortar/Nitsche interfaces (`link_non_matching_interface`, `link_non_matching_interface_3d`).
  - `field_split.py` + `SandboxForm.get_field_split_indices(...)` export disjoint per-subspace `EquationId` ranges, `LinearSolversApplication` / `TrilinosApplication` (`block_schur`) JSON parameters, and right-preconditioned Schur-complement GMRES.
- **HPC AOT pre-compilation, portable GPU codegen & live GPU runtime CSR assembly, & cross-platform CI**
  - `compile_cache.py` + `aot_cli.py` provide `inspect_cache()`, `clear_cache()`, LRU quotas (`KRATOS_SANDBOX_CACHE_MAX_MB`), relocatable read-only compiler-free compute-node loading (`KRATOS_SANDBOX_AOT_ONLY=1`), and JSON AOT manifests.
  - `form.export_gpu_cpp(..., backend="kokkos"|"sycl"|"openmp_target")` emits device-callable header-only C++20 GPU batched kernels; `form.compile_gpu_runtime(...)` (`gpu_runtime.py`) compiles and executes them live with fused parallel evaluation and atomic CSR matrix/RHS scatter (`< 1e-11` vs Kratos CPU).
  - `.github/workflows/sandbox_application.yml` + `benchmark_runner.py` cover Linux GCC/Clang (strict FEniCSx-free pure-BSD), MPI (`mpirun -np 2`), macOS Apple Clang, Windows MSVC, and nightly performance regression tracking.
- **Verified test suite**: **13 C++ Google Tests** (`KratosSandboxCoreTest`, FEniCS-free) and **93 Python `KratosUnittest` tests** across **31 test modules** (100% of `ROADMAP.md` Sections 1–10 complete and verified).

---

## Backends, Geometries, and Capabilities at a Glance

### Backends

| Backend | Optional Python deps | Dependency license | Supported features | Use case |
| :--- | :--- | :--- | :--- | :--- |
| `native` (`dsl.py`, auto for `dsl.Form`) | `sympy`, `numpy` | **BSD-3-Clause** | **All 27 geometries** (1D P1–P4 curves, 2D P1–P4 / Q1–Q2 / Q8, 3D volumes incl. H20 / prisms / pyramids, 3D manifolds) + pure-BSD IGA NURBS, scalar/vector/mixed & Taylor–Hood, DG + `dS`, `RT1`/`N1curl`, `complex128`, `dsl.derivative`, `dx`/`ds(tag)`/`dS`, 2D/3D Cut-FEM & Mortar, buffer steps, non-historical data, `export_cpp` (`kernel` & `sympy_gauss`), live GPU runtime CSR (`kokkos`/`sycl`/`openmp_target`) | **Primary pure-BSD workflow (100% parity, zero FEniCSx required)** |
| `sympy` (auto for `SymPyFormSpec`) | `sympy`, `numpy` | **BSD-3-Clause** | 8 core geometries, scalar & vector cell integrals, `export_cpp(mode="sympy_gauss")` | Declarative Gauss-point specs & Kratos-classic symbolic export |
| `ffcx` (optional fallback, auto for `ufl.Form`) | `fenics-ufl`, `fenics-ffcx`, `fenics-basix` | LGPL-3.0-or-later (`ufl`/`ffcx`), MIT (`basix`); generated C is public domain | 8 core geometries, UFL forms, DG + `dS`, `RT1`/`N1curl`, `complex128` frequency-domain forms | Optional FEniCSx/UFL compatibility |
| `reference` (tests) | `numpy` | **BSD-3-Clause** | Single-element Poisson reference tensors across the 8 core geometries (pure BSD, zero Basix) | Automated kernel verification |

### Supported Geometries and Registered Prototypes

| Kratos Geometry | gDim / tDim | Degree | Nodes | Registered Element Prototype | Boundary Geometry | Registered Condition Prototype |
| :--- | :---: | :---: | :---: | :--- | :--- | :--- |
| `Line2D2` | 2 / 1 | 1 | 2 | `SandboxElementLine2D2N` | `Point2D` | `SandboxConditionPoint2D1N` |
| `Line2D3` | 2 / 1 | 2 | 3 | `SandboxElementLine2D3N` | `Point2D` | `SandboxConditionPoint2D1N` |
| `Line3D2` | 3 / 1 | 1 | 2 | `SandboxElementLine3D2N` | `Point3D` | `SandboxConditionPoint3D1N` |
| `Line3D3` | 3 / 1 | 2 | 3 | `SandboxElementLine3D3N` | `Point3D` | `SandboxConditionPoint3D1N` |
| `Triangle2D3` | 2 / 2 | 1 | 3 | `SandboxElement2D3N` | `Line2D2` | `SandboxCondition2D2N` |
| `Triangle2D6` | 2 / 2 | 2 | 6 | `SandboxElement2D6N` | `Line2D3` | `SandboxCondition2D3N` |
| `Quadrilateral2D4` | 2 / 2 | 1 | 4 | `SandboxElement2D4N` | `Line2D2` | `SandboxCondition2D2N` |
| `Quadrilateral2D9` | 2 / 2 | 2 | 9 | `SandboxElement2D9N` | `Line2D3` | `SandboxCondition2D3N` |
| `Triangle3D3` | 3 / 2 | 1 | 3 | `SandboxElementTriangle3D3N` | `Line3D2` | `SandboxConditionLine3D2N` |
| `Triangle3D6` | 3 / 2 | 2 | 6 | `SandboxElementTriangle3D6N` | `Line3D3` | `SandboxConditionLine3D3N` |
| `Quadrilateral3D4` | 3 / 2 | 1 | 4 | `SandboxElementQuad3D4N` | `Line3D2` | `SandboxConditionLine3D2N` |
| `Quadrilateral3D9` | 3 / 2 | 2 | 9 | `SandboxElementQuad3D9N` | `Line3D3` | `SandboxConditionLine3D3N` |
| `Tetrahedra3D4` | 3 / 3 | 1 | 4 | `SandboxElement3D4N` | `Triangle3D3` | `SandboxCondition3D3N` |
| `Tetrahedra3D10` | 3 / 3 | 2 | 10 | `SandboxElement3D10N` | `Triangle3D6` | `SandboxCondition3D6N` |
| `Prism3D6` | 3 / 3 | 1 | 6 | `SandboxElementPrism3D6N` | `Triangle3D3` | `SandboxCondition3D3N` |
| `Prism3D15` | 3 / 3 | 2 | 15 | `SandboxElementPrism3D15N` | `Triangle3D6` | `SandboxCondition3D6N` |
| `Pyramid3D5` | 3 / 3 | 1 | 5 | `SandboxElementPyramid3D5N` | `Quadrilateral3D4` | `SandboxCondition3D4N` |
| `Pyramid3D13` | 3 / 3 | 2 | 13 | `SandboxElementPyramid3D13N` | `Quadrilateral3D9` | `SandboxCondition3D9N` |
| `Hexahedra3D8` | 3 / 3 | 1 | 8 | `SandboxElement3D8N` | `Quadrilateral3D4` | `SandboxCondition3D4N` |
| `Hexahedra3D27` | 3 / 3 | 2 | 27 | `SandboxElement3D27N` | `Quadrilateral3D9` | `SandboxCondition3D9N` |

### Capability Matrix & Scope

| Capability | Status |
| :--- | :--- |
| **Pure-BSD native pipeline** | `dsl.py` + `native_backend.py` + `reference_elements.py` (all 20 geometries, mixed & Taylor–Hood, DG `dS`, `RT1`/`N1curl`, `complex128`, `dx`/`ds(tag)`/`dS`, nonlinear, transient, zero FEniCSx) |
| **Optional FEniCSx fallback** | `ffcx_backend.py` retained for legacy `ufl.Form` compatibility |
| **Material / GP state** | Per-element `SandboxElementState` trial/committed history buffers + cloned Kratos `ConstitutiveLaw` vector via `custom_data` |
| **Standalone C++ export** | `export_cpp` (`"kernel"` and Kratos-classic `"sympy_gauss"` from both `dsl.Form` and `SymPyFormSpec`) + multi-geometry `export_templated_cpp<TDim, TNumNodes>` |
| **Sign convention** | Kratos residual-based Newton–Raphson: `LHS = +dF/du`, `RHS = -F(u)` (complex128: `[[Re J, -Im J], [Im J, Re J]]`, `[-Re F, -Im F]`) |
| **Parallelism** | Lock-free OpenMP assembly & batched chunk evaluation; MPI rank-0 compile + `DataCommunicator::Barrier()` |
| **Restart** | `StreamSerializer` and `FileSerializer` for `SandboxElement` (including GP state & DOF transforms) and `SandboxCondition` (exterior & interior facets) |

---

## Architecture & Kernel Pipeline

```mermaid
flowchart LR
    DSL["Python dsl.Form / SymPyFormSpec / UFL Form"] --> CG["Native Pointwise C99 Compiler (or FFCx fallback)"]
    CG --> CC["SHA-256 Compile Cache (0700 + flock/msvcrt + MPI rank-0)"]
    CC --> DL["SandboxDynamicLibrary (SHA-256 verify + dlopen/LoadLibrary)"]
    DL --> REG["KernelRegistry (SANDBOX_KERNEL_ID / KEY)"]
    REG --> EL["SandboxElement / SandboxCondition / BatchEvaluator (C++, OpenMP, no GIL)"]
    EL --> KR["Kratos BuilderAndSolver / Strategy / SandboxAnalysis"]
    CG -. "form.export_cpp(...)" .-> CPP["Standalone C++20 Element/Condition (zero Sandbox dependency)"]
```

Every compiled kernel — whether generated by the pure-BSD native compiler, the optional FFCx fallback, or written by hand in C — implements the single UFCx-compatible ABI declared in [`custom_utilities/kernel_abi.h`](custom_utilities/kernel_abi.h) (`SandboxTabulateTensorFloat64`, plus `SandboxTabulateTensorComplex128` and `SandboxTabulateBatchFloat64`):

```c
typedef void (*SandboxTabulateTensorFloat64)(
    double* A,
    const double* w,
    const double* c,
    const double* coordinate_dofs,
    const int* entity_local_index,
    const uint8_t* quadrature_permutation,
    void* custom_data);
```

---

## Quick Start

### 1. Build Kratos with `SandboxApplication`

Add `SandboxApplication` to your Kratos configure script (no extra C++ build dependencies beyond Kratos Core):

```sh
export KRATOS_APPLICATIONS="${KRATOS_APP_DIR}/LinearSolversApplication;${KRATOS_APP_DIR}/SandboxApplication"
```

Optionally include `ConvectionDiffusionApplication`, `StructuralMechanicsApplication`, and `FluidDynamicsApplication` to enable all native-element comparison tests.

### 2. Install Python Backends

```sh
# Primary pure BSD-3-Clause native DSL & SymPy backend (no FEniCSx needed)
pip install sympy numpy

# Optional FEniCSx / UFL fallback backend (for ufl.Form, DG dS, RT1/N1curl, complex128)
pip install fenics-ufl==2026.3.0 fenics-ffcx==0.12.0 fenics-basix==0.12.0
```

### 3. Minimal Poisson Example (Pure BSD-3-Clause Native DSL)

```python
import KratosMultiphysics as KM
from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.problem import (
    create_unit_square_mesh,
    create_newton_raphson_strategy,
)

mesh = dsl.Mesh("Triangle2D3")
V = dsl.FunctionSpace(mesh, degree=1)
u, v = dsl.Coefficient(V), dsl.TestFunction(V)
k, f = dsl.Constant(mesh), dsl.Constant(mesh)
F = (k * dsl.inner(dsl.grad(u), dsl.grad(v)) - f * v) * dsl.dx

model = KM.Model()
mp = model.CreateModelPart("Poisson")
mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
props = mp.GetProperties()[1]
props.SetValue(KM.CONDUCTIVITY, 1.0)
props.SetValue(KM.HEAT_FLUX, 2.0)

form = SandboxForm(
    F,
    unknown=u,
    variables={u: KM.TEMPERATURE},
    constants={k: ("Properties", KM.CONDUCTIVITY), f: ("Properties", KM.HEAT_FLUX)},
)  # backend="auto" selects "native" (pure BSD, zero FEniCSx)
form.register(mp, properties=props, element_name="SandboxPoisson")
create_unit_square_mesh(mp, 16, 16, "Triangle2D3", "SandboxPoisson", props)
KM.VariableUtils().AddDof(KM.TEMPERATURE, mp)

for node in mp.Nodes:
    if node.X0 in (0.0, 1.0) or node.Y0 in (0.0, 1.0):
        node.Fix(KM.TEMPERATURE)
        node.SetSolutionStepValue(KM.TEMPERATURE, 0.0)

create_newton_raphson_strategy(mp).Solve()
```

### 4. More Recipes (Nonlinear, Boundaries, Time, Mixed Flow, Export, UFL Fallback)

- **Nonlinear hyperelasticity (3D neo-Hookean on `Tetrahedra3D10`, pure BSD)**:
  ```python
  mesh = dsl.Mesh("Tetrahedra3D10")
  V = dsl.FunctionSpace(mesh, degree=2, shape=(3,))
  u, v = dsl.Coefficient(V), dsl.TestFunction(V)
  F_def = dsl.Identity(3) + dsl.grad(u)
  J_det = dsl.det(F_def)
  psi = 0.5 * mu * (dsl.tr(dsl.transpose(F_def) * F_def) - 3) - mu * dsl.ln(J_det) + 0.5 * lam * dsl.ln(J_det) ** 2
  form = SandboxForm(dsl.derivative(psi * dsl.dx, u, v), unknown=u,
                     variables={u: KM.DISPLACEMENT}, constants={...},
                     metadata={"quadrature_degree": 4})
  ```
- **Tagged Neumann / Robin `ds(tag)` conditions**:
  ```python
  F = dsl.inner(dsl.grad(u), dsl.grad(v)) * dsl.dx - g * v * dsl.ds(1) + alpha * (u - u_inf) * v * dsl.ds(2)
  form.register(mp, properties=props, boundary_sub_model_parts={1: sub_neumann, 2: sub_robin})
  ```
- **Transient BDF2 with previous buffer steps & `ProcessInfo`**:
  ```python
  form = SandboxForm(F_bdf2, unknown=u,
                     variables={u: KM.TEMPERATURE, u_n: (KM.TEMPERATURE, 1), u_nm1: (KM.TEMPERATURE, 2)},
                     constants={dt: ("ProcessInfo", KM.DELTA_TIME), t: ("ProcessInfo", KM.TIME)})
  ```
- **Mixed-order Taylor–Hood P2–P1 velocity–pressure (pure BSD)**:
  ```python
  mesh = dsl.Mesh("Triangle2D6")
  V_u = dsl.FunctionSpace(mesh, degree=2, shape=(2,))
  V_p = dsl.FunctionSpace(mesh, degree=1)
  W = dsl.MixedFunctionSpace([V_u, V_p])
  up, vq = dsl.Coefficient(W), dsl.TestFunction(W)
  u, p = dsl.split(up)
  v, q = dsl.split(vq)
  form = SandboxForm(F_stokes, unknown=up, variables={up: (KM.VELOCITY, KM.PRESSURE)}, constants={...})
  ```
- **Bake a prototyped form to standalone Kratos C++20 code**:
  ```python
  form.export_cpp("generated_cpp/", "MyPoissonElement", mode="kernel")
  # Or Kratos-classic symbolic Gauss-point code (from SymPyFormSpec):
  sympy_form.export_cpp("generated_cpp/", "MySymbolicPoissonElement", mode="sympy_gauss")
  ```
- **Optional UFL / FFCx fallback (identical `SandboxForm` API)**:
  Pass any `ufl.Form` directly to `SandboxForm(F_ufl, ...)` (`backend="auto"` dispatches to `"ffcx"` automatically, unlocking DG `dS`, `RT1`/`N1curl`, and `complex128`).

### Environment Variables

| Variable | Default | Purpose |
| :--- | :--- | :--- |
| `KRATOS_SANDBOX_CACHE_DIR` | `$XDG_CACHE_HOME/kratos_sandbox` or `~/.cache/kratos_sandbox` | Cache directory for `.c`, `.so`/`.dylib`/`.dll`, `.sha256`, `native_meta_*.json`, and `ffcx_meta_*.json` files (`0700` on POSIX). |
| `KRATOS_SANDBOX_CC` | `$CC`, then `gcc` / `clang` / `cc` / `cl.exe` | C99 compiler used to compile generated kernels. |
| `KRATOS_SANDBOX_AOT_ONLY` | unset (`0`) | Set to `1` on compiler-free HPC compute nodes to load pre-compiled relocatable caches strictly read-only (zero writes/locks; raises `SandboxCompileError` on miss). |
| `KRATOS_SANDBOX_CACHE_MAX_MB` | unset (unlimited) | Optional LRU cache disk quota in MiB enforced automatically after compilation. |

---

## Documentation

Full documentation lives in the Kratos documentation site (sources in [`docs/pages/Applications/Sandbox_Application/`](../../docs/pages/Applications/Sandbox_Application)):

| Section | Pages |
| :--- | :--- |
| General | [Overview](../../docs/pages/Applications/Sandbox_Application/General/Overview.md) · [Getting Started](../../docs/pages/Applications/Sandbox_Application/General/Getting_Started.md) |
| Theory | [Variational Formulation, Permutations, and Kernel ABI](../../docs/pages/Applications/Sandbox_Application/Theory/Variational_Formulation_And_ABI.md) |
| Implementation | [Architecture, Cache, and Restart](../../docs/pages/Applications/Sandbox_Application/Implementation/Architecture.md) |
| Usage | [User Guide and Worked Examples](../../docs/pages/Applications/Sandbox_Application/Usage/User_Guide_And_Examples.md) |
| Validation | [Benchmarks and Test Suite Reference](../../docs/pages/Applications/Sandbox_Application/Validation/Benchmarks_And_Tests.md) |

Each source folder also has a dedicated `README.md`:
[`custom_elements`](custom_elements/README.md), [`custom_conditions`](custom_conditions/README.md), [`custom_strategies`](custom_strategies/README.md), [`custom_utilities`](custom_utilities/README.md), [`custom_python`](custom_python/README.md), [`python_scripts`](python_scripts/README.md), [`tests`](tests/README.md).

Doxygen C++ API documentation is configured in [`documents/doxyfile`](documents/doxyfile). All nine roadmap sections are complete and tracked in [`ROADMAP.md`](ROADMAP.md).

---

## Structure of the Application

| Folder / File | Content |
| :--- | :--- |
| `sandbox_application.h/.cpp` | `KratosSandboxApplication` registering all 27 `SandboxElement*` and 13 `SandboxCondition*` prototypes in `RegisterComponents()`. |
| `sandbox_application_variables.h/.cpp` | Application variables: `SANDBOX_KERNEL_ID` (`int`) and `SANDBOX_KERNEL_KEY` (`std::string`). |
| [`custom_elements/`](custom_elements/README.md) | Non-templated `SandboxElement` (all 27 geometries, mixed-order/edge/complex DOFs, `SetDofTransform`, `CalculateMassMatrix`/`CalculateDampingMatrix`/`CalculateLumpedMassVector`/derivative vectors, `GetIntegrationMethod`/`CalculateOnIntegrationPoints`/`Calculate` post-processing, `CalculateFirstDerivativesLHS`/`CalculateSensitivityMatrix`, `SetCustomQuadrature`, `SandboxElementState` & `ConstitutiveLaw` hooks, `Check()`, `GetSpecifications()`, `save`/`load`). |
| [`custom_conditions/`](custom_conditions/README.md) | Non-templated `SandboxCondition` for exterior (`ds`/`ds(tag)`), immersed Cut-FEM (`SetImmersedBoundaryQuadrature`), paired interior (`dS`), and non-matching Mortar (`SetNonMatchingInterfaceParents`) facets across all 13 boundary geometries, boundary mass/damping & derivative delegation, `complex128` support, `save`/`load`. |
| [`custom_strategies/`](custom_strategies/README.md) | `SandboxBlockBuilderAndSolver` integrating OpenMP-parallel SIMD batched C99 kernels into Kratos `Build`/`BuildLHS`/`BuildRHS` with automatic fallback. |
| [`custom_utilities/`](custom_utilities/README.md) | `kernel_abi.h` (`float64`/`complex128`/batch ABI & `SandboxElementState`), `kernel_bundle.h`, `batch_evaluator.h/.cpp`, thread-safe `KernelRegistry`. |
| [`custom_python/`](custom_python/README.md) | pybind11 bindings (`KratosSandboxApplication`) for bundles, registry, dynamic libraries, `SandboxBlockBuilderAndSolver`, `ds`/`dS`/Cut-FEM/Mortar linking, DOF transforms, sensitivities, GP state accessors, batch evaluation, and C test kernels. |
| [`python_scripts/`](python_scripts/README.md) | `dsl.py`, `native_backend.py`, `reference_elements.py`, `iga_nurbs.py`, `stabilization.py`, `sensitivities.py`, `ale_fsi.py`, `immersed_mortar.py`, `field_split.py`, `gpu_runtime.py`, `forms.py` (`SandboxForm`), `ffcx_backend.py`, `sympy_backend.py`, `cpp_exporter.py` (CPU & GPU Kokkos/SYCL/OpenMP-target), `geometry_maps.py`, `compile_cache.py`, `aot_cli.py`, `benchmark_runner.py`, `problem.py`, `sandbox_solver.py`, `sandbox_analysis.py`, `reference_backend.py`. |
| [`tests/`](tests/README.md) | 13 C++ Google Tests (`cpp_tests/test_sandbox_element.cpp`) and 93 Python `KratosUnittest` tests across 31 test modules (plus MPI `mpirun` helper). |
| `documents/` | Doxygen configuration (`doxyfile`). |
| [`ROADMAP.md`](ROADMAP.md) | Full milestone tracker (Sections 1–10, 100% complete). |
| `license.txt` | BSD-3-Clause license. |

---

## Performance Benchmarks

Measured on a 40×40 unit square (`3,200` `Triangle2D3` elements, Release build, GCC 13.3, 10 repetitions of `CalculateLocalSystem` over all elements):

| Formulation | `SandboxElement2D3N` (µs/elem) | Native Kratos Element (µs/elem) | Ratio (Sandbox / Native) | Cold Compile | Warm Cache Hit |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 2D Poisson (`TEMPERATURE`, FFCx C++ loop) | 1.451 | 1.626 (`LaplacianElement2D3N`) | 0.89× | 0.324 s | 3.09 ms |
| 2D Plane-Strain Elasticity (`DISPLACEMENT`, FFCx C++ loop) | 1.485 | 2.921 (`SmallDisplacementElement2D3N`) | 0.51× | 0.407 s | 1.48 ms |
| 2D Poisson (`TEMPERATURE`, Python loop: Native BSD vs FFCx) | **6.058** (Native BSD) vs 7.866 (FFCx) | — | **0.77×** (Native / FFCx) | ~0.25 s | ~2 ms |

---

## Tests

```sh
# C++ Google Test suite (no FEniCSx or SymPy required)
LD_LIBRARY_PATH=bin/Release/libs bin/Release/test/KratosSandboxCoreTest

# Python suite (small / nightly / validation / all)
PYTHONPATH=bin/Release LD_LIBRARY_PATH=bin/Release/libs \
  python3 applications/SandboxApplication/tests/test_SandboxApplication.py -l small

# Via Kratos global Python test runner
PYTHONPATH=bin/Release LD_LIBRARY_PATH=bin/Release/libs \
  python3 kratos/python_scripts/testing/run_python_tests.py -a SandboxApplication
```

See [`tests/README.md`](tests/README.md) and the [Benchmarks and Test Suite Reference](../../docs/pages/Applications/Sandbox_Application/Validation/Benchmarks_And_Tests.md).

---

## Tips, Troubleshooting, and Limitations

- **Quadrature degree on nonlinear forms**: For rational or logarithmic integrands (e.g. neo-Hookean `ln(det(F))`, SUPG `1/sqrt(...)`), always pass `metadata={"quadrature_degree": q}` to `SandboxForm` to keep quadrature order predictable across both the native BSD and FFCx backends.
- **`ModelPart::Check()` errors**: `SandboxElement::Check` verifies that every DOF variable, historical/non-historical coefficient variable, buffer step (`mp.SetBufferSize(n)`), and `Properties`/`ProcessInfo` constant exists before assembly begins. Initialize `ProcessInfo[KM.TIME]` / `ProcessInfo[KM.DELTA_TIME]` before calling `strategy.Check()`.
- **Restart workflow**: In a new process, call `form.compile()` (hitting the disk cache in milliseconds) **before** calling `FileSerializer.Load("ModelPart", mp)` so `KernelRegistry` can resolve `SANDBOX_KERNEL_KEY`.
- **MPI runs**: Point `KRATOS_SANDBOX_CACHE_DIR` to a shared filesystem visible to all ranks (or node-local cache if compiling per node); rank 0 compiles while other ranks wait at `DataCommunicator::Barrier()`.
- **Custom compiler**: Set `KRATOS_SANDBOX_CC=clang` (or `CC`) if `gcc` is not your preferred C99 compiler.

---

## License and How to Cite

`SandboxApplication` is distributed under the **BSD-3-Clause** license (see [`license.txt`](license.txt)). No FEniCSx source code or `ufcx.h` is vendored into the repository:
- The primary `native` (`dsl.py`) and `sympy` backends depend solely on **BSD-3-Clause** packages (`sympy`, `numpy`) and a system C99 compiler.
- `fenics-basix` (MIT) and `fenics-ufl` / `fenics-ffcx` (LGPL-3.0-or-later) are optional user-installed runtime Python dependencies imported lazily only when `backend="ffcx"` (or a `ufl.Form`) is used; FFCx's generated C code templates are public domain.

If you use this application in academic work, please cite Kratos Multiphysics (and UFL/FEniCSx when using the `ffcx` backend):

```bibtex
@article{Dadvand2010,
  author  = {Dadvand, Pooyan and Rossi, Riccardo and O{\~n}ate, Eugenio},
  title   = {An object-oriented environment for developing finite element codes for multi-disciplinary applications},
  journal = {Archives of Computational Methods in Engineering},
  volume  = {17},
  pages   = {253--297},
  year    = {2010},
  doi     = {10.1007/s11831-010-9045-2}
}

@article{Alnaes2014,
  author  = {Aln{\ae}s, Martin S. and Logg, Anders and {\O}lgaard, Kristian B. and Rognes, Marie E. and Wells, Garth N.},
  title   = {Unified Form Language: A domain-specific language for weak formulations of partial differential equations},
  journal = {ACM Transactions on Mathematical Software},
  volume  = {40},
  number  = {2},
  year    = {2014},
  doi     = {10.1145/2566630}
}

@article{Baratta2023,
  author  = {Baratta, Igor A. and Dean, Joseph P. and Dokken, J{\o}rgen S. and Habera, Michal and Hale, Jack S. and Richardson, Chris N. and Rognes, Marie E. and Scroggs, Matthew W. and Sime, Nathan and Wells, Garth N.},
  title   = {{DOLFINx}: The next generation {FEniCS} problem solving environment},
  year    = {2023},
  doi     = {10.5281/zenodo.10447666}
}
```
