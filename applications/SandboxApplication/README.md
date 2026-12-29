# Sandbox Application

| **Application** | **Description** | **Status** | **Authors** |
| :---: | :---: | :---: | :---: |
| `SandboxApplication` | Runtime variational-form (UFL / FFCx / Basix and BSD-only SymPy) JIT element and condition generator for *Kratos Multiphysics*. | <img src="https://img.shields.io/badge/Status-%F0%9F%94%A7Maintained-blue" width="220px"> | Kratos Multiphysics contributors |

The **SandboxApplication** lets users write PDE weak forms in Python using a **pure BSD-3-Clause Kratos variational DSL (`dsl`)** — or optionally **UFL syntax** via the FEniCSx (`ffcx`) fallback backend — and obtain, at runtime and without rebuilding Kratos, native Kratos `Element` and `Condition` instances that assemble residuals and consistent tangent matrices directly into standard `ModelPart`s, builders-and-solvers, strategies, time-integration schemes, and linear solvers.

Traditionally, new formulations in Kratos are generated offline via SymPy scripts (`applications/*/symbolic_generation/`) and C++ templates, then committed and compiled into an application library. `SandboxApplication` provides the **online, form-language** counterpart: forms are compiled once to optimized C99 shared libraries (`-O3`), cached on disk, and invoked from C++ via raw function pointers with **zero Python calls during assembly** (fully OpenMP-safe, no GIL). Prototyped forms can also be baked into standalone, zero-dependency Kratos C++ classes via `SandboxForm.export_cpp(...)`.

---

## Features

- **Runtime JIT variational-form compilation (no Kratos rebuild)**
  - *Primary pure BSD-3-Clause backend (`native` + `dsl.py`)*: pointwise variational compiler with SymPy CSE + C99 quadrature-loop codegen covering all 8 geometries, scalar/vector/mixed & Taylor–Hood spaces, nonlinear Gateaux `dsl.derivative`, `dx` + tagged `ds(tag)` + `FacetNormal` + `CellDiameter`, previous buffer steps, non-historical nodal data, `ProcessInfo`/`Properties` constants, and pre-SymPy SHA-256 caching — **zero dependency on FEniCSx**.
  - *Optional FEniCSx fallback backend (`ffcx`)*: compiles full **UFL** forms via **FFCx** and **Basix**, also supporting `complex128` frequency-domain forms, DG interior facets (`dS`), and $H(\mathrm{div})$ (`RT1`) / $H(\mathrm{curl})$ (`N1curl`) spaces.
  - *Declarative BSD SymPy spec (`sympy`)*: `SymPyFormSpec` delegates to the pointwise native compiler (all 8 geometries) and supports Kratos-classic `export_cpp(..., mode="sympy_gauss")`.
  - *Reference backend (`reference_backend.py`)*: pure BSD NumPy single-element evaluator (`reference_elements.py`, zero Basix dependency) for unit-test cross-verification.
- **8 isoparametric Lagrange cell geometries + 6 boundary geometries**
  - 2D simplices & quads: `Triangle2D3` (P1), `Triangle2D6` (P2), `Quadrilateral2D4` (Q1), `Quadrilateral2D9` (Q2)
  - 3D simplices & hexes: `Tetrahedra3D4` (P1), `Tetrahedra3D10` (P2), `Hexahedra3D8` (Q1), `Hexahedra3D27` (Q2)
  - Matching exterior facet conditions: `Line2D2`, `Line2D3`, `Triangle3D3`, `Triangle3D6`, `Quadrilateral3D4`, `Quadrilateral3D9`
  - Verified two-way **Basix ↔ Kratos** node and facet permutation tables (`geometry_maps.py`, tested across all 8 geometries to `1e-12`).
- **Spaces, integrals, and nonlinearities**
  - $H^1$ Lagrange (P1/P2, Q1/Q2), discontinuous Galerkin (`DG` / `DG0`–`DG2`), equal-order mixed spaces (P1–P1 with PSPG/SUPG), **mixed-order Taylor–Hood** spaces (P2–P1, Q2–Q1), **$H(\mathrm{div})$ (`RT1`) & $H(\mathrm{curl})$ (`N1curl`)** Piola spaces with automatic edge orientation transforms, and **`complex128` frequency-domain forms** mapped to Kratos's real $2 \times 2$ block system.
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
  - `form.export_cpp(..., mode="sympy_gauss")` emits pure BSD Kratos-classic symbolic Gauss-point loops (`ComputeGaussPointLHSContribution` / `ComputeGaussPointRHSContribution`).
  - `SandboxForm.export_templated_cpp(forms, ...)` emits a multi-geometry templated `MyElement<TDim, TNumNodes>` class with explicit instantiations.
- **Verified test suite**: **8 C++ Google Tests** (`KratosSandboxCoreTest`, FEniCS-free) and **41 Python `KratosUnittest` tests** across 16 test modules (including zero-FEniCSx guard tests, all 8 geometries, MMS orders, FD tangent checks, mixed-order Taylor–Hood, DG2 SIPG, `RT1`/`N1curl`, `complex128` Helmholtz, Gauss-point state/CL hooks, standalone C++ compile-and-run export tests, `SandboxAnalysis`, batch evaluator, MPI cache, and live comparisons against `LaplacianElement2D3N`, `SmallDisplacementElement2D3N`, and `SymbolicStokes2D3N`).

---

## Backends, Geometries, and Capabilities at a Glance

### Backends

| Backend | Optional Python deps | Dependency license | Supported features | Use case |
| :--- | :--- | :--- | :--- | :--- |
| `native` (`dsl.py`, auto for `dsl.Form`) | `sympy`, `numpy` | **BSD-3-Clause** | All 8 geometries, scalar/vector/mixed & Taylor–Hood (P2–P1, Q2–Q1), `dsl.derivative`, `dx` + `ds(tag)` + `FacetNormal` + `CellDiameter`, buffer steps, non-historical data, `export_cpp` | **Primary pure-BSD workflow (no FEniCSx required)** |
| `sympy` (auto for `SymPyFormSpec`) | `sympy`, `numpy` | **BSD-3-Clause** | All 8 geometries, scalar & vector cell integrals, `export_cpp(mode="sympy_gauss")` | Declarative Gauss-point specs & Kratos-classic symbolic export |
| `ffcx` (optional fallback, auto for `ufl.Form`) | `fenics-ufl`, `fenics-ffcx`, `fenics-basix` | LGPL-3.0-or-later (`ufl`/`ffcx`), MIT (`basix`); generated C is public domain | All 8 geometries, UFL forms, DG + `dS`, `RT1`/`N1curl`, `complex128` frequency-domain forms | Optional FEniCSx/UFL compatibility & extended spaces |
| `reference` (tests) | `numpy` | **BSD-3-Clause** | Single-element Poisson reference tensors across all 8 geometries (pure BSD, zero Basix) | Automated kernel verification |

### Supported Geometries and Registered Prototypes

| Kratos Geometry | Dim | Degree | Nodes | Registered Element Prototype | Boundary Geometry | Registered Condition Prototype |
| :--- | :---: | :---: | :---: | :--- | :--- | :--- |
| `Triangle2D3` | 2 | 1 | 3 | `SandboxElement2D3N` | `Line2D2` | `SandboxCondition2D2N` |
| `Triangle2D6` | 2 | 2 | 6 | `SandboxElement2D6N` | `Line2D3` | `SandboxCondition2D3N` |
| `Quadrilateral2D4` | 2 | 1 | 4 | `SandboxElement2D4N` | `Line2D2` | `SandboxCondition2D2N` |
| `Quadrilateral2D9` | 2 | 2 | 9 | `SandboxElement2D9N` | `Line2D3` | `SandboxCondition2D3N` |
| `Tetrahedra3D4` | 3 | 1 | 4 | `SandboxElement3D4N` | `Triangle3D3` | `SandboxCondition3D3N` |
| `Tetrahedra3D10` | 3 | 2 | 10 | `SandboxElement3D10N` | `Triangle3D6` | `SandboxCondition3D6N` |
| `Hexahedra3D8` | 3 | 1 | 8 | `SandboxElement3D8N` | `Quadrilateral3D4` | `SandboxCondition3D4N` |
| `Hexahedra3D27` | 3 | 2 | 27 | `SandboxElement3D27N` | `Quadrilateral3D9` | `SandboxCondition3D9N` |

### Capability Matrix & Scope

| Capability | Status |
| :--- | :--- |
| **Pure-BSD native pipeline** | `dsl.py` + `native_backend.py` + `reference_elements.py` (all 8 geometries, mixed & Taylor–Hood, `dx`/`ds(tag)`, nonlinear, transient, zero FEniCSx) |
| **Optional FEniCSx fallback** | `ffcx_backend.py` retained for `ufl.Form`, DG (`dS`), $H(\mathrm{div})$ `RT1`, $H(\mathrm{curl})$ `N1curl`, `complex128` frequency-domain spaces |
| **Material / GP state** | Per-element `SandboxElementState` trial/committed history buffers + cloned Kratos `ConstitutiveLaw` vector via `custom_data` |
| **Standalone C++ export** | `export_cpp` (`"kernel"` and Kratos-classic `"sympy_gauss"` modes) + multi-geometry `export_templated_cpp<TDim, TNumNodes>` |
| **Sign convention** | Kratos residual-based Newton–Raphson: `LHS = +dF/du`, `RHS = -F(u)` (complex128: `[[Re J, -Im J], [Im J, Re J]]`, `[-Re F, -Im F]`) |
| **Parallelism** | Lock-free OpenMP assembly & batched chunk evaluation; MPI rank-0 compile + `DataCommunicator::Barrier()` |
| **Restart** | `StreamSerializer` and `FileSerializer` for `SandboxElement` (including GP state & DOF transforms) and `SandboxCondition` (exterior & interior facets) |

---

## Architecture & Kernel Pipeline

```mermaid
flowchart LR
    UFL["Python UFL / SymPy Form"] --> CG["FFCx or SymPy C99 Codegen"]
    CG --> CC["SHA-256 Compile Cache (0700 + flock + MPI rank-0)"]
    CC --> DL["SandboxDynamicLibrary (SHA-256 verify + dlopen)"]
    DL --> REG["KernelRegistry (SANDBOX_KERNEL_ID / KEY)"]
    REG --> EL["SandboxElement / SandboxCondition (C++, OpenMP, no GIL)"]
    EL --> KR["Kratos BuilderAndSolver / Strategy / LinearSolver"]
```

Every compiled kernel — whether generated by FFCx, SymPy, or written by hand in C — implements the single UFCx-compatible `float64` ABI declared in [`custom_utilities/kernel_abi.h`](custom_utilities/kernel_abi.h):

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

### 2. Install Optional Python Backends

```sh
# Primary UFL / FFCx / Basix backend (tested series)
pip install fenics-ufl==2026.3.0 fenics-ffcx==0.12.0 fenics-basix==0.12.0

# Optional BSD-only SymPy fallback backend
pip install sympy
```

### 3. Minimal Poisson Example (UFL / FFCx)

```python
import KratosMultiphysics as KM
import basix.ufl, ufl
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.problem import (
    create_unit_square_mesh,
    create_newton_raphson_strategy,
)

mesh = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
V = ufl.FunctionSpace(mesh, basix.ufl.element("Lagrange", "triangle", 1))
u, v = ufl.Coefficient(V), ufl.TestFunction(V)
k, f = ufl.Constant(mesh), ufl.Constant(mesh)
F = (k * ufl.inner(ufl.grad(u), ufl.grad(v)) - f * v) * ufl.dx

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
)
form.register(mp, properties=props, element_name="SandboxPoisson")
create_unit_square_mesh(mp, 16, 16, "Triangle2D3", "SandboxPoisson", props)
KM.VariableUtils().AddDof(KM.TEMPERATURE, mp)

for node in mp.Nodes:
    if node.X0 in (0.0, 1.0) or node.Y0 in (0.0, 1.0):
        node.Fix(KM.TEMPERATURE)
        node.SetSolutionStepValue(KM.TEMPERATURE, 0.0)

create_newton_raphson_strategy(mp).Solve()
```

### 4. More Recipes (Nonlinear, Boundaries, Time, Mixed Flow, SymPy)

- **Nonlinear hyperelasticity (neo-Hookean)**:
  ```python
  F_def = ufl.Identity(3) + ufl.grad(u)
  J_det = ufl.det(F_def)
  psi = 0.5 * mu * (ufl.tr(F_def.T * F_def) - 3) - mu * ufl.ln(J_det) + 0.5 * lam * ufl.ln(J_det) ** 2
  form = SandboxForm(ufl.derivative(psi * ufl.dx, u, v), unknown=u,
                     variables={u: KM.DISPLACEMENT}, constants={...},
                     metadata={"quadrature_degree": 4})
  ```
- **Tagged Neumann / Robin `ds(tag)` conditions**:
  ```python
  F = ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx - g * v * ufl.ds(1) + alpha * (u - u_inf) * v * ufl.ds(2)
  form.register(mp, properties=props, boundary_sub_model_parts={1: sub_neumann, 2: sub_robin})
  ```
- **Transient BDF2 with previous buffer steps & `ProcessInfo`**:
  ```python
  form = SandboxForm(F_bdf2, unknown=u,
                     variables={u: KM.TEMPERATURE, u_n: (KM.TEMPERATURE, 1), u_nm1: (KM.TEMPERATURE, 2)},
                     constants={dt: ("ProcessInfo", KM.DELTA_TIME), t: ("ProcessInfo", KM.TIME)})
  ```
- **Equal-order mixed P1–P1 velocity–pressure**:
  ```python
  W = ufl.FunctionSpace(mesh, basix.ufl.mixed_element([V_u, V_p]))
  form = SandboxForm(F_ns, unknown=up, variables={up: (KM.VELOCITY, KM.PRESSURE)}, constants={...})
  ```
- **BSD-only SymPy fallback**:
  ```python
  from KratosMultiphysics.SandboxApplication.sympy_backend import SymPyFormSpec
  spec = SymPyFormSpec(geometry="Triangle2D3", unknown_var=KM.TEMPERATURE, value_size=1,
                       residual_integrand=lambda u, gu, v, gv, c: c["k"] * (gu.T * gv)[0] - c["f"] * v,
                       constants=[("k", "Properties", KM.CONDUCTIVITY, 1), ("f", "Properties", KM.HEAT_FLUX, 1)])
  form = SandboxForm(spec, backend="sympy")
  ```

### Environment Variables

| Variable | Default | Purpose |
| :--- | :--- | :--- |
| `KRATOS_SANDBOX_CACHE_DIR` | `$XDG_CACHE_HOME/kratos_sandbox` or `~/.cache/kratos_sandbox` | Cache directory for `.c`, `.so`, `.sha256`, and `ffcx_meta_*.json` files (`0700` on POSIX). |
| `KRATOS_SANDBOX_CC` | `$CC`, then `gcc` / `clang` / `cc` | C99 compiler used to compile generated kernels. |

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
[`custom_elements`](custom_elements/README.md), [`custom_conditions`](custom_conditions/README.md), [`custom_utilities`](custom_utilities/README.md), [`custom_python`](custom_python/README.md), [`python_scripts`](python_scripts/README.md), [`tests`](tests/README.md).

Doxygen C++ API documentation is configured in [`documents/doxyfile`](documents/doxyfile). Planned future work (including removing the optional FEniCSx dependency and exporting JIT forms to standalone Kratos C++ elements) is tracked in [`ROADMAP.md`](ROADMAP.md).

---

## Structure of the Application

| Folder / File | Content |
| :--- | :--- |
| `sandbox_application.h/.cpp` | `KratosSandboxApplication` registering all 8 `SandboxElement*` and 6 `SandboxCondition*` prototypes in `RegisterComponents()`. |
| `sandbox_application_variables.h/.cpp` | Application variables: `SANDBOX_KERNEL_ID` (`int`) and `SANDBOX_KERNEL_KEY` (`std::string`). |
| [`custom_elements/`](custom_elements/README.md) | Non-templated `SandboxElement` (all 8 geometries, mixed-order/edge/complex DOFs, `SetDofTransform`, `SandboxElementState` & `ConstitutiveLaw` hooks, `Check()`, `GetSpecifications()`, `save`/`load`). |
| [`custom_conditions/`](custom_conditions/README.md) | Non-templated `SandboxCondition` for exterior (`ds`/`ds(tag)`) and paired interior (`dS`) facets, `complex128` support, `save`/`load`. |
| [`custom_utilities/`](custom_utilities/README.md) | `kernel_abi.h` (`float64`/`complex128`/batch ABI & `SandboxElementState`), `kernel_bundle.h`, `batch_evaluator.h/.cpp`, thread-safe `KernelRegistry`. |
| [`custom_python/`](custom_python/README.md) | pybind11 bindings (`KratosSandboxApplication`) for bundles, registry, dynamic libraries, `ds`/`dS` linking, DOF transforms, GP state accessors, batch evaluation, and C test kernels. |
| [`python_scripts/`](python_scripts/README.md) | `dsl.py`, `native_backend.py`, `reference_elements.py`, `forms.py` (`SandboxForm`), `ffcx_backend.py`, `sympy_backend.py`, `cpp_exporter.py`, `geometry_maps.py`, `compile_cache.py`, `problem.py`, `sandbox_solver.py`, `sandbox_analysis.py`, `reference_backend.py`. |
| [`tests/`](tests/README.md) | 8 C++ Google Tests (`cpp_tests/test_sandbox_element.cpp`) and 41 Python `KratosUnittest` tests across 16 test modules (plus MPI `mpirun` helper). |
| `documents/` | Doxygen configuration (`doxyfile`). |
| [`ROADMAP.md`](ROADMAP.md) | Completed and planned milestones (pure BSD DSL, standalone C++ export, extended spaces, performance/platform support). |
| `license.txt` | BSD-3-Clause license. |

---

## Performance Benchmarks

Measured on a 40×40 unit square (`3,200` `Triangle2D3` elements, Release build, GCC 13.3, 10 repetitions of `CalculateLocalSystem` over all elements):

| Formulation | `SandboxElement2D3N` (µs/elem) | Native Kratos Element (µs/elem) | Ratio (Sandbox / Native) | Cold Compile (FFCx + GCC) | Warm Cache Hit |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 2D Poisson (`TEMPERATURE`) | 1.451 | 1.626 (`LaplacianElement2D3N`) | 0.89× | 0.324 s | 3.09 ms |
| 2D Plane-Strain Elasticity (`DISPLACEMENT`) | 1.485 | 2.921 (`SmallDisplacementElement2D3N`) | 0.51× | 0.407 s | 1.48 ms |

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

- **Quadrature degree on nonlinear forms**: For rational or logarithmic integrands (e.g. neo-Hookean `ufl.ln(det(F))`, SUPG `1/sqrt(...)`), always pass `metadata={"quadrature_degree": q}` to `SandboxForm` to prevent FFCx from estimating an excessively high quadrature order.
- **`ModelPart::Check()` errors**: `SandboxElement::Check` verifies that every DOF variable, historical/non-historical coefficient variable, buffer step (`mp.SetBufferSize(n)`), and `Properties`/`ProcessInfo` constant exists before assembly begins. Initialize `ProcessInfo[KM.TIME]` / `ProcessInfo[KM.DELTA_TIME]` before calling `strategy.Check()`.
- **Restart workflow**: In a new process, call `form.compile()` (hitting the disk cache in milliseconds) **before** calling `FileSerializer.Load("ModelPart", mp)` so `KernelRegistry` can resolve `SANDBOX_KERNEL_KEY`.
- **MPI runs**: Point `KRATOS_SANDBOX_CACHE_DIR` to a shared filesystem visible to all ranks (or node-local cache if compiling per node); rank 0 compiles while other ranks wait at `DataCommunicator::Barrier()`.
- **Custom compiler**: Set `KRATOS_SANDBOX_CC=clang` (or `CC`) if `gcc` is not your preferred C99 compiler.

---

## License and How to Cite

`SandboxApplication` is distributed under the **BSD-3-Clause** license (see [`license.txt`](license.txt)). No FEniCSx source code or `ufcx.h` is vendored into the repository:
- `fenics-basix` (MIT) and `fenics-ufl` / `fenics-ffcx` (LGPL-3.0-or-later) are optional user-installed runtime Python dependencies imported lazily only when `backend="ffcx"` is selected; FFCx's generated C code templates are public domain.
- `sympy` (BSD-3-Clause) provides a strict BSD-only path via `backend="sympy"`.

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
