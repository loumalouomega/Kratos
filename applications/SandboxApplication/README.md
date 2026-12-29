# Sandbox Application

| **Application** | **Description** | **Status** | **Authors** |
| :---: | :---: | :---: | :---: |
| `SandboxApplication` | Runtime variational-form (UFL / FFCx / Basix and BSD-only SymPy) JIT element and condition generator for *Kratos Multiphysics*. | <img src="https://img.shields.io/badge/Status-%F0%9F%94%A7Maintained-blue" width="220px"> | Kratos Multiphysics contributors |

The **SandboxApplication** lets users write PDE weak forms in Python using **UFL syntax** (as in FEniCSx) — or a **BSD-only SymPy** quadrature-point DSL — and obtain, at runtime and without rebuilding Kratos, native Kratos `Element` and `Condition` instances that assemble residuals and consistent tangent matrices directly into standard `ModelPart`s, builders-and-solvers, strategies, time-integration schemes, and linear solvers.

Traditionally, new formulations in Kratos are generated offline via SymPy scripts (`applications/*/symbolic_generation/`) and C++ templates, then committed and compiled into an application library. `SandboxApplication` provides the **online, form-language** counterpart: forms are compiled once to optimized C99 shared libraries (`-O3`), cached on disk, and invoked from C++ via raw function pointers with **zero Python calls during assembly** (fully OpenMP-safe, no GIL).

---

## Features

- **Runtime JIT variational-form compilation (no Kratos rebuild)**
  - *Primary backend (`ffcx`)*: compiles full **UFL** forms via **FFCx** and **Basix** into optimized C99 kernels adhering to the UFCx `float64` ABI.
  - *BSD-only fallback backend (`sympy`)*: quadrature-point symbolic differentiation + common subexpression elimination (CSE) + C99 codegen emitting the exact same C ABI, with zero dependency on FEniCSx packages.
  - *Reference backend (`reference_backend.py`)*: pure NumPy/Basix single-element evaluator for unit-test cross-verification.
- **8 isoparametric Lagrange cell geometries + 6 boundary geometries**
  - 2D simplices & quads: `Triangle2D3` (P1), `Triangle2D6` (P2), `Quadrilateral2D4` (Q1), `Quadrilateral2D9` (Q2)
  - 3D simplices & hexes: `Tetrahedra3D4` (P1), `Tetrahedra3D10` (P2), `Hexahedra3D8` (Q1), `Hexahedra3D27` (Q2)
  - Matching exterior facet conditions: `Line2D2`, `Line2D3`, `Triangle3D3`, `Triangle3D6`, `Quadrilateral3D4`, `Quadrilateral3D9`
  - Verified two-way **Basix ↔ Kratos** node and facet permutation tables (`geometry_maps.py`, tested across all 8 geometries to `1e-12`).
- **Spaces, integrals, and nonlinearities**
  - Scalar, vector, and equal-order mixed spaces (e.g. P1–P1 velocity–pressure with PSPG/SUPG stabilization).
  - Automatic consistent tangent linearization via `ufl.derivative(F, unknown)` with configurable quadrature degree (`metadata={"quadrature_degree": q}`).
  - Cell (`dx`) and tagged exterior facet (`ds`, `ds(tag)`) integrals supporting Neumann, Robin, and `ufl.FacetNormal(mesh)`.
- **Native Kratos data bindings**
  - Historical nodal variables at current or previous buffer steps: `KM.TEMPERATURE`, `(KM.TEMPERATURE, 1)`, `(KM.TEMPERATURE, 2)` (e.g. BDF1/BDF2).
  - Non-historical nodal data: `("non_historical", KM.CONDUCTIVITY)`.
  - Constants from `Properties`, `ProcessInfo` (e.g. `DELTA_TIME`, `TIME`), or Python scalar/vector literals.
  - Dirichlet boundary conditions handled natively via `node.Fix(...)` — never baked into the form.
- **Zero-Python, OpenMP-safe C++ assembly**
  - `SandboxElement` and `SandboxCondition` cache `SandboxKernelBundle` once in `Initialize()` and evaluate kernels with stack-allocated scratch buffers (no mutex, no Python, no GIL).
  - Runtime element/condition prototype aliasing via `KernelRegistry::RegisterElementAlias` / `RegisterConditionAlias`.
- **Hardened compile cache, MPI safety, and restart**
  - Two-level SHA-256 cache (pre-FFCx form-signature metadata cache + C-source `.so` cache): warm hits take **1–3 ms**.
  - Enforced `0700` cache directory permissions on POSIX, cross-process `fcntl.flock` locking, and SHA-256 verification before every `dlopen`.
  - Distributed MPI protocol: rank 0 compiles and atomically publishes the `.so`; other ranks wait at `DataCommunicator::Barrier()` before verifying and loading.
  - Full Kratos `StreamSerializer` / `FileSerializer` restart via `SANDBOX_KERNEL_KEY` fallback resolution even when integer `SANDBOX_KERNEL_ID` changes across runs.
- **Verified test suite**: **5 C++ Google Tests** (`KratosSandboxCoreTest`, FEniCS-free) and **23 Python `KratosUnittest` tests** (all 8 geometries, MMS orders, FD tangent checks, and live comparisons against `LaplacianElement2D3N`, `SmallDisplacementElement2D3N`, and `SymbolicStokes2D3N`).

---

## Backends, Geometries, and Capabilities at a Glance

### Backends

| Backend | Optional Python deps | Dependency license | Supported features | Use case |
| :--- | :--- | :--- | :--- | :--- |
| `ffcx` (default) | `fenics-ufl`, `fenics-ffcx`, `fenics-basix` | LGPL-3.0-or-later (`ufl`/`ffcx`), MIT (`basix`); generated C is public domain | All 8 geometries, scalar/vector/mixed, `ufl.derivative`, `dx` + `ds(tag)` + `FacetNormal`, `CellDiameter` | Primary full-featured UFL workflow |
| `sympy` | `sympy` | BSD-3-Clause | `Triangle2D3`, `Quadrilateral2D4`, `Tetrahedra3D4`, scalar & vector cell integrals | Strict BSD-only environments |
| `reference` (tests) | `numpy`, `fenics-basix` | BSD / MIT | Single-element Poisson reference tensors across all 8 geometries | Automated kernel verification |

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

### Capability Matrix & v1 Scope

| Capability | Status |
| :--- | :--- |
| **Function spaces** | $H^1$ Lagrange P1/P2 and Q1/Q2; scalar, vector, and equal-order mixed spaces |
| **Sign convention** | Kratos residual-based Newton–Raphson: `LHS = +dF/du`, `RHS = -F(u)` |
| **Parallelism** | Lock-free OpenMP assembly; MPI rank-0 compile + `DataCommunicator::Barrier()` |
| **Restart** | `StreamSerializer` and `FileSerializer` for both `SandboxElement` and `SandboxCondition` |
| **Out of scope (v1)** | Mixed-order spaces (P2–P1), $H(\mathrm{div})/H(\mathrm{curl})$, DG / interior facets (`dS`), $p \ge 3$ DOF transformations, complex scalars, GPU |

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
| [`custom_elements/`](custom_elements/README.md) | Non-templated `SandboxElement` (all 8 geometries, lock-free cached `mpBundle`, stack buffers, `Check()`, `GetSpecifications()`, `save`/`load`). |
| [`custom_conditions/`](custom_conditions/README.md) | Non-templated `SandboxCondition` for exterior facets (`ds`/`ds(tag)`), delegating DOFs to `mpParentElement`, `save`/`load`. |
| [`custom_utilities/`](custom_utilities/README.md) | `kernel_abi.h` (`SandboxTabulateTensorFloat64`, `SandboxDynamicLibrary`), `kernel_bundle.h` (`SandboxKernelBundle` & packing helpers), thread-safe `KernelRegistry`. |
| [`custom_python/`](custom_python/README.md) | pybind11 bindings (`KratosSandboxApplication`) for bundles, registry, dynamic libraries, facet linking, and built-in C test kernels. |
| [`python_scripts/`](python_scripts/README.md) | `forms.py` (`SandboxForm`), `ffcx_backend.py`, `sympy_backend.py`, `geometry_maps.py`, `compile_cache.py`, `problem.py`, `reference_backend.py`. |
| [`tests/`](tests/README.md) | 5 C++ Google Tests (`cpp_tests/test_sandbox_element.cpp`) and 23 Python `KratosUnittest` tests across 12 test modules. |
| `documents/` | Doxygen configuration (`doxyfile`). |
| [`ROADMAP.md`](ROADMAP.md) | Planned milestones (removing FEniCSx dependency, standalone C++ export, mixed-order/DG spaces, MPI/GPU). |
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
