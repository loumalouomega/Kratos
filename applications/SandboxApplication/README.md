# Sandbox Application

| **Application** | **Description** | **Status** | **Authors** |
| :---: | :---: | :---: | :---: |
| `SandboxApplication` | Runtime variational-form (UFL/FFCx/Basix and BSD-only SymPy) JIT element and condition generator for *Kratos Multiphysics*. | <img src="https://img.shields.io/badge/Status-%F0%9F%94%A7Maintained-blue" width="220px"> | Kratos Multiphysics contributors |

The **SandboxApplication** lets users express PDE weak forms in Python using **UFL syntax** (as in FEniCSx) — or a **BSD-only SymPy** quadrature-point DSL — and obtain, at runtime and without rebuilding Kratos, native Kratos `Element` and `Condition` instances that assemble residual vectors and tangent matrices directly into standard `ModelPart`s, builders-and-solvers, strategies, schemes, and linear solvers.

## Features

- **Zero Python during assembly**: C++ `SandboxElement` and `SandboxCondition` invoke JIT-compiled C kernels (`SandboxTabulateTensorFloat64`, ABI-compatible with UFCx `float64`) via raw function pointers cached in a lock-free `SandboxKernelBundle`. Fully OpenMP-safe with no GIL acquisition.
- **8 isoparametric Lagrange geometries**:
  - Simplices: `Triangle2D3` (P1), `Triangle2D6` (P2), `Tetrahedra3D4` (P1), `Tetrahedra3D10` (P2)
  - Tensor-product cells: `Quadrilateral2D4` (Q1), `Quadrilateral2D9` (Q2), `Hexahedra3D8` (Q1), `Hexahedra3D27` (Q2)
  - Matching exterior facet conditions: `Line2D2`, `Line2D3`, `Triangle3D3`, `Triangle3D6`, `Quadrilateral3D4`, `Quadrilateral3D9`
- **Spaces & formulations**: scalar, vector, and equal-order mixed spaces (e.g. velocity–pressure P1–P1 with PSPG/SUPG); automatic nonlinear linearization via `ufl.derivative`; cell (`dx`) and tagged exterior facet (`ds(tag)`) integrals with `FacetNormal`.
- **Kratos data bindings**: historical nodal variables at current or previous buffer steps (`(KM.TEMPERATURE, 1)` / `(KM.TEMPERATURE, 2)` for BDF1/BDF2), non-historical nodal data (`("non_historical", var)`), and `Properties` / `ProcessInfo` / literal constants.
- **Hardened compile cache & restart**: SHA-256 content-addressed cache (`0700` directory permissions), pre-FFCx form-signature metadata cache, `fcntl.flock` cross-process locking, MPI rank-0 compile + `DataCommunicator::Barrier()`, SHA-256 verification before `dlopen`, and Kratos `Serializer` restart via `SANDBOX_KERNEL_KEY`.
- **BSD-clean architecture**: no vendored FEniCSx code or `ufcx.h`. `fenics-ufl`, `fenics-ffcx`, and `fenics-basix` are optional runtime Python dependencies imported lazily; a BSD-only `sympy` backend emitting the exact same C ABI is included.

## Backends at a Glance

| Backend | Optional Python deps | License of deps | Features | Use case |
| :--- | :--- | :--- | :--- | :--- |
| `ffcx` (default) | `fenics-ufl`, `fenics-ffcx`, `fenics-basix` | LGPL-3.0-or-later (`ufl`/`ffcx`), MIT (`basix`); generated C is public domain | All 8 geometries, scalar/vector/mixed, nonlinear `ufl.derivative`, `dx` + `ds(tag)` + `FacetNormal`, `CellDiameter` | Primary full-featured UFL workflow |
| `sympy` | `sympy` | BSD-3-Clause | `Triangle2D3`, `Quadrilateral2D4`, `Tetrahedra3D4`, scalar & vector cell integrals | Strict BSD-only environments |

## Quick Start

Compile Kratos with `SandboxApplication` enabled:

```sh
export KRATOS_APPLICATIONS="${KRATOS_APP_DIR}/LinearSolversApplication;${KRATOS_APP_DIR}/SandboxApplication"
```

Install optional Python dependencies for the FFCx backend (tested with):

```sh
pip install fenics-ufl==2026.3.0 fenics-ffcx==0.12.0 fenics-basix==0.12.0
```

Solve a 2D Poisson problem in Python:

```python
import KratosMultiphysics as KM
import ufl, basix.ufl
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

## Documentation

Full documentation lives in [`docs/pages/Applications/Sandbox_Application/`](../../docs/pages/Applications/Sandbox_Application):

| Section | Pages |
| :--- | :--- |
| General | [Overview](../../docs/pages/Applications/Sandbox_Application/General/Overview.md) · [Getting Started](../../docs/pages/Applications/Sandbox_Application/General/Getting_Started.md) |
| Theory | [Variational Formulation, Permutations, and Kernel ABI](../../docs/pages/Applications/Sandbox_Application/Theory/Variational_Formulation_And_ABI.md) |
| Implementation | [Architecture, Cache, and Restart](../../docs/pages/Applications/Sandbox_Application/Implementation/Architecture.md) |
| Usage | [User Guide and Worked Examples](../../docs/pages/Applications/Sandbox_Application/Usage/User_Guide_And_Examples.md) |
| Validation | [Benchmarks and Test Suite Reference](../../docs/pages/Applications/Sandbox_Application/Validation/Benchmarks_And_Tests.md) |

Each source folder also contains a focused `README.md`:
[`custom_elements`](custom_elements/README.md), [`custom_conditions`](custom_conditions/README.md), [`custom_utilities`](custom_utilities/README.md), [`custom_python`](custom_python/README.md), [`python_scripts`](python_scripts/README.md), [`tests`](tests/README.md).

Doxygen C++ API documentation can be generated from [`documents/doxyfile`](documents/doxyfile).

## Structure of the Application

| Folder / File | Content |
| :--- | :--- |
| `sandbox_application.h/.cpp` | Registers all 8 `SandboxElement*` and 6 `SandboxCondition*` prototypes in `RegisterComponents()`. |
| `sandbox_application_variables.h/.cpp` | Defines `SANDBOX_KERNEL_ID` (`int`) and `SANDBOX_KERNEL_KEY` (`std::string`). |
| [`custom_elements/`](custom_elements/README.md) | Non-templated `SandboxElement` calling cell residual/Jacobian C kernels (OpenMP-safe, zero Python). |
| [`custom_conditions/`](custom_conditions/README.md) | Non-templated `SandboxCondition` for exterior facet (`ds` / `ds(tag)`) integrals delegating DOFs to the parent cell. |
| [`custom_utilities/`](custom_utilities/README.md) | `kernel_abi.h` (BSD UFCx-compatible typedef + RAII `SandboxDynamicLibrary`), `kernel_bundle.h`, thread-safe `KernelRegistry`. |
| [`custom_python/`](custom_python/README.md) | pybind11 bindings (`KratosSandboxApplication`) exposing `SandboxKernelBundle`, `KernelRegistry`, `SandboxDynamicLibrary`, and facet linking. |
| [`python_scripts/`](python_scripts/README.md) | High-level `SandboxForm`, `ffcx_backend.py`, `sympy_backend.py`, `geometry_maps.py`, `compile_cache.py`, `problem.py`, `reference_backend.py`. |
| [`tests/`](tests/README.md) | 5 C++ GTests (`KratosSandboxCoreTest`) and 23 Python `KratosUnittest` tests across all 8 geometries and physics benchmarks. |
| `documents/` | Doxygen configuration (`doxyfile`) for C++ API docs. |

## Performance Benchmark

Measured on a 40×40 unit square (`3,200` `Triangle2D3` elements, Release build, GCC 13.3, 10 repetitions of `CalculateLocalSystem` over all elements):

| Formulation | `SandboxElement2D3N` (µs/elem) | Native Kratos Element (µs/elem) | Ratio (Sandbox / Native) | Cold Compile (FFCx + GCC) | Warm Cache Hit |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 2D Poisson (`TEMPERATURE`) | 1.451 | 1.626 (`LaplacianElement2D3N`) | 0.89× | 0.324 s | 3.09 ms |
| 2D Plane-Strain Elasticity (`DISPLACEMENT`) | 1.485 | 2.921 (`SmallDisplacementElement2D3N`) | 0.51× | 0.407 s | 1.48 ms |

## License

BSD-3-Clause (see [`license.txt`](license.txt) and repository root `license.txt`). Optional runtime backends: `fenics-basix` (MIT), `fenics-ufl` / `fenics-ffcx` (LGPL-3.0-or-later, lazy-imported at runtime; FFCx-generated C kernels are public domain), `sympy` (BSD-3-Clause).
