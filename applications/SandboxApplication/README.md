# SandboxApplication

Runtime variational-form (UFL / FFCx / Basix — plus a BSD-only SymPy fallback) JIT element and condition generator for **Kratos Multiphysics**.

Write a PDE weak form in Python using standard UFL syntax and obtain native Kratos `Element` and `Condition` instances at runtime — without rebuilding Kratos — that assemble residuals and Jacobians into standard Kratos `ModelPart`s, builders-and-solvers, strategies, schemes, and linear solvers.

## Highlights

- **Zero Python during assembly**: C++ `SandboxElement` and `SandboxCondition` invoke JIT-compiled C kernels (`SandboxTabulateTensorFloat64`, ABI-compatible with UFCx `float64`) directly via function pointers stored in a lock-free `SandboxKernelBundle`. Fully OpenMP-safe with no GIL acquisition.
- **8 isoparametric Lagrange geometries**: `Triangle2D3`, `Triangle2D6`, `Tetrahedra3D4`, `Tetrahedra3D10`, `Quadrilateral2D4`, `Quadrilateral2D9`, `Hexahedra3D8`, `Hexahedra3D27` (plus all 6 matching exterior facet condition geometries).
- **Rich form support**: scalar, vector, and equal-order mixed spaces (e.g. P1–P1 velocity–pressure); nonlinear PDEs via `ufl.derivative`; cell (`dx`) and tagged exterior facet (`ds(tag)`) integrals with `FacetNormal`; historical (current & previous buffer steps) and non-historical nodal coefficients; `Properties` and `ProcessInfo` constants.
- **Hardened compile cache**: SHA-256 content-addressed cache (`0700` directory permissions), `fcntl.flock` cross-process locking, MPI rank-0 compile + `DataCommunicator::Barrier()`, SHA-256 verification before `dlopen`, and Kratos `Serializer` restart via `SANDBOX_KERNEL_KEY`.
- **BSD-clean**: `SandboxApplication` contains no vendored FEniCSx source or `ufcx.h`. `fenics-ufl`, `fenics-ffcx`, and `fenics-basix` are optional runtime Python dependencies imported lazily; a BSD-only `sympy` backend emitting the exact same C ABI is also provided.

## Optional Python Dependencies (FFCx Backend)

Install a consistent FEniCSx series (tested with):

```bash
pip install fenics-ufl==2026.3.0 fenics-ffcx==0.12.0 fenics-basix==0.12.0
```

## Quick Example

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
# Apply Dirichlet BCs and solve with standard Kratos strategy
create_newton_raphson_strategy(mp).Solve()
```

## Performance Benchmark

Measured on a 40×40 unit square (`3,200` `Triangle2D3` elements, Release build, GCC 13.3, 10 repetitions of `CalculateLocalSystem` over all elements):

| Formulation | `SandboxElement2D3N` (µs/elem) | Native Kratos Element (µs/elem) | Ratio (Sandbox / Native) | Cold Compile (FFCx + GCC) | Warm Cache Hit |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 2D Poisson (`TEMPERATURE`) | 1.451 | 1.626 (`LaplacianElement2D3N`) | 0.89× | 0.324 s | 3.09 ms |
| 2D Plane-Strain Elasticity (`DISPLACEMENT`) | 1.485 | 2.921 (`SmallDisplacementElement2D3N`) | 0.51× | 0.407 s | 1.48 ms |

## License

BSD-3-Clause (same as Kratos Multiphysics; see `license.txt` at repository root). Optional runtime backends: `fenics-basix` (MIT), `fenics-ufl` / `fenics-ffcx` (LGPL-3.0-or-later, imported lazily at user runtime; FFCx-generated C code is public domain), `sympy` (BSD).
