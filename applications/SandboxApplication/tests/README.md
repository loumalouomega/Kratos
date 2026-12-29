# Tests

Automated C++ (Google Test) and Python (`KratosUnittest`) verification suite for `SandboxApplication`.

## Running the Tests

```sh
# C++ GTests (no FEniCSx required)
LD_LIBRARY_PATH=bin/Release/libs bin/Release/test/KratosSandboxCoreTest

# Python suite (direct)
PYTHONPATH=bin/Release LD_LIBRARY_PATH=bin/Release/libs python3 applications/SandboxApplication/tests/test_SandboxApplication.py

# Python suite (via Kratos test runner)
PYTHONPATH=bin/Release LD_LIBRARY_PATH=bin/Release/libs python3 kratos/python_scripts/testing/run_python_tests.py -a SandboxApplication
```

## Test Inventory

| File | Scope | Count |
| :--- | :--- | :---: |
| `cpp_tests/test_sandbox_element.cpp` | Analytic P1 2D3N & 3D4N stiffness/residual, Neumann `SandboxCondition`, OpenMP parallel assembly (200 elements), `StreamSerializer` round-trip. | 5 |
| `generalTests.py` | Application import and `SANDBOX_KERNEL_ID`/`SANDBOX_KERNEL_KEY` registration. | 1 |
| `test_compare_laplacian.py` | Built-in C kernel `SandboxElement2D3N` vs `LaplacianElement2D3N` (`< 1e-10`). | 1 |
| `test_permutations.py` | Two-way coordinate mapping, perturbed-geometry shape functions, and Basix facet tables across all 8 geometries. | 1 (8 subtests) |
| `test_poisson_mms.py` | Single-element tensors vs reference backend (`1e-12`) + 2D & 3D Poisson MMS ($L^2$ order $p+1$, $H^1$ order $p$, `±0.1`) across all 8 geometries. | 3 |
| `test_elasticity.py` | 2D/3D elasticity patch tests + comparison vs `SmallDisplacementElement2D3N` (`< 1e-10`). | 2 |
| `test_nonlinear_tangent.py` | Nonlinear diffusion & 2D/3D neo-Hookean hyperelasticity: central FD tangent (`< 1e-6`) + quadratic Newton convergence. | 2 |
| `test_neumann_robin.py` | 2D Neumann/Robin tagged `ds(1)`/`ds(2)` (`Triangle2D3`, `Quadrilateral2D4`) + 3D `FacetNormal` (`Tetrahedra3D4`, `Hexahedra3D8`). | 2 |
| `test_transient_heat.py` | Transient heat MMS (BDF1 order `1.0 ± 0.1`, BDF2 order `2.0 ± 0.1`) + nodal non-historical coefficient. | 2 |
| `test_restart.py` | `FileSerializer` save/load of `SandboxElement` + `SandboxCondition` with `SANDBOX_KERNEL_KEY` fallback resolution. | 1 |
| `test_mpi_cache.py` | Cache hit, `0700` permissions, SHA-256 tamper rejection, compiler diagnostics, 4-process `flock` race, MPI rank-0 + `Barrier()` protocol. | 4 |
| `test_stokes_ns.py` | Equal-order P1–P1 PSPG Stokes vs `SymbolicStokes2D3N` + Re=100 SUPG/PSPG Navier-Stokes cavity. | 2 |
| `test_sympy_backend.py` | BSD-only SymPy backend vs `LaplacianElement2D3N` and `SmallDisplacementElement2D3N` (`< 1e-10`). | 2 |

## Full Documentation

- [Benchmarks and Test Suite Reference](../../../docs/pages/Applications/Sandbox_Application/Validation/Benchmarks_And_Tests.md)
