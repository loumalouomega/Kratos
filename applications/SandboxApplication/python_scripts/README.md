# Python Scripts

High-level Python front end, JIT compilation backends, geometry permutation maps, compile cache, and convenience mesh/solver utilities.

| File | Purpose |
| :--- | :--- |
| `forms.py` | User-facing `SandboxForm` class (`compile()`, `register()`, alias registration, `Properties` attachment, automatic `ds` facet linking). |
| `ffcx_backend.py` | Lazy-imported UFL / FFCx / Basix compiler (`compile_ufl_form_to_bundle`): pre-FFCx form-signature cache, C codegen & `ufcx_form`/`ufcx_integral` parsing, mixed/vector/scalar DOF mapping, `SandboxKernelBundle` construction. |
| `sympy_backend.py` | BSD-only SymPy fallback backend (`SymPyFormSpec`, `compile_sympy_form_to_bundle`): quadrature-point differentiation + CSE + C99 codegen emitting the identical `SandboxTabulateTensorFloat64` ABI with zero FEniCSx imports. |
| `geometry_maps.py` | Verified Kratos↔Basix node & facet permutation tables (`GEOMETRY_SPECS`) for all 8 geometries, plus `build_facet_lookup()` and `link_boundary_conditions()`. |
| `compile_cache.py` | Content-addressed SHA-256 C compile cache (`compile_c_library`), `0700` directory permissions, `fcntl.flock` locking, MPI rank-0 compile + `Barrier()`, SHA-256 verification prior to `dlopen`, and `SandboxCompileError` diagnostics. |
| `problem.py` | Convenience helpers: `create_newton_raphson_strategy()`, `create_unit_square_mesh()`, `create_unit_cube_mesh()` (all 8 geometries). |
| `reference_backend.py` | Pure NumPy/Basix single-element reference evaluator used exclusively by unit tests. |

## Full Documentation

- [User Guide and Worked Examples](../../../docs/pages/Applications/Sandbox_Application/Usage/User_Guide_And_Examples.md)
