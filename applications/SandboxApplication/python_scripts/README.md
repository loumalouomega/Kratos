# Python Scripts

High-level Python front end, pure BSD-3-Clause native DSL & compiler, optional FEniCSx fallback, standalone C++ exporter, geometry maps, compile cache, and `AnalysisStage` / solver integration.

| File | Purpose |
| :--- | :--- |
| `dsl.py` | Pure BSD-3-Clause UFL-like variational DSL (`Mesh`, `FunctionSpace` with `Lagrange`/`DG`/`RT`/`N1curl`, `MixedFunctionSpace`, `Coefficient`, `TestFunction`, `TrialFunction`, `Constant`, `split`, `restrict`/`avg`/`jump`, `SpatialCoordinate`, `FacetNormal`, `CellDiameter`, `curl`, `conj`, sesquilinear `inner`, tensor/calculus operators, `dx`, `ds(tag)`, `dS`, `Form`, `derivative`) across all 20 Kratos geometries with canonical SHA-256 signatures and zero FEniCSx imports. |
| `native_backend.py` | Primary pure BSD-3-Clause pointwise variational compiler (`compile_native_form_to_bundle`): single-Gauss-point differentiation + SymPy CSE + C99 quadrature loops, unified manifold Jacobians ($1 \le t_{\text{dim}} \le g_{\text{dim}} \le 3$) & Nanson's formula for `ds(tag)` / `FacetNormal`, paired `dS` DG interior facets, `complex128` real/imag split codegen, Piola `RT1`/`N1curl` mapping, all 20 geometries, mixed & Taylor–Hood spaces, pre-SymPy SHA-256 metadata cache, and `export_cpp` metadata. |
| `reference_elements.py` | Pure BSD-3-Clause exact Lagrange/DG0 shape functions, Piola `RT1`/`N1curl` bases, local gradients, cell quadrature rules, exterior facet tables, and permutation-aligned interior facet (`dS`) tables for all 20 Kratos geometries (zero Basix dependency). |
| `forms.py` | User-facing `SandboxForm` class (`backend="auto"` dispatching `dsl.Form` → `"native"`, `SymPyFormSpec` → `"sympy"`, `ufl.Form` → `"ffcx"`; `compile()`, `register()`, alias registration, `ds`/`dS` facet linking, `RT1`/`N1curl` orientation transforms, `export_cpp()`, `export_templated_cpp()`). |
| `ffcx_backend.py` | Optional lazy-imported UFL / FFCx / Basix fallback compiler (`compile_ufl_form_to_bundle`): pre-FFCx form-signature cache, C codegen & `ufcx_form`/`ufcx_integral` parsing, mixed-order / DG `dS` / `RT1` / `N1curl` / `complex128` support, `SandboxKernelBundle` construction. |
| `sympy_backend.py` | Pure BSD-3-Clause declarative `SymPyFormSpec` front end (`compile_sympy_form_to_bundle` delegates to `dsl` + `native_backend` for all 8 core geometries; feeds `export_cpp(mode="sympy_gauss")`). |
| `cpp_exporter.py` | Standalone zero-dependency Kratos C++20 `Element` / `Condition` code generator (`export_element_kernel_mode`, `export_element_sympy_gauss_mode`, `export_templated_element_cpp`) supporting `"kernel"`, Kratos-classic `"sympy_gauss"` (directly from both `dsl.Form` and `SymPyFormSpec`), and multi-geometry templated `<TDim, TNumNodes>` modes plus `CMakeLists.txt`, `registration_snippet.inc`, and GTest generation. |
| `geometry_maps.py` | Verified Kratos↔Basix node & facet permutation tables (`GEOMETRY_SPECS` for the 8 core geometries + `EXTENDED_GEOMETRY_SPECS` for 12 additional 1D/prism/pyramid/3D-manifold geometries in `ALL_GEOMETRY_SPECS`), plus `build_facet_lookup()`, `link_boundary_conditions()`, `link_interior_facet_conditions()`, and `compute_edge_orientation_transforms()`. |
| `compile_cache.py` | Cross-platform content-addressed SHA-256 C compile cache (`compile_c_library`, Linux GCC/Clang `.so`, macOS Apple Clang `.dylib`, Windows MSVC `cl.exe` `.dll`), `0700` POSIX permissions, `fcntl.flock` / `msvcrt.locking`, MPI rank-0 compile + `Barrier()`, SHA-256 verification prior to load, and `SandboxCompileError` diagnostics. |
| `sandbox_solver.py` | `PythonSolver` subclass (`SandboxSolver`) integrating `SandboxForm` compilation/registration with Kratos `ProjectParameters.json`. |
| `sandbox_analysis.py` | `AnalysisStage` subclass (`SandboxAnalysis`) driving standard Kratos JSON-configured simulations with `SandboxSolver`. |
| `problem.py` | Convenience helpers: `create_newton_raphson_strategy()`, `create_unit_square_mesh()`, `create_unit_cube_mesh()` (all 8 geometries). |
| `reference_backend.py` | Pure BSD-3-Clause NumPy single-element reference evaluator (backed by `reference_elements.py`, zero Basix dependency) used by unit tests. |

## Full Documentation

- [User Guide and Worked Examples](../../../docs/pages/Applications/Sandbox_Application/Usage/User_Guide_And_Examples.md)
