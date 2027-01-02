# Tests

Automated C++ (Google Test) and Python (`KratosUnittest`) verification suite for `SandboxApplication`.

## Running the Tests

```sh
# C++ GTests (no FEniCSx or SymPy required)
LD_LIBRARY_PATH=bin/Release/libs bin/Release/test/KratosSandboxCoreTest

# Python suite (direct)
PYTHONPATH=bin/Release LD_LIBRARY_PATH=bin/Release/libs python3 applications/SandboxApplication/tests/test_SandboxApplication.py

# Python suite (via Kratos test runner)
PYTHONPATH=bin/Release LD_LIBRARY_PATH=bin/Release/libs python3 kratos/python_scripts/testing/run_python_tests.py -a SandboxApplication
```

## Test Inventory

### C++ Google Tests (`KratosSandboxCoreTest` — 11 tests, zero Python/FEniCSx)

| File | Scope | Count |
| :--- | :--- | :---: |
| `cpp_tests/test_sandbox_application.cpp` | `SANDBOX_KERNEL_ID` & `SANDBOX_KERNEL_KEY` registration. | 1 |
| `cpp_tests/test_sandbox_element.cpp` | Analytic P1 2D3N & 3D4N stiffness/residual + Neumann `SandboxCondition`, OpenMP parallel assembly (200 elements), `StreamSerializer` round-trip, `SandboxBatchEvaluator` vs single-element assembly, `SandboxElementState` GP-history lifecycle & serialization, `SetDofTransform` sign/permutation scattering, separate mass/damping/lumped-mass/derivative-vector overrides, `CalculateOnIntegrationPoints`/`Calculate`/`GetIntegrationMethod` post-processing, and `SandboxConstitutiveLawEvalFn` callback + stateful `InitializeSolutionStep`/`FinalizeSolutionStep` commit lifecycle. | 10 |

### Python `KratosUnittest` Suite (`test_SandboxApplication.py` — 67 tests across 20 modules)

| File | Scope | Count |
| :--- | :--- | :---: |
| `generalTests.py` | Application import and `SANDBOX_KERNEL_ID`/`SANDBOX_KERNEL_KEY` registration. | 1 |
| `test_compare_laplacian.py` | Built-in C kernel `SandboxElement2D3N` vs `LaplacianElement2D3N` (`< 1e-10`). | 1 |
| `test_permutations.py` | Two-way coordinate mapping, perturbed-geometry shape functions, and Basix facet tables across all 8 geometries. | 1 (8 subtests) |
| `test_poisson_mms.py` | Single-element tensors vs pure-BSD reference backend (`1e-12`) + 2D & 3D Poisson MMS ($L^2$ order $p+1$, $H^1$ order $p$, `±0.1`) across all 8 geometries. | 3 |
| `test_elasticity.py` | 2D/3D elasticity patch tests + comparison vs `SmallDisplacementElement2D3N` (`< 1e-10`). | 2 |
| `test_nonlinear_tangent.py` | Nonlinear diffusion & 2D/3D neo-Hookean hyperelasticity: central FD tangent (`< 1e-6`) + quadratic Newton convergence. | 2 |
| `test_neumann_robin.py` | 2D Neumann/Robin tagged `ds(1)`/`ds(2)` (`Triangle2D3`, `Quadrilateral2D4`) + 3D `FacetNormal` (`Tetrahedra3D4`, `Hexahedra3D8`). | 2 |
| `test_transient_heat.py` | Transient heat MMS (BDF1 order `1.0 ± 0.1`, BDF2 order `2.0 ± 0.1`) + nodal non-historical coefficient. | 2 |
| `test_restart.py` | `FileSerializer` save/load of `SandboxElement` + `SandboxCondition` with `SANDBOX_KERNEL_KEY` fallback resolution. | 1 |
| `test_mpi_cache.py` | Cache hit, `0700` permissions, SHA-256 tamper rejection, compiler diagnostics, 4-process `flock` race, cross-platform Linux/macOS/MSVC command builders, MPI rank-0 + `Barrier()` protocol, and `mpirun -np 2` shared & node-local cache tests (helper: `test_mpi_distributed.py`). | 6 |
| `test_stokes_ns.py` | Equal-order P1–P1 PSPG Stokes vs `SymbolicStokes2D3N` + Re=100 SUPG/PSPG Navier-Stokes cavity. | 2 |
| `test_sympy_backend.py` | BSD-only `SymPyFormSpec` backend vs `LaplacianElement2D3N` and `SmallDisplacementElement2D3N` (`< 1e-10`). | 2 |
| `test_sandbox_analysis.py` | End-to-end `SandboxAnalysis` (`AnalysisStage`) + `SandboxSolver` driven by `ProjectParameters.json`. | 1 |
| `test_extended_spaces.py` | Mixed-order Taylor–Hood P2–P1 & Q2–Q1 Stokes, Gauss-point `SandboxElementState` & `ConstitutiveLaw` hook, DG2 SIPG interior facets (`dS`), $H(\mathrm{div})$ `RT1` & $H(\mathrm{curl})$ `N1curl` mixed-orientation transforms, and `complex128` Helmholtz with absorbing Robin BC. | 6 |
| `test_cpp_exporter.py` | Standalone C++20 compilation & execution against `KratosCore` for `export_cpp(mode="kernel")`, `export_cpp(mode="sympy_gauss")` (both `SymPyFormSpec` and `dsl.Form`), and `export_templated_cpp<TDim, TNumNodes>`. | 4 |
| `test_native_dsl.py` | Pure BSD-3-Clause `dsl` + `native_backend` (all blocking `ufl`/`ffcx`/`basix`): zero-FEniCSx guard, all 8 core geometries, 3D Neo-Hookean `Tetrahedra3D10`, BDF2 + `ds(tag)` Robin, PSPG & Taylor–Hood P2–P1 Stokes, DG2 SIPG `dS`, `complex128` Helmholtz, `RT1` & `N1curl` mixed-orientation, and all 12 extended geometries (1D curves, 3D prisms & pyramids, 3D embedded surface Laplace–Beltrami). | 13 |
| `test_stabilization.py` | Pure BSD-3-Clause stabilization & VMS suite (blocking `ufl`/`ffcx`/`basix`): `MetricTensor`/streamline length, curved `Triangle2D6` Hessians & `laplacian` + FD Jacobian, `FacetArea`/`FacetDiameter`, `stop_grad`, high-Péclet ($Pe \approx 10^3$) skew advection (Galerkin vs SUPG vs GLS vs YZβ+Codina DC vs CIP `dS`), Cook's membrane ($\nu = 0.4999$, locking Q1 vs FIC Q1–Q1, Q1–P0 & `SmallDisplacementMixedVolumetricStrainElement2D4N`), undrained Biot, Helmholtz GLS, and lid-driven cavity ASGS (vs `QSVMS2D3N`), OSS (`L2ProjectionProcess`), and transient DSS (`GaussPointState` + `FileSerializer` restart). | 4 |
| `test_dynamics_future.py` | Pure BSD-3-Clause dynamics & `Kratos::Future` suite (blocking `ufl`/`ffcx`/`basix`): 2D elastodynamics with Bossak (`< 1e-10` vs `SmallDisplacementElement2D3N`) & BDF2, undamped energy conservation (`< 1e-10`) vs Rayleigh + boundary Lysmer–Kuhlemeyer `ds(1)` damper dissipation, 1D quadratic `Line2D3` rod modal frequencies (`< 5e-4`) + lumped mass row-sum, `Kratos::Future::BDFScheme` assembly contract (`< 1e-12`), and standalone C++20 dynamic `export_cpp(mode="kernel")` verification (`< 1e-12`). | 5 |
| `test_postprocessing.py` | Pure BSD-3-Clause post-processing & VTK suite (blocking `ufl`/`ffcx`/`basix`): 2D `Quadrilateral2D4` & 3D `Tetrahedra3D4` stress/strain/von Mises vs `SmallDisplacementElement` (`< 1e-10`), `VtkOutput` GP & extrapolated fields (`< 1e-5`), elemental Dirichlet energy (`< 1e-11`) & P2 `Triangle2D6` residual a posteriori error estimator ($O(h^2)$), 3D Neo-Hookean `Hexahedra3D8` with `GI_GAUSS_3` (27 GPs) & `GaussPointState`, and standalone C++20 post-processing `export_cpp(mode="kernel")` verification (`< 1e-12`). | 5 |
| `test_constitutive_law_bridge.py` | Pure BSD-3-Clause `dsl.constitutive_law` bridge suite (blocking `ufl`/`ffcx`/`basix`): 2D plane-strain/plane-stress, 3D isotropic & 2D anisotropic (`UserProvidedLinearElastic2DLaw`) elasticity vs `SmallDisplacementElement` (`< 1e-10`), coupled 2D thermo-elasticity & finite-strain Total Lagrangian PK2 (`< 1e-6` central-FD tangent), stateful 2D isotropic damage cyclic loading/unloading with quadratic Newton & irreversible `FinalizeSolutionStep` commit, and standalone C++20 `export_cpp(mode="kernel")` against `KratosCore` + `KratosStructuralMechanicsCore` (`< 1e-10`). | 4 |

## Full Documentation

- [Benchmarks and Test Suite Reference](../../../docs/pages/Applications/Sandbox_Application/Validation/Benchmarks_And_Tests.md)
