# Custom Elements

Generic, backend-agnostic finite element implementation for runtime JIT-compiled variational forms.

| File | Class | Purpose |
| :--- | :--- | :--- |
| `sandbox_element.h/.cpp` | `SandboxElement` | Single non-templated `Element` supporting all 20 Kratos geometries (1D curves, 2D/3D volumes, prisms, pyramids, and 3D embedded surfaces). |

## Design Notes

- **Lock-free assembly**: `Initialize()` resolves the `SandboxKernelBundle` once from `KernelRegistry` (via `SANDBOX_KERNEL_ID` or `SANDBOX_KERNEL_KEY` on `Properties`) and caches `mpBundle`. `CalculateLocalSystem`, `CalculateLeftHandSide`, and `CalculateRightHandSide` use stack buffers and call the C function pointers directly with no mutex locks and no Python/GIL involvement.
- **Sign conventions**: Following Kratos's residual-based Newton–Raphson convention, `CalculateLocalSystem` returns `LHS = +dF/du` and `RHS = -F(u)`. For `complex128` frequency-domain bundles (`is_complex = true`), Kratos's real $2 \times 2$ block system `[[Re J, -Im J], [Im J, Re J]]` and `[-Re F, -Im F]` is assembled automatically.
- **Extended spaces**: Supports mixed-order spaces (e.g. Taylor–Hood P2–P1, Q2–Q1, Q1–P0 via per-node `dof_node_indices` / `dof_var_indices`), $H(\mathrm{div})$ (`RT1`) and $H(\mathrm{curl})$ (`N1curl`) edge/facet orientation transforms (`SetDofTransform`), and DG spaces.
- **Dynamic & `Kratos::Future` schemes**: Optional cell mass and damping kernels power `CalculateMassMatrix`, `CalculateDampingMatrix`, `CalculateLumpedMassVector` (row-sum), `GetFirstDerivativesVector`, and `GetSecondDerivativesVector` (returning `(0, 0)` matrices when unconfigured and declaring `"explicit"` in `GetSpecifications()`), enabling `ResidualBasedBossakDisplacementScheme`, `ResidualBasedBDFDisplacementScheme`, `Kratos::Future::BDFScheme`, explicit dynamics, and modal solvers.
- **Elemental post-processing (`CalculateOnIntegrationPoints` & `Calculate`)**: Optional post-processing kernels evaluate pointwise expressions at Kratos's exact `GetIntegrationMethod()` Gauss points (`double`, `array_1d<double, 3/4/6/9>`, `Vector`, `Matrix`, `INTEGRATION_WEIGHT`, plus `ConstitutiveLaw::Pointer`) and elemental integrals via `Calculate(...)`, integrating directly with `VtkOutput` (`gauss_point_variables_in_elements` & `gauss_point_variables_extrapolated_to_nodes`), GiD, and a posteriori error estimators.
- **Gauss-point state (DSS) & `ConstitutiveLaw` bridge**: Optional per-element `SandboxElementState` (trial & committed history buffers, used by `dsl.GaussPointState` for Dynamic Subgrid-Scale VMS) and cloned Kratos `ConstitutiveLaw` instances with plain-C `SandboxConstitutiveLawEvalFn` callback (`dsl.constitutive_law(...)`) are passed via `custom_data`, with automatic `Check()` validation and stateful `InitializeSolutionStep` / `FinalizeSolutionStep` forwarding (`InitializeMaterialResponse` / `FinalizeMaterialResponse`).
- **Registered prototypes** (20 total in `sandbox_application.cpp`):
  - 2D/3D core volumes (8): `SandboxElement2D3N`, `SandboxElement2D6N`, `SandboxElement3D4N`, `SandboxElement3D10N`, `SandboxElement2D4N`, `SandboxElement2D9N`, `SandboxElement3D8N`, `SandboxElement3D27N`.
  - 1D curves (4): `SandboxElementLine2D2N`, `SandboxElementLine2D3N`, `SandboxElementLine3D2N`, `SandboxElementLine3D3N`.
  - 3D prisms & pyramids (4): `SandboxElementPrism3D6N`, `SandboxElementPrism3D15N`, `SandboxElementPyramid3D5N`, `SandboxElementPyramid3D13N`.
  - 3D embedded surfaces (4): `SandboxElementTriangle3D3N`, `SandboxElementTriangle3D6N`, `SandboxElementQuad3D4N`, `SandboxElementQuad3D9N`.
  - User-friendly aliases (e.g. `"SandboxPoisson"`) can be registered at runtime via `KernelRegistry::RegisterElementAlias`.
- **Serialization**: `save()`/`load()` persist `Properties` (carrying `SANDBOX_KERNEL_ID` and `SANDBOX_KERNEL_KEY`), DOF transforms, and Gauss-point history state; after restart, `ResolveBundle()` falls back to `SANDBOX_KERNEL_KEY` if the integer ID changed across processes.

## Full Documentation

- [Architecture, Cache, and Restart](../../../docs/pages/Applications/Sandbox_Application/Implementation/Architecture.md)
- [Variational Formulation and ABI](../../../docs/pages/Applications/Sandbox_Application/Theory/Variational_Formulation_And_ABI.md)
