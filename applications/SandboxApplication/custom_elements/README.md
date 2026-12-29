# Custom Elements

Generic, backend-agnostic finite element implementation for runtime JIT-compiled variational forms.

| File | Class | Purpose |
| :--- | :--- | :--- |
| `sandbox_element.h/.cpp` | `SandboxElement` | Single non-templated `Element` supporting all 8 Lagrange geometries (`Triangle2D3/2D6`, `Tetrahedra3D4/3D10`, `Quadrilateral2D4/2D9`, `Hexahedra3D8/3D27`). |

## Design Notes

- **Lock-free assembly**: `Initialize()` resolves the `SandboxKernelBundle` once from `KernelRegistry` (via `SANDBOX_KERNEL_ID` or `SANDBOX_KERNEL_KEY` on `Properties`) and caches `mpBundle`. `CalculateLocalSystem`, `CalculateLeftHandSide`, and `CalculateRightHandSide` use stack buffers and call the C function pointers directly with no mutex locks and no Python/GIL involvement.
- **Sign conventions**: Following Kratos's residual-based Newton–Raphson convention, `CalculateLocalSystem` returns `LHS = +dF/du` and `RHS = -F(u)`. For `complex128` frequency-domain bundles (`is_complex = true`), Kratos's real $2 \times 2$ block system `[[Re J, -Im J], [Im J, Re J]]` and `[-Re F, -Im F]` is assembled automatically.
- **Extended spaces**: Supports mixed-order spaces (e.g. Taylor–Hood P2–P1, Q2–Q1 via per-node `dof_node_indices` / `dof_var_indices`), $H(\mathrm{div})$ (`RT1`) and $H(\mathrm{curl})$ (`N1curl`) edge/facet orientation transforms (`SetDofTransform`), and DG spaces.
- **Gauss-point state & `ConstitutiveLaw` hooks**: Optional per-element `SandboxElementState` (trial & committed history buffers) and cloned Kratos `ConstitutiveLaw` vector are passed via `custom_data`, with full `InitializeSolutionStep` / `FinalizeSolutionStep` commit lifecycle.
- **Registered prototypes** (in `sandbox_application.cpp`): `SandboxElement2D3N`, `SandboxElement2D6N`, `SandboxElement3D4N`, `SandboxElement3D10N`, `SandboxElement2D4N`, `SandboxElement2D9N`, `SandboxElement3D8N`, `SandboxElement3D27N`. User-friendly aliases (e.g. `"SandboxPoisson"`) can be registered at runtime via `KernelRegistry::RegisterElementAlias`.
- **Serialization**: `save()`/`load()` persist `Properties` (carrying `SANDBOX_KERNEL_ID` and `SANDBOX_KERNEL_KEY`), DOF transforms, and Gauss-point history state; after restart, `ResolveBundle()` falls back to `SANDBOX_KERNEL_KEY` if the integer ID changed across processes.

## Full Documentation

- [Architecture, Cache, and Restart](../../../docs/pages/Applications/Sandbox_Application/Implementation/Architecture.md)
- [Variational Formulation and ABI](../../../docs/pages/Applications/Sandbox_Application/Theory/Variational_Formulation_And_ABI.md)
