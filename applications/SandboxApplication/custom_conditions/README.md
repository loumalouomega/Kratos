# Custom Conditions

Exterior facet (`ds` / `ds(tag)`) boundary condition implementation for runtime JIT-compiled variational forms.

| File | Class | Purpose |
| :--- | :--- | :--- |
| `sandbox_condition.h/.cpp` | `SandboxCondition` | Non-templated `Condition` evaluating exterior facet residual and Jacobian kernels (Neumann, Robin, `FacetNormal`) on parent cell geometries. |

## Design Notes

- **Parent-cell delegation**: UFCx exterior facet kernels (`tabulate_tensor_float64`) expect the **parent cell's** coordinates, nodal coefficients, and DOF layout plus `entity_local_index[0] = mLocalFacetIndex` (Basix local facet index). `SandboxCondition` stores `mpParentElement`, `mLocalFacetIndex`, and `mSubdomainId`, and delegates `EquationIdVector`, `GetDofList`, and `GetValuesVector` to `mpParentElement` so facet contributions scatter directly into the parent cell's DOFs.
- **Facet linking**: `SandboxForm.register(..., boundary_sub_model_parts={tag: sub_mp})` automatically matches each boundary condition's vertex set against its adjacent parent cell and calls `SetParentElement(parent, local_facet_idx, tag)`.
- **Registered prototypes** (in `sandbox_application.cpp`): `SandboxCondition2D2N`, `SandboxCondition2D3N`, `SandboxCondition3D3N`, `SandboxCondition3D6N`, `SandboxCondition3D4N`, `SandboxCondition3D9N`.
- **Serialization**: `save()`/`load()` serialize `mpParentElement`, `mLocalFacetIndex`, and `mSubdomainId` for full restart support.

## Full Documentation

- [Architecture, Cache, and Restart](../../../docs/pages/Applications/Sandbox_Application/Implementation/Architecture.md)
- [User Guide — Neumann and Robin Conditions](../../../docs/pages/Applications/Sandbox_Application/Usage/User_Guide_And_Examples.md)
