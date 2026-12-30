# Custom Conditions

Exterior (`ds` / `ds(tag)`) and paired interior (`dS`) facet condition implementation for runtime JIT-compiled variational forms.

| File | Class | Purpose |
| :--- | :--- | :--- |
| `sandbox_condition.h/.cpp` | `SandboxCondition` | Non-templated `Condition` evaluating exterior facet (Neumann, Robin, Nitsche, `FacetNormal`, `complex128` absorbing BCs) and paired interior facet (DG / SIPG jump & average) residual and Jacobian kernels on parent cell geometries. |

## Design Notes

- **Exterior facets (`ds` / `ds(tag)`)**: Kernels expect the **parent cell's** coordinates, nodal coefficients, and DOF layout plus `entity_local_index[0] = mLocalFacetIndex`. `SandboxCondition` stores `mpParentElement`, `mLocalFacetIndex`, and `mSubdomainId`, and delegates `EquationIdVector`, `GetDofList`, and `GetValuesVector` to `mpParentElement` so facet contributions scatter directly into the parent cell's DOFs.
- **Interior facets (`dS`, DG / SIPG / CIP)**: `SetInteriorFacetParents(parent_plus, facet_plus, parent_minus, facet_minus, subdomain_id)` pairs the two adjacent cells across an interior facet (both unshared-node DG and continuous CG meshes for Continuous Interior Penalty), concatenates their DOF lists, packs `2 * num_geom_nodes` coordinates and `2 * w` coefficients, and invokes the interior facet kernel with `entity_local_index = {facet_plus, facet_minus}`.
- **Dynamic boundary conditions (`ds` / `dS` mass & damping)**: `CalculateMassMatrix`, `CalculateDampingMatrix`, `GetValuesVector`, `GetFirstDerivativesVector`, and `GetSecondDerivativesVector` support absorbing/viscous dampers (e.g. Lysmer–Kuhlemeyer) and added-mass boundary terms under legacy and `Kratos::Future` dynamic schemes.
- **Facet linking**: `SandboxForm.register(..., boundary_sub_model_parts={tag: sub_mp}, link_interior_facets=...)` automatically matches each facet condition's vertex set against its adjacent parent cell(s) and links them.
- **Registered prototypes** (10 total in `sandbox_application.cpp`): `SandboxConditionPoint2D1N`, `SandboxConditionPoint3D1N`, `SandboxCondition2D2N`, `SandboxCondition2D3N`, `SandboxConditionLine3D2N`, `SandboxConditionLine3D3N`, `SandboxCondition3D3N`, `SandboxCondition3D6N`, `SandboxCondition3D4N`, `SandboxCondition3D9N`.
- **Serialization**: `save()`/`load()` serialize parent element pointer(s), local facet index/indices, `mSubdomainId`, and `mIsInteriorFacet` for full restart support.

## Full Documentation

- [Architecture, Cache, and Restart](../../../docs/pages/Applications/Sandbox_Application/Implementation/Architecture.md)
- [User Guide — Neumann, Robin, and DG Interior Facet Conditions](../../../docs/pages/Applications/Sandbox_Application/Usage/User_Guide_And_Examples.md)
