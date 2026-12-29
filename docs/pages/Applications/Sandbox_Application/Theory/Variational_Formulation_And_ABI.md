---
title: Variational Formulation, Permutations, and Kernel ABI
keywords: ufcx, abi, basix, kratos, permutation, dof ordering, residual, jacobian
tags: [sandbox, theory, abi, permutations, SandboxApplication]
sidebar: sandbox_application
summary: Residual/Jacobian sign conventions, the UFCx-compatible float64 C kernel ABI, Basix-to-Kratos node and facet permutation tables, and DOF ordering for vector and mixed spaces.
---

## 1. Residual and Tangent Sign Conventions

Kratos's residual-based Newton–Raphson strategy (`ResidualBasedNewtonRaphsonStrategy`) solves at each iteration:

$$\mathbf{K}(\mathbf{u}^k)\,\Delta \mathbf{u} = \mathbf{r}(\mathbf{u}^k), \qquad \mathbf{u}^{k+1} = \mathbf{u}^k + \Delta \mathbf{u}$$

where a variational residual form $F(\mathbf{u}; \mathbf{v}) = 0$ defines:

- **Left-hand side (tangent / Jacobian)**: $\mathbf{K}_{ij} = +\dfrac{\partial F_i}{\partial u_j}$
- **Right-hand side (negative residual)**: $\mathbf{r}_i = -F_i(\mathbf{u})$

Accordingly, `SandboxElement::CalculateLocalSystem` and `SandboxCondition::CalculateLocalSystem` evaluate:
- `LHS` from the Jacobian kernel $J = \mathrm{derivative}(F, u)$ with sign `+1`, and
- `RHS` from the residual kernel $F$ with sign `-1`.

Dirichlet boundary conditions are enforced natively by Kratos via `node.Fix(VAR)` and `ResidualBasedBlockBuilderAndSolver`, not inside the variational form.

## 2. Backend-Agnostic C Kernel ABI

Every compiled kernel (whether produced by FFCx, the SymPy backend, or a hand-written C test) implements the UFCx `float64` signature declared in `custom_utilities/kernel_abi.h`:

```c
typedef void (*SandboxTabulateTensorFloat64)(
    double* A,
    const double* w,
    const double* c,
    const double* coordinate_dofs,
    const int* entity_local_index,
    const uint8_t* quadrature_permutation,
    void* custom_data);
```

- `A`: output tensor (zero-initialized by `SandboxElement`/`SandboxCondition` before invocation; kernels accumulate via `+=`). Size is `num_dofs` for residuals and `num_dofs * num_dofs` (row-major) for Jacobians.
- `w`: flattened packed coefficient array in UFCx order (coefficients listed in FFCx's `original_coefficient_positions` order).
- `c`: flattened packed constant array (from `Properties`, `ProcessInfo`, or literals).
- `coordinate_dofs`: `[num_geom_nodes][3]` always 3D-padded `(x, y, z)`, packed in **Basix node order**.
- `entity_local_index`: `nullptr` for cell integrals; `&mLocalFacetIndex` (Basix local facet index) for exterior facet integrals.
- `quadrature_permutation` / `custom_data`: `nullptr` (v1 supports $p \le 2$ without DOF transformations).

## 3. Basix ↔ Kratos Node Permutations

Basix uses tensor-product ordering for quads/hexes on $[0, 1]^d$ and opposite-vertex edge/face numbering for simplices, whereas Kratos uses counter-clockwise vertex ordering on $[-1, 1]^d$ for quads/hexes. `geometry_maps.py` defines and `test_permutations.py` unit-tests the exact bijections `basix_to_kratos[b] = k`:

| Kratos Geometry | Basix Cell | Degree | `basix_to_kratos` (`b -> k`) |
| :--- | :--- | :---: | :--- |
| `Triangle2D3` | `triangle` | 1 | `[0, 1, 2]` |
| `Triangle2D6` | `triangle` | 2 | `[0, 1, 2, 4, 5, 3]` |
| `Tetrahedra3D4` | `tetrahedron` | 1 | `[0, 1, 2, 3]` |
| `Tetrahedra3D10` | `tetrahedron` | 2 | `[0, 1, 2, 3, 9, 8, 5, 7, 6, 4]` |
| `Quadrilateral2D4` | `quadrilateral` | 1 | `[0, 1, 3, 2]` |
| `Quadrilateral2D9` | `quadrilateral` | 2 | `[0, 1, 3, 2, 4, 7, 5, 6, 8]` |
| `Hexahedra3D8` | `hexahedron` | 1 | `[0, 1, 3, 2, 4, 5, 7, 6]` |
| `Hexahedra3D27` | `hexahedron` | 2 | `[0, 1, 3, 2, 4, 5, 7, 6, 8, 11, 12, 9, 13, 10, 15, 14, 16, 19, 17, 18, 20, 21, 24, 22, 23, 25, 26]` |

## 4. DOF Ordering for Vector and Equal-Order Mixed Spaces

- **Kratos element DOF layout** is strictly **node-major**: for an element with $N$ nodes and $d_{\text{node}}$ DOFs per node (e.g. `[VELOCITY_X, VELOCITY_Y, PRESSURE]`), local DOF index is:

  $$i_{\text{Kratos}} = k \cdot d_{\text{node}} + s$$

- **UFCx / FFCx mixed-element layout** is **sub-element-blocked**, and within each sub-element **Basix-node-major** with interleaved vector components. For sub-element $m$ starting at slot $s_m$ with value size $v_m$:

  $$\text{ufc\_to\_kratos\_dof}[i_{\text{UFC}}] = \text{basix\_to\_kratos}[b] \cdot d_{\text{node}} + s_m + c$$

`SandboxElement` and `SandboxCondition` scatter `A_ufc[i]` to `RHS[map[i]]` (negated) and `A_ufc[i * ndof + j]` to `LHS(map[i], map[j])` in a single tight C++ loop.
