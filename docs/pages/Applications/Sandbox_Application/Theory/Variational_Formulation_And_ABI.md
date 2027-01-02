---
title: Variational Formulation, Permutations, and Kernel ABI
keywords: ufcx, abi, basix, kratos, permutation, dof ordering, residual, jacobian, complex128, nanson, taylor-hood
tags: [sandbox, theory, abi, permutations, SandboxApplication]
sidebar: sandbox_application
summary: Residual/Jacobian sign conventions, the UFCx-compatible float64/complex128/batched C kernel ABI, Kratos-native vs Basix node permutations, mixed-order Taylor–Hood DOF maps, and H(div)/H(curl) orientation transforms.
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

For **`complex128` frequency-domain forms** (`is_complex = true`), each complex DOF $u = u_r + i\,u_i$ is mapped to a real Kratos variable pair `(VAR_RE, VAR_IM)`, assembling the equivalent real $2 \times 2$ block system:

$$\begin{bmatrix} \operatorname{Re}\mathbf{J} & -\operatorname{Im}\mathbf{J} \\ \operatorname{Im}\mathbf{J} & \operatorname{Re}\mathbf{J} \end{bmatrix} \begin{bmatrix} \Delta \mathbf{u}_r \\ \Delta \mathbf{u}_i \end{bmatrix} = \begin{bmatrix} -\operatorname{Re}\mathbf{F} \\ -\operatorname{Im}\mathbf{F} \end{bmatrix}$$

Dirichlet boundary conditions are enforced natively by Kratos via `node.Fix(VAR)` and `ResidualBasedBlockBuilderAndSolver`, not inside the variational form.

## 2. Backend-Agnostic C Kernel ABI

Every compiled kernel (whether produced by the pure-BSD `native` compiler, `ffcx`, or a hand-written C test) implements the UFCx-compatible signatures declared in `custom_utilities/kernel_abi.h`:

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

Additional entry points in `kernel_abi.h`:
- `SandboxTabulateTensorComplex128`: identical signature with interleaved `(re, im)` `double*` arrays for `complex128` kernels.
- `SandboxTabulateBatchFloat64`: chunked batch signature used by `SandboxBatchEvaluator`.
- `SandboxElementState`: POD struct passed through `custom_data` providing per-element trial/committed Gauss-point history arrays, an opaque handle to cloned Kratos `ConstitutiveLaw` instances, and the plain-C `SandboxConstitutiveLawEvalFn` callback (`eval_constitutive_law` + `constitutive_law_context`) used by `dsl.constitutive_law(...)`.

Argument contract:
- `A`: output tensor (zero-initialized by `SandboxElement`/`SandboxCondition` before invocation; kernels accumulate via `+=`).
- `w`: flattened packed coefficient array (`2 * num_w` entries for paired interior facets `dS`).
- `c`: flattened packed constant array (from `Properties`, `ProcessInfo`, or literals).
- `coordinate_dofs`: `[num_geom_nodes][3]` always 3D-padded `(x, y, z)` (`2 * num_geom_nodes` for paired interior facets `dS`).
- `entity_local_index`: `nullptr` for cell integrals; `&mLocalFacetIndex` for exterior facets `ds`; `{facet_plus, facet_minus}` for interior facets `dS`.
- `custom_data`: `nullptr` or pointer to the element's `SandboxElementState`.

## 3. Native Pointwise Compiler vs Basix ↔ Kratos Node Permutations

- **Pure BSD `native` backend (`native_backend.py` + `reference_elements.py`)** works directly in **Kratos reference node ordering** (`geom_basix_to_kratos = [0, 1, ..., N-1]`, identity permutations), differentiating once at a generic Gauss point and applying Nanson's formula for curved/affine exterior facets:
  $$\mathbf{n}_{\text{phys}} = \frac{\mathbf{J}^{-T}\mathbf{n}_{\text{ref}}}{\|\mathbf{J}^{-T}\mathbf{n}_{\text{ref}}\|}, \qquad dS = |\det \mathbf{J}|\,\|\mathbf{J}^{-T}\mathbf{n}_{\text{ref}}\|\,d\hat{S}_{\text{ref}}.$$
- **Optional `ffcx` fallback (`ffcx_backend.py` + `geometry_maps.py`)** maps between Basix's tensor-product/opposite-vertex ordering and Kratos's counter-clockwise node ordering using the verified bijections `basix_to_kratos[b] = k` (tested in `test_permutations.py`):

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

## 4. DOF Ordering for Equal-Order, Mixed-Order, and Piola Spaces

- **Equal-order spaces** use Kratos node-major ordering $i_{\text{Kratos}} = k \cdot d_{\text{node}} + s$, with `ufc_to_kratos_dof` scattering kernel output into `RHS` and `LHS`.
- **Mixed-order spaces** (e.g. Taylor–Hood P2–P1 on `Triangle2D6` or Q2–Q1 on `Quadrilateral2D9`, where pressure lives only on corner vertices) use explicit per-DOF `(dof_node_indices[d], dof_var_indices[d])` tables on `SandboxKernelBundle`, so `EquationIdVector` / `GetDofList` attach pressure DOFs strictly to vertex nodes while velocity DOFs live on all nodes.
- **$H(\mathrm{div})$ (`RT1`) and $H(\mathrm{curl})$ (`N1curl`) spaces** attach edge/facet DOFs to mid-edge nodes (on `Triangle2D6`) and apply per-element orientation sign/permutation transforms via `SandboxElement::SetDofTransform(signs, perm)` (computed automatically from global vertex-ID ordering by `compute_edge_orientation_transforms()`).

## 5. Stabilization Metric Tensors, Curved Isoparametric Hessians & `stop_grad`

- **Covariant metric tensor**: `dsl.MetricTensor(mesh)` evaluates the symmetric positive-definite tensor $\mathbf{G} = \mathbf{J}^{-T}\mathbf{J}^{-1}$ at each quadrature point (where $\mathbf{J} = \partial\mathbf{x}/\partial\boldsymbol{\xi}$). Directional element widths along advection $\mathbf{a}$ or facet normal $\mathbf{n}$ are computed in `stabilization.py` as $h_{\mathbf{a}} = s_{\text{ref}}\|\mathbf{a}\| / \sqrt{\mathbf{a}^T \mathbf{G} \mathbf{a}}$ ($s_{\text{ref}} = 2$ on $[-1, 1]$ quads/hexes/lines, $1$ on $[0, 1]$ simplices/prisms).
- **Curved isoparametric second derivatives**: When a form uses `dsl.hessian(u)` or `dsl.laplacian(u)`, `native_backend.py` computes the exact physical Hessian of every basis function via the chain rule:
  $$\frac{\partial^2 N_a}{\partial x_i \partial x_j} = \sum_{\alpha,\beta} \left(\frac{\partial^2 \hat{N}_a}{\partial \xi_\alpha \partial \xi_\beta} - \sum_k \frac{\partial N_a}{\partial x_k}\frac{\partial^2 x_k}{\partial \xi_\alpha \partial \xi_\beta}\right) (J^{-1})_{\alpha i} (J^{-1})_{\beta j}$$
  guaranteeing that linear physical fields have identically zero Laplacian even on curved quadratic (`Triangle2D6`, `Quadrilateral2D9`, `Tetrahedra3D10`, `Hexahedra3D27`) elements, with zero extra codegen cost when Hessians are not referenced.
- **Selective linearization (`dsl.stop_grad`)**: Wrapping stabilization parameters $\tau$ or shock-capturing viscosities $\nu_{\text{sc}}$ in `dsl.stop_grad(expr)` causes `dsl.derivative(F, u)` to treat the wrapped subexpression as constant during Gateaux differentiation while unwrapping it prior to CSE, preserving exact residual consistency while keeping Newton/Picard tangents well-conditioned.

