"""Pure NumPy + Basix single-element reference evaluator (tests only).

Independently evaluates element stiffness matrices and load vectors using
Basix quadrature and tabulation to cross-check FFCx kernels to 1e-12.
"""

from __future__ import annotations

import numpy as np

from .geometry_maps import GeometryMapSpec


def evaluate_poisson_element_reference(
    coords_kratos: np.ndarray,
    spec: GeometryMapSpec,
    k_val: float = 1.0,
    f_val: float = 0.0,
    quadrature_degree: int = 4,
):
    """Evaluate K_{ij} = int k grad(N_i).grad(N_j) dx and b_i = int f N_i dx in Kratos node order."""
    import basix

    ct = getattr(basix.CellType, spec.basix_cell)
    el = basix.create_element(
        basix.ElementFamily.P, ct, spec.degree, basix.LagrangeVariant.equispaced
    )
    qpts, qwts = basix.make_quadrature(ct, quadrature_degree)
    # tab shape: (1 + tdim, nq, n_nodes, 1)
    tab = el.tabulate(1, qpts)
    N = tab[0, :, :, 0]        # (nq, n_nodes)
    dN_dxi = tab[1:, :, :, 0]  # (tdim, nq, n_nodes)

    tdim = spec.dim
    n_nodes = spec.num_nodes
    # Reorder Kratos coordinates into Basix node order
    coords_b = coords_kratos[list(spec.basix_to_kratos), :tdim]  # (n_nodes, tdim)

    K_b = np.zeros((n_nodes, n_nodes), dtype=np.float64)
    b_b = np.zeros(n_nodes, dtype=np.float64)

    for q in range(len(qwts)):
        # Jacobian J[a, b] = dx_a / dxi_b
        dN_q = dN_dxi[:, q, :]  # (tdim, n_nodes)
        J = coords_b.T @ dN_q.T  # (tdim, tdim)
        detJ = abs(np.linalg.det(J))
        invJT = np.linalg.inv(J).T
        gradN = invJT @ dN_q  # (tdim, n_nodes)
        w = qwts[q] * detJ
        K_b += w * k_val * (gradN.T @ gradN)
        b_b += w * f_val * N[q, :]

    # Permute from Basix node order back to Kratos node order
    K_k = np.zeros_like(K_b)
    b_k = np.zeros_like(b_b)
    for bi in range(n_nodes):
        ki = spec.basix_to_kratos[bi]
        b_k[ki] = b_b[bi]
        for bj in range(n_nodes):
            kj = spec.basix_to_kratos[bj]
            K_k[ki, kj] = K_b[bi, bj]

    return K_k, b_k
