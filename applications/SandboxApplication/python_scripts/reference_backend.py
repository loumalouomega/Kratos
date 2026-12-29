"""Pure BSD NumPy single-element reference evaluator (tests only).

Independently evaluates element stiffness matrices and load vectors using
pure BSD reference Lagrange shape functions and quadrature rules in Kratos
node order (zero dependency on Basix, UFL, or FFCx).
"""

from __future__ import annotations

import numpy as np

from .geometry_maps import GeometryMapSpec
from .reference_elements import evaluate_shape_functions, make_cell_quadrature


def evaluate_poisson_element_reference(
    coords_kratos: np.ndarray,
    spec: GeometryMapSpec,
    k_val: float = 1.0,
    f_val: float = 0.0,
    quadrature_degree: int = 4,
):
    """Evaluate K_{ij} = int k grad(N_i).grad(N_j) dx and b_i = int f N_i dx in Kratos node order."""
    qpts, qwts = make_cell_quadrature(spec.kratos_name, quadrature_degree)
    N, dN_dxi = evaluate_shape_functions(spec.kratos_name, qpts)

    tdim = spec.dim
    n_nodes = spec.num_nodes
    coords_k = np.asarray(coords_kratos, dtype=np.float64)[:, :tdim]  # (n_nodes, tdim)

    K_k = np.zeros((n_nodes, n_nodes), dtype=np.float64)
    b_k = np.zeros(n_nodes, dtype=np.float64)

    for q in range(len(qwts)):
        # Jacobian J[a, b] = dx_a / dxi_b = sum_n coords[n, a] * dN[n, b]
        dN_q = dN_dxi[q]  # (n_nodes, tdim)
        J = coords_k.T @ dN_q  # (tdim, tdim)
        detJ = abs(float(np.linalg.det(J)))
        invJT = np.linalg.inv(J).T
        gradN = dN_q @ invJT.T  # (n_nodes, tdim)
        w = float(qwts[q]) * detJ
        K_k += w * k_val * (gradN @ gradN.T)
        b_k += w * f_val * N[q, :]

    return K_k, b_k
