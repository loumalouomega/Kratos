"""Pure BSD-3-Clause reference finite elements and quadrature rules in Kratos node order.

Provides exact analytic Lagrange shape functions, local gradients, exterior facet
parameterizations, outward reference normals, and Gauss quadrature rules for all 8
Kratos cell geometries (Triangle2D3/2D6, Quadrilateral2D4/2D9, Tetrahedra3D4/3D10,
Hexahedra3D8/3D27) with ZERO dependency on Basix, UFL, or FFCx.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Tuple
import math
import numpy as np

from .geometry_maps import ALL_GEOMETRY_SPECS, GEOMETRY_SPECS


# Verified Kratos PointsLocalCoordinates() from kratos/geometries/*.h
KRATOS_LOCAL_COORDS: Dict[str, np.ndarray] = {
    "Line2D2": np.array([[-1.0], [1.0]], dtype=np.float64),
    "Line2D3": np.array([[-1.0], [1.0], [0.0]], dtype=np.float64),
    "Line3D2": np.array([[-1.0], [1.0]], dtype=np.float64),
    "Line3D3": np.array([[-1.0], [1.0], [0.0]], dtype=np.float64),
    "Triangle2D3": np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]], dtype=np.float64),
    "Triangle2D6": np.array(
        [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [0.5, 0.0], [0.5, 0.5], [0.0, 0.5]],
        dtype=np.float64,
    ),
    "Triangle3D3": np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]], dtype=np.float64),
    "Triangle3D6": np.array(
        [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [0.5, 0.0], [0.5, 0.5], [0.0, 0.5]],
        dtype=np.float64,
    ),
    "Quadrilateral2D4": np.array(
        [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]], dtype=np.float64
    ),
    "Quadrilateral2D9": np.array(
        [
            [-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0],
            [0.0, -1.0], [1.0, 0.0], [0.0, 1.0], [-1.0, 0.0],
            [0.0, 0.0],
        ],
        dtype=np.float64,
    ),
    "Quadrilateral3D4": np.array(
        [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]], dtype=np.float64
    ),
    "Quadrilateral3D9": np.array(
        [
            [-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0],
            [0.0, -1.0], [1.0, 0.0], [0.0, 1.0], [-1.0, 0.0],
            [0.0, 0.0],
        ],
        dtype=np.float64,
    ),
    "Tetrahedra3D4": np.array(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        dtype=np.float64,
    ),
    "Tetrahedra3D10": np.array(
        [
            [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0],
            [0.5, 0.0, 0.0], [0.5, 0.5, 0.0], [0.0, 0.5, 0.0],
            [0.0, 0.0, 0.5], [0.5, 0.0, 0.5], [0.0, 0.5, 0.5],
        ],
        dtype=np.float64,
    ),
    "Prism3D6": np.array(
        [
            [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [0.0, 1.0, 1.0],
        ],
        dtype=np.float64,
    ),
    "Prism3D15": np.array(
        [
            [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [0.0, 1.0, 1.0],
            [0.5, 0.0, 0.0], [0.5, 0.5, 0.0], [0.0, 0.5, 0.0],
            [0.0, 0.0, 0.5], [1.0, 0.0, 0.5], [0.0, 1.0, 0.5],
            [0.5, 0.0, 1.0], [0.5, 0.5, 1.0], [0.0, 0.5, 1.0],
        ],
        dtype=np.float64,
    ),
    "Pyramid3D5": np.array(
        [
            [-1.0, -1.0, -1.0], [1.0, -1.0, -1.0], [1.0, 1.0, -1.0], [-1.0, 1.0, -1.0],
            [0.0, 0.0, 1.0],
        ],
        dtype=np.float64,
    ),
    "Pyramid3D13": np.array(
        [
            [-1.0, -1.0, -1.0], [1.0, -1.0, -1.0], [1.0, 1.0, -1.0], [-1.0, 1.0, -1.0],
            [0.0, 0.0, 1.0],
            [0.0, -1.0, -1.0], [1.0, 0.0, -1.0], [0.0, 1.0, -1.0], [-1.0, 0.0, -1.0],
            [-1.0, -1.0, 0.0], [1.0, -1.0, 0.0], [1.0, 1.0, 0.0], [-1.0, 1.0, 0.0],
        ],
        dtype=np.float64,
    ),
    "Hexahedra3D8": np.array(
        [
            [-1.0, -1.0, -1.0], [1.0, -1.0, -1.0], [1.0, 1.0, -1.0], [-1.0, 1.0, -1.0],
            [-1.0, -1.0, 1.0], [1.0, -1.0, 1.0], [1.0, 1.0, 1.0], [-1.0, 1.0, 1.0],
        ],
        dtype=np.float64,
    ),
    "Hexahedra3D27": np.array(
        [
            [-1.0, -1.0, -1.0], [1.0, -1.0, -1.0], [1.0, 1.0, -1.0], [-1.0, 1.0, -1.0],
            [-1.0, -1.0, 1.0], [1.0, -1.0, 1.0], [1.0, 1.0, 1.0], [-1.0, 1.0, 1.0],
            [0.0, -1.0, -1.0], [1.0, 0.0, -1.0], [0.0, 1.0, -1.0], [-1.0, 0.0, -1.0],
            [-1.0, -1.0, 0.0], [1.0, -1.0, 0.0], [1.0, 1.0, 0.0], [-1.0, 1.0, 0.0],
            [0.0, -1.0, 1.0], [1.0, 0.0, 1.0], [0.0, 1.0, 1.0], [-1.0, 0.0, 1.0],
            [0.0, 0.0, -1.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0],
            [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, 0.0],
        ],
        dtype=np.float64,
    ),
    "Line2D4": np.array([[-1.0], [1.0], [-1.0 / 3.0], [1.0 / 3.0]], dtype=np.float64),
    "Line2D5": np.array([[-1.0], [1.0], [-0.5], [0.0], [0.5]], dtype=np.float64),
    "Triangle2D10": np.array(
        [
            [0.0, 0.0], [1.0, 0.0], [0.0, 1.0],
            [1.0 / 3.0, 0.0], [2.0 / 3.0, 0.0],
            [2.0 / 3.0, 1.0 / 3.0], [1.0 / 3.0, 2.0 / 3.0],
            [0.0, 2.0 / 3.0], [0.0, 1.0 / 3.0],
            [1.0 / 3.0, 1.0 / 3.0],
        ],
        dtype=np.float64,
    ),
    "Triangle2D15": np.array(
        [
            [0.0, 0.0], [1.0, 0.0], [0.0, 1.0],
            [0.25, 0.0], [0.5, 0.0], [0.75, 0.0],
            [0.75, 0.25], [0.5, 0.5], [0.25, 0.75],
            [0.0, 0.75], [0.0, 0.5], [0.0, 0.25],
            [0.25, 0.25], [0.5, 0.25], [0.25, 0.5],
        ],
        dtype=np.float64,
    ),
    "Quadrilateral2D8": np.array(
        [
            [-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0],
            [0.0, -1.0], [1.0, 0.0], [0.0, 1.0], [-1.0, 0.0],
        ],
        dtype=np.float64,
    ),
    "Quadrilateral3D8": np.array(
        [
            [-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0],
            [0.0, -1.0], [1.0, 0.0], [0.0, 1.0], [-1.0, 0.0],
        ],
        dtype=np.float64,
    ),
    "Hexahedra3D20": np.array(
        [
            [-1.0, -1.0, -1.0], [1.0, -1.0, -1.0], [1.0, 1.0, -1.0], [-1.0, 1.0, -1.0],
            [-1.0, -1.0, 1.0], [1.0, -1.0, 1.0], [1.0, 1.0, 1.0], [-1.0, 1.0, 1.0],
            [0.0, -1.0, -1.0], [1.0, 0.0, -1.0], [0.0, 1.0, -1.0], [-1.0, 0.0, -1.0],
            [-1.0, -1.0, 0.0], [1.0, -1.0, 0.0], [1.0, 1.0, 0.0], [-1.0, 1.0, 0.0],
            [0.0, -1.0, 1.0], [1.0, 0.0, 1.0], [0.0, 1.0, 1.0], [-1.0, 0.0, 1.0],
        ],
        dtype=np.float64,
    ),
}


def _lagrange_1d(xi: float, c: float, degree: int) -> Tuple[float, float]:
    """Return (L(xi), dL/dxi) for 1D Lagrange basis on [-1, 1] centered at node c."""
    if degree == 1:
        return 0.5 * (1.0 + c * xi), 0.5 * c
    if degree == 2:
        if c < -0.5:
            return 0.5 * xi * (xi - 1.0), xi - 0.5
        if c > 0.5:
            return 0.5 * xi * (xi + 1.0), xi + 0.5
        return 1.0 - xi * xi, -2.0 * xi
    raise ValueError(f"Unsupported 1D Lagrange degree {degree}.")


def evaluate_shape_functions(geometry_name: str, xi_pts: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Evaluate Kratos-ordered Lagrange shape functions and reference gradients at `xi_pts`.

    Args:
        geometry_name: One of the 8 supported Kratos cell geometry names.
        xi_pts: Array of shape `(nq, dim)` in Kratos reference coordinates.

    Returns:
        N: Array of shape `(nq, num_nodes)`.
        dN_dxi: Array of shape `(nq, num_nodes, dim)`.
    """
    pts = np.asarray(xi_pts, dtype=np.float64)
    if pts.ndim == 1:
        pts = pts[None, :]
    nq = pts.shape[0]

    if geometry_name.startswith("DG0_"):
        base_name = geometry_name[4:]
        tdim = ALL_GEOMETRY_SPECS[base_name].topological_dim
        return np.ones((nq, 1), dtype=np.float64), np.zeros((nq, 1, tdim), dtype=np.float64)

    if geometry_name in ("Line2D2", "Line3D2"):
        r = pts[:, 0]
        N = np.zeros((nq, 2), dtype=np.float64)
        dN = np.zeros((nq, 2, 1), dtype=np.float64)
        N[:, 0] = 0.5 * (1.0 - r)
        N[:, 1] = 0.5 * (1.0 + r)
        dN[:, 0, 0] = -0.5
        dN[:, 1, 0] = 0.5
        return N, dN

    if geometry_name in ("Line2D3", "Line3D3"):
        r = pts[:, 0]
        N = np.zeros((nq, 3), dtype=np.float64)
        dN = np.zeros((nq, 3, 1), dtype=np.float64)
        N[:, 0] = 0.5 * r * (r - 1.0)
        N[:, 1] = 0.5 * r * (r + 1.0)
        N[:, 2] = 1.0 - r * r
        dN[:, 0, 0] = r - 0.5
        dN[:, 1, 0] = r + 0.5
        dN[:, 2, 0] = -2.0 * r
        return N, dN

    if geometry_name in ("Triangle2D3", "Triangle3D3"):
        N = np.zeros((nq, 3), dtype=np.float64)
        dN = np.zeros((nq, 3, 2), dtype=np.float64)
        r, s = pts[:, 0], pts[:, 1]
        N[:, 0] = 1.0 - r - s
        N[:, 1] = r
        N[:, 2] = s
        dN[:, 0, 0], dN[:, 0, 1] = -1.0, -1.0
        dN[:, 1, 0], dN[:, 1, 1] = 1.0, 0.0
        dN[:, 2, 0], dN[:, 2, 1] = 0.0, 1.0
        return N, dN

    if geometry_name in ("Triangle2D6", "Triangle3D6"):
        N = np.zeros((nq, 6), dtype=np.float64)
        dN = np.zeros((nq, 6, 2), dtype=np.float64)
        r, s = pts[:, 0], pts[:, 1]
        l0 = 1.0 - r - s
        l1 = r
        l2 = s
        N[:, 0] = l0 * (2.0 * l0 - 1.0)
        N[:, 1] = l1 * (2.0 * l1 - 1.0)
        N[:, 2] = l2 * (2.0 * l2 - 1.0)
        N[:, 3] = 4.0 * l0 * l1
        N[:, 4] = 4.0 * l1 * l2
        N[:, 5] = 4.0 * l2 * l0

        dN[:, 0, 0] = -(4.0 * l0 - 1.0)
        dN[:, 0, 1] = -(4.0 * l0 - 1.0)
        dN[:, 1, 0] = 4.0 * l1 - 1.0
        dN[:, 1, 1] = 0.0
        dN[:, 2, 0] = 0.0
        dN[:, 2, 1] = 4.0 * l2 - 1.0
        dN[:, 3, 0] = 4.0 * (l0 - l1)
        dN[:, 3, 1] = -4.0 * l1
        dN[:, 4, 0] = 4.0 * l2
        dN[:, 4, 1] = 4.0 * l1
        dN[:, 5, 0] = -4.0 * l2
        dN[:, 5, 1] = 4.0 * (l0 - l2)
        return N, dN

    if geometry_name == "Tetrahedra3D4":
        N = np.zeros((nq, 4), dtype=np.float64)
        dN = np.zeros((nq, 4, 3), dtype=np.float64)
        r, s, t = pts[:, 0], pts[:, 1], pts[:, 2]
        N[:, 0] = 1.0 - r - s - t
        N[:, 1] = r
        N[:, 2] = s
        N[:, 3] = t
        dN[:, 0, :] = -1.0
        dN[:, 1, 0] = 1.0
        dN[:, 2, 1] = 1.0
        dN[:, 3, 2] = 1.0
        return N, dN

    if geometry_name == "Tetrahedra3D10":
        N = np.zeros((nq, 10), dtype=np.float64)
        dN = np.zeros((nq, 10, 3), dtype=np.float64)
        r, s, t = pts[:, 0], pts[:, 1], pts[:, 2]
        l = [1.0 - r - s - t, r, s, t]
        dl = [
            np.array([-1.0, -1.0, -1.0]),
            np.array([1.0, 0.0, 0.0]),
            np.array([0.0, 1.0, 0.0]),
            np.array([0.0, 0.0, 1.0]),
        ]
        for i in range(4):
            N[:, i] = l[i] * (2.0 * l[i] - 1.0)
            for d in range(3):
                dN[:, i, d] = (4.0 * l[i] - 1.0) * dl[i][d]
        edges = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]
        for idx, (a, b) in enumerate(edges, start=4):
            N[:, idx] = 4.0 * l[a] * l[b]
            for d in range(3):
                dN[:, idx, d] = 4.0 * (dl[a][d] * l[b] + l[a] * dl[b][d])
        return N, dN

    if geometry_name == "Prism3D6":
        # Verified against kratos/geometries/prism_3d_6.h:676 (reference: T_2 x [0, 1])
        r, s, t = pts[:, 0], pts[:, 1], pts[:, 2]
        l0 = 1.0 - r - s
        N = np.zeros((nq, 6), dtype=np.float64)
        dN = np.zeros((nq, 6, 3), dtype=np.float64)
        N[:, 0] = l0 * (1.0 - t)
        N[:, 1] = r * (1.0 - t)
        N[:, 2] = s * (1.0 - t)
        N[:, 3] = l0 * t
        N[:, 4] = r * t
        N[:, 5] = s * t
        dN[:, 0, 0], dN[:, 0, 1], dN[:, 0, 2] = -(1.0 - t), -(1.0 - t), -l0
        dN[:, 1, 0], dN[:, 1, 1], dN[:, 1, 2] = (1.0 - t), 0.0, -r
        dN[:, 2, 0], dN[:, 2, 1], dN[:, 2, 2] = 0.0, (1.0 - t), -s
        dN[:, 3, 0], dN[:, 3, 1], dN[:, 3, 2] = -t, -t, l0
        dN[:, 4, 0], dN[:, 4, 1], dN[:, 4, 2] = t, 0.0, r
        dN[:, 5, 0], dN[:, 5, 1], dN[:, 5, 2] = 0.0, t, s
        return N, dN

    if geometry_name == "Prism3D15":
        # Verified against kratos/geometries/prism_3d_15.h:799-826 (reference: T_2 x [0, 1])
        r, s, t = pts[:, 0], pts[:, 1], pts[:, 2]
        N_t6, dN_t6 = evaluate_shape_functions("Triangle2D6", pts[:, :2])
        N_t3, dN_t3 = evaluate_shape_functions("Triangle2D3", pts[:, :2])
        b0 = (t - 1.0) * (2.0 * t - 1.0)
        db0 = 4.0 * t - 3.0
        b1 = t * (2.0 * t - 1.0)
        db1 = 4.0 * t - 1.0
        bm = 4.0 * t * (1.0 - t)
        dbm = 4.0 - 8.0 * t

        N = np.zeros((nq, 15), dtype=np.float64)
        dN = np.zeros((nq, 15, 3), dtype=np.float64)
        # Bottom triangle P2 nodes -> Kratos indices (0, 1, 2, 6, 7, 8)
        for t6_i, k_i in ((0, 0), (1, 1), (2, 2), (3, 6), (4, 7), (5, 8)):
            N[:, k_i] = b0 * N_t6[:, t6_i]
            dN[:, k_i, 0] = b0 * dN_t6[:, t6_i, 0]
            dN[:, k_i, 1] = b0 * dN_t6[:, t6_i, 1]
            dN[:, k_i, 2] = db0 * N_t6[:, t6_i]
        # Top triangle P2 nodes -> Kratos indices (3, 4, 5, 12, 13, 14)
        for t6_i, k_i in ((0, 3), (1, 4), (2, 5), (3, 12), (4, 13), (5, 14)):
            N[:, k_i] = b1 * N_t6[:, t6_i]
            dN[:, k_i, 0] = b1 * dN_t6[:, t6_i, 0]
            dN[:, k_i, 1] = b1 * dN_t6[:, t6_i, 1]
            dN[:, k_i, 2] = db1 * N_t6[:, t6_i]
        # Mid-height vertical edge nodes -> Kratos indices (9, 10, 11)
        for t3_i, k_i in ((0, 9), (1, 10), (2, 11)):
            N[:, k_i] = bm * N_t3[:, t3_i]
            dN[:, k_i, 0] = bm * dN_t3[:, t3_i, 0]
            dN[:, k_i, 1] = bm * dN_t3[:, t3_i, 1]
            dN[:, k_i, 2] = dbm * N_t3[:, t3_i]
        return N, dN

    if geometry_name == "Pyramid3D5":
        # Verified against kratos/geometries/pyramid_3d_5.h:799-820 (collapsed cube [-1, 1]^3)
        r, s, t = pts[:, 0], pts[:, 1], pts[:, 2]
        N = np.zeros((nq, 5), dtype=np.float64)
        dN = np.zeros((nq, 5, 3), dtype=np.float64)
        N[:, 0] = 0.125 * (1.0 - r) * (1.0 - s) * (1.0 - t)
        N[:, 1] = 0.125 * (1.0 + r) * (1.0 - s) * (1.0 - t)
        N[:, 2] = 0.125 * (1.0 + r) * (1.0 + s) * (1.0 - t)
        N[:, 3] = 0.125 * (1.0 - r) * (1.0 + s) * (1.0 - t)
        N[:, 4] = 0.5 * (1.0 + t)

        dN[:, 0, 0] = -0.125 * (1.0 - s) * (1.0 - t)
        dN[:, 0, 1] = -0.125 * (1.0 - r) * (1.0 - t)
        dN[:, 0, 2] = -0.125 * (1.0 - r) * (1.0 - s)
        dN[:, 1, 0] = +0.125 * (1.0 - s) * (1.0 - t)
        dN[:, 1, 1] = -0.125 * (1.0 + r) * (1.0 - t)
        dN[:, 1, 2] = -0.125 * (1.0 + r) * (1.0 - s)
        dN[:, 2, 0] = +0.125 * (1.0 + s) * (1.0 - t)
        dN[:, 2, 1] = +0.125 * (1.0 + r) * (1.0 - t)
        dN[:, 2, 2] = -0.125 * (1.0 + r) * (1.0 + s)
        dN[:, 3, 0] = -0.125 * (1.0 + s) * (1.0 - t)
        dN[:, 3, 1] = +0.125 * (1.0 - r) * (1.0 - t)
        dN[:, 3, 2] = -0.125 * (1.0 - r) * (1.0 + s)
        dN[:, 4, 2] = 0.5
        return N, dN

    if geometry_name == "Pyramid3D13":
        # Verified against kratos/geometries/pyramid_3d_13.h:598-650 and 753-790
        r, s, t = pts[:, 0], pts[:, 1], pts[:, 2]
        N = np.zeros((nq, 13), dtype=np.float64)
        dN = np.zeros((nq, 13, 3), dtype=np.float64)

        N[:, 0] = -0.0625 * (1 - r) * (1 - s) * (1 - t) * (4 + 3*r + 3*s + 2*r*s + 2*t + r*t + s*t + 2*r*s*t)
        N[:, 1] = -0.0625 * (1 + r) * (1 - s) * (1 - t) * (4 - 3*r + 3*s - 2*r*s + 2*t - r*t + s*t - 2*r*s*t)
        N[:, 2] = -0.0625 * (1 + r) * (1 + s) * (1 - t) * (4 - 3*r - 3*s + 2*r*s + 2*t - r*t - s*t + 2*r*s*t)
        N[:, 3] = -0.0625 * (1 - r) * (1 + s) * (1 - t) * (4 + 3*r - 3*s - 2*r*s + 2*t + r*t - s*t - 2*r*s*t)
        N[:, 4] = 0.5 * t * (1 + t)
        N[:, 5] = 0.125 * (1 - r*r) * (1 - s) * (1 - t) * (2 + s + s*t)
        N[:, 6] = 0.125 * (1 + r) * (1 - s*s) * (1 - t) * (2 - r - r*t)
        N[:, 7] = 0.125 * (1 - r*r) * (1 + s) * (1 - t) * (2 - s - s*t)
        N[:, 8] = 0.125 * (1 - r) * (1 - s*s) * (1 - t) * (2 + r + r*t)
        N[:, 9] = 0.25 * (1 - r) * (1 - s) * (1 - t*t)
        N[:, 10] = 0.25 * (1 + r) * (1 - s) * (1 - t*t)
        N[:, 11] = 0.25 * (1 + r) * (1 + s) * (1 - t*t)
        N[:, 12] = 0.25 * (1 - r) * (1 + s) * (1 - t*t)

        dN[:, 0, 0] = +0.0625 * (1 - s) * (1 - t) * (1 + 6*r + s + 4*r*s + t + 2*r*t - s*t + 4*r*s*t)
        dN[:, 0, 1] = +0.0625 * (1 - r) * (1 - t) * (1 + r + 6*s + 4*r*s + t - r*t + 2*s*t + 4*r*s*t)
        dN[:, 0, 2] = +0.125 * (1 - r) * (1 - s) * (1 + r + s + 2*t + r*t + s*t + 2*r*s*t)

        dN[:, 1, 0] = -0.0625 * (1 - s) * (1 - t) * (1 - 6*r + s - 4*r*s + t - 2*r*t - s*t - 4*r*s*t)
        dN[:, 1, 1] = +0.0625 * (1 + r) * (1 - t) * (1 - r + 6*s - 4*r*s + t + r*t + 2*s*t - 4*r*s*t)
        dN[:, 1, 2] = +0.125 * (1 + r) * (1 - s) * (1 - r + s + 2*t - r*t + s*t - 2*r*s*t)

        dN[:, 2, 0] = -0.0625 * (1 + s) * (1 - t) * (1 - 6*r - s + 4*r*s + t - 2*r*t + s*t + 4*r*s*t)
        dN[:, 2, 1] = -0.0625 * (1 + r) * (1 - t) * (1 - r - 6*s + 4*r*s + t + r*t - 2*s*t + 4*r*s*t)
        dN[:, 2, 2] = +0.125 * (1 + r) * (1 + s) * (1 - r - s + 2*t - r*t - s*t + 2*r*s*t)

        dN[:, 3, 0] = +0.0625 * (1 + s) * (1 - t) * (1 + 6*r - s - 4*r*s + t + 2*r*t + s*t - 4*r*s*t)
        dN[:, 3, 1] = -0.0625 * (1 - r) * (1 - t) * (1 + r - 6*s - 4*r*s + t - r*t - 2*s*t - 4*r*s*t)
        dN[:, 3, 2] = +0.125 * (1 - r) * (1 + s) * (1 + r - s + 2*t + r*t - s*t - 2*r*s*t)

        dN[:, 4, 2] = 0.5 + t

        dN[:, 5, 0] = -0.25 * r * (1 - s) * (1 - t) * (2 + s + s*t)
        dN[:, 5, 1] = -0.125 * (1 - r*r) * (1 - t) * (1 + 2*s - t + 2*s*t)
        dN[:, 5, 2] = -0.25 * (1 - r*r) * (1 - s) * (1 + s*t)

        dN[:, 6, 0] = +0.125 * (1 - s*s) * (1 - t) * (1 - 2*r - t - 2*r*t)
        dN[:, 6, 1] = -0.25 * (1 + r) * s * (1 - t) * (2 - r - r*t)
        dN[:, 6, 2] = -0.25 * (1 + r) * (1 - s*s) * (1 - r*t)

        dN[:, 7, 0] = -0.25 * r * (1 + s) * (1 - t) * (2 - s - s*t)
        dN[:, 7, 1] = +0.125 * (1 - r*r) * (1 - t) * (1 - 2*s - t - 2*s*t)
        dN[:, 7, 2] = -0.25 * (1 - r*r) * (1 + s) * (1 - s*t)

        dN[:, 8, 0] = -0.125 * (1 - s*s) * (1 - t) * (1 + 2*r - t + 2*r*t)
        dN[:, 8, 1] = -0.25 * (1 - r) * s * (1 - t) * (2 + r + r*t)
        dN[:, 8, 2] = -0.25 * (1 - r) * (1 - s*s) * (1 + r*t)

        dN[:, 9, 0] = -0.25 * (1 - s) * (1 - t*t)
        dN[:, 9, 1] = -0.25 * (1 - r) * (1 - t*t)
        dN[:, 9, 2] = -0.5 * (1 - r) * (1 - s) * t

        dN[:, 10, 0] = +0.25 * (1 - s) * (1 - t*t)
        dN[:, 10, 1] = -0.25 * (1 + r) * (1 - t*t)
        dN[:, 10, 2] = -0.5 * (1 + r) * (1 - s) * t

        dN[:, 11, 0] = +0.25 * (1 + s) * (1 - t*t)
        dN[:, 11, 1] = +0.25 * (1 + r) * (1 - t*t)
        dN[:, 11, 2] = -0.5 * (1 + r) * (1 + s) * t

        dN[:, 12, 0] = -0.25 * (1 + s) * (1 - t*t)
        dN[:, 12, 1] = +0.25 * (1 - r) * (1 - t*t)
        dN[:, 12, 2] = -0.5 * (1 - r) * (1 + s) * t
        return N, dN

    if geometry_name in (
        "Quadrilateral2D4", "Quadrilateral2D9",
        "Quadrilateral3D4", "Quadrilateral3D9",
        "Hexahedra3D8", "Hexahedra3D27",
    ):
        spec = ALL_GEOMETRY_SPECS[geometry_name]
        coords = KRATOS_LOCAL_COORDS[geometry_name]
        tdim = spec.topological_dim
        deg = spec.degree
        nn = spec.num_nodes
        N = np.zeros((nq, nn), dtype=np.float64)
        dN = np.zeros((nq, nn, tdim), dtype=np.float64)
        for q in range(nq):
            for a in range(nn):
                vals = [_lagrange_1d(float(pts[q, d]), float(coords[a, d]), deg) for d in range(tdim)]
                prod_val = 1.0
                for v, _ in vals:
                    prod_val *= v
                N[q, a] = prod_val
                for d in range(tdim):
                    dp = vals[d][1]
                    for od in range(tdim):
                        if od != d:
                            dp *= vals[od][0]
                    dN[q, a, d] = dp
        return N, dN

    if geometry_name in ("Line2D4", "Line2D5"):
        nodes_1d = KRATOS_LOCAL_COORDS[geometry_name][:, 0]
        nn = len(nodes_1d)
        r = pts[:, 0]
        N = np.zeros((nq, nn), dtype=np.float64)
        dN = np.zeros((nq, nn, 1), dtype=np.float64)
        for i in range(nn):
            ci = nodes_1d[i]
            val = np.ones(nq, dtype=np.float64)
            dval = np.zeros(nq, dtype=np.float64)
            for j in range(nn):
                if j == i:
                    continue
                val *= (r - nodes_1d[j]) / (ci - nodes_1d[j])
            for k in range(nn):
                if k == i:
                    continue
                term = np.full(nq, 1.0 / (ci - nodes_1d[k]), dtype=np.float64)
                for j in range(nn):
                    if j != i and j != k:
                        term *= (r - nodes_1d[j]) / (ci - nodes_1d[j])
                dval += term
            N[:, i] = val
            dN[:, i, 0] = dval
        return N, dN

    if geometry_name in ("Triangle2D10", "Triangle2D15"):
        p_deg = 3 if geometry_name == "Triangle2D10" else 4
        coords = KRATOS_LOCAL_COORDS[geometry_name]
        nn = coords.shape[0]
        r, s = pts[:, 0], pts[:, 1]
        lam = [1.0 - r - s, r, s]
        dlam = [(-1.0, -1.0), (1.0, 0.0), (0.0, 1.0)]

        def _bary_poly(l_arr: np.ndarray, m: int) -> Tuple[np.ndarray, np.ndarray]:
            if m == 0:
                return np.ones_like(l_arr), np.zeros_like(l_arr)
            val = np.ones_like(l_arr)
            dval = np.zeros_like(l_arr)
            for q_idx in range(m):
                val *= (p_deg * l_arr - q_idx) / float(m - q_idx)
            for k_idx in range(m):
                term = np.full_like(l_arr, float(p_deg) / float(m - k_idx))
                for q_idx in range(m):
                    if q_idx != k_idx:
                        term *= (p_deg * l_arr - q_idx) / float(m - q_idx)
                dval += term
            return val, dval

        N = np.zeros((nq, nn), dtype=np.float64)
        dN = np.zeros((nq, nn, 2), dtype=np.float64)
        for a in range(nn):
            j_idx = int(round(p_deg * coords[a, 0]))
            k_idx = int(round(p_deg * coords[a, 1]))
            i_idx = p_deg - j_idx - k_idx
            p0, dp0 = _bary_poly(lam[0], i_idx)
            p1, dp1 = _bary_poly(lam[1], j_idx)
            p2, dp2 = _bary_poly(lam[2], k_idx)
            N[:, a] = p0 * p1 * p2
            for d_ax in range(2):
                dN[:, a, d_ax] = (
                    dp0 * dlam[0][d_ax] * p1 * p2
                    + p0 * dp1 * dlam[1][d_ax] * p2
                    + p0 * p1 * dp2 * dlam[2][d_ax]
                )
        return N, dN

    if geometry_name in ("Quadrilateral2D8", "Quadrilateral3D8"):
        xi, eta = pts[:, 0], pts[:, 1]
        N = np.zeros((nq, 8), dtype=np.float64)
        dN = np.zeros((nq, 8, 2), dtype=np.float64)
        corners = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)]
        for a, (xc, yc) in enumerate(corners):
            N[:, a] = 0.25 * (1.0 + xc * xi) * (1.0 + yc * eta) * (xc * xi + yc * eta - 1.0)
            dN[:, a, 0] = 0.25 * xc * (1.0 + yc * eta) * (2.0 * xc * xi + yc * eta)
            dN[:, a, 1] = 0.25 * yc * (1.0 + xc * xi) * (xc * xi + 2.0 * yc * eta)
        # Edge midpoints: 4:(0,-1), 5:(1,0), 6:(0,1), 7:(-1,0)
        for a, yc in ((4, -1.0), (6, 1.0)):
            N[:, a] = 0.5 * (1.0 - xi * xi) * (1.0 + yc * eta)
            dN[:, a, 0] = -xi * (1.0 + yc * eta)
            dN[:, a, 1] = 0.5 * yc * (1.0 - xi * xi)
        for a, xc in ((5, 1.0), (7, -1.0)):
            N[:, a] = 0.5 * (1.0 + xc * xi) * (1.0 - eta * eta)
            dN[:, a, 0] = 0.5 * xc * (1.0 - eta * eta)
            dN[:, a, 1] = -eta * (1.0 + xc * xi)
        return N, dN

    if geometry_name == "Hexahedra3D20":
        xi, eta, zeta = pts[:, 0], pts[:, 1], pts[:, 2]
        coords = KRATOS_LOCAL_COORDS["Hexahedra3D20"]
        N = np.zeros((nq, 20), dtype=np.float64)
        dN = np.zeros((nq, 20, 3), dtype=np.float64)
        for a in range(8):
            xc, yc, zc = coords[a]
            N[:, a] = 0.125 * (1.0 + xc * xi) * (1.0 + yc * eta) * (1.0 + zc * zeta) * (
                xc * xi + yc * eta + zc * zeta - 2.0
            )
            dN[:, a, 0] = 0.125 * xc * (1.0 + yc * eta) * (1.0 + zc * zeta) * (
                2.0 * xc * xi + yc * eta + zc * zeta - 1.0
            )
            dN[:, a, 1] = 0.125 * yc * (1.0 + xc * xi) * (1.0 + zc * zeta) * (
                xc * xi + 2.0 * yc * eta + zc * zeta - 1.0
            )
            dN[:, a, 2] = 0.125 * zc * (1.0 + xc * xi) * (1.0 + yc * eta) * (
                xc * xi + yc * eta + 2.0 * zc * zeta - 1.0
            )
        for a in range(8, 20):
            xc, yc, zc = coords[a]
            if abs(xc) < 1e-12:
                N[:, a] = 0.25 * (1.0 - xi * xi) * (1.0 + yc * eta) * (1.0 + zc * zeta)
                dN[:, a, 0] = -0.5 * xi * (1.0 + yc * eta) * (1.0 + zc * zeta)
                dN[:, a, 1] = 0.25 * yc * (1.0 - xi * xi) * (1.0 + zc * zeta)
                dN[:, a, 2] = 0.25 * zc * (1.0 - xi * xi) * (1.0 + yc * eta)
            elif abs(yc) < 1e-12:
                N[:, a] = 0.25 * (1.0 + xc * xi) * (1.0 - eta * eta) * (1.0 + zc * zeta)
                dN[:, a, 0] = 0.25 * xc * (1.0 - eta * eta) * (1.0 + zc * zeta)
                dN[:, a, 1] = -0.5 * eta * (1.0 + xc * xi) * (1.0 + zc * zeta)
                dN[:, a, 2] = 0.25 * zc * (1.0 + xc * xi) * (1.0 - eta * eta)
            else:
                N[:, a] = 0.25 * (1.0 + xc * xi) * (1.0 + yc * eta) * (1.0 - zeta * zeta)
                dN[:, a, 0] = 0.25 * xc * (1.0 + yc * eta) * (1.0 - zeta * zeta)
                dN[:, a, 1] = 0.25 * yc * (1.0 + xc * xi) * (1.0 - zeta * zeta)
                dN[:, a, 2] = -0.5 * zeta * (1.0 + xc * xi) * (1.0 + yc * eta)
        return N, dN

    raise ValueError(f"Unsupported geometry '{geometry_name}'.")


def _gauss_legendre_1d(degree: int) -> Tuple[np.ndarray, np.ndarray]:
    """Return 1D Gauss-Legendre points & weights on [-1, 1] exact for polynomials up to `degree`."""
    n_pts = max(1, (int(degree) + 2) // 2)
    return np.polynomial.legendre.leggauss(n_pts)


def _triangle_quadrature(degree: int) -> Tuple[np.ndarray, np.ndarray]:
    """Return quadrature points & weights on reference triangle {(r, s) >= 0, r + s <= 1}."""
    deg = max(1, int(degree))
    if deg <= 1:
        return np.array([[1.0 / 3.0, 1.0 / 3.0]]), np.array([0.5])
    if deg <= 2:
        return (
            np.array([[1.0 / 6.0, 1.0 / 6.0], [2.0 / 3.0, 1.0 / 6.0], [1.0 / 6.0, 2.0 / 3.0]]),
            np.array([1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0]),
        )
    if deg <= 4:
        a = 0.44594849091596488632
        b = 0.09157621350977074346
        wa = 0.11169079483900573285
        wb = 0.05497587182766093382
        pts = np.array([
            [a, a], [1.0 - 2.0 * a, a], [a, 1.0 - 2.0 * a],
            [b, b], [1.0 - 2.0 * b, b], [b, 1.0 - 2.0 * b],
        ])
        wts = np.array([wa, wa, wa, wb, wb, wb])
        return pts, wts
    # Exact collapsed Duffy product for arbitrary higher degree
    n1d = max(1, (deg + 3) // 2)
    x1, w1 = np.polynomial.legendre.leggauss(n1d)
    u = 0.5 * (x1 + 1.0)
    wu = 0.5 * w1
    pts_list = []
    wts_list = []
    for i in range(n1d):
        for j in range(n1d):
            r = u[i]
            s = (1.0 - u[i]) * u[j]
            wt = wu[i] * wu[j] * (1.0 - u[i])
            pts_list.append([r, s])
            wts_list.append(wt)
    return np.array(pts_list, dtype=np.float64), np.array(wts_list, dtype=np.float64)


def _tetrahedron_quadrature(degree: int) -> Tuple[np.ndarray, np.ndarray]:
    """Return quadrature points & weights on reference tet {(r, s, t) >= 0, r + s + t <= 1}."""
    deg = max(1, int(degree))
    if deg <= 1:
        return np.array([[0.25, 0.25, 0.25]]), np.array([1.0 / 6.0])
    if deg <= 2:
        a = (5.0 - math.sqrt(5.0)) / 20.0
        b = (5.0 + 3.0 * math.sqrt(5.0)) / 20.0
        w = 1.0 / 24.0
        return (
            np.array([[a, a, a], [b, a, a], [a, b, a], [a, a, b]]),
            np.array([w, w, w, w]),
        )
    if deg <= 3:
        pts = np.array([
            [0.25, 0.25, 0.25],
            [0.5, 1.0 / 6.0, 1.0 / 6.0],
            [1.0 / 6.0, 0.5, 1.0 / 6.0],
            [1.0 / 6.0, 1.0 / 6.0, 0.5],
            [1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0],
        ])
        wts = np.array([-4.0 / 30.0, 9.0 / 120.0, 9.0 / 120.0, 9.0 / 120.0, 9.0 / 120.0])
        return pts, wts
    # Exact collapsed Duffy product on [0, 1]^3 -> unit tetrahedron for arbitrary degree >= 4
    n1d = max(1, (deg + 4) // 2)
    x1, w1 = np.polynomial.legendre.leggauss(n1d)
    u = 0.5 * (x1 + 1.0)
    wu = 0.5 * w1
    pts_list = []
    wts_list = []
    for i in range(n1d):
        ui = u[i]
        one_m_i = 1.0 - ui
        for j in range(n1d):
            uj = u[j]
            one_m_j = 1.0 - uj
            for k in range(n1d):
                uk = u[k]
                r = ui
                s = one_m_i * uj
                t = one_m_i * one_m_j * uk
                wt = wu[i] * wu[j] * wu[k] * (one_m_i ** 2) * one_m_j
                pts_list.append([r, s, t])
                wts_list.append(wt)
    return np.array(pts_list, dtype=np.float64), np.array(wts_list, dtype=np.float64)


def make_cell_quadrature(geometry_name: str, degree: int) -> Tuple[np.ndarray, np.ndarray]:
    """Return `(qpts, qwts)` in Kratos reference coordinates for any supported Kratos geometry."""
    spec = ALL_GEOMETRY_SPECS[geometry_name]
    if spec.basix_cell == "interval":
        x1, w1 = _gauss_legendre_1d(degree)
        return x1[:, None].astype(np.float64), w1.astype(np.float64)
    if spec.basix_cell == "triangle":
        return _triangle_quadrature(degree)
    if spec.basix_cell == "tetrahedron":
        return _tetrahedron_quadrature(degree)
    if spec.basix_cell == "quadrilateral":
        x1, w1 = _gauss_legendre_1d(degree)
        pts = np.array([[xi, eta] for eta in x1 for xi in x1], dtype=np.float64)
        wts = np.array([wi * wj for wj in w1 for wi in w1], dtype=np.float64)
        return pts, wts
    if spec.basix_cell == "prism":
        t_pts, t_wts = _triangle_quadrature(degree)
        x1, w1 = _gauss_legendre_1d(degree)
        z_pts = 0.5 * (x1 + 1.0)
        z_wts = 0.5 * w1
        pts = np.array(
            [[tp[0], tp[1], zv] for zv in z_pts for tp in t_pts],
            dtype=np.float64,
        )
        wts = np.array([tw * zw for zw in z_wts for tw in t_wts], dtype=np.float64)
        return pts, wts
    if spec.basix_cell == "pyramid":
        # Collapsed-cube [-1, 1]^3 map carries (1 - t)^2 Jacobian; add +2 degree in z
        x_xy, w_xy = _gauss_legendre_1d(degree)
        x_z, w_z = _gauss_legendre_1d(degree + 2)
        pts = np.array(
            [[xi, eta, zeta] for zeta in x_z for eta in x_xy for xi in x_xy],
            dtype=np.float64,
        )
        wts = np.array(
            [wi * wj * wk for wk in w_z for wj in w_xy for wi in w_xy],
            dtype=np.float64,
        )
        return pts, wts
    if spec.basix_cell == "hexahedron":
        x1, w1 = _gauss_legendre_1d(degree)
        pts = np.array([[xi, eta, zeta] for zeta in x1 for eta in x1 for xi in x1], dtype=np.float64)
        wts = np.array([wi * wj * wk for wk in w1 for wj in w1 for wi in w1], dtype=np.float64)
        return pts, wts
    raise ValueError(f"Unsupported cell '{spec.basix_cell}'.")


@dataclass(frozen=True)
class FacetQuadratureTable:
    """Quadrature points mapped onto each Basix-indexed facet of a Kratos reference cell."""

    num_facets: int
    num_qpts: int
    # Shape: (num_facets, num_qpts, dim) in parent cell's Kratos reference coordinates
    xi_pts: np.ndarray
    # Shape: (num_facets, num_qpts): reference facet measure weight * ref_area_scale
    ref_weights: np.ndarray
    # Shape: (num_facets, dim): unit outward normal in parent cell's reference space
    ref_normals: np.ndarray


def make_facet_quadrature_tables(geometry_name: str, degree: int) -> FacetQuadratureTable:
    """Build facet quadrature points, reference surface weights, and outward reference normals.

    Facet indices strictly match `ALL_GEOMETRY_SPECS[geometry_name].basix_facets_kratos_verts`
    so `SandboxCondition` and `link_boundary_conditions` work identically for native and FFCx backends.
    """
    spec = ALL_GEOMETRY_SPECS[geometry_name]
    coords = KRATOS_LOCAL_COORDS[geometry_name]
    tdim = spec.topological_dim
    facets = spec.basix_facets_kratos_verts
    centroid = np.mean(coords[: spec.num_vertices], axis=0)

    if tdim == 1:
        # 0D point facets (endpoints of Line2D2/2D3/3D2/3D3 at xi = -1 and xi = +1)
        xi_all = np.zeros((len(facets), 1, 1), dtype=np.float64)
        w_all = np.ones((len(facets), 1), dtype=np.float64)
        n_all = np.zeros((len(facets), 1), dtype=np.float64)
        for f_idx, (va,) in enumerate(facets):
            p0 = coords[va]
            xi_all[f_idx, 0, 0] = p0[0]
            n_all[f_idx, 0] = 1.0 if (p0[0] - centroid[0]) >= 0.0 else -1.0
        return FacetQuadratureTable(len(facets), 1, xi_all, w_all, n_all)

    if tdim == 2:
        # Line facet parameterized on [-1, 1]: xi(s) = 0.5*(1-s)*v0 + 0.5*(1+s)*v1
        s_pts, s_wts = _gauss_legendre_1d(degree)
        nq = len(s_wts)
        xi_all = np.zeros((len(facets), nq, 2), dtype=np.float64)
        w_all = np.zeros((len(facets), nq), dtype=np.float64)
        n_all = np.zeros((len(facets), 2), dtype=np.float64)

        for f_idx, (va, vb) in enumerate(facets):
            p0 = coords[va]
            p1 = coords[vb]
            edge = p1 - p0
            elen = float(np.linalg.norm(edge))
            # Outward unit normal in reference space
            n_cand = np.array([edge[1], -edge[0]], dtype=np.float64) / elen
            mid = 0.5 * (p0 + p1)
            if float(np.dot(n_cand, mid - centroid)) < 0.0:
                n_cand = -n_cand
            n_all[f_idx] = n_cand
            for q in range(nq):
                t = 0.5 * (s_pts[q] + 1.0)
                xi_all[f_idx, q] = (1.0 - t) * p0 + t * p1
                # s_wts sums to 2 on [-1, 1], so 0.5 * elen * s_wts sums to elen
                w_all[f_idx, q] = 0.5 * elen * s_wts[q]
        return FacetQuadratureTable(len(facets), nq, xi_all, w_all, n_all)

    # 3D cell facets: triangles (Tetrahedra) or quads (Hexahedra)
    if spec.basix_cell == "tetrahedron":
        f_pts, f_wts = _triangle_quadrature(degree)  # weights sum to 0.5 (unit ref triangle area)
        nq = len(f_wts)
        xi_all = np.zeros((len(facets), nq, 3), dtype=np.float64)
        w_all = np.zeros((len(facets), nq), dtype=np.float64)
        n_all = np.zeros((len(facets), 3), dtype=np.float64)

        for f_idx, (va, vb, vc) in enumerate(facets):
            p0, p1, p2 = coords[va], coords[vb], coords[vc]
            e1 = p1 - p0
            e2 = p2 - p0
            cross = np.cross(e1, e2)
            cnorm = float(np.linalg.norm(cross))  # = 2 * ref_face_area
            n_cand = cross / cnorm
            f_center = (p0 + p1 + p2) / 3.0
            if float(np.dot(n_cand, f_center - centroid)) < 0.0:
                n_cand = -n_cand
            n_all[f_idx] = n_cand
            for q in range(nq):
                r, s = f_pts[q]
                xi_all[f_idx, q] = (1.0 - r - s) * p0 + r * p1 + s * p2
                # f_wts sums to 0.5, so cnorm * f_wts sums to 0.5 * cnorm = ref_face_area
                w_all[f_idx, q] = cnorm * f_wts[q]
        return FacetQuadratureTable(len(facets), nq, xi_all, w_all, n_all)

    if spec.basix_cell == "hexahedron":
        x1, w1 = _gauss_legendre_1d(degree)
        q2d = [(xi, eta, wi * wj) for eta, wj in zip(x1, w1) for xi, wi in zip(x1, w1)]
        nq = len(q2d)
        xi_all = np.zeros((len(facets), nq, 3), dtype=np.float64)
        w_all = np.zeros((len(facets), nq), dtype=np.float64)
        n_all = np.zeros((len(facets), 3), dtype=np.float64)

        # In geometry_maps.py, hex facets are listed in Basix tensor-product order (v00, v10, v01, v11)
        for f_idx, (v00, v10, v01, v11) in enumerate(facets):
            p00, p10, p01, p11 = coords[v00], coords[v10], coords[v01], coords[v11]
            e1 = 0.5 * (p10 - p00)
            e2 = 0.5 * (p01 - p00)
            cross = np.cross(e1, e2)
            cnorm = float(np.linalg.norm(cross))  # = area / 4 since [-1,1]^2 has area 4
            n_cand = cross / cnorm
            f_center = 0.25 * (p00 + p10 + p01 + p11)
            if float(np.dot(n_cand, f_center - centroid)) < 0.0:
                n_cand = -n_cand
            n_all[f_idx] = n_cand
            for q, (u, v, wt) in enumerate(q2d):
                xi_all[f_idx, q] = (
                    0.25 * (1.0 - u) * (1.0 - v) * p00
                    + 0.25 * (1.0 + u) * (1.0 - v) * p10
                    + 0.25 * (1.0 - u) * (1.0 + v) * p01
                    + 0.25 * (1.0 + u) * (1.0 + v) * p11
                )
                w_all[f_idx, q] = cnorm * wt
        return FacetQuadratureTable(len(facets), nq, xi_all, w_all, n_all)

    raise ValueError(f"Unsupported cell '{spec.basix_cell}'.")


@dataclass(frozen=True)
class InteriorFacetQuadratureTable:
    """Quadrature points on each facet for every Basix facet orientation permutation."""

    num_facets: int
    num_perms: int
    num_qpts: int
    # Shape: (num_facets, num_perms, num_qpts, dim) in cell reference coordinates
    xi_pts_perm: np.ndarray
    # Shape: (num_facets, num_qpts): reference facet weights for perm=0 (cell+)
    ref_weights: np.ndarray
    # Shape: (num_facets, dim): unit outward normal in reference space
    ref_normals: np.ndarray


def make_interior_facet_quadrature_tables(
    geometry_name: str, degree: int
) -> InteriorFacetQuadratureTable:
    """Build paired interior-facet quadrature tables indexed by `(facet_idx, quad_perm, q)`.

    The permutation index strictly matches `geometry_maps._compute_facet_quadrature_permutation`
    so `SandboxCondition::CalculateInteriorFacetAll` aligns `cell+` (`perm=0`) and `cell-`
    (`perm=perm_m`) quadrature points identically on every shared facet.
    """
    spec = GEOMETRY_SPECS[geometry_name]
    coords = KRATOS_LOCAL_COORDS[geometry_name]
    base_tbl = make_facet_quadrature_tables(geometry_name, degree)
    facets = spec.basix_facets_kratos_verts
    nf = base_tbl.num_facets
    nq = base_tbl.num_qpts

    if spec.dim == 2:
        # 1D interval facet: perm 0 = (p0, p1), perm 1 = (p1, p0)
        s_pts, _ = _gauss_legendre_1d(degree)
        xi_perm = np.zeros((nf, 2, nq, 2), dtype=np.float64)
        for f_idx, (va, vb) in enumerate(facets):
            p0, p1 = coords[va], coords[vb]
            for perm, (qa, qb) in enumerate(((p0, p1), (p1, p0))):
                for q in range(nq):
                    t = 0.5 * (s_pts[q] + 1.0)
                    xi_perm[f_idx, perm, q] = (1.0 - t) * qa + t * qb
        return InteriorFacetQuadratureTable(
            nf, 2, nq, xi_perm, base_tbl.ref_weights, base_tbl.ref_normals
        )

    if spec.basix_cell == "tetrahedron":
        # 2D triangle facet: 6 permutations matching 2 * rot + reflect
        f_pts, _ = _triangle_quadrature(degree)
        xi_perm = np.zeros((nf, 6, nq, 3), dtype=np.float64)
        for f_idx, (va, vb, vc) in enumerate(facets):
            verts = (coords[va], coords[vb], coords[vc])
            for rot in range(3):
                rotated = verts[rot:] + verts[:rot]
                for refl in (0, 1):
                    perm = 2 * rot + refl
                    pv = rotated if refl == 0 else (rotated[0], rotated[2], rotated[1])
                    for q in range(nq):
                        r, s = f_pts[q]
                        xi_perm[f_idx, perm, q] = (1.0 - r - s) * pv[0] + r * pv[1] + s * pv[2]
        return InteriorFacetQuadratureTable(
            nf, 6, nq, xi_perm, base_tbl.ref_weights, base_tbl.ref_normals
        )

    if spec.basix_cell == "hexahedron":
        # 2D quad facet in Basix tensor-product order (0, 1, 2, 3): 8 permutations (2 * rot + reflect)
        x1, _ = _gauss_legendre_1d(degree)
        q2d = [(xi, eta) for eta in x1 for xi in x1]
        cyc = (0, 1, 3, 2)
        xi_perm = np.zeros((nf, 8, nq, 3), dtype=np.float64)
        for f_idx, vtuple in enumerate(facets):
            verts = tuple(coords[v] for v in vtuple)
            for rot in range(4):
                r_idx = [cyc[(cyc.index(i) + rot) % 4] for i in range(4)]
                for refl in (0, 1):
                    perm = 2 * rot + refl
                    p_idx = r_idx if refl == 0 else [r_idx[0], r_idx[2], r_idx[1], r_idx[3]]
                    p00, p10, p01, p11 = (verts[i] for i in p_idx)
                    for q, (u, v) in enumerate(q2d):
                        xi_perm[f_idx, perm, q] = (
                            0.25 * (1.0 - u) * (1.0 - v) * p00
                            + 0.25 * (1.0 + u) * (1.0 - v) * p10
                            + 0.25 * (1.0 - u) * (1.0 + v) * p01
                            + 0.25 * (1.0 + u) * (1.0 + v) * p11
                        )
        return InteriorFacetQuadratureTable(
            nf, 8, nq, xi_perm, base_tbl.ref_weights, base_tbl.ref_normals
        )

    raise ValueError(f"Interior facet quadrature is not supported for '{geometry_name}'.")


def evaluate_piola_basis(
    family: str, geometry_name: str, xi_pts: np.ndarray
) -> Tuple[np.ndarray, np.ndarray]:
    """Evaluate pure BSD reference vector basis and reference Jacobian for RT1 / N1curl.

    Edge DOFs are ordered strictly in `GEOMETRY_SPECS[geometry_name].basix_facets_kratos_verts`
    order (`(1, 2), (0, 2), (0, 1)` on triangles) so `apply_edge_dof_orientations` assigns
    globally consistent signs across shared edges.

    Returns:
        phi: Array of shape `(nq, num_dofs, dim)` (reference vector values).
        dphi_dxi: Array of shape `(nq, num_dofs, dim, dim)` with `dphi_dxi[q, a, k, m] = d(phi_a[k])/d(xi_m)`.
    """
    pts = np.asarray(xi_pts, dtype=np.float64)
    if pts.ndim == 1:
        pts = pts[None, :]
    nq = pts.shape[0]
    spec = GEOMETRY_SPECS[geometry_name]
    fam = family.upper()

    if spec.basix_cell == "triangle":
        r = pts[:, 0]
        s = pts[:, 1]
        phi = np.zeros((nq, 3, 2), dtype=np.float64)
        dphi = np.zeros((nq, 3, 2, 2), dtype=np.float64)
        if fam in ("RT", "RT1"):
            # Lowest-order Raviart-Thomas (contravariant Piola: phi_phys = J @ phi_ref / detJ).
            # Edge e=(va->vb) normal is tangent rotated -90 deg:
            #   e0=(1->2): n=(1, 1)/sqrt(2)  -> phi_0 = (r, s)
            #   e1=(0->2): n=(1, 0)          -> phi_1 = (1 - r, -s)
            #   e2=(0->1): n=(0, -1)         -> phi_2 = (r, s - 1)
            phi[:, 0, 0], phi[:, 0, 1] = r, s
            dphi[:, 0, 0, 0], dphi[:, 0, 1, 1] = 1.0, 1.0

            phi[:, 1, 0], phi[:, 1, 1] = 1.0 - r, -s
            dphi[:, 1, 0, 0], dphi[:, 1, 1, 1] = -1.0, -1.0

            phi[:, 2, 0], phi[:, 2, 1] = r, s - 1.0
            dphi[:, 2, 0, 0], dphi[:, 2, 1, 1] = 1.0, 1.0
            return phi, dphi

        if fam in ("N1CURL", "N1E", "NEDELEC"):
            # Lowest-order Nedelec 1st kind (covariant Piola: psi_phys = J^{-T} @ psi_ref).
            # Whitney 1-forms lambda_a grad(lambda_b) - lambda_b grad(lambda_a) on edge e=(va->vb):
            #   e0=(1->2): (-s, r)
            #   e1=(0->2): (s, 1 - r)
            #   e2=(0->1): (1 - s, r)
            phi[:, 0, 0], phi[:, 0, 1] = -s, r
            dphi[:, 0, 0, 1], dphi[:, 0, 1, 0] = -1.0, 1.0

            phi[:, 1, 0], phi[:, 1, 1] = s, 1.0 - r
            dphi[:, 1, 0, 1], dphi[:, 1, 1, 0] = 1.0, -1.0

            phi[:, 2, 0], phi[:, 2, 1] = 1.0 - s, r
            dphi[:, 2, 0, 1], dphi[:, 2, 1, 0] = -1.0, 1.0
            return phi, dphi

    raise ValueError(f"Unsupported Piola space family '{family}' on geometry '{geometry_name}'.")


def _lagrange_1d_d2(xi: float, c: float, degree: int) -> Tuple[float, float, float]:
    """Return `(L(xi), L'(xi), L''(xi))` for 1D Lagrange basis on [-1, 1] centered at node `c`."""
    if degree == 1:
        return 0.5 * (1.0 + c * xi), 0.5 * c, 0.0
    if degree == 2:
        if c < -0.5:
            return 0.5 * xi * (xi - 1.0), xi - 0.5, 1.0
        if c > 0.5:
            return 0.5 * xi * (xi + 1.0), xi + 0.5, 1.0
        return 1.0 - xi * xi, -2.0 * xi, -2.0
    raise ValueError(f"Unsupported 1D Lagrange degree {degree}.")


def evaluate_shape_function_hessians(geometry_name: str, xi_pts: np.ndarray) -> np.ndarray:
    """Evaluate exact second reference derivatives `d^2 N_a / (d xi_r d xi_s)` for any supported geometry.

    Returns:
        ddN: Array of shape `(nq, num_nodes, tdim, tdim)`.
    """
    pts = np.asarray(xi_pts, dtype=np.float64)
    if pts.ndim == 1:
        pts = pts[None, :]
    nq = pts.shape[0]

    if geometry_name.startswith("DG0_"):
        base_name = geometry_name[4:]
        tdim = ALL_GEOMETRY_SPECS[base_name].topological_dim
        return np.zeros((nq, 1, tdim, tdim), dtype=np.float64)

    if geometry_name in ("Line2D2", "Line3D2"):
        return np.zeros((nq, 2, 1, 1), dtype=np.float64)

    if geometry_name in ("Line2D3", "Line3D3"):
        ddN = np.zeros((nq, 3, 1, 1), dtype=np.float64)
        ddN[:, 0, 0, 0] = 1.0
        ddN[:, 1, 0, 0] = 1.0
        ddN[:, 2, 0, 0] = -2.0
        return ddN

    if geometry_name in ("Triangle2D3", "Triangle3D3"):
        return np.zeros((nq, 3, 2, 2), dtype=np.float64)

    if geometry_name in ("Triangle2D6", "Triangle3D6"):
        ddN = np.zeros((nq, 6, 2, 2), dtype=np.float64)
        dl = [np.array([-1.0, -1.0]), np.array([1.0, 0.0]), np.array([0.0, 1.0])]
        for i in range(3):
            for r in range(2):
                for s in range(2):
                    ddN[:, i, r, s] = 4.0 * dl[i][r] * dl[i][s]
        for idx, (a, b) in ((3, (0, 1)), (4, (1, 2)), (5, (2, 0))):
            for r in range(2):
                for s in range(2):
                    ddN[:, idx, r, s] = 4.0 * (dl[a][r] * dl[b][s] + dl[b][r] * dl[a][s])
        return ddN

    if geometry_name == "Tetrahedra3D4":
        return np.zeros((nq, 4, 3, 3), dtype=np.float64)

    if geometry_name == "Tetrahedra3D10":
        ddN = np.zeros((nq, 10, 3, 3), dtype=np.float64)
        dl = [
            np.array([-1.0, -1.0, -1.0]),
            np.array([1.0, 0.0, 0.0]),
            np.array([0.0, 1.0, 0.0]),
            np.array([0.0, 0.0, 1.0]),
        ]
        for i in range(4):
            for r in range(3):
                for s in range(3):
                    ddN[:, i, r, s] = 4.0 * dl[i][r] * dl[i][s]
        edges = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]
        for idx, (a, b) in enumerate(edges, start=4):
            for r in range(3):
                for s in range(3):
                    ddN[:, idx, r, s] = 4.0 * (dl[a][r] * dl[b][s] + dl[b][r] * dl[a][s])
        return ddN

    if geometry_name in (
        "Quadrilateral2D4", "Quadrilateral2D9",
        "Quadrilateral3D4", "Quadrilateral3D9",
        "Hexahedra3D8", "Hexahedra3D27",
    ):
        spec = ALL_GEOMETRY_SPECS[geometry_name]
        coords = KRATOS_LOCAL_COORDS[geometry_name]
        tdim = spec.topological_dim
        deg = spec.degree
        nn = spec.num_nodes
        ddN = np.zeros((nq, nn, tdim, tdim), dtype=np.float64)
        for q in range(nq):
            for a in range(nn):
                vals = [_lagrange_1d_d2(float(pts[q, d]), float(coords[a, d]), deg) for d in range(tdim)]
                for r in range(tdim):
                    for s in range(r, tdim):
                        if r == s:
                            prod = vals[r][2]
                            for k in range(tdim):
                                if k != r:
                                    prod *= vals[k][0]
                        else:
                            prod = vals[r][1] * vals[s][1]
                            for k in range(tdim):
                                if k != r and k != s:
                                    prod *= vals[k][0]
                        ddN[q, a, r, s] = prod
                        ddN[q, a, s, r] = prod
        return ddN

    if geometry_name in (
        "Prism3D6", "Prism3D15", "Pyramid3D5", "Pyramid3D13",
        "Line2D4", "Line2D5", "Triangle2D10", "Triangle2D15",
        "Quadrilateral2D8", "Quadrilateral3D8", "Hexahedra3D20",
    ):
        # 4th-order central difference on exact analytic dN is algebraically exact (~1e-12) for degree <= 4
        spec = ALL_GEOMETRY_SPECS[geometry_name]
        nn = spec.num_nodes
        tdim = spec.topological_dim
        ddN = np.zeros((nq, nn, tdim, tdim), dtype=np.float64)
        h = 1e-4
        for s in range(tdim):
            p_p1 = pts.copy(); p_p1[:, s] += h
            p_m1 = pts.copy(); p_m1[:, s] -= h
            p_p2 = pts.copy(); p_p2[:, s] += 2.0 * h
            p_m2 = pts.copy(); p_m2[:, s] -= 2.0 * h
            _, d_p1 = evaluate_shape_functions(geometry_name, p_p1)
            _, d_m1 = evaluate_shape_functions(geometry_name, p_m1)
            _, d_p2 = evaluate_shape_functions(geometry_name, p_p2)
            _, d_m2 = evaluate_shape_functions(geometry_name, p_m2)
            ddN[:, :, :, s] = (d_m2 - 8.0 * d_m1 + 8.0 * d_p1 - d_p2) / (12.0 * h)
        # Symmetrize minor floating-point asymmetry
        return 0.5 * (ddN + np.swapaxes(ddN, -1, -2))

    raise ValueError(f"Unsupported geometry '{geometry_name}'.")


