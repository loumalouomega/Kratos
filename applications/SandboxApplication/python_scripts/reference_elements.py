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

from .geometry_maps import GEOMETRY_SPECS


# Verified Kratos PointsLocalCoordinates() from kratos/geometries/*.h
KRATOS_LOCAL_COORDS: Dict[str, np.ndarray] = {
    "Triangle2D3": np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]], dtype=np.float64),
    "Triangle2D6": np.array(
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
        tdim = GEOMETRY_SPECS[base_name].dim
        return np.ones((nq, 1), dtype=np.float64), np.zeros((nq, 1, tdim), dtype=np.float64)

    if geometry_name == "Triangle2D3":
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

    if geometry_name == "Triangle2D6":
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

    if geometry_name in ("Quadrilateral2D4", "Quadrilateral2D9", "Hexahedra3D8", "Hexahedra3D27"):
        spec = GEOMETRY_SPECS[geometry_name]
        coords = KRATOS_LOCAL_COORDS[geometry_name]
        dim = spec.dim
        deg = spec.degree
        nn = spec.num_nodes
        N = np.zeros((nq, nn), dtype=np.float64)
        dN = np.zeros((nq, nn, dim), dtype=np.float64)
        for q in range(nq):
            for a in range(nn):
                vals = [_lagrange_1d(float(pts[q, d]), float(coords[a, d]), deg) for d in range(dim)]
                prod_val = 1.0
                for v, _ in vals:
                    prod_val *= v
                N[q, a] = prod_val
                for d in range(dim):
                    dp = vals[d][1]
                    for od in range(dim):
                        if od != d:
                            dp *= vals[od][0]
                    dN[q, a, d] = dp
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
    """Return `(qpts, qwts)` in Kratos reference coordinates for any of the 8 cell geometries."""
    spec = GEOMETRY_SPECS[geometry_name]
    if spec.basix_cell == "triangle":
        return _triangle_quadrature(degree)
    if spec.basix_cell == "tetrahedron":
        return _tetrahedron_quadrature(degree)
    if spec.basix_cell == "quadrilateral":
        x1, w1 = _gauss_legendre_1d(degree)
        pts = np.array([[xi, eta] for eta in x1 for xi in x1], dtype=np.float64)
        wts = np.array([wi * wj for wj in w1 for wi in w1], dtype=np.float64)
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

    Facet indices strictly match `GEOMETRY_SPECS[geometry_name].basix_facets_kratos_verts`
    so `SandboxCondition` and `link_boundary_conditions` work identically for native and FFCx backends.
    """
    spec = GEOMETRY_SPECS[geometry_name]
    coords = KRATOS_LOCAL_COORDS[geometry_name]
    dim = spec.dim
    facets = spec.basix_facets_kratos_verts
    centroid = np.mean(coords[: spec.num_vertices], axis=0)

    if dim == 2:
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

