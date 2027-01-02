"""Pure BSD-3-Clause Cut-FEM (immersed level-set) and Non-Matching Mortar/Nitsche utilities.

Provides:
  - `apply_level_set_cut_quadrature(...)`: Sutherland-Hodgman reference clipping for
    level-set cut elements (`Triangle2D3` / `Quadrilateral2D4`), attaching per-element
    sub-cell quadrature rules (`SandboxElement::SetCustomQuadrature`) and immersed
    boundary segment conditions (`SandboxCondition::SetImmersedBoundaryQuadrature`) for
    Nitsche weak Dirichlet/Neumann BCs on arbitrary cut interfaces.
  - `link_non_matching_interface(...)`: exact 1D clip-intersection pairing of boundary
    edges across non-matching 2D meshes (`Triangle2D3`, `Quadrilateral2D4`, `Triangle2D6`,
    `Quadrilateral2D9`), mapping Gauss points into both parent cells' reference frames
    (`SandboxCondition::SetNonMatchingInterfaceParents`) for Nitsche/Mortar `dS` coupling.
"""

from __future__ import annotations

from typing import Any, Callable, Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.SandboxApplication as Sandbox

from .reference_elements import (
    KRATOS_LOCAL_COORDS,
    evaluate_shape_functions,
    make_cell_quadrature,
)


def _gauss_legendre_1d(n_pts: int) -> Tuple[np.ndarray, np.ndarray]:
    """Return 1D Gauss-Legendre points and weights on [0, 1]."""
    pts, wts = np.polynomial.legendre.leggauss(max(1, int(n_pts)))
    return 0.5 * (pts + 1.0), 0.5 * wts


def _inverse_map_2d(geom_name: str, elem_coords: np.ndarray, x_phys: np.ndarray) -> np.ndarray:
    """Invert isoparametric mapping `x(xi) = x_phys` for 2D elements via Newton iterations."""
    xi = np.array([0.25, 0.25], dtype=np.float64) if "Triangle" in geom_name else np.array([0.0, 0.0], dtype=np.float64)
    for _ in range(15):
        N, dN = evaluate_shape_functions(geom_name, xi.reshape(1, 2))
        x_cur = N[0] @ elem_coords[:, :2]
        res = x_phys[:2] - x_cur
        if np.linalg.norm(res) < 1e-14:
            break
        J = elem_coords[:, :2].T @ dN[0]  # 2x2: dx / dxi
        dxi = np.linalg.solve(J, res)
        xi += dxi
        if np.linalg.norm(dxi) < 1e-14:
            break
    return xi


def _clip_polygon_halfspace(
    poly_xi: List[np.ndarray],
    phi_vals: List[float],
) -> Tuple[List[np.ndarray], List[np.ndarray]]:
    """Sutherland-Hodgman clip of a 2D convex polygon against `phi <= 0`.

    Returns `(clipped_poly_xi, cut_segment_endpoints_xi)`.
    """
    n = len(poly_xi)
    out: List[np.ndarray] = []
    cut_pts: List[np.ndarray] = []
    for i in range(n):
        j = (i + 1) % n
        p0, p1 = poly_xi[i], poly_xi[j]
        f0, f1 = phi_vals[i], phi_vals[j]
        in0 = f0 <= 0.0
        in1 = f1 <= 0.0
        if in0:
            out.append(p0)
        if in0 != in1:
            t = f0 / (f0 - f1)
            inter = p0 + t * (p1 - p0)
            out.append(inter)
            cut_pts.append(inter)
    # Deduplicate nearly coincident vertices
    clean_poly: List[np.ndarray] = []
    for p in out:
        if not clean_poly or np.linalg.norm(p - clean_poly[-1]) > 1e-13:
            clean_poly.append(p)
    if len(clean_poly) > 1 and np.linalg.norm(clean_poly[0] - clean_poly[-1]) <= 1e-13:
        clean_poly.pop()
    return clean_poly, cut_pts


def _triangulate_convex_poly_quadrature(
    poly_xi: List[np.ndarray],
    quad_degree: int,
) -> Tuple[List[float], List[float]]:
    """Generate reference quadrature `(qpts_3d_flat, qwts)` on a 2D convex polygon in reference space."""
    if len(poly_xi) < 3:
        return [], []
    tri_qpts, tri_qwts = make_cell_quadrature("Triangle2D3", max(1, int(quad_degree)))
    qpts_flat: List[float] = []
    qwts: List[float] = []
    v0 = poly_xi[0]
    for k in range(1, len(poly_xi) - 1):
        v1 = poly_xi[k]
        v2 = poly_xi[k + 1]
        # Reference sub-triangle Jacobian determinant (2 * area_ref)
        det_sub = abs((v1[0] - v0[0]) * (v2[1] - v0[1]) - (v2[0] - v0[0]) * (v1[1] - v0[1]))
        if det_sub < 1e-15:
            continue
        for qp, qw in zip(tri_qpts, tri_qwts):
            xi = (1.0 - qp[0] - qp[1]) * v0 + qp[0] * v1 + qp[1] * v2
            qpts_flat.extend([float(xi[0]), float(xi[1]), 0.0])
            qwts.append(float(det_sub * qw))
    return qpts_flat, qwts


def apply_level_set_cut_quadrature(
    model_part: KM.ModelPart,
    level_set_fn: Callable[[float, float], float],
    geometry_name: str = "Triangle2D3",
    condition_name: str = "SandboxCondition2D2N",
    interface_subdomain_id: int = 1,
    properties=None,
    cell_quad_degree: int = 2,
    interface_quad_degree: int = 2,
) -> Dict[str, Any]:
    """Classify elements against `level_set_fn(x, y) <= 0` and attach Cut-FEM quadrature & Nitsche conditions.

    - Fully inside (`phi <= 0` at all nodes): untouched (uses full standard quadrature).
    - Fully outside (`phi > 0` at all nodes): assigned empty custom quadrature `(0 points -> exact zero)`.
    - Cut (`min(phi) < 0 < max(phi)`): clipped via Sutherland-Hodgman in reference coordinates,
      assigned sub-cell quadrature on `phi <= 0`, and paired with a `SandboxCondition` on the
      immersed zero-isosurface `phi == 0` with exact outward unit normal `n = grad(phi)/|grad(phi)|`.
    """
    if geometry_name not in ("Triangle2D3", "Quadrilateral2D4"):
        raise ValueError(
            f"apply_level_set_cut_quadrature currently supports Triangle2D3 and Quadrilateral2D4, got '{geometry_name}'."
        )
    ref_verts = [KRATOS_LOCAL_COORDS[geometry_name][a].copy() for a in range(len(KRATOS_LOCAL_COORDS[geometry_name]))]
    if properties is None:
        properties = next(iter(model_part.Properties))

    next_cid = max((int(c.Id) for c in model_part.Conditions), default=0) + 1
    s_pts_1d, s_wts_1d = _gauss_legendre_1d(max(2, (interface_quad_degree + 2) // 2))

    inside_elems = []
    cut_elems = []
    outside_elems = []
    immersed_conds = []
    active_node_ids = set()

    for elem in list(model_part.Elements):
        geom = elem.GetGeometry()
        coords = np.array([[n.X0, n.Y0, n.Z0] for n in geom], dtype=np.float64)
        phis = [float(level_set_fn(coords[a, 0], coords[a, 1])) for a in range(len(geom))]

        if all(p <= 1e-14 for p in phis):
            inside_elems.append(elem)
            for n in geom:
                active_node_ids.add(int(n.Id))
            continue

        if all(p >= -1e-14 for p in phis):
            outside_elems.append(elem)
            Sandbox.set_element_custom_quadrature(elem, [], [])
            continue

        # Cut element!
        cut_elems.append(elem)
        for n in geom:
            active_node_ids.add(int(n.Id))

        poly_xi, cut_xi = _clip_polygon_halfspace(ref_verts, phis)
        qpts_flat, qwts = _triangulate_convex_poly_quadrature(poly_xi, cell_quad_degree)
        Sandbox.set_element_custom_quadrature(elem, qpts_flat, qwts)

        if len(cut_xi) >= 2:
            xi_a, xi_b = cut_xi[0], cut_xi[1]
            Na, _ = evaluate_shape_functions(geometry_name, xi_a.reshape(1, 2))
            Nb, _ = evaluate_shape_functions(geometry_name, xi_b.reshape(1, 2))
            xa = Na[0] @ coords[:, :2]
            xb = Nb[0] @ coords[:, :2]
            seg_vec = xb - xa
            seg_len = float(np.linalg.norm(seg_vec))
            if seg_len > 1e-14:
                # Candidate unit normal perpendicular to segment; orient outward (towards phi > 0)
                n_cand = np.array([seg_vec[1], -seg_vec[0]], dtype=np.float64) / seg_len
                x_mid = 0.5 * (xa + xb)
                eps_n = 1e-6 * max(seg_len, 1.0)
                phi_plus = float(level_set_fn(x_mid[0] + eps_n * n_cand[0], x_mid[1] + eps_n * n_cand[1]))
                phi_minus = float(level_set_fn(x_mid[0] - eps_n * n_cand[0], x_mid[1] - eps_n * n_cand[1]))
                if phi_plus < phi_minus:
                    n_cand = -n_cand

                iqpts_flat: List[float] = []
                iqwts: List[float] = []
                inorms_flat: List[float] = []
                for s_q, w_q in zip(s_pts_1d, s_wts_1d):
                    xi_q = (1.0 - s_q) * xi_a + s_q * xi_b
                    iqpts_flat.extend([float(xi_q[0]), float(xi_q[1]), 0.0])
                    iqwts.append(float(seg_len * w_q))
                    inorms_flat.extend([float(n_cand[0]), float(n_cand[1]), 0.0])

                # Attach condition using first two nodes of parent element as geometric placeholder
                cond = model_part.CreateNewCondition(
                    condition_name,
                    next_cid,
                    [int(geom[0].Id), int(geom[1].Id)],
                    properties,
                )
                next_cid += 1
                Sandbox.set_condition_immersed_quadrature(
                    cond, elem, iqpts_flat, iqwts, inorms_flat, int(interface_subdomain_id)
                )
                immersed_conds.append(cond)

    all_node_ids = {int(n.Id) for n in model_part.Nodes}
    inactive_node_ids = sorted(all_node_ids - active_node_ids)
    return {
        "inside_elements": inside_elems,
        "cut_elements": cut_elems,
        "outside_elements": outside_elems,
        "immersed_conditions": immersed_conds,
        "inactive_node_ids": inactive_node_ids,
    }


def _extract_boundary_segments_on_line(
    elements: Sequence[Any],
    geometry_name: str,
    axis: int,
    coord_val: float,
    tol: float = 1e-10,
) -> List[Tuple[Any, np.ndarray, float, float]]:
    """Return `(elem, elem_coords, s_min, s_max)` for each element edge lying on `x[axis] == coord_val`."""
    tang_axis = 1 - axis
    if geometry_name in ("Triangle2D3", "Triangle2D6"):
        edges = ((0, 1), (1, 2), (2, 0))
    elif geometry_name in ("Quadrilateral2D4", "Quadrilateral2D9"):
        edges = ((0, 1), (1, 2), (2, 3), (3, 0))
    else:
        raise ValueError(f"Unsupported 2D geometry '{geometry_name}' for non-matching line interface.")

    segments = []
    for elem in elements:
        geom = elem.GetGeometry()
        coords = np.array([[n.X0, n.Y0, n.Z0] for n in geom], dtype=np.float64)
        for v0, v1 in edges:
            if abs(coords[v0, axis] - coord_val) <= tol and abs(coords[v1, axis] - coord_val) <= tol:
                s0 = float(coords[v0, tang_axis])
                s1 = float(coords[v1, tang_axis])
                s_lo, s_hi = (s0, s1) if s0 <= s1 else (s1, s0)
                if s_hi - s_lo > tol:
                    segments.append((elem, coords, s_lo, s_hi))
    return segments


def link_non_matching_interface(
    model_part: KM.ModelPart,
    plus_elements: Sequence[Any],
    minus_elements: Sequence[Any],
    geometry_name: str,
    interface_axis: int,
    interface_coord: float,
    normal_sign: float = 1.0,
    condition_name: str = "SandboxCondition2D2N",
    subdomain_id: int = -1,
    properties=None,
    quad_degree: int = 3,
    tol: float = 1e-10,
) -> List[Any]:
    """Build Mortar/Nitsche clip-intersection `SandboxCondition` pairs across two non-matching 2D meshes.

    Clips every overlapping pair of boundary edges along `x[interface_axis] == interface_coord`,
    maps 1D Gauss points on each overlap segment into both `elem+` and `elem-` reference coordinates,
    and attaches them via `Sandbox.set_condition_non_matching_parents`.
    """
    if properties is None:
        properties = next(iter(model_part.Properties))
    tang_axis = 1 - int(interface_axis)
    segs_p = _extract_boundary_segments_on_line(plus_elements, geometry_name, interface_axis, interface_coord, tol)
    segs_m = _extract_boundary_segments_on_line(minus_elements, geometry_name, interface_axis, interface_coord, tol)

    s_pts_1d, s_wts_1d = _gauss_legendre_1d(max(2, (quad_degree + 2) // 2))
    normal = np.zeros(3, dtype=np.float64)
    normal[int(interface_axis)] = 1.0 if normal_sign >= 0.0 else -1.0

    next_cid = max((int(c.Id) for c in model_part.Conditions), default=0) + 1
    created = []

    for elem_p, coords_p, plo, phi in segs_p:
        for elem_m, coords_m, mlo, mhi in segs_m:
            ov_lo = max(plo, mlo)
            ov_hi = min(phi, mhi)
            ov_len = ov_hi - ov_lo
            if ov_len <= tol:
                continue

            qpts_p_flat: List[float] = []
            qpts_m_flat: List[float] = []
            qwts: List[float] = []
            norms_flat: List[float] = []

            for s_q, w_q in zip(s_pts_1d, s_wts_1d):
                x_phys = np.zeros(2, dtype=np.float64)
                x_phys[int(interface_axis)] = float(interface_coord)
                x_phys[tang_axis] = ov_lo + s_q * ov_len
                xi_p = _inverse_map_2d(geometry_name, coords_p, x_phys)
                xi_m = _inverse_map_2d(geometry_name, coords_m, x_phys)
                qpts_p_flat.extend([float(xi_p[0]), float(xi_p[1]), 0.0])
                qpts_m_flat.extend([float(xi_m[0]), float(xi_m[1]), 0.0])
                qwts.append(float(ov_len * w_q))
                norms_flat.extend([float(normal[0]), float(normal[1]), float(normal[2])])

            geom_p = elem_p.GetGeometry()
            cond = model_part.CreateNewCondition(
                condition_name,
                next_cid,
                [int(geom_p[0].Id), int(geom_p[1].Id)],
                properties,
            )
            next_cid += 1
            Sandbox.set_condition_non_matching_parents(
                cond, elem_p, elem_m, qpts_p_flat, qpts_m_flat, qwts, norms_flat, int(subdomain_id)
            )
            created.append(cond)

    return created
