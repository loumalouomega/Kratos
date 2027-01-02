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


# ---------------------------------------------------------------------------
# Section 10.2: 3D Cut-FEM (Marching Tetrahedra) & 3D Surface Mortar / Nitsche
# ---------------------------------------------------------------------------

# 6 non-overlapping Kuhn tetrahedra partitioning [-1, 1]^3 in Kratos Hexahedra3D8 vertex order
_HEX8_REF_TETS = (
    (0, 1, 2, 6),
    (0, 2, 3, 6),
    (0, 3, 7, 6),
    (0, 7, 4, 6),
    (0, 4, 5, 6),
    (0, 5, 1, 6),
)

_TET4_FACES = ((0, 1, 2), (0, 1, 3), (1, 2, 3), (2, 0, 3))
_HEX8_FACES = (
    (0, 1, 2, 3),
    (4, 5, 6, 7),
    (0, 1, 5, 4),
    (1, 2, 6, 5),
    (2, 3, 7, 6),
    (3, 0, 4, 7),
)


def _clip_tet_against_zero_levelset(
    verts: Sequence[np.ndarray],
    phis: Sequence[float],
    tol: float = 1e-13,
) -> Tuple[List[Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]], List[Tuple[np.ndarray, np.ndarray, np.ndarray]]]:
    """Marching-tetrahedra exact clipping of a 3D reference tetrahedron for `{phi <= 0}`.

    Returns:
        sub_tets: list of `(a, b, c, d)` physical-region sub-tetrahedra in reference coords.
        iface_tris: list of `(p0, p1, p2)` zero-isosurface triangles in reference coords.
    """
    inside_idx = [i for i in range(4) if phis[i] <= tol]
    outside_idx = [i for i in range(4) if phis[i] > tol]
    n_in = len(inside_idx)

    if n_in == 4:
        return [(verts[0], verts[1], verts[2], verts[3])], []
    if n_in == 0:
        return [], []

    def _lerp(ia: int, ib: int) -> np.ndarray:
        pa, pb = phis[ia], phis[ib]
        denom = pb - pa
        t = (-pa / denom) if abs(denom) > 1e-15 else 0.5
        t = min(1.0, max(0.0, t))
        return (1.0 - t) * verts[ia] + t * verts[ib]

    if n_in == 1:
        i0 = inside_idx[0]
        o0, o1, o2 = outside_idx
        p0 = _lerp(i0, o0)
        p1 = _lerp(i0, o1)
        p2 = _lerp(i0, o2)
        return [(verts[i0], p0, p1, p2)], [(p0, p1, p2)]

    if n_in == 3:
        i0, i1, i2 = inside_idx
        o0 = outside_idx[0]
        p0 = _lerp(i0, o0)
        p1 = _lerp(i1, o0)
        p2 = _lerp(i2, o0)
        # Decompose triangular prism (i0, i1, i2) -- (p0, p1, p2) into 3 non-overlapping tets
        sub_tets = [
            (verts[i0], verts[i1], verts[i2], p0),
            (verts[i1], verts[i2], p0, p1),
            (verts[i2], p0, p1, p2),
        ]
        return sub_tets, [(p0, p1, p2)]

    # n_in == 2: wedge (i0, i1) -- (p00, p01, p10, p11)
    i0, i1 = inside_idx
    o0, o1 = outside_idx
    p00 = _lerp(i0, o0)
    p01 = _lerp(i0, o1)
    p10 = _lerp(i1, o0)
    p11 = _lerp(i1, o1)
    sub_tets = [
        (verts[i0], verts[i1], p00, p01),
        (verts[i1], p00, p01, p11),
        (verts[i1], p00, p10, p11),
    ]
    iface_tris = [
        (p00, p10, p11),
        (p00, p11, p01),
    ]
    return sub_tets, iface_tris


def _tet_volume_ref(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> float:
    return abs(float(np.linalg.det(np.column_stack([b - a, c - a, d - a])))) / 6.0


def _inverse_map_3d(
    geometry_name: str,
    node_coords: np.ndarray,
    x_phys: np.ndarray,
    max_iter: int = 20,
    tol: float = 1e-13,
) -> np.ndarray:
    """Invert 3D isoparametric map x(xi) = sum N_a(xi) X_a via Newton's method."""
    if geometry_name == "Tetrahedra3D4":
        X0 = node_coords[0]
        J = np.column_stack([node_coords[1] - X0, node_coords[2] - X0, node_coords[3] - X0])
        return np.linalg.solve(J, x_phys - X0)

    xi = np.zeros(3, dtype=np.float64)
    for _ in range(max_iter):
        N, dN = evaluate_shape_functions(geometry_name, xi[None, :])
        x_cur = N[0] @ node_coords
        res = x_cur - x_phys
        if float(np.linalg.norm(res)) < tol:
            break
        J = node_coords.T @ dN[0]  # (3, 3)
        xi -= np.linalg.solve(J, res)
    return xi


def apply_level_set_cut_quadrature_3d(
    model_part: KM.ModelPart,
    level_set_fn: Callable[[float, float, float], float],
    geometry_name: str = "Tetrahedra3D4",
    condition_name: str = "SandboxCondition3D3N",
    interface_subdomain_id: int = 1,
    properties=None,
    cell_quad_degree: Optional[int] = None,
    interface_quad_degree: Optional[int] = None,
) -> Dict[str, Any]:
    """3D Marching-Tetrahedra Cut-FEM level-set clipping (`phi(x, y, z) <= 0`) for `Tetrahedra3D4` and `Hexahedra3D8`.

    - Fully inside elements keep standard quadrature.
    - Fully outside elements receive zero-weight quadrature (`0.0`).
    - Cut elements receive exact sub-tetrahedral physical quadrature and triangulated
      immersed `SandboxCondition3D3N` Nitsche boundary conditions (`interface_subdomain_id`).
    """
    from .reference_elements import _tetrahedron_quadrature, _triangle_quadrature

    if geometry_name not in ("Tetrahedra3D4", "Hexahedra3D8"):
        raise ValueError(f"apply_level_set_cut_quadrature_3d supports Tetrahedra3D4 and Hexahedra3D8, got '{geometry_name}'.")

    # Trilinear Hexahedra3D8 shape functions are degree 3 on oblique planes and have degree-2
    # gradients in volume sub-tets, so default to (3, 4) for Hex8 and (2, 2) for Tet4.
    if cell_quad_degree is None:
        cell_quad_degree = 3 if geometry_name == "Hexahedra3D8" else 2
    if interface_quad_degree is None:
        interface_quad_degree = 4 if geometry_name == "Hexahedra3D8" else 2

    if properties is None:
        properties = next(iter(model_part.Properties))

    ref_coords = KRATOS_LOCAL_COORDS[geometry_name]
    ref_tets = ((0, 1, 2, 3),) if geometry_name == "Tetrahedra3D4" else _HEX8_REF_TETS
    tet_qpts, tet_qwts = _tetrahedron_quadrature(cell_quad_degree)  # weights sum to 1/6
    tri_qpts, tri_qwts = _triangle_quadrature(interface_quad_degree)  # weights sum to 1/2

    next_cid = max((int(c.Id) for c in model_part.Conditions), default=0) + 1
    inside_elems: List[Any] = []
    cut_elems: List[Any] = []
    outside_elems: List[Any] = []
    immersed_conds: List[Any] = []
    active_node_ids = set()

    for elem in model_part.Elements:
        geom = elem.GetGeometry()
        node_xyz = np.array([[n.X0, n.Y0, n.Z0] for n in geom], dtype=np.float64)
        node_phis = [float(level_set_fn(p[0], p[1], p[2])) for p in node_xyz]

        if all(p <= 1e-13 for p in node_phis):
            inside_elems.append(elem)
            for n in geom:
                active_node_ids.add(int(n.Id))
            continue

        if all(p > 1e-13 for p in node_phis):
            outside_elems.append(elem)
            Sandbox.set_element_custom_quadrature(elem, [0.0, 0.0, 0.0], [0.0])
            continue

        # Cut element: march through reference tetrahedra
        cut_elems.append(elem)
        for n in geom:
            active_node_ids.add(int(n.Id))

        all_sub_tets = []
        all_iface_tris = []
        for t_idx in ref_tets:
            t_verts = [ref_coords[k] for k in t_idx]
            t_phis = [node_phis[k] for k in t_idx]
            stets, itris = _clip_tet_against_zero_levelset(t_verts, t_phis)
            all_sub_tets.extend(stets)
            all_iface_tris.extend(itris)

        cell_qpts_flat: List[float] = []
        cell_qwts: List[float] = []
        for a, b, c, d in all_sub_tets:
            det_sub = abs(float(np.linalg.det(np.column_stack([b - a, c - a, d - a]))))
            if det_sub < 1e-15:
                continue
            for (r, s, t), w_q in zip(tet_qpts, tet_qwts):
                xi_q = (1.0 - r - s - t) * a + r * b + s * c + t * d
                cell_qpts_flat.extend([float(xi_q[0]), float(xi_q[1]), float(xi_q[2])])
                cell_qwts.append(float(det_sub * w_q))

        if not cell_qwts:
            Sandbox.set_element_custom_quadrature(elem, [0.0, 0.0, 0.0], [0.0])
        else:
            Sandbox.set_element_custom_quadrature(elem, cell_qpts_flat, cell_qwts)

        # Build immersed 3D surface quadrature for Nitsche ds(interface_subdomain_id)
        if all_iface_tris:
            iqpts_flat: List[float] = []
            iqwts: List[float] = []
            inorms_flat: List[float] = []
            for pa, pb, pc in all_iface_tris:
                N_tri, _ = evaluate_shape_functions(geometry_name, np.vstack([pa, pb, pc]))
                Xa, Xb, Xc = N_tri @ node_xyz
                cross = np.cross(Xb - Xa, Xc - Xa)
                cnorm = float(np.linalg.norm(cross))  # = 2 * physical triangle area
                if cnorm < 1e-14:
                    continue
                n_cand = cross / cnorm
                x_mid = (Xa + Xb + Xc) / 3.0
                eps_n = 1e-6 * max(np.sqrt(cnorm), 1.0)
                phi_p = float(level_set_fn(*(x_mid + eps_n * n_cand)))
                phi_m = float(level_set_fn(*(x_mid - eps_n * n_cand)))
                if phi_p < phi_m:
                    n_cand = -n_cand

                for (r, s), w_q in zip(tri_qpts, tri_qwts):
                    xi_q = (1.0 - r - s) * pa + r * pb + s * pc
                    iqpts_flat.extend([float(xi_q[0]), float(xi_q[1]), float(xi_q[2])])
                    # tri_qwts sums to 0.5, so cnorm * w_q sums to 0.5 * cnorm = phys_area
                    iqwts.append(float(cnorm * w_q))
                    inorms_flat.extend([float(n_cand[0]), float(n_cand[1]), float(n_cand[2])])

            if iqwts:
                cond = model_part.CreateNewCondition(
                    condition_name,
                    next_cid,
                    [int(geom[0].Id), int(geom[1].Id), int(geom[2].Id)],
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


def _ensure_ccw_2d(poly: List[np.ndarray]) -> List[np.ndarray]:
    area2 = 0.0
    n = len(poly)
    for i in range(n):
        p0, p1 = poly[i], poly[(i + 1) % n]
        area2 += p0[0] * p1[1] - p1[0] * p0[1]
    return list(reversed(poly)) if area2 < 0.0 else list(poly)


def _clip_convex_polygons_2d(subject: List[np.ndarray], clipper: List[np.ndarray]) -> List[np.ndarray]:
    """Exact 2D Sutherland-Hodgman intersection of two CCW convex polygons."""
    out = list(subject)
    m = len(clipper)
    for i in range(m):
        if not out:
            return []
        a = clipper[i]
        b = clipper[(i + 1) % m]
        edge = b - a

        def _inside(pt: np.ndarray) -> bool:
            return float(edge[0] * (pt[1] - a[1]) - edge[1] * (pt[0] - a[0])) >= -1e-13

        def _intersect(p1: np.ndarray, p2: np.ndarray) -> np.ndarray:
            d = p2 - p1
            denom = float(d[0] * edge[1] - d[1] * edge[0])
            if abs(denom) < 1e-15:
                return 0.5 * (p1 + p2)
            t = float(((a[0] - p1[0]) * edge[1] - (a[1] - p1[1]) * edge[0]) / denom)
            t = min(1.0, max(0.0, t))
            return p1 + t * d

        inp = out
        out = []
        s = inp[-1]
        for e in inp:
            if _inside(e):
                if not _inside(s):
                    out.append(_intersect(s, e))
                out.append(e)
            elif _inside(s):
                out.append(_intersect(s, e))
            s = e
    return out


def link_non_matching_interface_3d(
    model_part: KM.ModelPart,
    plus_elements: Sequence[Any],
    minus_elements: Sequence[Any],
    geometry_name: str,
    interface_axis: int,
    interface_coord: float,
    normal_sign: float = 1.0,
    condition_name: str = "SandboxCondition3D3N",
    subdomain_id: int = -1,
    properties=None,
    quad_degree: int = 2,
    tol: float = 1e-9,
) -> List[Any]:
    """Pair non-matching 3D `Tetrahedra3D4` or `Hexahedra3D8` meshes across a planar interface `x[axis] = coord`.

    Uses exact 2D Sutherland-Hodgman convex polygon clipping on the planar interface, triangulates
    each non-empty overlap polygon, maps surface Gauss points back into both parent cells' 3D
    reference coordinates via Newton inversion, and attaches `SandboxCondition`s with
    `SetNonMatchingInterfaceParents`.
    """
    from .reference_elements import _triangle_quadrature

    if geometry_name not in ("Tetrahedra3D4", "Hexahedra3D8"):
        raise ValueError(f"link_non_matching_interface_3d supports Tetrahedra3D4 and Hexahedra3D8, got '{geometry_name}'.")
    if properties is None:
        properties = next(iter(model_part.Properties))

    ax = int(interface_axis)
    tang_axes = [a for a in (0, 1, 2) if a != ax]
    face_table = _TET4_FACES if geometry_name == "Tetrahedra3D4" else _HEX8_FACES

    def _extract_faces(elems):
        out = []
        for elem in elems:
            geom = elem.GetGeometry()
            coords = np.array([[n.X0, n.Y0, n.Z0] for n in geom], dtype=np.float64)
            for fverts in face_table:
                if all(abs(coords[k, ax] - interface_coord) <= tol for k in fverts):
                    poly2d = _ensure_ccw_2d([coords[k, tang_axes] for k in fverts])
                    out.append((elem, coords, poly2d))
        return out

    faces_p = _extract_faces(plus_elements)
    faces_m = _extract_faces(minus_elements)
    tri_qpts, tri_qwts = _triangle_quadrature(quad_degree)

    normal = np.zeros(3, dtype=np.float64)
    normal[ax] = 1.0 if normal_sign >= 0.0 else -1.0

    next_cid = max((int(c.Id) for c in model_part.Conditions), default=0) + 1
    created = []

    for elem_p, coords_p, poly_p in faces_p:
        for elem_m, coords_m, poly_m in faces_m:
            clip_poly = _clip_convex_polygons_2d(poly_p, poly_m)
            if len(clip_poly) < 3:
                continue

            # Fan-triangulate overlap polygon and generate Gauss points
            qpts_p_flat: List[float] = []
            qpts_m_flat: List[float] = []
            qwts: List[float] = []
            norms_flat: List[float] = []

            p0 = clip_poly[0]
            for k in range(1, len(clip_poly) - 1):
                p1, p2 = clip_poly[k], clip_poly[k + 1]
                area2 = abs(float((p1[0] - p0[0]) * (p2[1] - p0[1]) - (p1[1] - p0[1]) * (p2[0] - p0[0])))
                if area2 < 1e-13:
                    continue
                for (r, s), w_q in zip(tri_qpts, tri_qwts):
                    uv = (1.0 - r - s) * p0 + r * p1 + s * p2
                    x_phys = np.zeros(3, dtype=np.float64)
                    x_phys[ax] = float(interface_coord)
                    x_phys[tang_axes[0]] = float(uv[0])
                    x_phys[tang_axes[1]] = float(uv[1])
                    xi_p = _inverse_map_3d(geometry_name, coords_p, x_phys)
                    xi_m = _inverse_map_3d(geometry_name, coords_m, x_phys)
                    qpts_p_flat.extend([float(xi_p[0]), float(xi_p[1]), float(xi_p[2])])
                    qpts_m_flat.extend([float(xi_m[0]), float(xi_m[1]), float(xi_m[2])])
                    qwts.append(float(area2 * w_q))
                    norms_flat.extend([float(normal[0]), float(normal[1]), float(normal[2])])

            if not qwts:
                continue

            geom_p = elem_p.GetGeometry()
            cond = model_part.CreateNewCondition(
                condition_name,
                next_cid,
                [int(geom_p[0].Id), int(geom_p[1].Id), int(geom_p[2].Id)],
                properties,
            )
            next_cid += 1
            Sandbox.set_condition_non_matching_parents(
                cond, elem_p, elem_m, qpts_p_flat, qpts_m_flat, qwts, norms_flat, int(subdomain_id)
            )
            created.append(cond)

    return created

