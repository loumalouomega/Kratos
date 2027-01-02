"""Pure BSD-3-Clause Isogeometric Analysis (IGA) B-Spline & NURBS basis and patch solver.

Implements exact Cox-de Boor B-spline basis functions and derivatives up to order 2,
rational NURBS curve and tensor-product surface evaluation, exact quarter-circle /
annulus NURBS patch construction, and Galerkin Poisson / Laplace-Beltrami assembly
integrated cleanly with Kratos geometries and zero third-party IGA dependencies.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, List, Optional, Sequence, Tuple
import numpy as np


def make_open_uniform_knot_vector(num_spans: int, degree: int) -> np.ndarray:
    """Create a clamped (open) uniform knot vector on [0, 1] with `num_spans` non-empty spans."""
    p = int(degree)
    n = int(num_spans)
    if p < 1 or n < 1:
        raise ValueError("degree and num_spans must be >= 1.")
    interior = np.linspace(0.0, 1.0, n + 1)[1:-1]
    return np.concatenate([np.zeros(p + 1), interior, np.ones(p + 1)])


def find_knot_span(n_ctrl: int, degree: int, u: float, knots: np.ndarray) -> int:
    """Find knot span index `span` such that `knots[span] <= u < knots[span+1]` (Algorithm A2.1)."""
    p = int(degree)
    if u >= knots[n_ctrl] - 1e-15:
        return n_ctrl - 1
    if u <= knots[p] + 1e-15:
        return p
    low = p
    high = n_ctrl
    mid = (low + high) // 2
    while u < knots[mid] or u >= knots[mid + 1]:
        if u < knots[mid]:
            high = mid
        else:
            low = mid
        mid = (low + high) // 2
    return mid


def evaluate_bspline_basis_and_ders(
    span: int,
    u: float,
    degree: int,
    knots: np.ndarray,
    max_der: int = 1,
) -> np.ndarray:
    """Evaluate non-zero B-spline basis functions and derivatives at `u` (Piegl & Tiller Algorithm A2.3).

    Returns:
        ders: shape `(max_der + 1, degree + 1)` where `ders[k, j]` is the k-th derivative
            of `N_{span - degree + j, degree}(u)`.
    """
    p = int(degree)
    ndu = np.zeros((p + 1, p + 1), dtype=np.float64)
    left = np.zeros(p + 1, dtype=np.float64)
    right = np.zeros(p + 1, dtype=np.float64)
    ndu[0, 0] = 1.0

    for j in range(1, p + 1):
        left[j] = u - knots[span + 1 - j]
        right[j] = knots[span + j] - u
        saved = 0.0
        for r in range(j):
            ndu[j, r] = right[r + 1] + left[j - r]
            temp = ndu[r, j - 1] / ndu[j, r]
            ndu[r, j] = saved + right[r + 1] * temp
            saved = left[j - r] * temp
        ndu[j, j] = saved

    n_out = min(int(max_der), p)
    ders = np.zeros((int(max_der) + 1, p + 1), dtype=np.float64)
    for j in range(p + 1):
        ders[0, j] = ndu[j, p]

    a = np.zeros((2, p + 1), dtype=np.float64)
    for r in range(p + 1):
        s1, s2 = 0, 1
        a[0, 0] = 1.0
        for k in range(1, n_out + 1):
            d = 0.0
            rk = r - k
            pk = p - k
            if r >= k:
                a[s2, 0] = a[s1, 0] / ndu[pk + 1, rk]
                d = a[s2, 0] * ndu[rk, pk]
            j1 = 1 if rk >= -1 else -rk
            j2 = k - 1 if (r - 1) <= pk else p - r
            for j in range(j1, j2 + 1):
                a[s2, j] = (a[s1, j] - a[s1, j - 1]) / ndu[pk + 1, rk + j]
                d += a[s2, j] * ndu[rk + j, pk]
            if r <= pk:
                a[s2, k] = -a[s1, k - 1] / ndu[pk + 1, r]
                d += a[s2, k] * ndu[r, pk]
            ders[k, r] = d
            s1, s2 = s2, s1

    r_fac = float(p)
    for k in range(1, n_out + 1):
        ders[k, :] *= r_fac
        r_fac *= float(p - k)

    return ders


def evaluate_nurbs_1d(
    u: float,
    degree: int,
    knots: np.ndarray,
    weights: np.ndarray,
    max_der: int = 1,
) -> Tuple[np.ndarray, np.ndarray]:
    """Evaluate active rational NURBS basis functions `R` and derivatives `dR/du` at `u`.

    Returns:
        active_indices: 1D int array of length `degree + 1`.
        R_ders: shape `(max_der + 1, degree + 1)` with `R_ders[0]` = values, `R_ders[1]` = first derivatives.
    """
    n_ctrl = len(weights)
    span = find_knot_span(n_ctrl, degree, u, knots)
    active = np.arange(span - degree, span + 1, dtype=np.int64)
    w_loc = weights[active]
    N_ders = evaluate_bspline_basis_and_ders(span, u, degree, knots, max_der=max_der)

    W0 = float(np.dot(N_ders[0], w_loc))
    R = np.zeros_like(N_ders)
    R[0] = (N_ders[0] * w_loc) / W0
    if max_der >= 1:
        W1 = float(np.dot(N_ders[1], w_loc))
        R[1] = (N_ders[1] * w_loc - R[0] * W1) / W0
    if max_der >= 2:
        W2 = float(np.dot(N_ders[2], w_loc))
        R[2] = (N_ders[2] * w_loc - 2.0 * R[1] * W1 - R[0] * W2) / W0
    return active, R


@dataclass
class NURBSPatch2D:
    """Pure-BSD 2D tensor-product NURBS surface/planar patch for Isogeometric Analysis (IGA)."""

    degree_u: int
    degree_v: int
    knots_u: np.ndarray
    knots_v: np.ndarray
    control_points: np.ndarray  # shape (nu, nv, dim) where dim is 2 or 3
    weights: np.ndarray         # shape (nu, nv)

    @property
    def nu(self) -> int:
        return int(self.control_points.shape[0])

    @property
    def nv(self) -> int:
        return int(self.control_points.shape[1])

    @property
    def dim(self) -> int:
        return int(self.control_points.shape[2])

    @property
    def num_control_points(self) -> int:
        return self.nu * self.nv

    def evaluate_basis(self, u: float, v: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Return `(active_global_ids, R, dR_duv)` at `(u, v)` with exact rational quotient rule."""
        span_u = find_knot_span(self.nu, self.degree_u, u, self.knots_u)
        span_v = find_knot_span(self.nv, self.degree_v, v, self.knots_v)
        act_u = np.arange(span_u - self.degree_u, span_u + 1, dtype=np.int64)
        act_v = np.arange(span_v - self.degree_v, span_v + 1, dtype=np.int64)
        Nu = evaluate_bspline_basis_and_ders(span_u, u, self.degree_u, self.knots_u, max_der=1)
        Nv = evaluate_bspline_basis_and_ders(span_v, v, self.degree_v, self.knots_v, max_der=1)

        w_sub = self.weights[np.ix_(act_u, act_v)]
        N_uv = np.outer(Nu[0], Nv[0]) * w_sub
        dN_u = np.outer(Nu[1], Nv[0]) * w_sub
        dN_v = np.outer(Nu[0], Nv[1]) * w_sub

        W = float(np.sum(N_uv))
        Wu = float(np.sum(dN_u))
        Wv = float(np.sum(dN_v))

        R = (N_uv / W).ravel()
        dR_du = ((dN_u * W - N_uv * Wu) / (W * W)).ravel()
        dR_dv = ((dN_v * W - N_uv * Wv) / (W * W)).ravel()

        gids = np.array([iu * self.nv + iv for iu in act_u for iv in act_v], dtype=np.int64)
        dR = np.column_stack([dR_du, dR_dv])
        return gids, R, dR

    def map_point(self, u: float, v: float) -> Tuple[np.ndarray, np.ndarray]:
        """Map `(u, v)` to physical point `x` and Jacobian `J = dx/d(u,v)` of shape `(dim, 2)`."""
        gids, R, dR = self.evaluate_basis(u, v)
        pts_flat = self.control_points.reshape(-1, self.dim)[gids]
        x = R @ pts_flat
        J = pts_flat.T @ dR  # (dim, 2)
        return x, J

    def solve_poisson(
        self,
        rhs_fn: Callable[[np.ndarray], float],
        dirichlet_fn: Callable[[np.ndarray], float],
        conductivity: float = 1.0,
        quad_order_u: Optional[int] = None,
        quad_order_v: Optional[int] = None,
    ) -> np.ndarray:
        """Assemble and solve `-k * div(grad(u)) = f` on this NURBS patch with boundary Dirichlet BCs.

        Supports both 2D planar patches and 3D curved NURBS surface manifolds (Laplace-Beltrami).
        Returns control-point solution vector `U` of shape `(nu * nv,)`.
        """
        n_ctrl = self.num_control_points
        K = np.zeros((n_ctrl, n_ctrl), dtype=np.float64)
        F = np.zeros(n_ctrl, dtype=np.float64)

        qu = int(quad_order_u) if quad_order_u is not None else (self.degree_u + 2)
        qv = int(quad_order_v) if quad_order_v is not None else (self.degree_v + 2)
        xi_u, wt_u = np.polynomial.legendre.leggauss(qu)
        xi_v, wt_v = np.polynomial.legendre.leggauss(qv)

        unique_u = np.unique(self.knots_u)
        unique_v = np.unique(self.knots_v)
        pts_flat = self.control_points.reshape(-1, self.dim)

        for eu in range(len(unique_u) - 1):
            u0, u1 = float(unique_u[eu]), float(unique_u[eu + 1])
            if u1 - u0 < 1e-14:
                continue
            for ev in range(len(unique_v) - 1):
                v0, v1 = float(unique_v[ev]), float(unique_v[ev + 1])
                if v1 - v0 < 1e-14:
                    continue
                jac_par = 0.25 * (u1 - u0) * (v1 - v0)
                for su, wu in zip(xi_u, wt_u):
                    u_q = 0.5 * (u1 - u0) * float(su) + 0.5 * (u1 + u0)
                    for sv, wv in zip(xi_v, wt_v):
                        v_q = 0.5 * (v1 - v0) * float(sv) + 0.5 * (v1 + v0)
                        gids, R, dR = self.evaluate_basis(u_q, v_q)
                        ctrl_loc = pts_flat[gids]
                        x_q = R @ ctrl_loc
                        J = ctrl_loc.T @ dR  # (dim, 2)
                        # First fundamental form g = J^T J (works for both 2D planar and 3D curved surfaces)
                        g_mat = J.T @ J
                        det_g = float(np.linalg.det(g_mat))
                        dA = np.sqrt(max(det_g, 0.0)) * jac_par * float(wu) * float(wv)
                        # Physical / tangential gradient: grad_x R = dR @ g^{-1} @ J^T -> shape (nloc, dim)
                        g_inv = np.linalg.inv(g_mat)
                        grad_R = dR @ g_inv @ J.T
                        K_loc = conductivity * (grad_R @ grad_R.T) * dA
                        F_loc = float(rhs_fn(x_q)) * R * dA
                        K[np.ix_(gids, gids)] += K_loc
                        F[gids] += F_loc

        # Impose strong Dirichlet BCs on all 4 boundary control-point edges via L2 boundary projection
        # (for clamped open knot vectors, boundary curves depend strictly on boundary control points)
        bnd_ids = set()
        for iu in range(self.nu):
            bnd_ids.add(iu * self.nv + 0)
            bnd_ids.add(iu * self.nv + (self.nv - 1))
        for iv in range(self.nv):
            bnd_ids.add(0 * self.nv + iv)
            bnd_ids.add((self.nu - 1) * self.nv + iv)
        bnd_sorted = sorted(bnd_ids)
        free_sorted = [i for i in range(n_ctrl) if i not in bnd_ids]

        # Fit boundary control values by exact least-squares collocation at Greville abscissae
        grev_u = [float(np.mean(self.knots_u[i + 1 : i + 1 + self.degree_u])) for i in range(self.nu)]
        grev_v = [float(np.mean(self.knots_v[j + 1 : j + 1 + self.degree_v])) for j in range(self.nv)]
        n_b = len(bnd_sorted)
        M_b = np.zeros((n_b, n_b), dtype=np.float64)
        rhs_b = np.zeros(n_b, dtype=np.float64)
        b_pos = {gid: idx for idx, gid in enumerate(bnd_sorted)}
        for row, gid in enumerate(bnd_sorted):
            iu, iv = divmod(gid, self.nv)
            gids_c, R_c, _ = self.evaluate_basis(grev_u[iu], grev_v[iv])
            x_c = R_c @ pts_flat[gids_c]
            rhs_b[row] = float(dirichlet_fn(x_c))
            for g, rv in zip(gids_c, R_c):
                if int(g) in b_pos:
                    M_b[row, b_pos[int(g)]] = rv
        u_bnd = np.linalg.solve(M_b, rhs_b)

        U = np.zeros(n_ctrl, dtype=np.float64)
        U[bnd_sorted] = u_bnd
        if free_sorted:
            K_ff = K[np.ix_(free_sorted, free_sorted)]
            rhs_f = F[free_sorted] - K[np.ix_(free_sorted, bnd_sorted)] @ u_bnd
            U[free_sorted] = np.linalg.solve(K_ff, rhs_f)
        return U


def make_exact_quarter_annulus_nurbs(
    r_inner: float = 1.0,
    r_outer: float = 2.0,
    n_radial: int = 4,
    n_angular: int = 4,
) -> NURBSPatch2D:
    """Construct an exact quadratic (p=2) rational NURBS quarter-annulus patch (exact circular arcs!)."""
    # Exact quadratic NURBS quarter circle: 3 control points (1,0), (1,1), (0,1) with weights [1, sqrt(2)/2, 1]
    w_mid = 1.0 / np.sqrt(2.0)
    # Build base (2 x 3) linear-in-r x quadratic-in-theta, then refine via knot insertion
    # For clean arbitrary refinement, elevate radial to degree 2 and insert uniform interior knots
    def _insert_knot_1d(knots: np.ndarray, p: int, ctrl_w: np.ndarray, u_bar: float):
        """Boehm's knot insertion on homogeneous control points `ctrl_w` of shape (n, ...)."""
        n = ctrl_w.shape[0]
        k = find_knot_span(n, p, u_bar, knots)
        new_knots = np.insert(knots, k + 1, u_bar)
        new_cw = np.zeros((n + 1,) + ctrl_w.shape[1:], dtype=np.float64)
        for i in range(0, k - p + 1):
            new_cw[i] = ctrl_w[i]
        for i in range(k - p + 1, k + 1):
            denom = knots[i + p] - knots[i]
            alpha = (u_bar - knots[i]) / denom if abs(denom) > 1e-15 else 0.0
            new_cw[i] = alpha * ctrl_w[i] + (1.0 - alpha) * ctrl_w[i - 1]
        for i in range(k + 1, n + 1):
            new_cw[i] = ctrl_w[i - 1]
        return new_knots, new_cw

    # Radial degree 2: 3 control points at r_inner, r_mid, r_outer with weight 1
    r_vals = [r_inner, 0.5 * (r_inner + r_outer), r_outer]
    ang_pts = np.array([[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], dtype=np.float64)
    ang_wts = np.array([1.0, w_mid, 1.0], dtype=np.float64)

    ku = np.array([0.0, 0.0, 0.0, 1.0, 1.0, 1.0], dtype=np.float64)
    kv = np.array([0.0, 0.0, 0.0, 1.0, 1.0, 1.0], dtype=np.float64)

    # Homogeneous coordinates (x*w, y*w, w) of shape (nu, nv, 3)
    cw = np.zeros((3, 3, 3), dtype=np.float64)
    for iu, rv in enumerate(r_vals):
        for iv in range(3):
            w = ang_wts[iv]
            cw[iu, iv, 0] = rv * ang_pts[iv, 0] * w
            cw[iu, iv, 1] = rv * ang_pts[iv, 1] * w
            cw[iu, iv, 2] = w

    for u_ins in np.linspace(0.0, 1.0, n_radial + 1)[1:-1]:
        ku, cw = _insert_knot_1d(ku, 2, cw, float(u_ins))

    cw_t = np.swapaxes(cw, 0, 1)
    for v_ins in np.linspace(0.0, 1.0, n_angular + 1)[1:-1]:
        kv, cw_t = _insert_knot_1d(kv, 2, cw_t, float(v_ins))
    cw = np.swapaxes(cw_t, 0, 1)

    weights = cw[:, :, 2].copy()
    ctrl_pts = cw[:, :, :2] / weights[:, :, None]
    return NURBSPatch2D(2, 2, ku, kv, ctrl_pts, weights)
