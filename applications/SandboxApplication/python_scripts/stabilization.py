"""Pure BSD-3-Clause stabilization, VMS subscales (ASGS / OSS / DSS), and discontinuity capturing library.

Provides reusable, Kratos-consistent variational stabilization building blocks on top of
`KratosMultiphysics.SandboxApplication.dsl` with zero dependency on FEniCSx:

- Geometric / metric helpers: `streamline_length`, `normal_element_length`, `metric_cell_length`
- Advection-diffusion-reaction: `tau_adr`, `advection_diffusion_residual`,
  `advection_diffusion_supg`, `advection_diffusion_gls`, `yzbeta_shock_capturing`,
  `codina_crosswind_dc`, `cip_gradient_jump`
- Incompressible Stokes & Navier-Stokes: `tau_vms_fluid`, `navier_stokes_asgs`, `navier_stokes_dss`
- Nearly incompressible solids & multiphysics: `mixed_up_elasticity_stabilized` (FIC / PPP / B-bar),
  `biot_consolidation_stabilized`, `helmholtz_gls`
- Orthogonal Subgrid Scales (OSS): `L2ProjectionProcess` (lumped-mass nodal L2 projection writing
  to non-historical Kratos nodal variables)
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
import sympy as sp

import KratosMultiphysics as KM

from . import dsl


# ---------------------------------------------------------------------------
# Geometric & metric-tensor length scales
# ---------------------------------------------------------------------------

def _ref_cell_scale(mesh: dsl.Mesh) -> float:
    """Reference-domain side length (2.0 on [-1, 1] quads/hexes/lines, 1.0 on [0, 1] simplices/prisms)."""
    return 2.0 if mesh.spec.kratos_ref_shift_unit else 1.0


def streamline_length(a, mesh: dsl.Mesh, eps: float = 1e-12):
    """Anisotropic element length along advection vector `a` via `G = MetricTensor(mesh)`.

    Evaluates `h_a = s_ref * sqrt(|a|^2 + eps^2) / sqrt(a^T G a + eps^2)`, giving exact
    directional widths `h_x`, `h_y` on stretched quads/hexes and skewed simplices.
    """
    av = dsl._to_sympy(a)
    G = dsl.MetricTensor(mesh)
    s_ref = sp.Float(_ref_cell_scale(mesh))
    ep2 = sp.Float(float(eps) ** 2)
    a_norm2 = dsl.dot(av, av)
    aGa = dsl.dot(av, dsl.dot(G, av))
    return s_ref * sp.sqrt((a_norm2 + ep2) / (aGa + ep2))


def normal_element_length(mesh: dsl.Mesh, eps: float = 1e-12):
    """Element length normal to the current facet: `h_n = s_ref / sqrt(n^T G n + eps^2)`."""
    n = dsl.FacetNormal(mesh)
    G = dsl.MetricTensor(mesh)
    s_ref = sp.Float(_ref_cell_scale(mesh))
    ep2 = sp.Float(float(eps) ** 2)
    nGn = dsl.dot(n, dsl.dot(G, n))
    return s_ref / sp.sqrt(nGn + ep2)


def metric_cell_length(mesh: dsl.Mesh, eps: float = 1e-12):
    """Harmonic isotropic element size from `MetricTensor(mesh)`: `s_ref / sqrt(tr(G)/d + eps^2)`."""
    G = dsl.MetricTensor(mesh)
    s_ref = sp.Float(_ref_cell_scale(mesh))
    ep2 = sp.Float(float(eps) ** 2)
    return s_ref / sp.sqrt(dsl.tr(G) / sp.Integer(mesh.dim) + ep2)


# ---------------------------------------------------------------------------
# Advection-Diffusion-Reaction: SUPG, GLS, YZbeta, Codina Crosswind DC, CIP
# ---------------------------------------------------------------------------

def tau_adr(
    a,
    kappa,
    h,
    sigma=0.0,
    dt=None,
    c1: float = 4.0,
    c2: float = 2.0,
    method: str = "codina",
    freeze: bool = True,
    eps: float = 1e-12,
):
    """Intrinsic time scale `tau` for advection-diffusion-reaction equations.

    Args:
        method: `"codina"` (sum of inverse scales) or `"shakib"` (Euclidean root-sum-square).
        freeze: If True, wraps `tau` in `dsl.stop_grad` for clean Newton linearization.
    """
    a_norm = dsl.smooth_norm(a, eps=eps)
    ka = dsl._to_sympy(kappa)
    hv = dsl._to_sympy(h)
    sg = dsl._to_sympy(sigma)
    ep = sp.Float(float(eps))

    t_diff = sp.Float(float(c1)) * ka / (hv * hv + ep * ep)
    t_adv = sp.Float(float(c2)) * a_norm / (hv + ep)
    t_reac = dsl.smooth_abs(sg, eps=eps) if sg != 0 else sp.S.Zero

    mlow = method.lower()
    if mlow == "codina":
        inv_tau = t_diff + t_adv + t_reac
        if dt is not None:
            inv_tau = inv_tau + sp.S.One / (dsl._to_sympy(dt) + ep)
        tau = sp.S.One / (inv_tau + ep)
    elif mlow == "shakib":
        sq = t_diff * t_diff + t_adv * t_adv + t_reac * t_reac
        if dt is not None:
            t_dt = sp.Float(2.0) / (dsl._to_sympy(dt) + ep)
            sq = sq + t_dt * t_dt
        tau = sp.S.One / sp.sqrt(sq + ep * ep)
    else:
        raise ValueError(f"Unknown tau_adr method '{method}'. Use 'codina' or 'shakib'.")

    return dsl.stop_grad(tau) if freeze else tau


def advection_diffusion_residual(
    u,
    a,
    kappa,
    f,
    sigma=0.0,
    dt=None,
    u_n=None,
    include_laplacian: bool = False,
):
    """Strong-form element residual `R(u) = (u - u_n)/dt + a.grad(u) - kappa*laplacian(u) + sigma*u - f`."""
    res = dsl.dot(a, dsl.grad(u)) - dsl._to_sympy(f)
    if dt is not None and u_n is not None:
        res = (dsl._to_sympy(u) - dsl._to_sympy(u_n)) / dsl._to_sympy(dt) + res
    if include_laplacian:
        res = res - dsl._to_sympy(kappa) * dsl.laplacian(u)
    sg = dsl._to_sympy(sigma)
    if sg != 0:
        res = res + sg * dsl._to_sympy(u)
    return res


def advection_diffusion_supg(
    u,
    v,
    a,
    kappa,
    f,
    mesh: dsl.Mesh,
    sigma=0.0,
    dt=None,
    u_n=None,
    proj=None,
    use_metric: bool = True,
    include_laplacian: bool = False,
    c1: float = 4.0,
    c2: float = 2.0,
    method: str = "codina",
    freeze_tau: bool = True,
    eps: float = 1e-12,
):
    """Consistent SUPG stabilized advection-diffusion-reaction integrand (multiply by `dsl.dx`).

    When `proj` (nodal non-historical L2 projection of `R(u)`) is supplied, uses OSS residual `R(u) - proj`.
    """
    h = streamline_length(a, mesh, eps=eps) if use_metric else dsl.CellDiameter(mesh)
    tau = tau_adr(a, kappa, h, sigma=sigma, dt=dt, c1=c1, c2=c2, method=method, freeze=freeze_tau, eps=eps)

    # Galerkin weak form
    gal = dsl._to_sympy(kappa) * dsl.inner(dsl.grad(u), dsl.grad(v)) + dsl.dot(a, dsl.grad(u)) * v - dsl._to_sympy(f) * v
    if dt is not None and u_n is not None:
        gal = ((dsl._to_sympy(u) - dsl._to_sympy(u_n)) / dsl._to_sympy(dt)) * v + gal
    sg = dsl._to_sympy(sigma)
    if sg != 0:
        gal = gal + sg * dsl._to_sympy(u) * v

    res = advection_diffusion_residual(u, a, kappa, f, sigma=sigma, dt=dt, u_n=u_n, include_laplacian=include_laplacian)
    if proj is not None:
        res = res - dsl._to_sympy(proj)

    return gal + tau * dsl.dot(a, dsl.grad(v)) * res


def advection_diffusion_gls(
    u,
    v,
    a,
    kappa,
    f,
    mesh: dsl.Mesh,
    sigma=0.0,
    dt=None,
    u_n=None,
    proj=None,
    use_metric: bool = True,
    include_laplacian: bool = True,
    c1: float = 4.0,
    c2: float = 2.0,
    method: str = "codina",
    freeze_tau: bool = True,
    eps: float = 1e-12,
):
    """Galerkin/Least-Squares (GLS) stabilized ADR integrand including `-kappa*laplacian(v)` on P2/Q2."""
    h = streamline_length(a, mesh, eps=eps) if use_metric else dsl.CellDiameter(mesh)
    tau = tau_adr(a, kappa, h, sigma=sigma, dt=dt, c1=c1, c2=c2, method=method, freeze=freeze_tau, eps=eps)

    gal = dsl._to_sympy(kappa) * dsl.inner(dsl.grad(u), dsl.grad(v)) + dsl.dot(a, dsl.grad(u)) * v - dsl._to_sympy(f) * v
    if dt is not None and u_n is not None:
        gal = ((dsl._to_sympy(u) - dsl._to_sympy(u_n)) / dsl._to_sympy(dt)) * v + gal
    sg = dsl._to_sympy(sigma)
    if sg != 0:
        gal = gal + sg * dsl._to_sympy(u) * v

    res = advection_diffusion_residual(u, a, kappa, f, sigma=sigma, dt=dt, u_n=u_n, include_laplacian=include_laplacian)
    if proj is not None:
        res = res - dsl._to_sympy(proj)

    L_v = dsl.dot(a, dsl.grad(v))
    if include_laplacian:
        L_v = L_v - dsl._to_sympy(kappa) * dsl.laplacian(v)
    if sg != 0:
        L_v = L_v + sg * v

    return gal + tau * L_v * res


def yzbeta_shock_capturing(
    u,
    v,
    res,
    h,
    u_ref: float = 1.0,
    beta: float = 1.0,
    c_yz: float = 1.0,
    freeze: bool = True,
    eps: float = 1e-12,
):
    """Tezduyar-Senga YZbeta isotropic discontinuity capturing term `nu_yz * inner(grad(u), grad(v))`.

    For `beta=1` (smoother shocks): `nu = c_yz * |res| / |grad u| * (h / 2)`.
    For `beta=2` (sharper shocks):  `nu = c_yz * |res| / u_ref * (h / 2)^2`.
    """
    grad_u = dsl.grad(u)
    abs_res = dsl.smooth_abs(res, eps=eps)
    norm_gu = dsl.smooth_norm(grad_u, eps=eps)
    uref = sp.Float(float(u_ref))
    hv = dsl._to_sympy(h)
    half_h = sp.Rational(1, 2) * hv

    if abs(beta - 1.0) < 1e-12:
        nu_dc = sp.Float(float(c_yz)) * (abs_res / norm_gu) * half_h
    elif abs(beta - 2.0) < 1e-12:
        nu_dc = sp.Float(float(c_yz)) * (abs_res / uref) * (half_h ** 2)
    else:
        nu_dc = (
            sp.Float(float(c_yz))
            * (abs_res / uref)
            * ((norm_gu / uref) ** (float(beta) - 2.0))
            * (half_h ** float(beta))
        )

    if freeze:
        nu_dc = dsl.stop_grad(nu_dc)
    return nu_dc * dsl.inner(grad_u, dsl.grad(v))


def codina_crosswind_dc(
    u,
    v,
    a,
    res,
    h,
    kappa=0.0,
    c_dc: float = 0.7,
    freeze: bool = True,
    eps: float = 1e-12,
):
    """Codina anisotropic crosswind discontinuity capturing `nu_cw * inner((I - a_hat a_hat^T) grad u, grad v)`."""
    grad_u = dsl.grad(u)
    grad_v = dsl.grad(v)
    av = dsl._to_sympy(a)
    dim = av.rows

    abs_res = dsl.smooth_abs(res, eps=eps)
    norm_gu = dsl.smooth_norm(grad_u, eps=eps)
    nu_raw = sp.Float(float(c_dc)) * sp.Rational(1, 2) * dsl._to_sympy(h) * (abs_res / norm_gu) - dsl._to_sympy(kappa)
    nu_cw = dsl.pos_part(nu_raw, eps=eps)

    a_norm2 = dsl.dot(av, av) + sp.Float(float(eps) ** 2)
    P_perp = dsl.Identity(dim) - (dsl.outer(av, av) / a_norm2)
    if freeze:
        nu_cw = dsl.stop_grad(nu_cw)
        P_perp = dsl.stop_grad(P_perp)
    return nu_cw * dsl.inner(dsl.dot(P_perp, grad_u), grad_v)


def cip_gradient_jump(
    u,
    v,
    mesh: dsl.Mesh,
    a=None,
    gamma: float = 0.05,
    eps: float = 1e-12,
):
    """Continuous Interior Penalty (CIP) edge-gradient jump integrand (multiply by `dsl.dS`).

    Emits `gamma * |a| * h_F^2 * inner(jump(grad(u)), jump(grad(v)))` using `FacetDiameter(mesh)`.
    """
    h_f = dsl.FacetDiameter(mesh)
    scale = sp.Float(float(gamma)) * (h_f * h_f)
    if a is not None:
        scale = scale * dsl.stop_grad(dsl.smooth_norm(a, eps=eps))
    return scale * dsl.inner(dsl.jump(dsl.grad(u)), dsl.jump(dsl.grad(v)))


# ---------------------------------------------------------------------------
# Incompressible Stokes & Navier-Stokes: ASGS / PSPG / SUPG / OSS / DSS
# ---------------------------------------------------------------------------

def tau_vms_fluid(
    u_conv,
    rho,
    mu,
    h,
    dt=None,
    c1: float = 8.0,
    c2: float = 2.0,
    freeze: bool = True,
    eps: float = 1e-12,
) -> Tuple[sp.Expr, sp.Expr]:
    """Kratos-consistent VMS stabilization parameters `(tau_1, tau_2)` matching `DVMS` (`d_vms.cpp:704-706`)."""
    u_norm = dsl.smooth_norm(u_conv, eps=eps)
    rh = dsl._to_sympy(rho)
    mv = dsl._to_sympy(mu)
    hv = dsl._to_sympy(h)
    ep = sp.Float(float(eps))

    inv_tau1 = sp.Float(float(c1)) * mv / (hv * hv + ep * ep) + rh * sp.Float(float(c2)) * u_norm / (hv + ep)
    if dt is not None:
        inv_tau1 = inv_tau1 + rh / (dsl._to_sympy(dt) + ep)
    tau1 = sp.S.One / (inv_tau1 + ep)
    tau2 = mv + rh * sp.Float(float(c2) / float(c1)) * u_norm * hv
    if freeze:
        tau1 = dsl.stop_grad(tau1)
        tau2 = dsl.stop_grad(tau2)
    return tau1, tau2


def _navier_stokes_vms_core(
    u,
    p,
    v,
    q,
    rho,
    mu,
    f,
    mesh: dsl.Mesh,
    u_conv=None,
    dt=None,
    u_n=None,
    proj_u=None,
    proj_p=None,
    u_ss_old=None,
    use_metric: bool = False,
    include_laplacian: bool = False,
    include_grad_div: bool = True,
    c1: float = 8.0,
    c2: float = 2.0,
    freeze_tau: bool = True,
    convective: bool = True,
    eps: float = 1e-12,
):
    rh = dsl._to_sympy(rho)
    mv = dsl._to_sympy(mu)
    fv = dsl._to_sympy(f)
    u_c = u if u_conv is None else u_conv
    if convective:
        h = streamline_length(u_c, mesh, eps=eps) if use_metric else dsl.CellDiameter(mesh)
    else:
        h = metric_cell_length(mesh, eps=eps) if use_metric else dsl.CellDiameter(mesh)

    tau1, tau2 = tau_vms_fluid(
        u_c if convective else dsl.as_vector([0.0] * mesh.dim),
        rho=rh,
        mu=mv,
        h=h,
        dt=dt,
        c1=c1,
        c2=c2,
        freeze=freeze_tau,
        eps=eps,
    )

    # Galerkin weak form:
    #   int [ rho*(u - u_n)/dt . v + rho*(u_c . grad u) . v + 2*mu*sym(grad u):sym(grad v)
    #         - p*div(v) + q*div(u) - f . v ] dx
    eps_u = dsl.sym(dsl.grad(u))
    eps_v = dsl.sym(dsl.grad(v))
    gal = 2.0 * mv * dsl.inner(eps_u, eps_v) - p * dsl.div(v) + q * dsl.div(u) - dsl.inner(fv, v)
    if convective:
        gal = gal + rh * dsl.inner(dsl.dot(dsl.grad(u), u_c), v)
    if dt is not None and u_n is not None:
        gal = gal + (rh / dsl._to_sympy(dt)) * dsl.inner(u - u_n, v)

    # Strong momentum residual R_m(u, p) = rho*(u - u_n)/dt + rho*(u_c.grad u) - mu*laplacian(u) + grad(p) - f
    R_m = dsl.grad(p) - fv
    if convective:
        R_m = R_m + rh * dsl.dot(dsl.grad(u), u_c)
    if dt is not None and u_n is not None:
        R_m = R_m + (rh / dsl._to_sympy(dt)) * (u - u_n)
    if include_laplacian:
        R_m = R_m - mv * dsl.laplacian(u)
    if proj_u is not None:
        R_m = R_m - dsl._to_sympy(proj_u)

    # Velocity subscale u_ss (sign convention matching Kratos DVMS: u_ss = tau_1 * (-R_m + rho/dt * u_ss_old))
    if u_ss_old is not None and dt is not None:
        u_ss = tau1 * (-R_m + (rh / dsl._to_sympy(dt)) * dsl._to_sympy(u_ss_old))
    else:
        u_ss = -tau1 * R_m

    # VMS test operator L*(v, q) applied to u_ss:
    #   + (rho*(u_c.grad v) + grad(q)) . (-u_ss)   [PSPG + SUPG]
    L_star = dsl.grad(q)
    if convective:
        L_star = L_star + rh * dsl.dot(dsl.grad(v), u_c)
    stab = -dsl.inner(L_star, u_ss)

    # Dynamic subscale time derivative contribution: (rho/dt) * v . (u_ss - u_ss_old)
    if u_ss_old is not None and dt is not None:
        stab = stab + (rh / dsl._to_sympy(dt)) * dsl.inner(v, u_ss - dsl._to_sympy(u_ss_old))

    # Continuity subscale / grad-div stabilization: tau_2 * div(v) * (div(u) - proj_p)
    if include_grad_div:
        div_res = dsl.div(u) if proj_p is None else (dsl.div(u) - dsl._to_sympy(proj_p))
        stab = stab + tau2 * dsl.div(v) * div_res

    return gal + stab, u_ss


def navier_stokes_asgs(
    u,
    p,
    v,
    q,
    rho,
    mu,
    f,
    mesh: dsl.Mesh,
    u_conv=None,
    dt=None,
    u_n=None,
    proj_u=None,
    proj_p=None,
    use_metric: bool = False,
    include_laplacian: bool = False,
    include_grad_div: bool = True,
    c1: float = 8.0,
    c2: float = 2.0,
    freeze_tau: bool = True,
    convective: bool = True,
    eps: float = 1e-12,
):
    """Quasi-static ASGS / OSS stabilized Stokes or Navier-Stokes integrand (multiply by `dsl.dx`)."""
    integrand, _ = _navier_stokes_vms_core(
        u=u, p=p, v=v, q=q, rho=rho, mu=mu, f=f, mesh=mesh,
        u_conv=u_conv, dt=dt, u_n=u_n, proj_u=proj_u, proj_p=proj_p, u_ss_old=None,
        use_metric=use_metric, include_laplacian=include_laplacian,
        include_grad_div=include_grad_div, c1=c1, c2=c2,
        freeze_tau=freeze_tau, convective=convective, eps=eps,
    )
    return integrand


def navier_stokes_dss(
    u,
    p,
    v,
    q,
    rho,
    mu,
    f,
    mesh: dsl.Mesh,
    dt,
    u_n,
    u_ss_old: dsl.GaussPointState,
    u_conv=None,
    proj_u=None,
    proj_p=None,
    use_metric: bool = False,
    include_laplacian: bool = False,
    include_grad_div: bool = True,
    c1: float = 8.0,
    c2: float = 2.0,
    freeze_tau: bool = True,
    convective: bool = True,
    eps: float = 1e-12,
):
    """Dynamic Subgrid-Scale (DSS) VMS Navier-Stokes builder matching Kratos `DVMS`.

    Returns `(integrand, gp_state_updates)` where `gp_state_updates = {u_ss_old: u_ss_new}`
    can be passed directly to `SandboxForm(integrand * dsl.dx, ..., gp_state_updates=gp_state_updates)`.
    """
    integrand, u_ss_new = _navier_stokes_vms_core(
        u=u, p=p, v=v, q=q, rho=rho, mu=mu, f=f, mesh=mesh,
        u_conv=u_conv, dt=dt, u_n=u_n, proj_u=proj_u, proj_p=proj_p, u_ss_old=u_ss_old,
        use_metric=use_metric, include_laplacian=include_laplacian,
        include_grad_div=include_grad_div, c1=c1, c2=c2,
        freeze_tau=freeze_tau, convective=convective, eps=eps,
    )
    return integrand, {u_ss_old: u_ss_new}


# ---------------------------------------------------------------------------
# Nearly Incompressible Solids (FIC / PPP / B-bar) & Multiphysics (Biot / Helmholtz)
# ---------------------------------------------------------------------------

def mixed_up_elasticity_stabilized(
    u,
    p,
    v,
    q,
    mu,
    lam,
    f,
    mesh: dsl.Mesh,
    alpha_stab: float = 1.0,
    method: str = "fic",
    p_proj=None,
    use_metric: bool = False,
    eps: float = 1e-12,
):
    """Locking-free mixed u-p small-strain linear elasticity (2D plane strain & 3D).

    Uses the symmetric Lamé pressure split `sigma = 2*mu*sym(grad u) + p*I` with `p = lam*div(u)`,
    which remains uniformly well-posed as `nu -> 0.5` (`1/lam -> 0`):
      - `method="fic"` (equal-order P1-P1 / Q1-Q1): `-tau_p * inner(grad(p), grad(q))`, `tau_p = alpha * h^2 / (2*mu)`
      - `method="ppp"` (OSS / Polynomial Pressure Projection): `-(alpha / (2*mu)) * (p - p_proj) * q`
      - `method="bbar"` (e.g. Q1-P0 with `DG0` pressure or Taylor-Hood): zero pressure stabilization needed.
    """
    mv = dsl._to_sympy(mu)
    lm = dsl._to_sympy(lam)
    fv = dsl._to_sympy(f)

    eps_u = dsl.sym(dsl.grad(u))
    eps_v = dsl.sym(dsl.grad(v))
    gal = (
        2.0 * mv * dsl.inner(eps_u, eps_v)
        + p * dsl.div(v)
        - dsl.inner(fv, v)
        + q * dsl.div(u)
        - (sp.S.One / lm) * p * q
    )

    mlow = method.lower()
    if mlow == "fic":
        h = metric_cell_length(mesh, eps=eps) if use_metric else dsl.CellDiameter(mesh)
        tau_p = sp.Float(float(alpha_stab)) * (h * h) / (sp.Float(2.0) * mv)
        return gal - tau_p * dsl.inner(dsl.grad(p), dsl.grad(q))
    if mlow in ("ppp", "oss"):
        if p_proj is None:
            raise ValueError("method='ppp'/'oss' requires `p_proj` (projected pressure coefficient).")
        return gal - (sp.Float(float(alpha_stab)) / (sp.Float(2.0) * mv)) * (p - dsl._to_sympy(p_proj)) * q
    if mlow in ("bbar", "none"):
        return gal
    raise ValueError(f"Unknown mixed_up_elasticity_stabilized method '{method}'. Use 'fic', 'ppp', or 'bbar'.")


def biot_consolidation_stabilized(
    u,
    p,
    v,
    q,
    mu,
    lam,
    alpha_biot,
    k_perm,
    M_inv,
    dt,
    u_n,
    p_n,
    mesh: dsl.Mesh,
    f=None,
    s_src=None,
    beta_stab: float = 0.25,
):
    """Equal-order stabilized Biot consolidation (backward Euler) safe in the undrained limit `k -> 0, dt -> 0`."""
    mv = dsl._to_sympy(mu)
    lm = dsl._to_sympy(lam)
    ab = dsl._to_sympy(alpha_biot)
    kp = dsl._to_sympy(k_perm)
    mi = dsl._to_sympy(M_inv)
    dtv = dsl._to_sympy(dt)
    h = dsl.CellDiameter(mesh)

    eps_u = dsl.sym(dsl.grad(u))
    eps_v = dsl.sym(dsl.grad(v))
    # Momentum balance: div(sigma_eff - alpha*p*I) + f = 0
    F_u = 2.0 * mv * dsl.inner(eps_u, eps_v) + lm * dsl.div(u) * dsl.div(v) - ab * p * dsl.div(v)
    if f is not None:
        F_u = F_u - dsl.inner(dsl._to_sympy(f), v)

    # Mass conservation (multiplied by dt for symmetric scaling):
    #   (1/M)*(p - p_n)*q + alpha*div(u - u_n)*q + dt*k*grad(p).grad(q) - dt*s*q = 0
    F_p = (
        mi * (p - dsl._to_sympy(p_n)) * q
        + ab * dsl.div(u - u_n) * q
        + dtv * kp * dsl.inner(dsl.grad(p), dsl.grad(q))
    )
    if s_src is not None:
        F_p = F_p - dtv * dsl._to_sympy(s_src) * q

    # Undrained-limit pressure-gradient stabilization (Rodrigo et al. / Berger et al.)
    tau_biot = sp.Float(float(beta_stab)) * (h * h) / (sp.Float(4.0) * (lm + sp.Float(2.0) * mv))
    F_stab = tau_biot * dsl.inner(dsl.grad(p - dsl._to_sympy(p_n)), dsl.grad(q))
    return F_u + F_p + F_stab


def helmholtz_gls(
    u,
    v,
    k_wave,
    f,
    mesh: dsl.Mesh,
    tau=None,
    c_gls: float = 1.0 / 12.0,
    freeze: bool = True,
):
    """GLS-stabilized Helmholtz integrand `inner(grad u, grad v) - k^2 * inner(u, v) - f*v + tau * L(v) * R(u)`."""
    kw = dsl._to_sympy(k_wave)
    fv = dsl._to_sympy(f)
    h = dsl.CellDiameter(mesh)
    if tau is None:
        tau_expr = sp.Float(float(c_gls)) * (h * h)
    else:
        tau_expr = dsl._to_sympy(tau)
    if freeze:
        tau_expr = dsl.stop_grad(tau_expr)

    gal = dsl.inner(dsl.grad(u), dsl.grad(v)) - (kw * kw) * dsl.inner(u, v) - dsl.inner(fv, v)
    res = -dsl.laplacian(u) - (kw * kw) * dsl._to_sympy(u) - fv
    L_v = -dsl.laplacian(v) - (kw * kw) * dsl._to_sympy(v)
    return gal + tau_expr * dsl.inner(res, L_v)


# ---------------------------------------------------------------------------
# Orthogonal Subgrid Scales (OSS): Lumped-Mass Nodal L2 Projection Process
# ---------------------------------------------------------------------------

class L2ProjectionProcess:
    """Fast O(N) lumped-mass nodal L2 projection writing `Pi_h(expr)` into a non-historical nodal variable.

    Compiles two lightweight pure-BSD C99 residual kernels (lumped mass `m_I = int N_I dx` and
    projection RHS `b_I = int expr * N_I dx`) via `SandboxForm` so quadrature evaluation runs
    at native C99 speed with zero core changes and supports all 20 Kratos geometries.

    Example:
        >>> proj_proc = L2ProjectionProcess(
        ...     model_part=mp, mesh=mesh, expr=R_mom_expr, target_var=KM.BODY_FORCE,
        ...     variables={up: (KM.VELOCITY, KM.PRESSURE)}, constants={...},
        ... )
        >>> proj_proc.Execute()  # updates node.SetValue(KM.BODY_FORCE, ...)
    """

    def __init__(
        self,
        model_part,
        mesh: dsl.Mesh,
        expr,
        target_var,
        variables: Optional[Dict[Any, Any]] = None,
        constants: Optional[Dict[Any, Any]] = None,
        properties=None,
        metadata: Optional[Dict[str, Any]] = None,
        cache_dir=None,
        name: str = "l2_proj",
    ):
        from .forms import SandboxForm
        from .native_backend import _split_kratos_var_components

        self.model_part = model_part
        self.mesh = mesh
        self.target_var = target_var
        self.properties = properties

        e = dsl._to_sympy(expr)
        if isinstance(e, sp.MatrixBase) and e.cols == 1:
            self.value_size = int(e.rows)
            shape = (self.value_size,)
        else:
            self.value_size = 1
            shape = ()

        V_proj = dsl.FunctionSpace(mesh, shape=shape)
        self._dummy_u = dsl.Coefficient(V_proj, name=f"_{name}_u")
        v_proj = dsl.TestFunction(V_proj, name=f"_{name}_v")

        # Scalar lumped mass form: int 1 * v_s dx
        V_s = dsl.FunctionSpace(mesh)
        u_s = dsl.Coefficient(V_s, name=f"_{name}_ms_u")
        v_s = dsl.TestFunction(V_s, name=f"_{name}_ms_v")
        # Include 0*u_s so dummy unknown is registered cleanly
        F_mass = (sp.S.One + sp.Float(0.0) * u_s) * v_s * dsl.dx

        # RHS projection form: int (-expr . v) dx so Kratos RHS = -F = +int (expr . v) dx
        # Add 0 * inner(dummy_u, v_proj) so dummy_u is present in F.coefficients()
        F_rhs = (-dsl.inner(e, v_proj) + sp.Float(0.0) * dsl.inner(self._dummy_u, v_proj)) * dsl.dx

        # Reuse any existing historical scalar variable on model_part for dummy_u's binding (never read!)
        dummy_kvar = self._pick_dummy_var(variables or {}, target_var)
        mass_vars = {u_s: dummy_kvar}
        rhs_vars = dict(variables or {})
        rhs_vars[self._dummy_u] = [dummy_kvar] * self.value_size if self.value_size > 1 else dummy_kvar

        self._mass_form = SandboxForm(
            F_mass, unknown=u_s, variables=mass_vars, metadata=metadata,
            cache_dir=cache_dir, name=f"{name}_lumped_mass",
        )
        self._rhs_form = SandboxForm(
            F_rhs, unknown=self._dummy_u, variables=rhs_vars, constants=constants,
            metadata=metadata, cache_dir=cache_dir, name=f"{name}_rhs",
        )
        self._mass_form.compile(data_communicator=model_part.GetCommunicator().GetDataCommunicator())
        self._rhs_form.compile(data_communicator=model_part.GetCommunicator().GetDataCommunicator())

        self._comp_vars = _split_kratos_var_components(target_var, self.value_size, is_complex=False)
        self._is_array3 = self.value_size > 1 and not isinstance(target_var, (list, tuple))
        self._lumped_mass: Optional[Dict[int, float]] = None

    @staticmethod
    def _pick_dummy_var(variables: Dict[Any, Any], target_var):
        for entry in variables.values():
            raw = entry
            if isinstance(raw, tuple) and len(raw) >= 2:
                raw = raw[1] if isinstance(raw[0], str) else raw[0]
            if isinstance(raw, (list, tuple)):
                raw = raw[0]
            if raw is not None:
                vname = raw.Name()
                if KM.KratosGlobals.HasVariable(f"{vname}_X"):
                    return KM.KratosGlobals.GetVariable(f"{vname}_X")
                return raw
        raw = target_var[0] if isinstance(target_var, (list, tuple)) else target_var
        if raw is not None:
            vname = raw.Name()
            if KM.KratosGlobals.HasVariable(f"{vname}_X"):
                return KM.KratosGlobals.GetVariable(f"{vname}_X")
        return raw

    def _assemble_nodal_vector(self, form, n_comp: int) -> Dict[int, np.ndarray]:
        import KratosMultiphysics.SandboxApplication as Sandbox

        mp = self.model_part
        pi = mp.ProcessInfo
        accum: Dict[int, np.ndarray] = {nd.Id: np.zeros(n_comp, dtype=np.float64) for nd in mp.Nodes}
        rhs_vec = KM.Vector()

        # Temporarily swap SANDBOX_KERNEL_ID on element properties, evaluate RHS, then restore
        prop_saved: Dict[int, Tuple[Any, int, str]] = {}
        try:
            for elem in mp.Elements:
                pr = elem.Properties
                if pr.Id not in prop_saved:
                    old_id = pr.GetValue(Sandbox.SANDBOX_KERNEL_ID) if pr.Has(Sandbox.SANDBOX_KERNEL_ID) else -1
                    old_key = pr.GetValue(Sandbox.SANDBOX_KERNEL_KEY) if pr.Has(Sandbox.SANDBOX_KERNEL_KEY) else ""
                    prop_saved[pr.Id] = (pr, old_id, old_key)
                    pr.SetValue(Sandbox.SANDBOX_KERNEL_ID, form.kernel_id)
                    pr.SetValue(Sandbox.SANDBOX_KERNEL_KEY, form.bundle.key)
                elem.Initialize(pi)
                elem.CalculateRightHandSide(rhs_vec, pi)
                geom = elem.GetGeometry()
                for a in range(len(geom)):
                    nid = geom[a].Id
                    for c in range(n_comp):
                        accum[nid][c] += rhs_vec[a * n_comp + c]
        finally:
            for pr, old_id, old_key in prop_saved.values():
                if old_id >= 0:
                    pr.SetValue(Sandbox.SANDBOX_KERNEL_ID, old_id)
                    pr.SetValue(Sandbox.SANDBOX_KERNEL_KEY, old_key)
            for elem in mp.Elements:
                elem.Initialize(pi)

        return accum

    def Execute(self, recompute_mass: bool = False) -> None:
        """Compute lumped-mass nodal L2 projection and store on `node.SetValue(target_var, ...)`."""
        if self._lumped_mass is None or recompute_mass:
            m_dict = self._assemble_nodal_vector(self._mass_form, 1)
            # Kratos RHS = -F = -int N_I dx, so take abs(m_I)
            self._lumped_mass = {nid: abs(float(v[0])) for nid, v in m_dict.items()}

        rhs_dict = self._assemble_nodal_vector(self._rhs_form, self.value_size)
        for nd in self.model_part.Nodes:
            m_i = self._lumped_mass.get(nd.Id, 0.0)
            vals = rhs_dict[nd.Id] / m_i if m_i > 1e-30 else np.zeros(self.value_size, dtype=np.float64)
            if self.value_size == 1:
                nd.SetValue(self.target_var, float(vals[0]))
            elif self._is_array3:
                arr = KM.Array3([0.0, 0.0, 0.0])
                for c in range(min(3, self.value_size)):
                    arr[c] = float(vals[c])
                nd.SetValue(self.target_var, arr)
            else:
                for cv, val in zip(self._comp_vars, vals):
                    nd.SetValue(cv, float(val))
