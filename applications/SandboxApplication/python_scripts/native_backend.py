"""Pure BSD-3-Clause pointwise variational compiler backend for SandboxApplication.

Compiles `dsl.Form` objects (zero UFL, zero FFCx, zero Basix) into optimized C99
shared libraries adhering to the `SandboxTabulateTensorFloat64` ABI.

Key design:
- Differentiates symbolically at the *pointwise* level `(u, grad u; v, grad v)` once per
  integral, yielding compact CSE-optimized flux/source `(r0, r1)` and tangent
  `(K00, K01, K10, K11)` kernels independent of element node count or quadrature order.
- Emits a tight C99 quadrature loop using native Kratos-ordered reference shape tables
  (`reference_elements.py`), Nanson's formula for `ds(tag)` exterior facets + `FacetNormal`,
  and exact `CellDiameter`.
- Supports all 8 Kratos geometries (P1/P2/Q1/Q2), scalar/vector/equal-order mixed and
  mixed-order Taylor-Hood spaces, current/previous buffer steps, non-historical nodal data,
  `Properties`/`ProcessInfo`/literal constants, pre-SymPy SHA-256 caching, and `export_cpp`.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import sympy as sp

import KratosMultiphysics as KM
import KratosMultiphysics.SandboxApplication as Sandbox

from .compile_cache import (
    SandboxCompileError,
    _ensure_secure_cache_dir,
    _touch_best_effort,
    _verify_cached_so,
    compile_c_library,
    get_default_cache_dir,
    is_aot_only,
)
from .dsl import (
    Coefficient,
    Constant,
    Form,
    GaussPointState,
    Integral,
    SubSpaceSpec,
    TestFunction,
    TrialFunction,
    _CL_CALL_SPECS,
    _ConstitutiveStressComp,
    _SYMBOL_OWNER_MAP,
    _canonicalize_cl_expr,
    _collect_expr_free_symbols,
    _to_sympy,
    unwrap_stop_grad,
)
from .geometry_maps import GeometryMapSpec
from .reference_elements import (
    evaluate_piola_basis,
    evaluate_shape_function_hessians,
    evaluate_shape_functions,
    make_cell_quadrature,
    make_facet_quadrature_tables,
    make_interior_facet_quadrature_tables,
)

_STANDARD_TIME_DERIVATIVES = {
    "DISPLACEMENT": ("VELOCITY", "ACCELERATION"),
    "ROTATION": ("ANGULAR_VELOCITY", "ANGULAR_ACCELERATION"),
    "VELOCITY": ("ACCELERATION", None),
}


def _infer_derivative_kratos_var(scalar_var, order: int):
    """Safely infer the 1st or 2nd Kratos time-derivative DoubleVariable (or None if unregistered)."""
    if scalar_var is None:
        return None
    name = scalar_var.Name()
    comp_suffix = ""
    base = name
    for suf in ("_X", "_Y", "_Z"):
        if name.endswith(suf):
            base = name[: -len(suf)]
            comp_suffix = suf
            break
    cand = None
    if base in _STANDARD_TIME_DERIVATIVES:
        d_base = _STANDARD_TIME_DERIVATIVES[base][order - 1]
        if d_base is not None:
            cand = f"{d_base}{comp_suffix}"
    else:
        dt_suf = "_DT" if order == 1 else "_DT2"
        cand = f"{base}{dt_suf}{comp_suffix}" if comp_suffix else f"{name}{dt_suf}"
    if cand and KM.KratosGlobals.HasVariable(cand):
        return KM.KratosGlobals.GetVariable(cand)
    return None


def _resolve_block_derivative_vars(
    u_blocks: Sequence[SubSpaceSpec],
    per_block_u_vars: Sequence[Any],
    user_spec: Any,
    order: int,
) -> List[List[Any]]:
    """Return per-block list of scalar Kratos DoubleVariables (or None) for 1st/2nd time derivatives."""
    if user_spec is not None:
        per_blk_raw = [user_spec] if len(u_blocks) == 1 else list(user_spec)
        if len(per_blk_raw) != len(u_blocks):
            raise ValueError(
                f"Expected {len(u_blocks)} derivative variables for order {order}, got {len(per_blk_raw)}."
            )
        out: List[List[Any]] = []
        for blk, raw_v in zip(u_blocks, per_blk_raw):
            if raw_v is None:
                out.append([None] * blk.dofs_per_node)
            else:
                out.append(_split_kratos_var_components(raw_v, blk.dofs_per_node, is_complex=False))
        return out

    out = []
    for blk, u_kvar in zip(u_blocks, per_block_u_vars):
        u_comps = _split_kratos_var_components(u_kvar, blk.dofs_per_node, is_complex=False)
        out.append([_infer_derivative_kratos_var(cv, order) for cv in u_comps])
    return out


def _find_trial_function(form: Form) -> Optional[TrialFunction]:
    """Return the unique TrialFunction in `form`, or None if residual-style."""
    found: Dict[int, TrialFunction] = {}
    for itg in form.integrals():
        if hasattr(itg.integrand, "free_symbols"):
            for sym in itg.integrand.free_symbols:
                owner = _SYMBOL_OWNER_MAP.get(sym)
                if isinstance(owner, TrialFunction):
                    found[owner.count()] = owner
    if len(found) > 1:
        raise ValueError(f"Expected at most 1 TrialFunction in matrix form, found {len(found)}.")
    return next(iter(found.values())) if found else None


def _split_kratos_var_components(kratos_var, n_comp: int, is_complex: bool = False) -> List[Any]:
    if is_complex:
        if not isinstance(kratos_var, (list, tuple)) or len(kratos_var) != 2:
            raise ValueError(
                f"Complex128 variable binding must be a 2-tuple (real_var, imag_var), got {kratos_var!r}."
            )
        re_comps = _split_kratos_var_components(kratos_var[0], n_comp, is_complex=False)
        im_comps = _split_kratos_var_components(kratos_var[1], n_comp, is_complex=False)
        interleaved: List[Any] = []
        for rv, iv in zip(re_comps, im_comps):
            interleaved.append(rv)
            interleaved.append(iv)
        return interleaved
    if n_comp == 1:
        return [kratos_var]
    if isinstance(kratos_var, (list, tuple)):
        if len(kratos_var) != n_comp:
            raise ValueError(f"Expected {n_comp} component variables, got {len(kratos_var)}.")
        return list(kratos_var)
    base_name = kratos_var.Name()
    comps = []
    for s in ("X", "Y", "Z")[:n_comp]:
        cname = f"{base_name}_{s}"
        if not KM.KratosGlobals.HasVariable(cname):
            raise ValueError(f"Kratos variable '{base_name}' has no component '{cname}'.")
        comps.append(KM.KratosGlobals.GetVariable(cname))
    return comps


def _parse_var_spec(var_entry) -> Tuple[Any, Any, int]:
    if isinstance(var_entry, tuple) and len(var_entry) >= 2:
        first = var_entry[0]
        if isinstance(first, str):
            tag = first.lower()
            if tag in ("historical", "solution_step"):
                step = int(var_entry[2]) if len(var_entry) >= 3 else 0
                return Sandbox.SandboxCoeffSource.NodalHistorical, var_entry[1], step
            if tag in ("non_historical", "nodal_data", "data"):
                return Sandbox.SandboxCoeffSource.NodalNonHistorical, var_entry[1], 0
            raise ValueError(f"Unknown variable source tag '{first}'.")
        if isinstance(var_entry[1], int):
            return Sandbox.SandboxCoeffSource.NodalHistorical, var_entry[0], int(var_entry[1])
    return Sandbox.SandboxCoeffSource.NodalHistorical, var_entry, 0


def _build_coeff_binding(
    coeff: Coefficient,
    var_entry,
    w_offset: int,
    is_complex: bool = False,
) -> Tuple[Sandbox.SandboxCoeffBinding, Dict[str, Any], int]:
    blocks = coeff.space.blocks
    source, raw_vars, step = _parse_var_spec(var_entry)
    if len(blocks) == 1:
        per_block_vars = [raw_vars]
    else:
        if not isinstance(raw_vars, (list, tuple)) or len(raw_vars) != len(blocks):
            raise ValueError(
                f"Mixed coefficient requires a tuple/list of {len(blocks)} Kratos variables, got {raw_vars!r}."
            )
        per_block_vars = list(raw_vars)

    binding = Sandbox.SandboxCoeffBinding()
    binding.source = source
    binding.buffer_step = step
    binding.w_offset = w_offset
    binding.apply_dof_transform = any(b.needs_dof_transform for b in blocks)

    meta_blocks = []
    total = 0
    for blk, kvar in zip(blocks, per_block_vars):
        n_dofs_per_node = blk.dofs_per_node
        comp_vars = _split_kratos_var_components(kvar, n_dofs_per_node, is_complex=is_complex)
        cb = Sandbox.SandboxCoeffBlock()
        for cv in comp_vars:
            cb.add_variable(cv)
        cb.basix_to_kratos = list(blk.kratos_nodes)
        binding.add_block(cb)
        meta_blocks.append({
            "scalar_vars": [cv.Name() for cv in comp_vars],
            "basix_to_kratos": list(blk.kratos_nodes),
        })
        total += blk.num_nodes * len(comp_vars)

    meta = {
        "source": "NodalHistorical" if source == Sandbox.SandboxCoeffSource.NodalHistorical else "NodalNonHistorical",
        "buffer_step": int(step),
        "w_offset": int(w_offset),
        "apply_dof_transform": bool(binding.apply_dof_transform),
        "blocks": meta_blocks,
    }
    return binding, meta, w_offset + total


def _build_const_binding(
    const: Constant,
    const_entry,
    c_offset: int,
    is_complex: bool = False,
) -> Tuple[Sandbox.SandboxConstBinding, Dict[str, Any], int]:
    size = const.size
    binding = Sandbox.SandboxConstBinding()
    binding.c_offset = c_offset

    if is_complex:
        if isinstance(const_entry, (int, float, complex)):
            if size != 1:
                raise ValueError(f"Scalar literal provided for constant of shape {const.shape}.")
            z = complex(const_entry)
            binding.source = Sandbox.SandboxConstSource.Literal
            binding.size = 2
            binding.literal_values = [float(z.real), float(z.imag)]
            meta = {
                "source": "Literal", "value_type": "Complex", "var_name": "",
                "c_offset": int(c_offset), "size": 2, "literal_values": [float(z.real), float(z.imag)],
            }
            return binding, meta, c_offset + 2
        if isinstance(const_entry, (list, tuple)) and not (
            len(const_entry) == 2 and isinstance(const_entry[0], str)
        ):
            flat: List[float] = []
            for x in const_entry:
                z = complex(x)
                flat.extend([float(z.real), float(z.imag)])
            if len(flat) != 2 * size:
                raise ValueError(f"Complex literal length {len(const_entry)} != constant size {size}.")
            binding.source = Sandbox.SandboxConstSource.Literal
            binding.size = 2 * size
            binding.literal_values = flat
            meta = {
                "source": "Literal", "value_type": "ComplexVector", "var_name": "",
                "c_offset": int(c_offset), "size": 2 * size, "literal_values": flat,
            }
            return binding, meta, c_offset + 2 * size
        raise ValueError(
            f"Unsupported complex128 constant binding {const_entry!r}. Expected a complex/real literal or sequence."
        )

    if isinstance(const_entry, (int, float)):
        if size != 1:
            raise ValueError(f"Scalar literal provided for constant of shape {const.shape}.")
        binding.source = Sandbox.SandboxConstSource.Literal
        binding.size = 1
        binding.literal_values = [float(const_entry)]
        meta = {
            "source": "Literal", "value_type": "Double", "var_name": "",
            "c_offset": int(c_offset), "size": 1, "literal_values": [float(const_entry)],
        }
        return binding, meta, c_offset + 1

    if isinstance(const_entry, (list, tuple)) and not (
        len(const_entry) == 2 and isinstance(const_entry[0], str)
    ):
        flat = [float(x) for x in const_entry]
        if len(flat) != size:
            raise ValueError(f"Literal length {len(flat)} != constant size {size}.")
        binding.source = Sandbox.SandboxConstSource.Literal
        binding.size = size
        binding.literal_values = flat
        meta = {
            "source": "Literal", "value_type": "Vector", "var_name": "",
            "c_offset": int(c_offset), "size": int(size), "literal_values": flat,
        }
        return binding, meta, c_offset + size

    if isinstance(const_entry, tuple) and len(const_entry) == 2 and isinstance(const_entry[0], str):
        src_name, kvar = const_entry
        src_low = src_name.lower()
        if src_low == "properties":
            binding.source = Sandbox.SandboxConstSource.Properties
            src_str = "Properties"
        elif src_low in ("processinfo", "process_info"):
            binding.source = Sandbox.SandboxConstSource.ProcessInfo
            src_str = "ProcessInfo"
        else:
            raise ValueError(f"Unknown constant source '{src_name}'. Use 'Properties' or 'ProcessInfo'.")

        if size == 1:
            binding.set_double_variable(kvar)
            vt_str = "Double"
        else:
            vtype = type(kvar).__name__
            if "Array1D" in vtype or "Array3" in vtype or size <= 3:
                try:
                    binding.set_array3_variable(kvar, size)
                    vt_str = "Array3"
                except TypeError:
                    binding.set_vector_variable(kvar, size)
                    vt_str = "Vector"
            else:
                binding.set_vector_variable(kvar, size)
                vt_str = "Vector"

        meta = {
            "source": src_str, "value_type": vt_str, "var_name": kvar.Name(),
            "c_offset": int(c_offset), "size": int(size), "literal_values": [],
        }
        return binding, meta, c_offset + size

    raise ValueError(
        f"Unsupported constant binding {const_entry!r}. Expected ('Properties', VAR), "
        f"('ProcessInfo', VAR), or a numeric literal."
    )


def _format_c_array_1d(vals: np.ndarray) -> str:
    return "{" + ", ".join(f"{float(v):.17g}" for v in vals) + "}"


def _format_c_array_2d(arr: np.ndarray) -> str:
    return "{" + ",\n    ".join(_format_c_array_1d(row) for row in arr) + "}"


def _format_c_array_3d(arr: np.ndarray) -> str:
    return "{\n    " + ",\n    ".join(_format_c_array_2d(mat) for mat in arr) + "\n  }"


def _format_c_array_4d(arr: np.ndarray) -> str:
    return "{\n  " + ",\n  ".join(_format_c_array_3d(blk) for blk in arr) + "\n}"


def _format_c_array_5d(arr: np.ndarray) -> str:
    return "{\n" + ",\n".join(_format_c_array_4d(blk) for blk in arr) + "\n}"


def _emit_jacobian_and_grad_c(
    gdim: int,
    tdim: int,
    nn_geom: int,
    dn_expr: str,
    coord_ptr: str = "coordinate_dofs",
    sfx: str = "",
) -> List[str]:
    """Emit C99 code computing J[gdim][tdim], detJ, inv_det, and iJT[gdim][tdim] = J (J^T J)^{-1}.

    For full-dimensional cells (`tdim == gdim`), `detJ = det(J)` and `iJT = J^{-T}`.
    For embedded manifolds (`tdim < gdim`, i.e., 1D curves in 2D/3D and 2D surfaces in 3D),
    `detJ = sqrt(det(J^T J))` is the exact curve/surface measure element and `iJT = J (J^T J)^{-1}`
    maps reference derivatives directly to tangential physical gradients in R^gdim.
    """
    lines: List[str] = []
    if tdim == 1:
        lines.append(f"    double J{sfx}[{gdim}][1] = {{{{0}}}};")
        lines.append(f"    for (int a = 0; a < {nn_geom}; ++a) {{")
        lines.append(f"      const double d0 = {dn_expr}[a][0];")
        for r in range(gdim):
            lines.append(f"      J{sfx}[{r}][0] += {coord_ptr}[3 * a + {r}] * d0;")
        lines.append("    }")
        g00_terms = " + ".join(f"J{sfx}[{r}][0]*J{sfx}[{r}][0]" for r in range(gdim))
        lines.extend([
            f"    const double g00{sfx} = {g00_terms};",
            f"    const double detJ{sfx} = sqrt(g00{sfx});",
            f"    const double inv_det{sfx} = 1.0 / detJ{sfx};",
            f"    const double inv_g00{sfx} = 1.0 / g00{sfx};",
        ])
        ijt_rows = ", ".join(f"{{J{sfx}[{r}][0] * inv_g00{sfx}}}" for r in range(gdim))
        lines.append(f"    const double iJT{sfx}[{gdim}][1] = {{{ijt_rows}}};")
        lines.append(f"    (void)iJT{sfx}; (void)inv_det{sfx};")
        return lines

    if tdim == 2 and gdim == 2:
        lines.extend([
            f"    double J{sfx}[2][2] = {{{{0.0, 0.0}}, {{0.0, 0.0}}}};",
            f"    for (int a = 0; a < {nn_geom}; ++a) {{",
            f"      const double xa = {coord_ptr}[3 * a + 0];",
            f"      const double ya = {coord_ptr}[3 * a + 1];",
            f"      const double d0 = {dn_expr}[a][0];",
            f"      const double d1 = {dn_expr}[a][1];",
            f"      J{sfx}[0][0] += xa * d0; J{sfx}[0][1] += xa * d1;",
            f"      J{sfx}[1][0] += ya * d0; J{sfx}[1][1] += ya * d1;",
            "    }",
            f"    const double detJ{sfx} = J{sfx}[0][0] * J{sfx}[1][1] - J{sfx}[0][1] * J{sfx}[1][0];",
            f"    const double inv_det{sfx} = 1.0 / detJ{sfx};",
            f"    const double iJT{sfx}[2][2] = {{{{ J{sfx}[1][1] * inv_det{sfx}, -J{sfx}[1][0] * inv_det{sfx} }}, {{ -J{sfx}[0][1] * inv_det{sfx}, J{sfx}[0][0] * inv_det{sfx} }}}};",
            f"    (void)iJT{sfx}; (void)inv_det{sfx};",
        ])
        return lines

    if tdim == 2 and gdim == 3:
        lines.extend([
            f"    double J{sfx}[3][2] = {{{{0}}}};",
            f"    for (int a = 0; a < {nn_geom}; ++a) {{",
            f"      const double xa = {coord_ptr}[3 * a + 0];",
            f"      const double ya = {coord_ptr}[3 * a + 1];",
            f"      const double za = {coord_ptr}[3 * a + 2];",
            f"      const double d0 = {dn_expr}[a][0];",
            f"      const double d1 = {dn_expr}[a][1];",
            f"      J{sfx}[0][0] += xa * d0; J{sfx}[0][1] += xa * d1;",
            f"      J{sfx}[1][0] += ya * d0; J{sfx}[1][1] += ya * d1;",
            f"      J{sfx}[2][0] += za * d0; J{sfx}[2][1] += za * d1;",
            "    }",
            f"    const double g00{sfx} = J{sfx}[0][0]*J{sfx}[0][0] + J{sfx}[1][0]*J{sfx}[1][0] + J{sfx}[2][0]*J{sfx}[2][0];",
            f"    const double g01{sfx} = J{sfx}[0][0]*J{sfx}[0][1] + J{sfx}[1][0]*J{sfx}[1][1] + J{sfx}[2][0]*J{sfx}[2][1];",
            f"    const double g11{sfx} = J{sfx}[0][1]*J{sfx}[0][1] + J{sfx}[1][1]*J{sfx}[1][1] + J{sfx}[2][1]*J{sfx}[2][1];",
            f"    const double det_g{sfx} = g00{sfx}*g11{sfx} - g01{sfx}*g01{sfx};",
            f"    const double detJ{sfx} = sqrt(det_g{sfx});",
            f"    const double inv_det{sfx} = 1.0 / detJ{sfx};",
            f"    const double inv_det_g{sfx} = 1.0 / det_g{sfx};",
            f"    const double ig00{sfx} = g11{sfx} * inv_det_g{sfx};",
            f"    const double ig01{sfx} = -g01{sfx} * inv_det_g{sfx};",
            f"    const double ig11{sfx} = g00{sfx} * inv_det_g{sfx};",
            f"    const double iJT{sfx}[3][2] = {{",
            f"      {{ J{sfx}[0][0]*ig00{sfx} + J{sfx}[0][1]*ig01{sfx}, J{sfx}[0][0]*ig01{sfx} + J{sfx}[0][1]*ig11{sfx} }},",
            f"      {{ J{sfx}[1][0]*ig00{sfx} + J{sfx}[1][1]*ig01{sfx}, J{sfx}[1][0]*ig01{sfx} + J{sfx}[1][1]*ig11{sfx} }},",
            f"      {{ J{sfx}[2][0]*ig00{sfx} + J{sfx}[2][1]*ig01{sfx}, J{sfx}[2][0]*ig01{sfx} + J{sfx}[2][1]*ig11{sfx} }}",
            "    };",
            f"    (void)iJT{sfx}; (void)inv_det{sfx};",
        ])
        return lines

    if tdim == 3 and gdim == 3:
        lines.extend([
            f"    double J{sfx}[3][3] = {{{{0}}}};",
            f"    for (int a = 0; a < {nn_geom}; ++a) {{",
            f"      const double xa = {coord_ptr}[3 * a + 0];",
            f"      const double ya = {coord_ptr}[3 * a + 1];",
            f"      const double za = {coord_ptr}[3 * a + 2];",
            "      for (int s = 0; s < 3; ++s) {",
            f"        const double ds = {dn_expr}[a][s];",
            f"        J{sfx}[0][s] += xa * ds; J{sfx}[1][s] += ya * ds; J{sfx}[2][s] += za * ds;",
            "      }",
            "    }",
            f"    const double c00{sfx} = J{sfx}[1][1]*J{sfx}[2][2] - J{sfx}[1][2]*J{sfx}[2][1];",
            f"    const double c01{sfx} = -(J{sfx}[1][0]*J{sfx}[2][2] - J{sfx}[1][2]*J{sfx}[2][0]);",
            f"    const double c02{sfx} = J{sfx}[1][0]*J{sfx}[2][1] - J{sfx}[1][1]*J{sfx}[2][0];",
            f"    const double c10{sfx} = -(J{sfx}[0][1]*J{sfx}[2][2] - J{sfx}[0][2]*J{sfx}[2][1]);",
            f"    const double c11{sfx} = J{sfx}[0][0]*J{sfx}[2][2] - J{sfx}[0][2]*J{sfx}[2][0];",
            f"    const double c12{sfx} = -(J{sfx}[0][0]*J{sfx}[2][1] - J{sfx}[0][1]*J{sfx}[2][0]);",
            f"    const double c20{sfx} = J{sfx}[0][1]*J{sfx}[1][2] - J{sfx}[0][2]*J{sfx}[1][1];",
            f"    const double c21{sfx} = -(J{sfx}[0][0]*J{sfx}[1][2] - J{sfx}[0][2]*J{sfx}[1][0]);",
            f"    const double c22{sfx} = J{sfx}[0][0]*J{sfx}[1][1] - J{sfx}[0][1]*J{sfx}[1][0];",
            f"    const double detJ{sfx} = J{sfx}[0][0]*c00{sfx} + J{sfx}[0][1]*c01{sfx} + J{sfx}[0][2]*c02{sfx};",
            f"    const double inv_det{sfx} = 1.0 / detJ{sfx};",
            f"    const double iJT{sfx}[3][3] = {{",
            f"      {{c00{sfx} * inv_det{sfx}, c01{sfx} * inv_det{sfx}, c02{sfx} * inv_det{sfx}}},",
            f"      {{c10{sfx} * inv_det{sfx}, c11{sfx} * inv_det{sfx}, c12{sfx} * inv_det{sfx}}},",
            f"      {{c20{sfx} * inv_det{sfx}, c21{sfx} * inv_det{sfx}, c22{sfx} * inv_det{sfx}}}",
            "    };",
            f"    (void)iJT{sfx}; (void)inv_det{sfx};",
        ])
        return lines

    raise ValueError(f"Unsupported manifold dimensions (gdim={gdim}, tdim={tdim}).")


def _emit_cell_diameter_c(
    dim: int,
    n_verts: int,
    coord_ptr: str = "coordinate_dofs",
    var_name: str = "h_cell",
) -> List[str]:
    lines = [
        f"  double {var_name} = 0.0;",
        f"  for (int va = 0; va < {n_verts}; ++va) {{",
        f"    for (int vb = va + 1; vb < {n_verts}; ++vb) {{",
        f"      const double dx0 = {coord_ptr}[3*vb + 0] - {coord_ptr}[3*va + 0];",
        f"      const double dx1 = {coord_ptr}[3*vb + 1] - {coord_ptr}[3*va + 1];",
    ]
    if dim == 3:
        lines.append(f"      const double dx2 = {coord_ptr}[3*vb + 2] - {coord_ptr}[3*va + 2];")
        lines.append("      const double d2 = dx0*dx0 + dx1*dx1 + dx2*dx2;")
    else:
        lines.append("      const double d2 = dx0*dx0 + dx1*dx1;")
    lines.extend([
        f"      if (d2 > {var_name}) {var_name} = d2;",
        "    }",
        "  }",
        f"  {var_name} = sqrt({var_name});",
    ])
    return lines


def _emit_metric_tensor_c(gdim: int, tdim: int, sfx: str = "") -> List[str]:
    """Emit symmetric covariant metric tensor `G{sfx}[gdim][gdim] = iJT{sfx} * iJT{sfx}^T`."""
    lines = [f"    double G{sfx}[{gdim}][{gdim}];"]
    for i in range(gdim):
        for j in range(i, gdim):
            terms = " + ".join(f"iJT{sfx}[{i}][{k}]*iJT{sfx}[{j}][{k}]" for k in range(tdim))
            lines.append(f"    G{sfx}[{i}][{j}] = {terms};")
            if j != i:
                lines.append(f"    G{sfx}[{j}][{i}] = G{sfx}[{i}][{j}];")
    lines.append(f"    (void)G{sfx};")
    return lines


def _emit_facet_diameter_c(
    dim: int,
    spec: GeometryMapSpec,
    coord_ptr: str = "coordinate_dofs",
    fi_var: str = "fi",
    var_name: str = "facet_diam",
) -> List[str]:
    """Emit maximum vertex-to-vertex distance among vertices of facet `fi_var`."""
    facets = spec.basix_facets_kratos_verts
    nf = len(facets)
    max_fv = max(len(f) for f in facets)
    fverts_rows = ", ".join(
        "{" + ", ".join(str(f[k] if k < len(f) else 0) for k in range(max_fv)) + "}"
        for f in facets
    )
    fvcnt_str = ", ".join(str(len(f)) for f in facets)
    lines = [
        f"  static const int FVERTS[{nf}][{max_fv}] = {{{fverts_rows}}};",
        f"  static const int FVERT_CNT[{nf}] = {{{fvcnt_str}}};",
        f"  double {var_name} = 0.0;",
        f"  const int fvc = FVERT_CNT[{fi_var}];",
        "  for (int ia = 0; ia < fvc; ++ia) {",
        f"    const int va = FVERTS[{fi_var}][ia];",
        "    for (int ib = ia + 1; ib < fvc; ++ib) {",
        f"      const int vb = FVERTS[{fi_var}][ib];",
        f"      const double dx0 = {coord_ptr}[3*vb + 0] - {coord_ptr}[3*va + 0];",
        f"      const double dx1 = {coord_ptr}[3*vb + 1] - {coord_ptr}[3*va + 1];",
    ]
    if dim == 3:
        lines.append(f"      const double dx2 = {coord_ptr}[3*vb + 2] - {coord_ptr}[3*va + 2];")
        lines.append("      const double d2 = dx0*dx0 + dx1*dx1 + dx2*dx2;")
    else:
        lines.append("      const double d2 = dx0*dx0 + dx1*dx1;")
    lines.extend([
        f"      if (d2 > {var_name}) {var_name} = d2;",
        "    }",
        "  }",
        f"  {var_name} = sqrt({var_name});",
    ])
    return lines


_CL_TANGENT_SYM_RE = re.compile(r"^__sb_cl_(\d+)_C_(\d+)_(\d+)$")


def _extract_cl_calls(exprs: Sequence[sp.Expr]) -> Dict[int, Tuple[bool, bool]]:
    """Return `{cl_id: (needs_stress, needs_tangent)}` for all CL references in `exprs`."""
    calls: Dict[int, List[bool]] = {}
    for ex in exprs:
        if hasattr(ex, "atoms"):
            for atom in ex.atoms(_ConstitutiveStressComp):
                cid = int(atom.args[0])
                entry = calls.setdefault(cid, [False, False])
                entry[0] = True
        if hasattr(ex, "free_symbols"):
            for sym in ex.free_symbols:
                m = _CL_TANGENT_SYM_RE.match(sym.name)
                if m:
                    cid = int(m.group(1))
                    entry = calls.setdefault(cid, [False, False])
                    entry[1] = True
    return {cid: (v[0], v[1]) for cid, v in sorted(calls.items())}


def _cl_call_input_symbols(cl_calls: Dict[int, Tuple[bool, bool]]) -> set:
    """Collect all free symbols required to evaluate strain and optional F/detF for `cl_calls`."""
    syms: set = set()
    for cid in cl_calls:
        spec = _CL_CALL_SPECS[cid]
        for ex in spec.strain_voigt:
            if hasattr(ex, "free_symbols"):
                syms |= ex.free_symbols
        if spec.def_grad_flat is not None:
            for ex in spec.def_grad_flat:
                if hasattr(ex, "free_symbols"):
                    syms |= ex.free_symbols
        if spec.det_f is not None and hasattr(spec.det_f, "free_symbols"):
            syms |= spec.det_f.free_symbols
    return syms


def _emit_cl_calls_and_replace(
    cl_calls: Dict[int, Tuple[bool, bool]],
    exprs: Sequence[sp.Expr],
    c_subs: Dict[sp.Symbol, sp.Expr],
) -> Tuple[List[str], List[sp.Expr]]:
    """Emit C99 ConstitutiveLaw callback invocations and substitute stress/tangent symbols in `exprs`."""
    if not cl_calls:
        return [], list(exprs)

    cl_lines: List[str] = []
    tangent_subs: Dict[sp.Symbol, sp.Symbol] = {}

    for cid, (needs_stress, needs_tangent) in sorted(cl_calls.items()):
        spec = _CL_CALL_SPECS[cid]
        s = spec.strain_size
        dim_cl = spec.dim
        m_code = spec.stress_measure_code

        pre_list = [unwrap_stop_grad(ex.xreplace(c_subs)) for ex in spec.strain_voigt]
        has_f = spec.def_grad_flat is not None and spec.det_f is not None
        if has_f:
            assert spec.def_grad_flat is not None and spec.det_f is not None
            pre_list.extend(unwrap_stop_grad(ex.xreplace(c_subs)) for ex in spec.def_grad_flat)
            pre_list.append(unwrap_stop_grad(spec.det_f.xreplace(c_subs)))

        pre_repls, pre_red = sp.cse(pre_list, symbols=sp.numbered_symbols(f"clt{cid}_"))
        for psym, pex in pre_repls:
            cl_lines.append(f"    const double {psym} = {sp.ccode(pex)};")

        eps_init = ", ".join(sp.ccode(e) for e in pre_red[:s])
        cl_lines.append(f"    const double cl_eps_{cid}[{s}] = {{{eps_init}}};")
        if has_f:
            f_len = dim_cl * dim_cl
            f_init = ", ".join(sp.ccode(e) for e in pre_red[s : s + f_len])
            cl_lines.append(f"    const double cl_F_{cid}[{f_len}] = {{{f_init}}};")
            cl_lines.append(f"    const double cl_detF_{cid} = {sp.ccode(pre_red[s + f_len])};")
            f_ptr = f"cl_F_{cid}"
            detf_expr = f"cl_detF_{cid}"
        else:
            f_ptr = "NULL"
            detf_expr = "1.0"

        cl_lines.append(f"    double cl_sig_{cid}[{s}] = {{0}};")
        if needs_tangent:
            cl_lines.append(f"    double cl_C_{cid}[{s * s}] = {{0}};")
            c_ptr = f"cl_C_{cid}"
            comp_t = 1
            for a in range(s):
                for b in range(s):
                    tangent_subs[sp.Symbol(f"__sb_cl_{cid}_C_{a}_{b}", real=True)] = sp.Symbol(
                        f"cl_C_{cid}[{a * s + b}]", real=True
                    )
        else:
            c_ptr = "NULL"
            comp_t = 0

        cl_lines.append("    if (sb_st && sb_st->eval_constitutive_law) {")
        cl_lines.append(
            f"      sb_st->eval_constitutive_law(sb_st->constitutive_law_context, (size_t)q, "
            f"{m_code}, {s}, cl_eps_{cid}, {f_ptr}, {dim_cl}, {detf_expr}, {comp_t}, "
            f"cl_sig_{cid}, {c_ptr});"
        )
        cl_lines.append("    }")
        if not needs_stress:
            cl_lines.append(f"    (void)cl_sig_{cid};")

    def _sub_stress(cid_arg, comp_arg, *_args):
        return sp.Symbol(f"cl_sig_{int(cid_arg)}[{int(comp_arg)}]", real=True)

    replaced: List[sp.Expr] = []
    for ex in exprs:
        cur = ex
        if hasattr(cur, "has") and cur.has(_ConstitutiveStressComp):
            cur = cur.replace(_ConstitutiveStressComp, _sub_stress)
        if tangent_subs and hasattr(cur, "xreplace"):
            cur = cur.xreplace(tangent_subs)
        replaced.append(cur)
    return cl_lines, replaced


def _emit_runtime_shape_eval_c(geom_name: str, tdim: int) -> str:
    """Emit a `static inline` C99 evaluator `sandbox_eval_shape_<geom>(xi, N, dN)` for runtime custom quadrature."""
    fn = f"sandbox_eval_shape_{geom_name}"
    if geom_name in ("Triangle2D3", "Triangle3D3"):
        return (
            f"static inline void {fn}(const double* xi, double* N, double dN[3][{tdim}]) {{\n"
            "  const double r = xi[0], s = xi[1];\n"
            "  N[0] = 1.0 - r - s; N[1] = r; N[2] = s;\n"
            "  dN[0][0] = -1.0; dN[0][1] = -1.0;\n"
            "  dN[1][0] =  1.0; dN[1][1] =  0.0;\n"
            "  dN[2][0] =  0.0; dN[2][1] =  1.0;\n"
            "}"
        )
    if geom_name in ("Triangle2D6", "Triangle3D6"):
        return (
            f"static inline void {fn}(const double* xi, double* N, double dN[6][{tdim}]) {{\n"
            "  const double r = xi[0], s = xi[1], l0 = 1.0 - r - s;\n"
            "  N[0] = l0*(2.0*l0 - 1.0); N[1] = r*(2.0*r - 1.0); N[2] = s*(2.0*s - 1.0);\n"
            "  N[3] = 4.0*l0*r; N[4] = 4.0*r*s; N[5] = 4.0*s*l0;\n"
            "  dN[0][0] = 1.0 - 4.0*l0; dN[0][1] = 1.0 - 4.0*l0;\n"
            "  dN[1][0] = 4.0*r - 1.0;  dN[1][1] = 0.0;\n"
            "  dN[2][0] = 0.0;          dN[2][1] = 4.0*s - 1.0;\n"
            "  dN[3][0] = 4.0*(l0 - r); dN[3][1] = -4.0*r;\n"
            "  dN[4][0] = 4.0*s;        dN[4][1] = 4.0*r;\n"
            "  dN[5][0] = -4.0*s;       dN[5][1] = 4.0*(l0 - s);\n"
            "}"
        )
    if geom_name in ("Quadrilateral2D4", "Quadrilateral3D4"):
        return (
            f"static inline void {fn}(const double* xi, double* N, double dN[4][{tdim}]) {{\n"
            "  const double r = xi[0], s = xi[1];\n"
            "  N[0] = 0.25*(1.0-r)*(1.0-s); N[1] = 0.25*(1.0+r)*(1.0-s);\n"
            "  N[2] = 0.25*(1.0+r)*(1.0+s); N[3] = 0.25*(1.0-r)*(1.0+s);\n"
            "  dN[0][0] = -0.25*(1.0-s); dN[0][1] = -0.25*(1.0-r);\n"
            "  dN[1][0] =  0.25*(1.0-s); dN[1][1] = -0.25*(1.0+r);\n"
            "  dN[2][0] =  0.25*(1.0+s); dN[2][1] =  0.25*(1.0+r);\n"
            "  dN[3][0] = -0.25*(1.0+s); dN[3][1] =  0.25*(1.0-r);\n"
            "}"
        )
    if geom_name in ("Quadrilateral2D9", "Quadrilateral3D9"):
        return (
            f"static inline void {fn}(const double* xi, double* N, double dN[9][{tdim}]) {{\n"
            "  const double r = xi[0], s = xi[1];\n"
            "  const double lr[3] = {0.5*r*(r-1.0), 0.5*r*(r+1.0), 1.0-r*r};\n"
            "  const double dr[3] = {r-0.5, r+0.5, -2.0*r};\n"
            "  const double ls[3] = {0.5*s*(s-1.0), 0.5*s*(s+1.0), 1.0-s*s};\n"
            "  const double ds[3] = {s-0.5, s+0.5, -2.0*s};\n"
            "  static const int ir[9] = {0,1,1,0,2,1,2,0,2};\n"
            "  static const int is[9] = {0,0,1,1,0,2,1,2,2};\n"
            "  for (int a = 0; a < 9; ++a) {\n"
            "    N[a] = lr[ir[a]] * ls[is[a]];\n"
            "    dN[a][0] = dr[ir[a]] * ls[is[a]];\n"
            "    dN[a][1] = lr[ir[a]] * ds[is[a]];\n"
            "  }\n"
            "}"
        )
    if geom_name == "Tetrahedra3D4":
        return (
            f"static inline void {fn}(const double* xi, double* N, double dN[4][{tdim}]) {{\n"
            "  const double r = xi[0], s = xi[1], t = xi[2];\n"
            "  N[0] = 1.0 - r - s - t; N[1] = r; N[2] = s; N[3] = t;\n"
            "  dN[0][0] = -1.0; dN[0][1] = -1.0; dN[0][2] = -1.0;\n"
            "  dN[1][0] =  1.0; dN[1][1] =  0.0; dN[1][2] =  0.0;\n"
            "  dN[2][0] =  0.0; dN[2][1] =  1.0; dN[2][2] =  0.0;\n"
            "  dN[3][0] =  0.0; dN[3][1] =  0.0; dN[3][2] =  1.0;\n"
            "}"
        )
    if geom_name == "Hexahedra3D8":
        return (
            f"static inline void {fn}(const double* xi, double* N, double dN[8][{tdim}]) {{\n"
            "  const double r = xi[0], s = xi[1], t = xi[2];\n"
            "  static const double cr[8] = {-1, 1, 1,-1,-1, 1, 1,-1};\n"
            "  static const double cs[8] = {-1,-1, 1, 1,-1,-1, 1, 1};\n"
            "  static const double ct[8] = {-1,-1,-1,-1, 1, 1, 1, 1};\n"
            "  for (int a = 0; a < 8; ++a) {\n"
            "    N[a] = 0.125*(1.0+cr[a]*r)*(1.0+cs[a]*s)*(1.0+ct[a]*t);\n"
            "    dN[a][0] = 0.125*cr[a]*(1.0+cs[a]*s)*(1.0+ct[a]*t);\n"
            "    dN[a][1] = 0.125*cs[a]*(1.0+cr[a]*r)*(1.0+ct[a]*t);\n"
            "    dN[a][2] = 0.125*ct[a]*(1.0+cr[a]*r)*(1.0+cs[a]*s);\n"
            "  }\n"
            "}"
        )
    if geom_name in ("Line2D2", "Line3D2"):
        return (
            f"static inline void {fn}(const double* xi, double* N, double dN[2][{tdim}]) {{\n"
            "  const double r = xi[0];\n"
            "  N[0] = 0.5*(1.0 - r); N[1] = 0.5*(1.0 + r);\n"
            "  dN[0][0] = -0.5; dN[1][0] = 0.5;\n"
            "}"
        )
    raise NotImplementedError(f"Runtime custom quadrature shape evaluation not implemented for '{geom_name}'.")


def _generate_integral_c_kernels(
    fn_res_name: str,
    fn_jac_name: str,
    integral_type: str,
    integrand: sp.Expr,
    spec: GeometryMapSpec,
    unknown: Coefficient,
    test_fn: TestFunction,
    ordered_coeffs: List[Coefficient],
    coeff_w_offsets: Dict[int, int],
    ordered_consts: List[Constant],
    const_c_offsets: Dict[int, int],
    dof_map_per_block: List[List[List[int]]],
    num_scalar_dofs: int,
    quad_degree: int,
    is_complex: bool = False,
    gp_states: Optional[List[GaussPointState]] = None,
    gp_update_slots: Optional[List[Tuple[int, sp.Expr]]] = None,
    emit_residual: bool = True,
    emit_jacobian: bool = True,
    allow_custom_quadrature: bool = False,
) -> Tuple[str, bool, bool, int]:
    """Generate C99 residual & Jacobian functions for one cell or exterior_facet integral.

    Supports float64, complex128, Lagrange/DG/DG0, Piola vector bases (RT1, N1curl),
    MetricTensor, FacetArea/FacetDiameter, exact isoparametric Hessians/Laplacian,
    `stop_grad`, and `GaussPointState` reads/writes (DSS).
    Returns `(c_code, has_residual, has_jacobian, num_qpts)`.
    """
    dim = spec.dim
    tdim = spec.topological_dim
    gname = spec.kratos_name
    nn_geom = spec.num_nodes
    is_facet = integral_type == "exterior_facet"
    gp_states = list(gp_states or [])
    gp_update_slots = list(gp_update_slots or [])

    sym_pairs: List[Tuple[int, int]] = [(d1, d2) for d1 in range(dim) for d2 in range(d1, dim)]
    P = len(sym_pairs)

    # Collect unique scalar space geometries and Piola families
    space_geoms: Dict[str, int] = {gname: nn_geom}
    piola_fams: Dict[str, int] = {}
    for blk in unknown.space.blocks:
        if blk.is_piola:
            piola_fams[blk.family] = blk.num_nodes
        else:
            space_geoms[blk.geometry_name] = blk.num_nodes
    for c in ordered_coeffs:
        for blk in c.space.blocks:
            if blk.is_piola:
                piola_fams[blk.family] = blk.num_nodes
            else:
                space_geoms[blk.geometry_name] = blk.num_nodes

    # Flatten pointwise test and unknown component descriptors
    v_comps = []
    u_comps = []
    for b_idx, blk in enumerate(unknown.space.blocks):
        for c_idx in range(blk.value_size):
            v_comps.append((
                b_idx, c_idx,
                test_fn._block_val_syms[b_idx][c_idx],
                test_fn._block_grad_syms[b_idx][c_idx],
                test_fn._block_hess_syms[b_idx][c_idx],
                blk,
            ))
            u_comps.append((
                b_idx, c_idx,
                unknown._block_val_syms[b_idx][c_idx],
                unknown._block_grad_syms[b_idx][c_idx],
                unknown._block_hess_syms[b_idx][c_idx],
                blk,
            ))
    M = len(v_comps)

    # Pointwise variational differentiation:
    #   I(u, gu, hu; v, gv, hv) = sum_i r0[i]*v_i + sum_{i,d} r1[i,d]*gv_{i,d} + sum_{i,p} r2[i,p]*hv_{i,p}
    free = integrand.free_symbols
    r0: List[sp.Expr] = [
        sp.diff(integrand, v_comps[i][2]) if v_comps[i][2] in free else sp.S.Zero
        for i in range(M)
    ]
    r1: List[List[sp.Expr]] = [
        [
            sp.diff(integrand, v_comps[i][3][d]) if v_comps[i][3][d] in free else sp.S.Zero
            for d in range(dim)
        ]
        for i in range(M)
    ]
    r2: List[List[sp.Expr]] = [
        [
            sp.diff(integrand, v_comps[i][4][d1][d2]) if v_comps[i][4][d1][d2] in free else sp.S.Zero
            for d1, d2 in sym_pairs
        ]
        for i in range(M)
    ]

    K00 = [[sp.S.Zero for _ in range(M)] for _ in range(M)]
    K01 = [[[sp.S.Zero for _ in range(dim)] for _ in range(M)] for _ in range(M)]
    K02 = [[[sp.S.Zero for _ in range(P)] for _ in range(M)] for _ in range(M)]
    K10 = [[[sp.S.Zero for _ in range(M)] for _ in range(dim)] for _ in range(M)]
    K11 = [[[[sp.S.Zero for _ in range(dim)] for _ in range(M)] for _ in range(dim)] for _ in range(M)]
    K12 = [[[[sp.S.Zero for _ in range(P)] for _ in range(M)] for _ in range(dim)] for _ in range(M)]
    K20 = [[[sp.S.Zero for _ in range(M)] for _ in range(P)] for _ in range(M)]
    K21 = [[[[sp.S.Zero for _ in range(dim)] for _ in range(M)] for _ in range(P)] for _ in range(M)]
    K22 = [[[[sp.S.Zero for _ in range(P)] for _ in range(M)] for _ in range(P)] for _ in range(M)]

    for i in range(M):
        if r0[i] != 0:
            f0 = r0[i].free_symbols
            for j in range(M):
                if u_comps[j][2] in f0:
                    K00[i][j] = sp.diff(r0[i], u_comps[j][2])
                for d2 in range(dim):
                    if u_comps[j][3][d2] in f0:
                        K01[i][j][d2] = sp.diff(r0[i], u_comps[j][3][d2])
                for p2, (d2a, d2b) in enumerate(sym_pairs):
                    if u_comps[j][4][d2a][d2b] in f0:
                        K02[i][j][p2] = sp.diff(r0[i], u_comps[j][4][d2a][d2b])
        for d1 in range(dim):
            if r1[i][d1] != 0:
                f1 = r1[i][d1].free_symbols
                for j in range(M):
                    if u_comps[j][2] in f1:
                        K10[i][d1][j] = sp.diff(r1[i][d1], u_comps[j][2])
                    for d2 in range(dim):
                        if u_comps[j][3][d2] in f1:
                            K11[i][d1][j][d2] = sp.diff(r1[i][d1], u_comps[j][3][d2])
                    for p2, (d2a, d2b) in enumerate(sym_pairs):
                        if u_comps[j][4][d2a][d2b] in f1:
                            K12[i][d1][j][p2] = sp.diff(r1[i][d1], u_comps[j][4][d2a][d2b])
        for p1 in range(P):
            if r2[i][p1] != 0:
                f2 = r2[i][p1].free_symbols
                for j in range(M):
                    if u_comps[j][2] in f2:
                        K20[i][p1][j] = sp.diff(r2[i][p1], u_comps[j][2])
                    for d2 in range(dim):
                        if u_comps[j][3][d2] in f2:
                            K21[i][p1][j][d2] = sp.diff(r2[i][p1], u_comps[j][3][d2])
                    for p2, (d2a, d2b) in enumerate(sym_pairs):
                        if u_comps[j][4][d2a][d2b] in f2:
                            K22[i][p1][j][p2] = sp.diff(r2[i][p1], u_comps[j][4][d2a][d2b])

    # Build symbol -> C variable substitution map
    mesh = unknown.mesh
    c_subs: Dict[sp.Symbol, sp.Expr] = {}
    for d in range(dim):
        c_subs[mesh._x_syms[d]] = sp.Symbol(f"xq[{d}]", real=True)
        c_subs[mesh._n_syms[d]] = sp.Symbol(f"nf[{d}]", real=True)
    c_subs[mesh._h_sym] = sp.Symbol("h_cell", real=True)
    c_subs[mesh._facet_area_sym] = sp.Symbol("facet_area", real=True)
    c_subs[mesh._facet_diam_sym] = sp.Symbol("facet_diam", real=True)
    for gi in range(dim):
        for gj in range(gi, dim):
            c_subs[mesh._G_syms[gi][gj]] = sp.Symbol(f"G[{gi}][{gj}]", real=True)

    for st_idx, st in enumerate(gp_states):
        for ci, ssym in enumerate(st._syms):
            c_subs[ssym] = sp.Symbol(f"gps_{st_idx}_{ci}", real=True)

    for const in ordered_consts:
        off = const_c_offsets[const.count()]
        if is_complex:
            for i, ks in enumerate(const._syms):
                c_subs[ks] = (
                    sp.Symbol(f"c[{off + 2 * i}]", real=True)
                    + sp.I * sp.Symbol(f"c[{off + 2 * i + 1}]", real=True)
                )
        else:
            for i, ks in enumerate(const._syms):
                c_subs[ks] = sp.Symbol(f"c[{off + i}]", real=True)

    # Track per-coefficient C variable names for pointwise value, gradient, and Hessian
    coeff_val_cnames: Dict[int, List[List[str]]] = {}
    coeff_grad_cnames: Dict[int, List[List[List[str]]]] = {}
    coeff_hess_cnames: Dict[int, List[List[List[str]]]] = {}
    for c_idx, coeff in enumerate(ordered_coeffs):
        b_vnames = []
        b_gnames = []
        b_hnames = []
        for b_i, blk in enumerate(coeff.space.blocks):
            vn = []
            gn = []
            hn = []
            for comp in range(blk.value_size):
                vname = f"cf{c_idx}_b{b_i}_c{comp}"
                vn.append(vname)
                if is_complex:
                    c_subs[coeff._block_val_syms[b_i][comp]] = (
                        sp.Symbol(f"{vname}_re", real=True) + sp.I * sp.Symbol(f"{vname}_im", real=True)
                    )
                else:
                    c_subs[coeff._block_val_syms[b_i][comp]] = sp.Symbol(vname, real=True)
                g_row = []
                for d in range(dim):
                    grad_cname = f"gcf{c_idx}_b{b_i}_c{comp}_d{d}"
                    g_row.append(grad_cname)
                    if is_complex:
                        c_subs[coeff._block_grad_syms[b_i][comp][d]] = (
                            sp.Symbol(f"{grad_cname}_re", real=True)
                            + sp.I * sp.Symbol(f"{grad_cname}_im", real=True)
                        )
                    else:
                        c_subs[coeff._block_grad_syms[b_i][comp][d]] = sp.Symbol(grad_cname, real=True)
                gn.append(g_row)
                h_row = []
                for p, (d1, d2) in enumerate(sym_pairs):
                    h_cname = f"hcf{c_idx}_b{b_i}_c{comp}_p{p}"
                    h_row.append(h_cname)
                    if is_complex:
                        c_subs[coeff._block_hess_syms[b_i][comp][d1][d2]] = (
                            sp.Symbol(f"{h_cname}_re", real=True)
                            + sp.I * sp.Symbol(f"{h_cname}_im", real=True)
                        )
                    else:
                        c_subs[coeff._block_hess_syms[b_i][comp][d1][d2]] = sp.Symbol(h_cname, real=True)
                hn.append(h_row)
            b_vnames.append(vn)
            b_gnames.append(gn)
            b_hnames.append(hn)
        coeff_val_cnames[coeff.count()] = b_vnames
        coeff_grad_cnames[coeff.count()] = b_gnames
        coeff_hess_cnames[coeff.count()] = b_hnames

    # Build quadrature tables (Hessian tables built lazily only if needed)
    tab_N: Dict[str, np.ndarray] = {}
    tab_dN: Dict[str, np.ndarray] = {}
    tab_ddN: Dict[str, np.ndarray] = {}
    tab_pphi: Dict[str, np.ndarray] = {}
    tab_pdphi: Dict[str, np.ndarray] = {}

    if not is_facet:
        qpts, qwts = make_cell_quadrature(gname, quad_degree)
        nq = len(qwts)
        for sg in space_geoms:
            N_s, dN_s = evaluate_shape_functions(sg, qpts)
            tab_N[sg] = N_s
            tab_dN[sg] = dN_s
        for fam in piola_fams:
            p_v, p_dv = evaluate_piola_basis(fam, gname, qpts)
            tab_pphi[fam] = p_v
            tab_pdphi[fam] = p_dv
        facet_tbl = None
    else:
        facet_tbl = make_facet_quadrature_tables(gname, quad_degree)
        nq = facet_tbl.num_qpts
        nf = facet_tbl.num_facets
        for sg, nn_s in space_geoms.items():
            N_all = np.zeros((nf, nq, nn_s), dtype=np.float64)
            dN_all = np.zeros((nf, nq, nn_s, tdim), dtype=np.float64)
            for f_i in range(nf):
                Nf, dNf = evaluate_shape_functions(sg, facet_tbl.xi_pts[f_i])
                N_all[f_i] = Nf
                dN_all[f_i] = dNf
            tab_N[sg] = N_all
            tab_dN[sg] = dN_all
        for fam, nn_p in piola_fams.items():
            P_all = np.zeros((nf, nq, nn_p, dim), dtype=np.float64)
            dP_all = np.zeros((nf, nq, nn_p, dim, dim), dtype=np.float64)
            for f_i in range(nf):
                Pf, dPf = evaluate_piola_basis(fam, gname, facet_tbl.xi_pts[f_i])
                P_all[f_i] = Pf
                dP_all[f_i] = dPf
            tab_pphi[fam] = P_all
            tab_pdphi[fam] = dP_all

    def _ensure_ddn_table(sg: str):
        if sg in tab_ddN:
            return
        if not is_facet:
            tab_ddN[sg] = evaluate_shape_function_hessians(sg, qpts)
        else:
            assert facet_tbl is not None
            nn_s = space_geoms[sg]
            dd_all = np.zeros((facet_tbl.num_facets, nq, nn_s, tdim, tdim), dtype=np.float64)
            for f_i in range(facet_tbl.num_facets):
                dd_all[f_i] = evaluate_shape_function_hessians(sg, facet_tbl.xi_pts[f_i])
            tab_ddN[sg] = dd_all

    def _emit_one_kernel(fn_name: str, expr_entries: List[Tuple[str, sp.Expr]], is_jacobian: bool) -> str:
        nonzero_entries = [(k, ex) for k, ex in expr_entries if ex != 0]
        extra_updates = gp_update_slots if (not is_jacobian and not is_facet and gp_update_slots) else []
        if not nonzero_entries and not extra_updates:
            return ""

        cl_calls = _extract_cl_calls(
            [ex for _, ex in nonzero_entries] + [uex for _, uex in extra_updates]
        )
        if cl_calls and is_complex:
            raise NotImplementedError("dsl.constitutive_law with complex128 is not supported.")

        used_syms = set()
        for _, ex in nonzero_entries:
            used_syms |= ex.free_symbols
        for _, uex in extra_updates:
            used_syms |= uex.free_symbols
        used_syms |= _cl_call_input_symbols(cl_calls)

        needs_x = any(mesh._x_syms[d] in used_syms for d in range(dim))
        needs_h = mesh._h_sym in used_syms
        needs_G = any(mesh._G_syms[gi][gj] in used_syms for gi in range(dim) for gj in range(gi, dim))
        needs_farea = is_facet and (mesh._facet_area_sym in used_syms)
        needs_fdiam = is_facet and (mesh._facet_diam_sym in used_syms)

        needed_gp_reads = [
            (st_idx, ci, st.offset + ci)
            for st_idx, st in enumerate(gp_states)
            for ci in range(st.size)
            if st._syms[ci] in used_syms
        ]
        needs_state_ptr = bool(needed_gp_reads) or bool(extra_updates) or bool(cl_calls) or bool(allow_custom_quadrature)

        needed_coeff_vals: set = set()
        needed_coeff_grads: set = set()
        needed_coeff_hesses: set = set()
        for coeff in ordered_coeffs:
            cid = coeff.count()
            for b_i, blk in enumerate(coeff.space.blocks):
                for comp in range(blk.value_size):
                    if coeff._block_val_syms[b_i][comp] in used_syms:
                        needed_coeff_vals.add((cid, b_i, comp))
                    for d in range(dim):
                        if coeff._block_grad_syms[b_i][comp][d] in used_syms:
                            needed_coeff_grads.add((cid, b_i, comp, d))
                    for p, (d1, d2) in enumerate(sym_pairs):
                        if coeff._block_hess_syms[b_i][comp][d1][d2] in used_syms:
                            needed_coeff_hesses.add((cid, b_i, comp, p))

        needed_grad_geoms: set = set()
        needed_hess_geoms: set = set()
        for cid, b_i, _, _ in needed_coeff_grads:
            for c_obj in ordered_coeffs:
                if c_obj.count() == cid and not c_obj.space.blocks[b_i].is_piola:
                    needed_grad_geoms.add(c_obj.space.blocks[b_i].geometry_name)
        for cid, b_i, _, _ in needed_coeff_hesses:
            for c_obj in ordered_coeffs:
                if c_obj.count() == cid and not c_obj.space.blocks[b_i].is_piola:
                    needed_hess_geoms.add(c_obj.space.blocks[b_i].geometry_name)
        if not is_jacobian:
            for i in range(M):
                blk_i = v_comps[i][5]
                if not blk_i.is_piola and any(r1[i][d] != 0 for d in range(dim)):
                    needed_grad_geoms.add(blk_i.geometry_name)
                if not blk_i.is_piola and any(r2[i][p] != 0 for p in range(P)):
                    needed_hess_geoms.add(blk_i.geometry_name)
        else:
            for i in range(M):
                blk_i = v_comps[i][5]
                for j in range(M):
                    blk_j = u_comps[j][5]
                    if not blk_j.is_piola and any(K01[i][j][d] != 0 for d in range(dim)):
                        needed_grad_geoms.add(blk_j.geometry_name)
                    if not blk_j.is_piola and any(K02[i][j][p] != 0 for p in range(P)):
                        needed_hess_geoms.add(blk_j.geometry_name)
                    if not blk_i.is_piola and any(K10[i][d][j] != 0 for d in range(dim)):
                        needed_grad_geoms.add(blk_i.geometry_name)
                    if any(K11[i][d1][j][d2] != 0 for d1 in range(dim) for d2 in range(dim)):
                        if not blk_i.is_piola:
                            needed_grad_geoms.add(blk_i.geometry_name)
                        if not blk_j.is_piola:
                            needed_grad_geoms.add(blk_j.geometry_name)
                    if any(K12[i][d1][j][p2] != 0 for d1 in range(dim) for p2 in range(P)):
                        if not blk_i.is_piola:
                            needed_grad_geoms.add(blk_i.geometry_name)
                        if not blk_j.is_piola:
                            needed_hess_geoms.add(blk_j.geometry_name)
                    if not blk_i.is_piola and any(K20[i][p1][j] != 0 for p1 in range(P)):
                        needed_hess_geoms.add(blk_i.geometry_name)
                    if any(K21[i][p1][j][d2] != 0 for p1 in range(P) for d2 in range(dim)):
                        if not blk_i.is_piola:
                            needed_hess_geoms.add(blk_i.geometry_name)
                        if not blk_j.is_piola:
                            needed_grad_geoms.add(blk_j.geometry_name)
                    if any(K22[i][p1][j][p2] != 0 for p1 in range(P) for p2 in range(P)):
                        if not blk_i.is_piola:
                            needed_hess_geoms.add(blk_i.geometry_name)
                        if not blk_j.is_piola:
                            needed_hess_geoms.add(blk_j.geometry_name)

        # Isoparametric physical Hessian requires dNdx for each Hessian geometry and DDN for gname
        if needed_hess_geoms:
            needed_grad_geoms |= needed_hess_geoms
            _ensure_ddn_table(gname)
            for sg in needed_hess_geoms:
                _ensure_ddn_table(sg)

        # Substitute CL calls & DSL symbols -> C names, unwrap _StopGrad, split Re/Im when complex, and run CSE
        all_cse_entries = list(nonzero_entries) + [
            (f"gp_upd_{u_i}", uex) for u_i, (_, uex) in enumerate(extra_updates)
        ]
        cl_lines, all_no_cl = _emit_cl_calls_and_replace(
            cl_calls, [ex for _, ex in all_cse_entries], c_subs
        )
        all_cse_no_cl = [(k, ex) for (k, _), ex in zip(all_cse_entries, all_no_cl)]
        if is_complex:
            split_keys: List[str] = []
            split_exprs: List[sp.Expr] = []
            for k, ex in all_cse_no_cl:
                subbed = sp.expand(unwrap_stop_grad(ex.xreplace(c_subs)), complex=True)
                re_p = sp.re(subbed)
                im_p = sp.im(subbed)
                if re_p != 0:
                    split_keys.append(f"{k}__re")
                    split_exprs.append(re_p)
                if im_p != 0:
                    split_keys.append(f"{k}__im")
                    split_exprs.append(im_p)
            if not split_exprs:
                return ""
            cse_repls, cse_reduced = sp.cse(split_exprs, symbols=sp.numbered_symbols("t"))
            reduced_map = dict(zip(split_keys, cse_reduced))
        else:
            subbed_exprs = [unwrap_stop_grad(ex.xreplace(c_subs)) for _, ex in all_cse_no_cl]
            cse_repls, cse_reduced = sp.cse(subbed_exprs, symbols=sp.numbered_symbols("t"))
            reduced_map = {k: red for (k, _), red in zip(all_cse_no_cl, cse_reduced)}

        lines = [
            f"void {fn_name}(double* A, const double* w, const double* c,",
            "    const double* coordinate_dofs, const int* entity_local_index,",
            "    const uint8_t* quadrature_permutation, void* custom_data) {",
            "  (void)A; (void)w; (void)c; (void)entity_local_index; (void)quadrature_permutation; (void)custom_data;",
        ]

        # Static reference tables
        if not is_facet:
            lines.append(f"  static const double QW[{nq}] = {_format_c_array_1d(qwts)};")
            for sg, nn_s in space_geoms.items():
                lines.append(f"  static const double N_{sg}[{nq}][{nn_s}] = {_format_c_array_2d(tab_N[sg])};")
                if sg == gname or sg in needed_grad_geoms:
                    lines.append(
                        f"  static const double DN_{sg}[{nq}][{nn_s}][{tdim}] = {_format_c_array_3d(tab_dN[sg])};"
                    )
                if needed_hess_geoms and (sg == gname or sg in needed_hess_geoms):
                    lines.append(
                        f"  static const double DDN_{sg}[{nq}][{nn_s}][{tdim}][{tdim}] = {_format_c_array_4d(tab_ddN[sg])};"
                    )
            for fam, nn_p in piola_fams.items():
                lines.append(
                    f"  static const double RPHI_{fam}[{nq}][{nn_p}][{dim}] = {_format_c_array_3d(tab_pphi[fam])};"
                )
                lines.append(
                    f"  static const double RDPHI_{fam}[{nq}][{nn_p}][{dim}][{dim}] = {_format_c_array_4d(tab_pdphi[fam])};"
                )
        else:
            assert facet_tbl is not None
            nf_cnt = facet_tbl.num_facets
            lines.append("  const int fi = entity_local_index[0];")
            lines.append(f"  static const double RW[{nf_cnt}][{nq}] = {_format_c_array_2d(facet_tbl.ref_weights)};")
            lines.append(f"  static const double RN[{nf_cnt}][{tdim}] = {_format_c_array_2d(facet_tbl.ref_normals)};")
            for sg, nn_s in space_geoms.items():
                lines.append(
                    f"  static const double N_{sg}[{nf_cnt}][{nq}][{nn_s}] = {_format_c_array_3d(tab_N[sg])};"
                )
                if sg == gname or sg in needed_grad_geoms:
                    lines.append(
                        f"  static const double DN_{sg}[{nf_cnt}][{nq}][{nn_s}][{tdim}] = {_format_c_array_4d(tab_dN[sg])};"
                    )
                if needed_hess_geoms and (sg == gname or sg in needed_hess_geoms):
                    lines.append(
                        f"  static const double DDN_{sg}[{nf_cnt}][{nq}][{nn_s}][{tdim}][{tdim}] = {_format_c_array_5d(tab_ddN[sg])};"
                    )
            for fam, nn_p in piola_fams.items():
                lines.append(
                    f"  static const double RPHI_{fam}[{nf_cnt}][{nq}][{nn_p}][{dim}] = {_format_c_array_4d(tab_pphi[fam])};"
                )
                lines.append(
                    f"  static const double RDPHI_{fam}[{nf_cnt}][{nq}][{nn_p}][{dim}][{dim}] = {_format_c_array_5d(tab_pdphi[fam])};"
                )

        # Static DOF index maps per unknown sub-block
        for b_idx, blk_map in enumerate(dof_map_per_block):
            nn_b = len(blk_map)
            vs_b = len(blk_map[0])
            rows_str = ", ".join("{" + ", ".join(str(x) for x in r) + "}" for r in blk_map)
            lines.append(f"  static const int DMAP_{b_idx}[{nn_b}][{vs_b}] = {{{rows_str}}};")

        if needs_h:
            lines.extend(_emit_cell_diameter_c(dim, spec.num_vertices))
        if needs_fdiam:
            lines.extend(_emit_facet_diameter_c(dim, spec, "coordinate_dofs", "fi", "facet_diam"))
        if needs_farea:
            lines.append("  double facet_area = 0.0;")
            lines.append(f"  for (int qf = 0; qf < {nq}; ++qf) {{")
            lines.extend(_emit_jacobian_and_grad_c(dim, tdim, nn_geom, f"DN_{gname}[fi][qf]", "coordinate_dofs", "_fa"))
            for r in range(dim):
                mn_terms = " + ".join(f"iJT_fa[{r}][{s}]*RN[fi][{s}]" for s in range(tdim))
                lines.append(f"    const double mn_fa{r} = {mn_terms};")
            mnorm_terms = " + ".join(f"mn_fa{r}*mn_fa{r}" for r in range(dim))
            lines.append(f"    facet_area += fabs(detJ_fa) * sqrt({mnorm_terms}) * RW[fi][qf];")
            lines.append("  }")
        if needs_state_ptr:
            lines.append("  const SandboxElementStateC* sb_st = (const SandboxElementStateC*)custom_data;")

        # Quadrature loop
        if allow_custom_quadrature:
            lines.append("  const int use_cq = (sb_st && sb_st->use_custom_quadrature) ? 1 : 0;")
            lines.append(f"  const int nq_eff = use_cq ? (int)sb_st->custom_num_qpts : {nq};")
            lines.append("  for (int q = 0; q < nq_eff; ++q) {")
            for sg, nn_s in space_geoms.items():
                lines.append(f"    double cur_N_{sg}[{nn_s}];")
                lines.append(f"    double cur_DN_{sg}[{nn_s}][{tdim}];")
                n_stat = f"N_{sg}[fi][q]" if is_facet else f"N_{sg}[q]"
                dn_stat = f"DN_{sg}[fi][q]" if is_facet else f"DN_{sg}[q]"
                has_dn_stat = (sg == gname or sg in needed_grad_geoms)
                lines.append("    if (use_cq) {")
                lines.append(f"      sandbox_eval_shape_{sg}(sb_st->custom_qpts_plus + 3 * q, cur_N_{sg}, cur_DN_{sg});")
                lines.append("    } else {")
                lines.append(f"      for (int a = 0; a < {nn_s}; ++a) {{")
                lines.append(f"        cur_N_{sg}[a] = {n_stat}[a];")
                if has_dn_stat:
                    for s_i in range(tdim):
                        lines.append(f"        cur_DN_{sg}[a][{s_i}] = {dn_stat}[a][{s_i}];")
                lines.append("      }")
                lines.append("    }")
                lines.append(f"    (void)cur_N_{sg}; (void)cur_DN_{sg};")
            dn_geom_expr = f"cur_DN_{gname}"
            n_geom_expr = f"cur_N_{gname}"
        else:
            lines.append(f"  for (int q = 0; q < {nq}; ++q) {{")
            dn_geom_expr = f"DN_{gname}[fi][q]" if is_facet else f"DN_{gname}[q]"
            n_geom_expr = f"N_{gname}[fi][q]" if is_facet else f"N_{gname}[q]"
        ddn_geom_expr = f"DDN_{gname}[fi][q]" if is_facet else f"DDN_{gname}[q]"
        lines.extend(_emit_jacobian_and_grad_c(dim, tdim, nn_geom, dn_geom_expr))
        if needs_G:
            lines.extend(_emit_metric_tensor_c(dim, tdim))

        if not is_facet:
            if allow_custom_quadrature:
                lines.append("    const double wq = fabs(detJ) * (use_cq ? sb_st->custom_qwts[q] : QW[q]);")
            else:
                lines.append("    const double wq = fabs(detJ) * QW[q];")
        else:
            if allow_custom_quadrature:
                lines.append(f"    double nf[{dim}];")
                lines.append("    double wq = 0.0;")
                lines.append("    if (use_cq) {")
                for r in range(dim):
                    lines.append(f"      nf[{r}] = sb_st->custom_normals[3 * q + {r}];")
                lines.append("      wq = sb_st->custom_qwts[q];")
                lines.append("    } else {")
                for r in range(dim):
                    mn_terms = " + ".join(f"iJT[{r}][{s}]*RN[fi][{s}]" for s in range(tdim))
                    lines.append(f"      const double mn{r} = {mn_terms};")
                mnorm_terms = " + ".join(f"mn{r}*mn{r}" for r in range(dim))
                lines.append(f"      const double mnorm = sqrt({mnorm_terms});")
                for r in range(dim):
                    lines.append(f"      nf[{r}] = mn{r} / mnorm;")
                lines.append("      wq = fabs(detJ) * mnorm * RW[fi][q];")
                lines.append("    }")
                lines.append("    (void)nf;")
            else:
                for r in range(dim):
                    mn_terms = " + ".join(f"iJT[{r}][{s}]*RN[fi][{s}]" for s in range(tdim))
                    lines.append(f"    const double mn{r} = {mn_terms};")
                mnorm_terms = " + ".join(f"mn{r}*mn{r}" for r in range(dim))
                nf_init = ", ".join(f"mn{r} / mnorm" for r in range(dim))
                lines.extend([
                    f"    const double mnorm = sqrt({mnorm_terms});",
                    f"    const double nf[{dim}] = {{ {nf_init} }};",
                    "    (void)nf;",
                    "    const double wq = fabs(detJ) * mnorm * RW[fi][q];",
                ])

        # Load committed Gauss-point history state if referenced
        for st_idx, ci, slot in needed_gp_reads:
            lines.append(
                f"    const double gps_{st_idx}_{ci} = (sb_st && sb_st->committed_state && (size_t)q < sb_st->num_gauss_points) "
                f"? sb_st->committed_state[(size_t)q * sb_st->state_stride + {slot}] : 0.0;"
            )

        # Physical coordinate xq if needed
        if needs_x:
            lines.append(f"    double xq[{dim}] = {{0}};")
            lines.append(f"    for (int a = 0; a < {nn_geom}; ++a) {{")
            lines.append(f"      const double na = {n_geom_expr}[a];")
            for d in range(dim):
                lines.append(f"      xq[{d}] += na * coordinate_dofs[3 * a + {d}];")
            lines.append("    }")

        # Physical gradients dN_dx for each needed scalar space geometry
        for sg in sorted(needed_grad_geoms):
            nn_s = space_geoms[sg]
            if allow_custom_quadrature:
                dn_s_expr = f"cur_DN_{sg}"
            else:
                dn_s_expr = f"DN_{sg}[fi][q]" if is_facet else f"DN_{sg}[q]"
            lines.append(f"    double dNdx_{sg}[{nn_s}][{dim}];")
            lines.append(f"    for (int a = 0; a < {nn_s}; ++a) {{")
            for r in range(dim):
                terms = " + ".join(f"iJT[{r}][{s}] * {dn_s_expr}[a][{s}]" for s in range(tdim))
                lines.append(f"      dNdx_{sg}[a][{r}] = {terms};")
            lines.append("    }")

        # Exact isoparametric physical Hessians ddNdx_{sg}[nn_s][dim][dim] if needed
        if needed_hess_geoms:
            lines.append(f"    double d2x[{dim}][{tdim}][{tdim}] = {{{{{{0}}}}}};")
            lines.append(f"    for (int b = 0; b < {nn_geom}; ++b) {{")
            for k in range(dim):
                lines.append(f"      const double xbk{k} = coordinate_dofs[3 * b + {k}];")
            for r in range(tdim):
                for s in range(tdim):
                    lines.append(f"      const double ddn_b_{r}_{s} = {ddn_geom_expr}[b][{r}][{s}];")
                    for k in range(dim):
                        lines.append(f"      d2x[{k}][{r}][{s}] += xbk{k} * ddn_b_{r}_{s};")
            lines.append("    }")
            for sg in sorted(needed_hess_geoms):
                nn_s = space_geoms[sg]
                ddn_s_expr = f"DDN_{sg}[fi][q]" if is_facet else f"DDN_{sg}[q]"
                lines.append(f"    double ddNdx_{sg}[{nn_s}][{dim}][{dim}];")
                lines.append(f"    for (int a = 0; a < {nn_s}; ++a) {{")
                lines.append(f"      double corr[{tdim}][{tdim}];")
                for r in range(tdim):
                    for s in range(tdim):
                        sub_terms = " - ".join(f"d2x[{k}][{r}][{s}] * dNdx_{sg}[a][{k}]" for k in range(dim))
                        lines.append(f"      corr[{r}][{s}] = {ddn_s_expr}[a][{r}][{s}] - {sub_terms};")
                for gi in range(dim):
                    for gj in range(gi, dim):
                        h_terms = " + ".join(
                            f"iJT[{gi}][{r}] * iJT[{gj}][{s}] * corr[{r}][{s}]"
                            for r in range(tdim) for s in range(tdim)
                        )
                        lines.append(f"      ddNdx_{sg}[a][{gi}][{gj}] = {h_terms};")
                        if gj != gi:
                            lines.append(f"      ddNdx_{sg}[a][{gj}][{gi}] = ddNdx_{sg}[a][{gi}][{gj}];")
                lines.append("    }")

        # Physical Piola basis PHI & DPHI for RT / N1curl spaces
        for fam, nn_p in sorted(piola_fams.items()):
            rphi_expr = f"RPHI_{fam}[fi][q]" if is_facet else f"RPHI_{fam}[q]"
            rdphi_expr = f"RDPHI_{fam}[fi][q]" if is_facet else f"RDPHI_{fam}[q]"
            lines.append(f"    double PHI_{fam}[{nn_p}][{dim}];")
            lines.append(f"    double DPHI_{fam}[{nn_p}][{dim}][{dim}];")
            lines.append(f"    for (int a = 0; a < {nn_p}; ++a) {{")
            lines.append(f"      for (int pi = 0; pi < {dim}; ++pi) {{")
            if fam == "RT":
                v_sum = " + ".join(f"J[pi][{k}] * {rphi_expr}[a][{k}]" for k in range(dim))
                lines.append(f"        PHI_{fam}[a][pi] = ({v_sum}) * inv_det;")
                lines.append(f"        for (int pj = 0; pj < {dim}; ++pj) {{")
                lines.append("          double gsum = 0.0;")
                lines.append(f"          for (int pk = 0; pk < {dim}; ++pk)")
                lines.append(f"            for (int pm = 0; pm < {dim}; ++pm)")
                lines.append(f"              gsum += J[pi][pk] * {rdphi_expr}[a][pk][pm] * iJT[pj][pm];")
                lines.append(f"          DPHI_{fam}[a][pi][pj] = gsum * inv_det;")
                lines.append("        }")
            else:
                v_sum = " + ".join(f"iJT[pi][{k}] * {rphi_expr}[a][{k}]" for k in range(dim))
                lines.append(f"        PHI_{fam}[a][pi] = {v_sum};")
                lines.append(f"        for (int pj = 0; pj < {dim}; ++pj) {{")
                lines.append("          double gsum = 0.0;")
                lines.append(f"          for (int pk = 0; pk < {dim}; ++pk)")
                lines.append(f"            for (int pm = 0; pm < {dim}; ++pm)")
                lines.append(f"              gsum += iJT[pi][pk] * {rdphi_expr}[a][pk][pm] * iJT[pj][pm];")
                lines.append(f"          DPHI_{fam}[a][pi][pj] = gsum;")
                lines.append("        }")
            lines.append("      }")
            lines.append("    }")
            lines.append(f"    (void)PHI_{fam}; (void)DPHI_{fam};")

        def _val_b(blk: SubSpaceSpec, idx_var: str, comp_idx: int) -> str:
            if blk.is_piola:
                return f"PHI_{blk.family}[{idx_var}][{comp_idx}]"
            if allow_custom_quadrature:
                return f"cur_N_{blk.geometry_name}[{idx_var}]"
            return f"N_{blk.geometry_name}[fi][q][{idx_var}]" if is_facet else f"N_{blk.geometry_name}[q][{idx_var}]"

        def _grad_b(blk: SubSpaceSpec, idx_var: str, comp_idx: int, d_idx: int) -> str:
            if blk.is_piola:
                return f"DPHI_{blk.family}[{idx_var}][{comp_idx}][{d_idx}]"
            return f"dNdx_{blk.geometry_name}[{idx_var}][{d_idx}]"

        def _hess_b(blk: SubSpaceSpec, idx_var: str, p_idx_sym: int) -> str:
            d1, d2 = sym_pairs[p_idx_sym]
            return f"ddNdx_{blk.geometry_name}[{idx_var}][{d1}][{d2}]"

        def _dmap_e(b_idx: int, idx_var: str, comp_idx: int, blk: SubSpaceSpec) -> str:
            slot = 0 if blk.is_piola else comp_idx
            return f"DMAP_{b_idx}[{idx_var}][{slot}]"

        # Interpolate needed coefficient values, gradients, & Hessians at Gauss point q
        stride = 2 if is_complex else 1
        for coeff in ordered_coeffs:
            cid = coeff.count()
            off = coeff_w_offsets[cid]
            for b_i, blk in enumerate(coeff.space.blocks):
                nn_b = blk.num_nodes
                dofs_pn = blk.dofs_per_node
                for comp in range(blk.value_size):
                    c_slot = 0 if blk.is_piola else comp
                    if (cid, b_i, comp) in needed_coeff_vals:
                        vname = coeff_val_cnames[cid][b_i][comp]
                        b_expr = _val_b(blk, "a", comp)
                        if is_complex:
                            lines.append(f"    double {vname}_re = 0.0, {vname}_im = 0.0;")
                            lines.append(f"    for (int a = 0; a < {nn_b}; ++a) {{")
                            lines.append(f"      const double bv = {b_expr};")
                            lines.append(f"      {vname}_re += bv * w[{off} + (a * {dofs_pn} + {c_slot}) * 2 + 0];")
                            lines.append(f"      {vname}_im += bv * w[{off} + (a * {dofs_pn} + {c_slot}) * 2 + 1];")
                            lines.append("    }")
                        else:
                            lines.append(f"    double {vname} = 0.0;")
                            lines.append(
                                f"    for (int a = 0; a < {nn_b}; ++a) {vname} += {b_expr} * w[{off} + a * {dofs_pn} + {c_slot}];"
                            )
                    for d in range(dim):
                        if (cid, b_i, comp, d) in needed_coeff_grads:
                            gname_c = coeff_grad_cnames[cid][b_i][comp][d]
                            gb_expr = _grad_b(blk, "a", comp, d)
                            if is_complex:
                                lines.append(f"    double {gname_c}_re = 0.0, {gname_c}_im = 0.0;")
                                lines.append(f"    for (int a = 0; a < {nn_b}; ++a) {{")
                                lines.append(f"      const double gbv = {gb_expr};")
                                lines.append(f"      {gname_c}_re += gbv * w[{off} + (a * {dofs_pn} + {c_slot}) * 2 + 0];")
                                lines.append(f"      {gname_c}_im += gbv * w[{off} + (a * {dofs_pn} + {c_slot}) * 2 + 1];")
                                lines.append("    }")
                            else:
                                lines.append(f"    double {gname_c} = 0.0;")
                                lines.append(
                                    f"    for (int a = 0; a < {nn_b}; ++a) {gname_c} += {gb_expr} * w[{off} + a * {dofs_pn} + {c_slot}];"
                                )
                    for p in range(P):
                        if (cid, b_i, comp, p) in needed_coeff_hesses:
                            hname_c = coeff_hess_cnames[cid][b_i][comp][p]
                            hb_expr = _hess_b(blk, "a", p)
                            if is_complex:
                                lines.append(f"    double {hname_c}_re = 0.0, {hname_c}_im = 0.0;")
                                lines.append(f"    for (int a = 0; a < {nn_b}; ++a) {{")
                                lines.append(f"      const double hbv = {hb_expr};")
                                lines.append(f"      {hname_c}_re += hbv * w[{off} + (a * {dofs_pn} + {c_slot}) * 2 + 0];")
                                lines.append(f"      {hname_c}_im += hbv * w[{off} + (a * {dofs_pn} + {c_slot}) * 2 + 1];")
                                lines.append("    }")
                            else:
                                lines.append(f"    double {hname_c} = 0.0;")
                                lines.append(
                                    f"    for (int a = 0; a < {nn_b}; ++a) {hname_c} += {hb_expr} * w[{off} + a * {dofs_pn} + {c_slot}];"
                                )
                off += nn_b * dofs_pn * stride

        # ConstitutiveLaw callbacks (if any) & CSE temporaries
        lines.extend(cl_lines)
        for sym, ex in cse_repls:
            lines.append(f"    const double {sym} = {sp.ccode(ex)};")

        # Write trial Gauss-point state updates (e.g. DSS subscales) during cell residual pass
        if extra_updates:
            lines.append("    if (sb_st && sb_st->trial_state && (size_t)q < sb_st->num_gauss_points) {")
            for u_i, (slot, _) in enumerate(extra_updates):
                ukey = f"gp_upd_{u_i}"
                if ukey in reduced_map:
                    lines.append(
                        f"      sb_st->trial_state[(size_t)q * sb_st->state_stride + {slot}] = {sp.ccode(reduced_map[ukey])};"
                    )
            lines.append("    }")

        # Pointwise evaluation & contraction into A[]
        part_tags = ("__re", "__im") if is_complex else ("",)
        if not is_jacobian:
            for i in range(M):
                b_i, c_i, _, _, _, blk_i = v_comps[i]
                nn_i = blk_i.num_nodes
                for p_idx, ptag in enumerate(part_tags):
                    r0_k = f"r0_{i}{ptag}"
                    has_r0 = r0_k in reduced_map
                    r1_dims = [d for d in range(dim) if f"r1_{i}_{d}{ptag}" in reduced_map]
                    r2_pairs = [p for p in range(P) if f"r2_{i}_{p}{ptag}" in reduced_map]
                    if not has_r0 and not r1_dims and not r2_pairs:
                        continue
                    if has_r0:
                        lines.append(f"    const double val_r0_{i}_{p_idx} = wq * ({sp.ccode(reduced_map[r0_k])});")
                    for d in r1_dims:
                        lines.append(
                            f"    const double val_r1_{i}_{d}_{p_idx} = wq * ({sp.ccode(reduced_map[f'r1_{i}_{d}{ptag}'])});"
                        )
                    for p in r2_pairs:
                        lines.append(
                            f"    const double val_r2_{i}_{p}_{p_idx} = wq * ({sp.ccode(reduced_map[f'r2_{i}_{p}{ptag}'])});"
                        )
                    lines.append(f"    for (int a = 0; a < {nn_i}; ++a) {{")
                    terms = []
                    if has_r0:
                        terms.append(f"val_r0_{i}_{p_idx} * {_val_b(blk_i, 'a', c_i)}")
                    for d in r1_dims:
                        terms.append(f"val_r1_{i}_{d}_{p_idx} * {_grad_b(blk_i, 'a', c_i, d)}")
                    for p in r2_pairs:
                        terms.append(f"val_r2_{i}_{p}_{p_idx} * {_hess_b(blk_i, 'a', p)}")
                    dm = _dmap_e(b_i, "a", c_i, blk_i)
                    target = f"A[2 * ({dm}) + {p_idx}]" if is_complex else f"A[{dm}]"
                    lines.append(f"      {target} += {' + '.join(terms)};")
                    lines.append("    }")
        else:
            for i in range(M):
                b_i, c_i, _, _, _, blk_i = v_comps[i]
                nn_i = blk_i.num_nodes
                for j in range(M):
                    b_j, c_j, _, _, _, blk_j = u_comps[j]
                    nn_j = blk_j.num_nodes
                    for p_idx, ptag in enumerate(part_tags):
                        k00_k = f"k00_{i}_{j}{ptag}"
                        has_00 = k00_k in reduced_map
                        d01_list = [d2 for d2 in range(dim) if f"k01_{i}_{j}_{d2}{ptag}" in reduced_map]
                        p02_list = [p2 for p2 in range(P) if f"k02_{i}_{j}_{p2}{ptag}" in reduced_map]
                        d10_list = [d1 for d1 in range(dim) if f"k10_{i}_{d1}_{j}{ptag}" in reduced_map]
                        d11_list = [
                            (d1, d2) for d1 in range(dim) for d2 in range(dim)
                            if f"k11_{i}_{d1}_{j}_{d2}{ptag}" in reduced_map
                        ]
                        dp12_list = [
                            (d1, p2) for d1 in range(dim) for p2 in range(P)
                            if f"k12_{i}_{d1}_{j}_{p2}{ptag}" in reduced_map
                        ]
                        p20_list = [p1 for p1 in range(P) if f"k20_{i}_{p1}_{j}{ptag}" in reduced_map]
                        pd21_list = [
                            (p1, d2) for p1 in range(P) for d2 in range(dim)
                            if f"k21_{i}_{p1}_{j}_{d2}{ptag}" in reduced_map
                        ]
                        pp22_list = [
                            (p1, p2) for p1 in range(P) for p2 in range(P)
                            if f"k22_{i}_{p1}_{j}_{p2}{ptag}" in reduced_map
                        ]
                        if not (
                            has_00 or d01_list or p02_list or d10_list or d11_list
                            or dp12_list or p20_list or pd21_list or pp22_list
                        ):
                            continue

                        if has_00:
                            lines.append(f"    const double v00_{i}_{j}_{p_idx} = wq * ({sp.ccode(reduced_map[k00_k])});")
                        for d2 in d01_list:
                            lines.append(
                                f"    const double v01_{i}_{j}_{d2}_{p_idx} = wq * ({sp.ccode(reduced_map[f'k01_{i}_{j}_{d2}{ptag}'])});"
                            )
                        for p2 in p02_list:
                            lines.append(
                                f"    const double v02_{i}_{j}_{p2}_{p_idx} = wq * ({sp.ccode(reduced_map[f'k02_{i}_{j}_{p2}{ptag}'])});"
                            )
                        for d1 in d10_list:
                            lines.append(
                                f"    const double v10_{i}_{d1}_{j}_{p_idx} = wq * ({sp.ccode(reduced_map[f'k10_{i}_{d1}_{j}{ptag}'])});"
                            )
                        for d1, d2 in d11_list:
                            lines.append(
                                f"    const double v11_{i}_{d1}_{j}_{d2}_{p_idx} = wq * ({sp.ccode(reduced_map[f'k11_{i}_{d1}_{j}_{d2}{ptag}'])});"
                            )
                        for d1, p2 in dp12_list:
                            lines.append(
                                f"    const double v12_{i}_{d1}_{j}_{p2}_{p_idx} = wq * ({sp.ccode(reduced_map[f'k12_{i}_{d1}_{j}_{p2}{ptag}'])});"
                            )
                        for p1 in p20_list:
                            lines.append(
                                f"    const double v20_{i}_{p1}_{j}_{p_idx} = wq * ({sp.ccode(reduced_map[f'k20_{i}_{p1}_{j}{ptag}'])});"
                            )
                        for p1, d2 in pd21_list:
                            lines.append(
                                f"    const double v21_{i}_{p1}_{j}_{d2}_{p_idx} = wq * ({sp.ccode(reduced_map[f'k21_{i}_{p1}_{j}_{d2}{ptag}'])});"
                            )
                        for p1, p2 in pp22_list:
                            lines.append(
                                f"    const double v22_{i}_{p1}_{j}_{p2}_{p_idx} = wq * ({sp.ccode(reduced_map[f'k22_{i}_{p1}_{j}_{p2}{ptag}'])});"
                            )

                        lines.append(f"    for (int a = 0; a < {nn_i}; ++a) {{")
                        dm_i = _dmap_e(b_i, "a", c_i, blk_i)
                        lines.append(f"      const int row_a = ({dm_i}) * {num_scalar_dofs};")
                        has_u_col = bool(has_00 or d10_list or p20_list)
                        if has_u_col:
                            p_terms = []
                            if has_00:
                                p_terms.append(f"v00_{i}_{j}_{p_idx} * {_val_b(blk_i, 'a', c_i)}")
                            for d1 in d10_list:
                                p_terms.append(f"v10_{i}_{d1}_{j}_{p_idx} * {_grad_b(blk_i, 'a', c_i, d1)}")
                            for p1 in p20_list:
                                p_terms.append(f"v20_{i}_{p1}_{j}_{p_idx} * {_hess_b(blk_i, 'a', p1)}")
                            lines.append(f"      const double fa_u = {' + '.join(p_terms)};")
                        g_d2s = sorted(set(d01_list) | {d2 for _, d2 in d11_list} | {d2 for _, d2 in pd21_list})
                        for d2 in g_d2s:
                            g_terms = []
                            if d2 in d01_list:
                                g_terms.append(f"v01_{i}_{j}_{d2}_{p_idx} * {_val_b(blk_i, 'a', c_i)}")
                            for d1, d2_ in d11_list:
                                if d2_ == d2:
                                    g_terms.append(f"v11_{i}_{d1}_{j}_{d2}_{p_idx} * {_grad_b(blk_i, 'a', c_i, d1)}")
                            for p1, d2_ in pd21_list:
                                if d2_ == d2:
                                    g_terms.append(f"v21_{i}_{p1}_{j}_{d2}_{p_idx} * {_hess_b(blk_i, 'a', p1)}")
                            lines.append(f"      const double fa_g{d2} = {' + '.join(g_terms)};")
                        h_p2s = sorted(set(p02_list) | {p2 for _, p2 in dp12_list} | {p2 for _, p2 in pp22_list})
                        for p2 in h_p2s:
                            h_terms = []
                            if p2 in p02_list:
                                h_terms.append(f"v02_{i}_{j}_{p2}_{p_idx} * {_val_b(blk_i, 'a', c_i)}")
                            for d1, p2_ in dp12_list:
                                if p2_ == p2:
                                    h_terms.append(f"v12_{i}_{d1}_{j}_{p2}_{p_idx} * {_grad_b(blk_i, 'a', c_i, d1)}")
                            for p1, p2_ in pp22_list:
                                if p2_ == p2:
                                    h_terms.append(f"v22_{i}_{p1}_{j}_{p2}_{p_idx} * {_hess_b(blk_i, 'a', p1)}")
                            lines.append(f"      const double fa_h{p2} = {' + '.join(h_terms)};")
                        lines.append(f"      for (int b = 0; b < {nn_j}; ++b) {{")
                        b_terms = []
                        if has_u_col:
                            b_terms.append(f"fa_u * {_val_b(blk_j, 'b', c_j)}")
                        for d2 in g_d2s:
                            b_terms.append(f"fa_g{d2} * {_grad_b(blk_j, 'b', c_j, d2)}")
                        for p2 in h_p2s:
                            b_terms.append(f"fa_h{p2} * {_hess_b(blk_j, 'b', p2)}")
                        dm_j = _dmap_e(b_j, "b", c_j, blk_j)
                        target = f"A[2 * (row_a + ({dm_j})) + {p_idx}]" if is_complex else f"A[row_a + ({dm_j})]"
                        lines.append(f"        {target} += {' + '.join(b_terms)};")
                        lines.append("      }")
                        lines.append("    }")

        lines.append("  }")
        lines.append("}")
        return "\n".join(lines)

    res_entries: List[Tuple[str, sp.Expr]] = []
    for i in range(M):
        res_entries.append((f"r0_{i}", r0[i]))
        for d in range(dim):
            res_entries.append((f"r1_{i}_{d}", r1[i][d]))
        for p in range(P):
            res_entries.append((f"r2_{i}_{p}", r2[i][p]))

    jac_entries: List[Tuple[str, sp.Expr]] = []
    for i in range(M):
        for j in range(M):
            jac_entries.append((f"k00_{i}_{j}", K00[i][j]))
            for d2 in range(dim):
                jac_entries.append((f"k01_{i}_{j}_{d2}", K01[i][j][d2]))
            for p2 in range(P):
                jac_entries.append((f"k02_{i}_{j}_{p2}", K02[i][j][p2]))
            for d1 in range(dim):
                jac_entries.append((f"k10_{i}_{d1}_{j}", K10[i][d1][j]))
                for d2 in range(dim):
                    jac_entries.append((f"k11_{i}_{d1}_{j}_{d2}", K11[i][d1][j][d2]))
                for p2 in range(P):
                    jac_entries.append((f"k12_{i}_{d1}_{j}_{p2}", K12[i][d1][j][p2]))
            for p1 in range(P):
                jac_entries.append((f"k20_{i}_{p1}_{j}", K20[i][p1][j]))
                for d2 in range(dim):
                    jac_entries.append((f"k21_{i}_{p1}_{j}_{d2}", K21[i][p1][j][d2]))
                for p2 in range(P):
                    jac_entries.append((f"k22_{i}_{p1}_{j}_{p2}", K22[i][p1][j][p2]))

    c_res = _emit_one_kernel(fn_res_name, res_entries, is_jacobian=False) if emit_residual else ""
    c_jac = _emit_one_kernel(fn_jac_name, jac_entries, is_jacobian=True) if emit_jacobian else ""
    code = "\n\n".join(part for part in (c_res, c_jac) if part)
    return code, bool(c_res), bool(c_jac), int(nq)


def _generate_interior_facet_c_kernels(
    fn_res_name: str,
    fn_jac_name: str,
    integrand: sp.Expr,
    spec: GeometryMapSpec,
    unknown: Coefficient,
    test_fn: TestFunction,
    ordered_coeffs: List[Coefficient],
    coeff_w_offsets: Dict[int, int],
    num_w_per_cell: int,
    ordered_consts: List[Constant],
    const_c_offsets: Dict[int, int],
    dof_map_per_block: List[List[List[int]]],
    num_dofs_per_cell: int,
    quad_degree: int,
    emit_residual: bool = True,
    allow_custom_quadrature: bool = False,
) -> Tuple[str, bool, bool]:
    """Generate C99 residual & Jacobian functions for a paired interior-facet (`dS`) integral.

    Matches `SandboxCondition::CalculateInteriorFacetAll`:
      - `coordinate_dofs`: `coords_p[0..3*nn-1]` followed by `coords_m[3*nn..6*nn-1]`
      - `w`: `w_p[0..num_w-1]` followed by `w_m[num_w..2*num_w-1]`
      - `entity_local_index = {f_plus, f_minus}`
      - `quadrature_permutation = {perm_plus, perm_minus}`
      - Output `A`: `(2*num_dofs)` for residual and `(2*num_dofs) x (2*num_dofs)` for Jacobian.
    """
    dim = spec.dim
    gname = spec.kratos_name
    nn_geom = spec.num_nodes
    total_dofs = 2 * num_dofs_per_cell

    space_geoms: Dict[str, int] = {gname: nn_geom}
    for blk in unknown.space.blocks:
        space_geoms[blk.geometry_name] = blk.num_nodes
    for c in ordered_coeffs:
        for blk in c.space.blocks:
            space_geoms[blk.geometry_name] = blk.num_nodes

    # Flatten pointwise test/unknown components across both '+' (side_idx=0) and '-' (side_idx=1)
    # Entry: (side_idx, b_idx, c_idx, val_sym, grad_syms_tuple, blk_spec)
    v_comps: List[Tuple[int, int, int, sp.Symbol, Tuple[sp.Symbol, ...], SubSpaceSpec]] = []
    u_comps: List[Tuple[int, int, int, sp.Symbol, Tuple[sp.Symbol, ...], SubSpaceSpec]] = []
    for side_idx, side in enumerate(("+", "-")):
        for b_idx, blk in enumerate(unknown.space.blocks):
            for c_idx in range(blk.value_size):
                v_comps.append((
                    side_idx, b_idx, c_idx,
                    test_fn._block_val_syms_side[side][b_idx][c_idx],
                    test_fn._block_grad_syms_side[side][b_idx][c_idx],
                    blk,
                ))
                u_comps.append((
                    side_idx, b_idx, c_idx,
                    unknown._block_val_syms_side[side][b_idx][c_idx],
                    unknown._block_grad_syms_side[side][b_idx][c_idx],
                    blk,
                ))
    M2 = len(v_comps)

    free = integrand.free_symbols
    r0: List[sp.Expr] = [
        sp.diff(integrand, v_comps[i][3]) if v_comps[i][3] in free else sp.S.Zero
        for i in range(M2)
    ]
    r1: List[List[sp.Expr]] = [
        [
            sp.diff(integrand, v_comps[i][4][d]) if v_comps[i][4][d] in free else sp.S.Zero
            for d in range(dim)
        ]
        for i in range(M2)
    ]

    K00 = [[sp.S.Zero for _ in range(M2)] for _ in range(M2)]
    K01 = [[[sp.S.Zero for _ in range(dim)] for _ in range(M2)] for _ in range(M2)]
    K10 = [[[sp.S.Zero for _ in range(M2)] for _ in range(dim)] for _ in range(M2)]
    K11 = [[[[sp.S.Zero for _ in range(dim)] for _ in range(M2)] for _ in range(dim)] for _ in range(M2)]

    for i in range(M2):
        if r0[i] != 0:
            f0 = r0[i].free_symbols
            for j in range(M2):
                if u_comps[j][3] in f0:
                    K00[i][j] = sp.diff(r0[i], u_comps[j][3])
                for d2 in range(dim):
                    if u_comps[j][4][d2] in f0:
                        K01[i][j][d2] = sp.diff(r0[i], u_comps[j][4][d2])
        for d1 in range(dim):
            if r1[i][d1] != 0:
                f1 = r1[i][d1].free_symbols
                for j in range(M2):
                    if u_comps[j][3] in f1:
                        K10[i][d1][j] = sp.diff(r1[i][d1], u_comps[j][3])
                    for d2 in range(dim):
                        if u_comps[j][4][d2] in f1:
                            K11[i][d1][j][d2] = sp.diff(r1[i][d1], u_comps[j][4][d2])

    mesh = unknown.mesh
    c_subs: Dict[sp.Symbol, sp.Expr] = {}
    for d in range(dim):
        c_subs[mesh._x_syms[d]] = sp.Symbol(f"xq[{d}]", real=True)
        c_subs[mesh._n_plus_syms[d]] = sp.Symbol(f"nf[{d}]", real=True)
        c_subs[mesh._n_syms[d]] = sp.Symbol(f"nf[{d}]", real=True)
    c_subs[mesh._h_plus_sym] = sp.Symbol("h_cell_p", real=True)
    c_subs[mesh._h_minus_sym] = sp.Symbol("h_cell_m", real=True)
    c_subs[mesh._h_sym] = sp.Symbol("h_cell_p", real=True)
    c_subs[mesh._facet_area_sym] = sp.Symbol("facet_area", real=True)
    c_subs[mesh._facet_diam_sym] = sp.Symbol("facet_diam", real=True)
    for gi in range(dim):
        for gj in range(gi, dim):
            c_subs[mesh._G_syms[gi][gj]] = sp.Symbol(f"G_p[{gi}][{gj}]", real=True)
            c_subs[mesh._G_plus_syms[gi][gj]] = sp.Symbol(f"G_p[{gi}][{gj}]", real=True)
            c_subs[mesh._G_minus_syms[gi][gj]] = sp.Symbol(f"G_m[{gi}][{gj}]", real=True)

    for const in ordered_consts:
        off = const_c_offsets[const.count()]
        for i, ks in enumerate(const._syms):
            c_subs[ks] = sp.Symbol(f"c[{off + i}]", real=True)

    coeff_val_cnames: Dict[Tuple[int, str], List[List[str]]] = {}
    coeff_grad_cnames: Dict[Tuple[int, str], List[List[List[str]]]] = {}
    for c_idx, coeff in enumerate(ordered_coeffs):
        for side, stag in (("+", "p"), ("-", "m")):
            b_vnames = []
            b_gnames = []
            for b_i, blk in enumerate(coeff.space.blocks):
                vn = []
                gn = []
                for comp in range(blk.value_size):
                    vname = f"cf{c_idx}_{stag}_b{b_i}_c{comp}"
                    vn.append(vname)
                    c_subs[coeff._block_val_syms_side[side][b_i][comp]] = sp.Symbol(vname, real=True)
                    g_row = []
                    for d in range(dim):
                        gc = f"gcf{c_idx}_{stag}_b{b_i}_c{comp}_d{d}"
                        g_row.append(gc)
                        c_subs[coeff._block_grad_syms_side[side][b_i][comp][d]] = sp.Symbol(gc, real=True)
                    gn.append(g_row)
                b_vnames.append(vn)
                b_gnames.append(gn)
            coeff_val_cnames[(coeff.count(), side)] = b_vnames
            coeff_grad_cnames[(coeff.count(), side)] = b_gnames

    itbl = make_interior_facet_quadrature_tables(gname, quad_degree)
    nf_cnt = itbl.num_facets
    nperm = itbl.num_perms
    nq = itbl.num_qpts

    tab_N: Dict[str, np.ndarray] = {}
    tab_dN: Dict[str, np.ndarray] = {}
    for sg, nn_s in space_geoms.items():
        N_all = np.zeros((nf_cnt, nperm, nq, nn_s), dtype=np.float64)
        dN_all = np.zeros((nf_cnt, nperm, nq, nn_s, dim), dtype=np.float64)
        for f_i in range(nf_cnt):
            for p_i in range(nperm):
                Nf, dNf = evaluate_shape_functions(sg, itbl.xi_pts_perm[f_i, p_i])
                N_all[f_i, p_i] = Nf
                dN_all[f_i, p_i] = dNf
        tab_N[sg] = N_all
        tab_dN[sg] = dN_all

    def _emit_one(fn_name: str, expr_entries: List[Tuple[str, sp.Expr]], is_jacobian: bool) -> str:
        nonzero = [(k, ex) for k, ex in expr_entries if ex != 0]
        if not nonzero:
            return ""

        used_syms = set()
        for _, ex in nonzero:
            used_syms |= ex.free_symbols

        needs_x = any(mesh._x_syms[d] in used_syms for d in range(dim))
        needs_hp = (mesh._h_plus_sym in used_syms) or (mesh._h_sym in used_syms)
        needs_hm = mesh._h_minus_sym in used_syms
        needs_farea = mesh._facet_area_sym in used_syms
        needs_fdiam = mesh._facet_diam_sym in used_syms
        needs_Gp = any(
            (mesh._G_syms[gi][gj] in used_syms) or (mesh._G_plus_syms[gi][gj] in used_syms)
            for gi in range(dim) for gj in range(gi, dim)
        )
        needs_Gm = any(mesh._G_minus_syms[gi][gj] in used_syms for gi in range(dim) for gj in range(gi, dim))

        needed_cvals: set = set()
        needed_cgrads: set = set()
        for coeff in ordered_coeffs:
            cid = coeff.count()
            for side in ("+", "-"):
                for b_i, blk in enumerate(coeff.space.blocks):
                    for comp in range(blk.value_size):
                        if coeff._block_val_syms_side[side][b_i][comp] in used_syms:
                            needed_cvals.add((cid, side, b_i, comp))
                        for d in range(dim):
                            if coeff._block_grad_syms_side[side][b_i][comp][d] in used_syms:
                                needed_cgrads.add((cid, side, b_i, comp, d))

        needed_grad_geoms_side: Dict[str, set] = {"+": set(), "-": set()}
        for cid, side, b_i, _, _ in needed_cgrads:
            for c_obj in ordered_coeffs:
                if c_obj.count() == cid:
                    needed_grad_geoms_side[side].add(c_obj.space.blocks[b_i].geometry_name)

        side_str = ("+", "-")
        if not is_jacobian:
            for i in range(M2):
                if any(r1[i][d] != 0 for d in range(dim)):
                    needed_grad_geoms_side[side_str[v_comps[i][0]]].add(v_comps[i][5].geometry_name)
        else:
            for i in range(M2):
                for j in range(M2):
                    if any(K01[i][j][d] != 0 for d in range(dim)):
                        needed_grad_geoms_side[side_str[u_comps[j][0]]].add(u_comps[j][5].geometry_name)
                    if any(K10[i][d][j] != 0 for d in range(dim)):
                        needed_grad_geoms_side[side_str[v_comps[i][0]]].add(v_comps[i][5].geometry_name)
                    if any(K11[i][d1][j][d2] != 0 for d1 in range(dim) for d2 in range(dim)):
                        needed_grad_geoms_side[side_str[v_comps[i][0]]].add(v_comps[i][5].geometry_name)
                        needed_grad_geoms_side[side_str[u_comps[j][0]]].add(u_comps[j][5].geometry_name)

        subbed = [unwrap_stop_grad(ex.xreplace(c_subs)) for _, ex in nonzero]
        cse_repls, cse_reduced = sp.cse(subbed, symbols=sp.numbered_symbols("t"))
        reduced_map = {k: red for (k, _), red in zip(nonzero, cse_reduced)}

        lines = [
            f"void {fn_name}(double* A, const double* w, const double* c,",
            "    const double* coordinate_dofs, const int* entity_local_index,",
            "    const uint8_t* quadrature_permutation, void* custom_data) {",
            "  (void)w; (void)c; (void)custom_data;",
            "  const int fp = entity_local_index[0];",
            "  const int fm = entity_local_index[1];",
            "  const int pp = quadrature_permutation ? (int)quadrature_permutation[0] : 0;",
            "  const int pm = quadrature_permutation ? (int)quadrature_permutation[1] : 0;",
            "  const double* coords_p = coordinate_dofs;",
            f"  const double* coords_m = coordinate_dofs + {3 * nn_geom};",
            "  (void)coords_m;",
            "  const double* w_p = w;",
            f"  const double* w_m = w + {num_w_per_cell};",
            "  (void)w_p; (void)w_m;",
            f"  static const double RW[{nf_cnt}][{nq}] = {_format_c_array_2d(itbl.ref_weights)};",
            f"  static const double RN[{nf_cnt}][{dim}] = {_format_c_array_2d(itbl.ref_normals)};",
        ]

        all_grad_geoms = needed_grad_geoms_side["+"] | needed_grad_geoms_side["-"]
        for sg, nn_s in space_geoms.items():
            lines.append(
                f"  static const double N_{sg}[{nf_cnt}][{nperm}][{nq}][{nn_s}] = {_format_c_array_4d(tab_N[sg])};"
            )
            if sg == gname or sg in all_grad_geoms:
                lines.append(
                    f"  static const double DN_{sg}[{nf_cnt}][{nperm}][{nq}][{nn_s}][{dim}] = {_format_c_array_5d(tab_dN[sg])};"
                )

        for b_idx, blk_map in enumerate(dof_map_per_block):
            nn_b = len(blk_map)
            vs_b = len(blk_map[0])
            rows_str = ", ".join("{" + ", ".join(str(x) for x in r) + "}" for r in blk_map)
            lines.append(f"  static const int DMAP_{b_idx}[{nn_b}][{vs_b}] = {{{rows_str}}};")

        if needs_hp:
            lines.extend(_emit_cell_diameter_c(dim, spec.num_vertices, "coords_p", "h_cell_p"))
        if needs_hm:
            lines.extend(_emit_cell_diameter_c(dim, spec.num_vertices, "coords_m", "h_cell_m"))
        if needs_fdiam:
            lines.extend(_emit_facet_diameter_c(dim, spec, "coords_p", "fp", "facet_diam"))
        if needs_farea:
            lines.append("  double facet_area = 0.0;")
            lines.append(f"  for (int qf = 0; qf < {nq}; ++qf) {{")
            lines.extend(_emit_jacobian_and_grad_c(dim, spec.topological_dim, nn_geom, f"DN_{gname}[fp][pp][qf]", "coords_p", "_fa"))
            for r in range(dim):
                mn_terms = " + ".join(f"iJT_fa[{r}][{s}]*RN[fp][{s}]" for s in range(dim))
                lines.append(f"    const double mn_fa{r} = {mn_terms};")
            mnorm_terms = " + ".join(f"mn_fa{r}*mn_fa{r}" for r in range(dim))
            lines.append(f"    facet_area += fabs(detJ_fa) * sqrt({mnorm_terms}) * RW[fp][qf];")
            lines.append("  }")

        if allow_custom_quadrature:
            lines.append("  const SandboxElementStateC* sb_st = (const SandboxElementStateC*)custom_data;")
            lines.append("  const int use_cq = (sb_st && sb_st->use_custom_quadrature) ? 1 : 0;")
            lines.append(f"  const int nq_eff = use_cq ? (int)sb_st->custom_num_qpts : {nq};")
            lines.append("  for (int q = 0; q < nq_eff; ++q) {")
            for sg, nn_s in space_geoms.items():
                has_dn = (sg == gname or sg in all_grad_geoms)
                for stag, fvar, pvar, qptr in (("p", "fp", "pp", "custom_qpts_plus"), ("m", "fm", "pm", "custom_qpts_minus")):
                    lines.append(f"    double cur_N_{stag}_{sg}[{nn_s}];")
                    lines.append(f"    double cur_DN_{stag}_{sg}[{nn_s}][{dim}];")
                    lines.append("    if (use_cq) {")
                    lines.append(f"      sandbox_eval_shape_{sg}(sb_st->{qptr} + 3 * q, cur_N_{stag}_{sg}, cur_DN_{stag}_{sg});")
                    lines.append("    } else {")
                    lines.append(f"      for (int a = 0; a < {nn_s}; ++a) {{")
                    lines.append(f"        cur_N_{stag}_{sg}[a] = N_{sg}[{fvar}][{pvar}][q][a];")
                    if has_dn:
                        for s_i in range(dim):
                            lines.append(f"        cur_DN_{stag}_{sg}[a][{s_i}] = DN_{sg}[{fvar}][{pvar}][q][a][{s_i}];")
                    lines.append("      }")
                    lines.append("    }")
                    lines.append(f"    (void)cur_N_{stag}_{sg}; (void)cur_DN_{stag}_{sg};")
            dn_p_geom = f"cur_DN_p_{gname}"
            dn_m_geom = f"cur_DN_m_{gname}"
            n_p_geom = f"cur_N_p_{gname}"
        else:
            lines.append(f"  for (int q = 0; q < {nq}; ++q) {{")
            dn_p_geom = f"DN_{gname}[fp][pp][q]"
            dn_m_geom = f"DN_{gname}[fm][pm][q]"
            n_p_geom = f"N_{gname}[fp][pp][q]"

        lines.extend(_emit_jacobian_and_grad_c(dim, spec.topological_dim, nn_geom, dn_p_geom, "coords_p", "_p"))
        if needs_Gp:
            lines.extend(_emit_metric_tensor_c(dim, spec.topological_dim, "_p"))
        if needed_grad_geoms_side["-"] or needs_Gm:
            lines.extend(_emit_jacobian_and_grad_c(dim, spec.topological_dim, nn_geom, dn_m_geom, "coords_m", "_m"))
            if needs_Gm:
                lines.extend(_emit_metric_tensor_c(dim, spec.topological_dim, "_m"))

        if allow_custom_quadrature:
            lines.append(f"    double nf[{dim}];")
            lines.append("    double wq = 0.0;")
            lines.append("    if (use_cq) {")
            for r in range(dim):
                lines.append(f"      nf[{r}] = sb_st->custom_normals[3 * q + {r}];")
            lines.append("      wq = sb_st->custom_qwts[q];")
            lines.append("    } else {")
            for r in range(dim):
                mn_terms = " + ".join(f"iJT_p[{r}][{s}]*RN[fp][{s}]" for s in range(dim))
                lines.append(f"      const double mn{r} = {mn_terms};")
            mnorm_terms = " + ".join(f"mn{r}*mn{r}" for r in range(dim))
            lines.append(f"      const double mnorm = sqrt({mnorm_terms});")
            for r in range(dim):
                lines.append(f"      nf[{r}] = mn{r} / mnorm;")
            lines.append("      wq = fabs(detJ_p) * mnorm * RW[fp][q];")
            lines.append("    }")
            lines.append("    (void)nf;")
        elif dim == 2:
            lines.extend([
                "    const double mn0 = iJT_p[0][0]*RN[fp][0] + iJT_p[0][1]*RN[fp][1];",
                "    const double mn1 = iJT_p[1][0]*RN[fp][0] + iJT_p[1][1]*RN[fp][1];",
                "    const double mnorm = sqrt(mn0*mn0 + mn1*mn1);",
                "    const double nf[2] = { mn0 / mnorm, mn1 / mnorm };",
                "    (void)nf;",
                "    const double wq = fabs(detJ_p) * mnorm * RW[fp][q];",
            ])
        else:
            lines.extend([
                "    const double mn0 = iJT_p[0][0]*RN[fp][0] + iJT_p[0][1]*RN[fp][1] + iJT_p[0][2]*RN[fp][2];",
                "    const double mn1 = iJT_p[1][0]*RN[fp][0] + iJT_p[1][1]*RN[fp][1] + iJT_p[1][2]*RN[fp][2];",
                "    const double mn2 = iJT_p[2][0]*RN[fp][0] + iJT_p[2][1]*RN[fp][1] + iJT_p[2][2]*RN[fp][2];",
                "    const double mnorm = sqrt(mn0*mn0 + mn1*mn1 + mn2*mn2);",
                "    const double nf[3] = { mn0 / mnorm, mn1 / mnorm, mn2 / mnorm };",
                "    (void)nf;",
                "    const double wq = fabs(detJ_p) * mnorm * RW[fp][q];",
            ])

        if needs_x:
            lines.append(f"    double xq[{dim}] = {{0}};")
            lines.append(f"    for (int a = 0; a < {nn_geom}; ++a) {{")
            lines.append(f"      const double na = {n_p_geom}[a];")
            for d in range(dim):
                lines.append(f"      xq[{d}] += na * coords_p[3 * a + {d}];")
            lines.append("    }")

        for side, stag, fvar, pvar in (("+", "p", "fp", "pp"), ("-", "m", "fm", "pm")):
            for sg in sorted(needed_grad_geoms_side[side]):
                nn_s = space_geoms[sg]
                dn_s_ref = f"cur_DN_{stag}_{sg}" if allow_custom_quadrature else f"DN_{sg}[{fvar}][{pvar}][q]"
                lines.append(f"    double dNdx_{stag}_{sg}[{nn_s}][{dim}];")
                lines.append(f"    for (int a = 0; a < {nn_s}; ++a) {{")
                for r in range(dim):
                    terms = " + ".join(
                        f"iJT_{stag}[{r}][{s}] * {dn_s_ref}[a][{s}]" for s in range(dim)
                    )
                    lines.append(f"      dNdx_{stag}_{sg}[a][{r}] = {terms};")
                lines.append("    }")

        for coeff in ordered_coeffs:
            cid = coeff.count()
            for side, stag, fvar, pvar, wvar in (
                ("+", "p", "fp", "pp", "w_p"),
                ("-", "m", "fm", "pm", "w_m"),
            ):
                off = coeff_w_offsets[cid]
                for b_i, blk in enumerate(coeff.space.blocks):
                    sg = blk.geometry_name
                    nn_b = blk.num_nodes
                    vs_b = blk.value_size
                    n_s_ref = f"cur_N_{stag}_{sg}" if allow_custom_quadrature else f"N_{sg}[{fvar}][{pvar}][q]"
                    for comp in range(vs_b):
                        if (cid, side, b_i, comp) in needed_cvals:
                            vname = coeff_val_cnames[(cid, side)][b_i][comp]
                            lines.append(f"    double {vname} = 0.0;")
                            lines.append(
                                f"    for (int a = 0; a < {nn_b}; ++a) {vname} += {n_s_ref}[a] * {wvar}[{off} + a * {vs_b} + {comp}];"
                            )
                        for d in range(dim):
                            if (cid, side, b_i, comp, d) in needed_cgrads:
                                gname_c = coeff_grad_cnames[(cid, side)][b_i][comp][d]
                                lines.append(f"    double {gname_c} = 0.0;")
                                lines.append(
                                    f"    for (int a = 0; a < {nn_b}; ++a) {gname_c} += dNdx_{stag}_{sg}[a][{d}] * {wvar}[{off} + a * {vs_b} + {comp}];"
                                )
                    off += nn_b * vs_b

        for sym, ex in cse_repls:
            lines.append(f"    const double {sym} = {sp.ccode(ex)};")

        def _n_side(s_idx: int, sg: str) -> str:
            if allow_custom_quadrature:
                return f"cur_N_p_{sg}" if s_idx == 0 else f"cur_N_m_{sg}"
            return f"N_{sg}[fp][pp][q]" if s_idx == 0 else f"N_{sg}[fm][pm][q]"

        def _dn_side(s_idx: int, sg: str) -> str:
            return f"dNdx_p_{sg}" if s_idx == 0 else f"dNdx_m_{sg}"

        def _dof_side(s_idx: int, b_idx: int, idx_var: str, comp_idx: int) -> str:
            base = f"DMAP_{b_idx}[{idx_var}][{comp_idx}]"
            return base if s_idx == 0 else f"({num_dofs_per_cell} + {base})"

        if not is_jacobian:
            for i in range(M2):
                si, b_i, c_i, _, _, blk_i = v_comps[i]
                sg_i = blk_i.geometry_name
                nn_i = blk_i.num_nodes
                has_r0 = f"r0_{i}" in reduced_map
                r1_dims = [d for d in range(dim) if f"r1_{i}_{d}" in reduced_map]
                if not has_r0 and not r1_dims:
                    continue
                if has_r0:
                    lines.append(f"    const double val_r0_{i} = wq * ({sp.ccode(reduced_map[f'r0_{i}'])});")
                for d in r1_dims:
                    lines.append(f"    const double val_r1_{i}_{d} = wq * ({sp.ccode(reduced_map[f'r1_{i}_{d}'])});")
                lines.append(f"    for (int a = 0; a < {nn_i}; ++a) {{")
                terms = []
                if has_r0:
                    terms.append(f"val_r0_{i} * {_n_side(si, sg_i)}[a]")
                for d in r1_dims:
                    terms.append(f"val_r1_{i}_{d} * {_dn_side(si, sg_i)}[a][{d}]")
                lines.append(f"      A[{_dof_side(si, b_i, 'a', c_i)}] += {' + '.join(terms)};")
                lines.append("    }")
        else:
            for i in range(M2):
                si, b_i, c_i, _, _, blk_i = v_comps[i]
                sg_i = blk_i.geometry_name
                nn_i = blk_i.num_nodes
                for j in range(M2):
                    sj, b_j, c_j, _, _, blk_j = u_comps[j]
                    sg_j = blk_j.geometry_name
                    nn_j = blk_j.num_nodes

                    k00_k = f"k00_{i}_{j}"
                    has_00 = k00_k in reduced_map
                    d01_list = [d2 for d2 in range(dim) if f"k01_{i}_{j}_{d2}" in reduced_map]
                    d10_list = [d1 for d1 in range(dim) if f"k10_{i}_{d1}_{j}" in reduced_map]
                    d11_list = [
                        (d1, d2) for d1 in range(dim) for d2 in range(dim)
                        if f"k11_{i}_{d1}_{j}_{d2}" in reduced_map
                    ]
                    if not (has_00 or d01_list or d10_list or d11_list):
                        continue

                    if has_00:
                        lines.append(f"    const double v00_{i}_{j} = wq * ({sp.ccode(reduced_map[k00_k])});")
                    for d2 in d01_list:
                        lines.append(f"    const double v01_{i}_{j}_{d2} = wq * ({sp.ccode(reduced_map[f'k01_{i}_{j}_{d2}'])});")
                    for d1 in d10_list:
                        lines.append(f"    const double v10_{i}_{d1}_{j} = wq * ({sp.ccode(reduced_map[f'k10_{i}_{d1}_{j}'])});")
                    for d1, d2 in d11_list:
                        lines.append(f"    const double v11_{i}_{d1}_{j}_{d2} = wq * ({sp.ccode(reduced_map[f'k11_{i}_{d1}_{j}_{d2}'])});")

                    lines.append(f"    for (int a = 0; a < {nn_i}; ++a) {{")
                    lines.append(f"      const int row_a = ({_dof_side(si, b_i, 'a', c_i)}) * {total_dofs};")
                    if has_00 or d10_list:
                        p_terms = []
                        if has_00:
                            p_terms.append(f"v00_{i}_{j} * {_n_side(si, sg_i)}[a]")
                        for d1 in d10_list:
                            p_terms.append(f"v10_{i}_{d1}_{j} * {_dn_side(si, sg_i)}[a][{d1}]")
                        lines.append(f"      const double fa_u = {' + '.join(p_terms)};")
                    g_d2s = sorted(set(d01_list) | {d2 for _, d2 in d11_list})
                    for d2 in g_d2s:
                        g_terms = []
                        if d2 in d01_list:
                            g_terms.append(f"v01_{i}_{j}_{d2} * {_n_side(si, sg_i)}[a]")
                        for d1, d2_ in d11_list:
                            if d2_ == d2:
                                g_terms.append(f"v11_{i}_{d1}_{j}_{d2} * {_dn_side(si, sg_i)}[a][{d1}]")
                        lines.append(f"      const double fa_g{d2} = {' + '.join(g_terms)};")
                    lines.append(f"      for (int b = 0; b < {nn_j}; ++b) {{")
                    b_terms = []
                    if has_00 or d10_list:
                        b_terms.append(f"fa_u * {_n_side(sj, sg_j)}[b]")
                    for d2 in g_d2s:
                        b_terms.append(f"fa_g{d2} * {_dn_side(sj, sg_j)}[b][{d2}]")
                    lines.append(f"        A[row_a + ({_dof_side(sj, b_j, 'b', c_j)})] += {' + '.join(b_terms)};")
                    lines.append("      }")
                    lines.append("    }")

        lines.append("  }")
        lines.append("}")
        return "\n".join(lines)

    res_entries: List[Tuple[str, sp.Expr]] = []
    for i in range(M2):
        res_entries.append((f"r0_{i}", r0[i]))
        for d in range(dim):
            res_entries.append((f"r1_{i}_{d}", r1[i][d]))

    jac_entries: List[Tuple[str, sp.Expr]] = []
    for i in range(M2):
        for j in range(M2):
            jac_entries.append((f"k00_{i}_{j}", K00[i][j]))
            for d2 in range(dim):
                jac_entries.append((f"k01_{i}_{j}_{d2}", K01[i][j][d2]))
            for d1 in range(dim):
                jac_entries.append((f"k10_{i}_{d1}_{j}", K10[i][d1][j]))
                for d2 in range(dim):
                    jac_entries.append((f"k11_{i}_{d1}_{j}_{d2}", K11[i][d1][j][d2]))

    c_res = _emit_one(fn_res_name, res_entries, is_jacobian=False) if emit_residual else ""
    c_jac = _emit_one(fn_jac_name, jac_entries, is_jacobian=True)
    code = "\n\n".join(part for part in (c_res, c_jac) if part)
    return code, bool(c_res), bool(c_jac)


_INTEGRATION_METHOD_MAP: Dict[str, int] = {
    "GI_GAUSS_1": 0,
    "GI_GAUSS_2": 1,
    "GI_GAUSS_3": 2,
    "GI_GAUSS_4": 3,
    "GI_GAUSS_5": 4,
    "GI_LOBATTO_1": 5,
}


def _resolve_integration_method(method_spec: Any) -> int:
    """Resolve None / int / 'GI_GAUSS_*' string into Kratos GeometryData::IntegrationMethod int (-1 = default)."""
    if method_spec is None:
        return -1
    if isinstance(method_spec, int):
        if method_spec < -1 or method_spec > 5:
            raise ValueError(f"Unsupported integration method index {method_spec}; expected -1..5.")
        return int(method_spec)
    key = str(method_spec).strip().upper()
    if key.startswith("INTEGRATIONMETHOD."):
        key = key.split(".", 1)[1]
    if key not in _INTEGRATION_METHOD_MAP:
        raise ValueError(
            f"Unsupported integration method '{method_spec}'. Expected one of {sorted(_INTEGRATION_METHOD_MAP.keys())}."
        )
    return _INTEGRATION_METHOD_MAP[key]


def _sanitize_c_ident(name: str) -> str:
    return "".join(ch if (ch.isalnum() or ch == "_") else "_" for ch in name)


def _normalize_postprocess_item(raw_val: Any, default_qdeg: int) -> Tuple[str, List[sp.Expr], int, int, int]:
    """Normalize a postprocess value into `(kind, flat_exprs, rows, cols, qdeg)`."""
    if isinstance(raw_val, Form):
        total_expr = sp.S.Zero
        qdeg = default_qdeg
        for itg in raw_val.integrals():
            if itg.integral_type != "cell":
                raise ValueError(
                    f"Post-processing Form integrals must be cell integrals (dx), got '{itg.integral_type}'."
                )
            total_expr = total_expr + itg.integrand
            if "quadrature_degree" in itg.metadata:
                qdeg = max(qdeg, int(itg.metadata["quadrature_degree"]))
        return "elemental_integral", [_to_sympy(total_expr)], 1, 1, qdeg

    expr = _to_sympy(raw_val)
    if isinstance(expr, sp.MatrixBase):
        r, c = int(expr.rows), int(expr.cols)
        if r == 1 and c == 1:
            return "gauss_points", [expr[0, 0]], 1, 1, default_qdeg
        if c == 1:
            return "gauss_points", [expr[i, 0] for i in range(r)], r, 1, default_qdeg
        if r == 1:
            return "gauss_points", [expr[0, j] for j in range(c)], c, 1, default_qdeg
        flat = [expr[i, j] for i in range(r) for j in range(c)]
        return "gauss_points", flat, r, c, default_qdeg
    return "gauss_points", [expr], 1, 1, default_qdeg


def _generate_postprocess_c_kernel(
    fn_name: str,
    kind: str,
    flat_exprs: Sequence[sp.Expr],
    spec: GeometryMapSpec,
    mesh,
    qpts: np.ndarray,
    qwts: np.ndarray,
    ordered_coeffs: Sequence[Coefficient],
    coeff_w_offsets: Dict[int, int],
    ordered_consts: Sequence[Constant],
    const_c_offsets: Dict[int, int],
    gp_states: Sequence[GaussPointState],
) -> str:
    """Emit a C99 post-processing kernel adhering to SandboxTabulateTensorFloat64.

    - kind == 'gauss_points': writes `A[q * val_size + k]` for each integration point q.
    - kind == 'elemental_integral': accumulates `A[k] += wq * val_k` over the cell quadrature rule.
    """
    dim = spec.dim
    tdim = spec.topological_dim
    gname = spec.kratos_name
    nn_geom = spec.num_nodes
    nq = int(qpts.shape[0])
    val_size = len(flat_exprs)

    sym_pairs: List[Tuple[int, int]] = [(i, j) for i in range(dim) for j in range(i, dim)]
    P = len(sym_pairs)

    cl_calls = _extract_cl_calls(flat_exprs)
    used_syms: set = set()
    for ex in flat_exprs:
        if hasattr(ex, "free_symbols"):
            used_syms |= ex.free_symbols
    used_syms |= _cl_call_input_symbols(cl_calls)

    needs_x = any(mesh._x_syms[d] in used_syms for d in range(dim))
    needs_h = mesh._h_sym in used_syms
    needs_G = any(mesh._G_syms[gi][gj] in used_syms for gi in range(dim) for gj in range(gi, dim))
    needed_gp_reads = [
        (st_idx, ci, st.offset + ci)
        for st_idx, st in enumerate(gp_states)
        for ci in range(st.size)
        if st._syms[ci] in used_syms
    ]
    needs_state_ptr = bool(needed_gp_reads) or bool(cl_calls)

    needed_coeff_vals: set = set()
    needed_coeff_grads: set = set()
    needed_coeff_hesses: set = set()
    space_geoms: Dict[str, int] = {gname: nn_geom}
    piola_fams: Dict[str, int] = {}
    for coeff in ordered_coeffs:
        cid = coeff.count()
        for b_i, blk in enumerate(coeff.space.blocks):
            if blk.is_piola:
                piola_fams[blk.family] = blk.num_nodes
            else:
                space_geoms[blk.geometry_name] = blk.num_nodes
            for comp in range(blk.value_size):
                if coeff._block_val_syms[b_i][comp] in used_syms:
                    needed_coeff_vals.add((cid, b_i, comp))
                for d in range(dim):
                    if coeff._block_grad_syms[b_i][comp][d] in used_syms:
                        needed_coeff_grads.add((cid, b_i, comp, d))
                for p, (d1, d2) in enumerate(sym_pairs):
                    if coeff._block_hess_syms[b_i][comp][d1][d2] in used_syms:
                        needed_coeff_hesses.add((cid, b_i, comp, p))

    needed_grad_geoms: set = set()
    needed_hess_geoms: set = set()
    for cid, b_i, _, _ in needed_coeff_grads:
        for c_obj in ordered_coeffs:
            if c_obj.count() == cid and not c_obj.space.blocks[b_i].is_piola:
                needed_grad_geoms.add(c_obj.space.blocks[b_i].geometry_name)
    for cid, b_i, _, _ in needed_coeff_hesses:
        for c_obj in ordered_coeffs:
            if c_obj.count() == cid and not c_obj.space.blocks[b_i].is_piola:
                needed_hess_geoms.add(c_obj.space.blocks[b_i].geometry_name)
    if needed_hess_geoms:
        needed_grad_geoms |= needed_hess_geoms

    # Evaluate shape tables at the exact target points qpts
    tab_N: Dict[str, np.ndarray] = {}
    tab_dN: Dict[str, np.ndarray] = {}
    tab_ddN: Dict[str, np.ndarray] = {}
    for sg in space_geoms:
        N_q, dN_q = evaluate_shape_functions(sg, qpts)
        tab_N[sg] = N_q
        tab_dN[sg] = dN_q
    if needed_hess_geoms:
        tab_ddN[gname] = evaluate_shape_function_hessians(gname, qpts)
        for sg in needed_hess_geoms:
            if sg not in tab_ddN:
                tab_ddN[sg] = evaluate_shape_function_hessians(sg, qpts)
    tab_pphi: Dict[str, np.ndarray] = {}
    tab_pdphi: Dict[str, np.ndarray] = {}
    for fam in piola_fams:
        pphi_q, pdphi_q = evaluate_piola_basis(fam, gname, qpts)
        tab_pphi[fam] = pphi_q
        tab_pdphi[fam] = pdphi_q

    # Build symbol -> C expression substitutions
    c_subs: Dict[sp.Symbol, sp.Symbol] = {}
    for d in range(dim):
        c_subs[mesh._x_syms[d]] = sp.Symbol(f"xq[{d}]", real=True)
    c_subs[mesh._h_sym] = sp.Symbol("h_cell", real=True)
    for gi in range(dim):
        for gj in range(gi, dim):
            c_subs[mesh._G_syms[gi][gj]] = sp.Symbol(f"G_m[{gi}][{gj}]", real=True)
    for st_idx, st in enumerate(gp_states):
        for ci, ssym in enumerate(st._syms):
            c_subs[ssym] = sp.Symbol(f"gps_{st_idx}_{ci}", real=True)

    coeff_val_cnames: Dict[int, List[List[str]]] = {}
    coeff_grad_cnames: Dict[int, List[List[List[str]]]] = {}
    coeff_hess_cnames: Dict[int, List[List[List[str]]]] = {}
    for coeff in ordered_coeffs:
        cid = coeff.count()
        v_blks, g_blks, h_blks = [], [], []
        for b_i, blk in enumerate(coeff.space.blocks):
            v_c, g_c, h_c = [], [], []
            for comp in range(blk.value_size):
                vn = f"cv_{cid}_{b_i}_{comp}"
                v_c.append(vn)
                c_subs[coeff._block_val_syms[b_i][comp]] = sp.Symbol(vn, real=True)
                gd = []
                for d in range(dim):
                    gn = f"cg_{cid}_{b_i}_{comp}_{d}"
                    gd.append(gn)
                    c_subs[coeff._block_grad_syms[b_i][comp][d]] = sp.Symbol(gn, real=True)
                g_c.append(gd)
                hp = []
                for p, (d1, d2) in enumerate(sym_pairs):
                    hn = f"ch_{cid}_{b_i}_{comp}_{p}"
                    hp.append(hn)
                    c_subs[coeff._block_hess_syms[b_i][comp][d1][d2]] = sp.Symbol(hn, real=True)
                h_c.append(hp)
            v_blks.append(v_c)
            g_blks.append(g_c)
            h_blks.append(h_c)
        coeff_val_cnames[cid] = v_blks
        coeff_grad_cnames[cid] = g_blks
        coeff_hess_cnames[cid] = h_blks

    for const in ordered_consts:
        off = const_c_offsets[const.count()]
        for ci, ksym in enumerate(const._syms):
            c_subs[ksym] = sp.Symbol(f"c[{off + ci}]", real=True)

    cl_lines, flat_no_cl = _emit_cl_calls_and_replace(cl_calls, flat_exprs, c_subs)
    subbed_exprs = [unwrap_stop_grad(ex.xreplace(c_subs)) for ex in flat_no_cl]
    cse_repls, cse_reduced = sp.cse(subbed_exprs, symbols=sp.numbered_symbols("t"))

    needs_jacobian = (
        (kind == "elemental_integral")
        or bool(needed_grad_geoms)
        or bool(needed_hess_geoms)
        or bool(piola_fams)
        or needs_G
    )

    lines = [
        f"void {fn_name}(",
        "    double* A, const double* w, const double* c,",
        "    const double* coordinate_dofs, const int* entity_local_index,",
        "    const uint8_t* quadrature_permutation, void* custom_data) {",
        "  (void)A; (void)w; (void)c; (void)coordinate_dofs; (void)entity_local_index; (void)quadrature_permutation; (void)custom_data;",
    ]
    if kind == "elemental_integral":
        lines.append(f"  static const double QW[{nq}] = {_format_c_array_1d(qwts)};")
    for sg, nn_s in space_geoms.items():
        if sg == gname and not needs_x and not any(
            c_obj.space.blocks[b_i].geometry_name == sg
            for cid, b_i, _ in needed_coeff_vals
            for c_obj in ordered_coeffs
            if c_obj.count() == cid and not c_obj.space.blocks[b_i].is_piola
        ):
            pass
        else:
            lines.append(f"  static const double N_{sg}[{nq}][{nn_s}] = {_format_c_array_2d(tab_N[sg])};")
        if (sg == gname and needs_jacobian) or sg in needed_grad_geoms:
            lines.append(
                f"  static const double DN_{sg}[{nq}][{nn_s}][{tdim}] = {_format_c_array_3d(tab_dN[sg])};"
            )
        if needed_hess_geoms and (sg == gname or sg in needed_hess_geoms):
            lines.append(
                f"  static const double DDN_{sg}[{nq}][{nn_s}][{tdim}][{tdim}] = {_format_c_array_4d(tab_ddN[sg])};"
            )
    for fam, nn_p in piola_fams.items():
        lines.append(
            f"  static const double RPHI_{fam}[{nq}][{nn_p}][{dim}] = {_format_c_array_3d(tab_pphi[fam])};"
        )
        lines.append(
            f"  static const double RDPHI_{fam}[{nq}][{nn_p}][{dim}][{dim}] = {_format_c_array_4d(tab_pdphi[fam])};"
        )

    if needs_h:
        lines.extend(_emit_cell_diameter_c(dim, spec.num_vertices))
    if needs_state_ptr:
        lines.append("  const SandboxElementStateC* sb_st = (const SandboxElementStateC*)custom_data;")

    lines.append(f"  for (int q = 0; q < {nq}; ++q) {{")
    if needs_jacobian:
        lines.extend(_emit_jacobian_and_grad_c(dim, tdim, nn_geom, f"DN_{gname}[q]"))
    if needs_G:
        lines.extend(_emit_metric_tensor_c(dim, tdim))
    if kind == "elemental_integral":
        lines.append("    const double wq = fabs(detJ) * QW[q];")

    for st_idx, ci, slot in needed_gp_reads:
        lines.append(
            f"    const double gps_{st_idx}_{ci} = (sb_st && sb_st->committed_state && (size_t)q < sb_st->num_gauss_points) "
            f"? sb_st->committed_state[(size_t)q * sb_st->state_stride + {slot}] : 0.0;"
        )

    if needs_x:
        lines.append(f"    double xq[{dim}] = {{0}};")
        lines.append(f"    for (int a = 0; a < {nn_geom}; ++a) {{")
        lines.append(f"      const double na = N_{gname}[q][a];")
        for d in range(dim):
            lines.append(f"      xq[{d}] += na * coordinate_dofs[3 * a + {d}];")
        lines.append("    }")

    for sg in sorted(needed_grad_geoms):
        nn_s = space_geoms[sg]
        lines.append(f"    double dNdx_{sg}[{nn_s}][{dim}];")
        lines.append(f"    for (int a = 0; a < {nn_s}; ++a) {{")
        for r in range(dim):
            terms = " + ".join(f"iJT[{r}][{s}] * DN_{sg}[q][a][{s}]" for s in range(tdim))
            lines.append(f"      dNdx_{sg}[a][{r}] = {terms};")
        lines.append("    }")

    if needed_hess_geoms:
        lines.append(f"    double d2x[{dim}][{tdim}][{tdim}] = {{{{{{0}}}}}};")
        lines.append(f"    for (int b = 0; b < {nn_geom}; ++b) {{")
        for k in range(dim):
            lines.append(f"      const double xbk{k} = coordinate_dofs[3 * b + {k}];")
        for r in range(tdim):
            for s in range(tdim):
                lines.append(f"      const double ddn_b_{r}_{s} = DDN_{gname}[q][b][{r}][{s}];")
                for k in range(dim):
                    lines.append(f"      d2x[{k}][{r}][{s}] += xbk{k} * ddn_b_{r}_{s};")
        lines.append("    }")
        for sg in sorted(needed_hess_geoms):
            nn_s = space_geoms[sg]
            lines.append(f"    double ddNdx_{sg}[{nn_s}][{dim}][{dim}];")
            lines.append(f"    for (int a = 0; a < {nn_s}; ++a) {{")
            lines.append(f"      double corr[{tdim}][{tdim}];")
            for r in range(tdim):
                for s in range(tdim):
                    sub_terms = " - ".join(f"d2x[{k}][{r}][{s}] * dNdx_{sg}[a][{k}]" for k in range(dim))
                    lines.append(f"      corr[{r}][{s}] = DDN_{sg}[q][a][{r}][{s}] - {sub_terms};")
            for gi in range(dim):
                for gj in range(gi, dim):
                    h_terms = " + ".join(
                        f"iJT[{gi}][{r}] * iJT[{gj}][{s}] * corr[{r}][{s}]"
                        for r in range(tdim) for s in range(tdim)
                    )
                    lines.append(f"      ddNdx_{sg}[a][{gi}][{gj}] = {h_terms};")
                    if gj != gi:
                        lines.append(f"      ddNdx_{sg}[a][{gj}][{gi}] = ddNdx_{sg}[a][{gi}][{gj}];")
            lines.append("    }")

    for fam, nn_p in sorted(piola_fams.items()):
        lines.append(f"    double PHI_{fam}[{nn_p}][{dim}];")
        lines.append(f"    double DPHI_{fam}[{nn_p}][{dim}][{dim}];")
        lines.append(f"    for (int a = 0; a < {nn_p}; ++a) {{")
        lines.append(f"      for (int pi = 0; pi < {dim}; ++pi) {{")
        if fam == "RT":
            v_sum = " + ".join(f"J[pi][{k}] * RPHI_{fam}[q][a][{k}]" for k in range(dim))
            lines.append(f"        PHI_{fam}[a][pi] = ({v_sum}) * inv_det;")
            lines.append(f"        for (int pj = 0; pj < {dim}; ++pj) {{")
            lines.append("          double gsum = 0.0;")
            lines.append(f"          for (int pk = 0; pk < {dim}; ++pk)")
            lines.append(f"            for (int pm = 0; pm < {dim}; ++pm)")
            lines.append(f"              gsum += J[pi][pk] * RDPHI_{fam}[q][a][pk][pm] * iJT[pj][pm];")
            lines.append(f"          DPHI_{fam}[a][pi][pj] = gsum * inv_det;")
            lines.append("        }")
        else:
            v_sum = " + ".join(f"iJT[pi][{k}] * RPHI_{fam}[q][a][{k}]" for k in range(dim))
            lines.append(f"        PHI_{fam}[a][pi] = {v_sum};")
            lines.append(f"        for (int pj = 0; pj < {dim}; ++pj) {{")
            lines.append("          double gsum = 0.0;")
            lines.append(f"          for (int pk = 0; pk < {dim}; ++pk)")
            lines.append(f"            for (int pm = 0; pm < {dim}; ++pm)")
            lines.append(f"              gsum += iJT[pi][pk] * RDPHI_{fam}[q][a][pk][pm] * iJT[pj][pm];")
            lines.append(f"          DPHI_{fam}[a][pi][pj] = gsum;")
            lines.append("        }")
        lines.append("      }")
        lines.append("    }")
        lines.append(f"    (void)PHI_{fam}; (void)DPHI_{fam};")

    for coeff in ordered_coeffs:
        cid = coeff.count()
        off = coeff_w_offsets[cid]
        for b_i, blk in enumerate(coeff.space.blocks):
            nn_b = blk.num_nodes
            dofs_pn = blk.dofs_per_node
            for comp in range(blk.value_size):
                c_slot = 0 if blk.is_piola else comp
                if (cid, b_i, comp) in needed_coeff_vals:
                    vname = coeff_val_cnames[cid][b_i][comp]
                    b_expr = f"PHI_{blk.family}[a][{comp}]" if blk.is_piola else f"N_{blk.geometry_name}[q][a]"
                    lines.append(f"    double {vname} = 0.0;")
                    lines.append(
                        f"    for (int a = 0; a < {nn_b}; ++a) {vname} += {b_expr} * w[{off} + a * {dofs_pn} + {c_slot}];"
                    )
                for d in range(dim):
                    if (cid, b_i, comp, d) in needed_coeff_grads:
                        gname_c = coeff_grad_cnames[cid][b_i][comp][d]
                        gb_expr = (
                            f"DPHI_{blk.family}[a][{comp}][{d}]"
                            if blk.is_piola
                            else f"dNdx_{blk.geometry_name}[a][{d}]"
                        )
                        lines.append(f"    double {gname_c} = 0.0;")
                        lines.append(
                            f"    for (int a = 0; a < {nn_b}; ++a) {gname_c} += {gb_expr} * w[{off} + a * {dofs_pn} + {c_slot}];"
                        )
                for p, (d1, d2) in enumerate(sym_pairs):
                    if (cid, b_i, comp, p) in needed_coeff_hesses:
                        hname_c = coeff_hess_cnames[cid][b_i][comp][p]
                        hb_expr = f"ddNdx_{blk.geometry_name}[a][{d1}][{d2}]"
                        lines.append(f"    double {hname_c} = 0.0;")
                        lines.append(
                            f"    for (int a = 0; a < {nn_b}; ++a) {hname_c} += {hb_expr} * w[{off} + a * {dofs_pn} + {c_slot}];"
                        )
            off += nn_b * dofs_pn

    lines.extend(cl_lines)
    for sym, ex in cse_repls:
        lines.append(f"    const double {sym} = {sp.ccode(ex)};")

    if kind == "gauss_points":
        for k, red_ex in enumerate(cse_reduced):
            lines.append(f"    A[q * {val_size} + {k}] = {sp.ccode(red_ex)};")
    else:
        for k, red_ex in enumerate(cse_reduced):
            lines.append(f"    A[{k}] += wq * ({sp.ccode(red_ex)});")

    lines.append("  }")
    lines.append("}")
    return "\n".join(lines)


def _normalize_parameter_sensitivities(
    param_sens_spec: Any,
    constants: Dict[Any, Any],
) -> List[Tuple[str, Constant]]:
    """Normalize `parameter_sensitivities` into sorted `[(design_var_name, dsl.Constant), ...]`."""
    if not param_sens_spec:
        return []

    def _var_name_from_const_entry(const_obj: Constant, entry: Any) -> str:
        if isinstance(entry, tuple) and len(entry) >= 2 and isinstance(entry[0], str):
            var_obj = entry[1]
            return var_obj.Name() if hasattr(var_obj, "Name") else str(var_obj)
        if hasattr(entry, "Name"):
            return entry.Name()
        return str(const_obj.name)

    out_map: Dict[str, Constant] = {}
    if isinstance(param_sens_spec, dict):
        items = list(param_sens_spec.items())
        for raw_k, const_obj in items:
            if not isinstance(const_obj, Constant):
                raise TypeError(
                    f"parameter_sensitivities dict values must be dsl.Constant, got {type(const_obj).__name__}."
                )
            if const_obj.size != 1:
                raise ValueError(
                    f"Parameter sensitivity currently supports scalar Constants (size=1), got shape {const_obj.shape}."
                )
            dname = raw_k.Name() if hasattr(raw_k, "Name") else str(raw_k)
            out_map[dname] = const_obj
    else:
        seq = [param_sens_spec] if isinstance(param_sens_spec, (Constant, str)) or hasattr(param_sens_spec, "Name") else list(param_sens_spec)
        # Build reverse lookup var_name -> Constant
        by_vname: Dict[str, Constant] = {}
        for c_obj, c_entry in constants.items():
            if isinstance(c_obj, Constant):
                by_vname[_var_name_from_const_entry(c_obj, c_entry)] = c_obj
        for item in seq:
            if isinstance(item, Constant):
                if item.size != 1:
                    raise ValueError(
                        f"Parameter sensitivity currently supports scalar Constants (size=1), got shape {item.shape}."
                    )
                if item not in constants:
                    raise ValueError(
                        f"Constant '{item.name}' requested in parameter_sensitivities is not in `constants`."
                    )
                dname = _var_name_from_const_entry(item, constants[item])
                out_map[dname] = item
            else:
                dname = item.Name() if hasattr(item, "Name") else str(item)
                if dname not in by_vname:
                    raise ValueError(
                        f"Design variable '{dname}' requested in parameter_sensitivities does not match any Constant in `constants`."
                    )
                c_obj = by_vname[dname]
                if c_obj.size != 1:
                    raise ValueError(
                        f"Parameter sensitivity for '{dname}' requires scalar Constant (size=1), got shape {c_obj.shape}."
                    )
                out_map[dname] = c_obj

    return sorted(out_map.items(), key=lambda kv: kv[0])


def _generate_shape_sensitivity_c_kernel(
    fn_name: str,
    integrand: sp.Expr,
    spec: GeometryMapSpec,
    unknown: Coefficient,
    test_fn: TestFunction,
    ordered_coeffs: List[Coefficient],
    coeff_w_offsets: Dict[int, int],
    ordered_consts: List[Constant],
    const_c_offsets: Dict[int, int],
    dof_map_per_block: List[List[List[int]]],
    num_scalar_dofs: int,
    quad_degree: int,
    gp_states: Optional[List[GaussPointState]] = None,
) -> str:
    """Emit an exact analytical C99 shape-sensitivity kernel `dF / dX`.

    Writes row-major `A[(a_g * dim + d_g) * num_scalar_dofs + dof_j]` for each
    geometry node `a_g` (0..num_nodes-1), coordinate direction `d_g` (0..dim-1),
    and element DOF `dof_j`. Covers measure (`d|det J|/dX`), test gradient
    (`d(grad v)/dX`), explicit spatial coordinate (`dx/dX`), and coefficient
    gradient (`d(grad c)/dX`) terms analytically at every quadrature point.
    """
    dim = spec.dim
    tdim = spec.topological_dim
    gname = spec.kratos_name
    nn_geom = spec.num_nodes
    gp_states = list(gp_states or [])
    mesh = unknown.mesh

    space_geoms: Dict[str, int] = {gname: nn_geom}
    for blk in unknown.space.blocks:
        if blk.is_piola:
            raise NotImplementedError("Analytical shape sensitivity is not yet supported for Piola spaces.")
        space_geoms[blk.geometry_name] = blk.num_nodes
    for c in ordered_coeffs:
        for blk in c.space.blocks:
            if not blk.is_piola:
                space_geoms[blk.geometry_name] = blk.num_nodes

    v_comps = []
    for b_idx, blk in enumerate(unknown.space.blocks):
        for c_idx in range(blk.value_size):
            v_comps.append((
                b_idx, c_idx,
                test_fn._block_val_syms[b_idx][c_idx],
                test_fn._block_grad_syms[b_idx][c_idx],
                blk,
            ))
    M = len(v_comps)

    integrand_u = unwrap_stop_grad(integrand)
    free = integrand_u.free_symbols
    r0: List[sp.Expr] = [
        sp.diff(integrand_u, v_comps[i][2]) if v_comps[i][2] in free else sp.S.Zero
        for i in range(M)
    ]
    r1: List[List[sp.Expr]] = [
        [
            sp.diff(integrand_u, v_comps[i][3][m]) if v_comps[i][3][m] in free else sp.S.Zero
            for m in range(dim)
        ]
        for i in range(M)
    ]

    # Pre-collect all coefficient gradient tuples (g_syms_tuple) across ordered_coeffs
    all_coeff_grad_tuples: List[Tuple[sp.Symbol, ...]] = []
    for coeff in ordered_coeffs:
        for b_i, blk in enumerate(coeff.space.blocks):
            for comp in range(blk.value_size):
                all_coeff_grad_tuples.append(tuple(coeff._block_grad_syms[b_i][comp]))

    def _build_grad_contraction(expr: sp.Expr) -> List[List[sp.Expr]]:
        """Return M[d_g][n] = sum_c (d(expr)/d(c_{,n})) * c_{,d_g}."""
        mat = [[sp.S.Zero for _ in range(dim)] for _ in range(dim)]
        if expr == 0:
            return mat
        efree = expr.free_symbols
        for g_tup in all_coeff_grad_tuples:
            for n in range(dim):
                if g_tup[n] in efree:
                    deriv_n = sp.diff(expr, g_tup[n])
                    if deriv_n != 0:
                        for d_g in range(dim):
                            mat[d_g][n] = mat[d_g][n] + deriv_n * g_tup[d_g]
        return mat

    # Collect all symbolic quantities to CSE once per quadrature point
    expr_entries: List[Tuple[str, sp.Expr]] = []
    for i in range(M):
        if r0[i] != 0:
            expr_entries.append((f"r0_{i}", r0[i]))
            f0 = r0[i].free_symbols
            for d_g in range(dim):
                if mesh._x_syms[d_g] in f0:
                    dx_e = sp.diff(r0[i], mesh._x_syms[d_g])
                    if dx_e != 0:
                        expr_entries.append((f"dr0x_{i}_{d_g}", dx_e))
            m0 = _build_grad_contraction(r0[i])
            for d_g in range(dim):
                for n in range(dim):
                    if m0[d_g][n] != 0:
                        expr_entries.append((f"m0_{i}_{d_g}_{n}", m0[d_g][n]))
        for m in range(dim):
            if r1[i][m] != 0:
                expr_entries.append((f"r1_{i}_{m}", r1[i][m]))
                f1 = r1[i][m].free_symbols
                for d_g in range(dim):
                    if mesh._x_syms[d_g] in f1:
                        dx_e = sp.diff(r1[i][m], mesh._x_syms[d_g])
                        if dx_e != 0:
                            expr_entries.append((f"dr1x_{i}_{m}_{d_g}", dx_e))
                m1 = _build_grad_contraction(r1[i][m])
                for d_g in range(dim):
                    for n in range(dim):
                        if m1[d_g][n] != 0:
                            expr_entries.append((f"m1_{i}_{m}_{d_g}_{n}", m1[d_g][n]))

    if not expr_entries:
        return (
            f"void {fn_name}(double* A, const double* w, const double* c,\n"
            "    const double* coordinate_dofs, const int* entity_local_index,\n"
            "    const uint8_t* quadrature_permutation, void* custom_data) {\n"
            "  (void)A; (void)w; (void)c; (void)coordinate_dofs;\n"
            "  (void)entity_local_index; (void)quadrature_permutation; (void)custom_data;\n"
            "}"
        )

    c_subs: Dict[sp.Symbol, sp.Expr] = {}
    for d in range(dim):
        c_subs[mesh._x_syms[d]] = sp.Symbol(f"xq[{d}]", real=True)
    c_subs[mesh._h_sym] = sp.Symbol("h_cell", real=True)
    for gi in range(dim):
        for gj in range(gi, dim):
            c_subs[mesh._G_syms[gi][gj]] = sp.Symbol(f"G[{gi}][{gj}]", real=True)
    for const in ordered_consts:
        off = const_c_offsets[const.count()]
        for i, ks in enumerate(const._syms):
            c_subs[ks] = sp.Symbol(f"c[{off + i}]", real=True)
    for st_idx, st in enumerate(gp_states):
        for ci, ss in enumerate(st._syms):
            c_subs[ss] = sp.Symbol(f"gps_{st_idx}_{ci}", real=True)

    coeff_val_cnames: Dict[int, List[List[str]]] = {}
    coeff_grad_cnames: Dict[int, List[List[List[str]]]] = {}
    for c_idx, coeff in enumerate(ordered_coeffs):
        b_vnames = []
        b_gnames = []
        for b_i, blk in enumerate(coeff.space.blocks):
            vn = []
            gn = []
            for comp in range(blk.value_size):
                vname = f"cf{c_idx}_b{b_i}_c{comp}"
                vn.append(vname)
                c_subs[coeff._block_val_syms[b_i][comp]] = sp.Symbol(vname, real=True)
                g_row = []
                for d in range(dim):
                    gc = f"gcf{c_idx}_b{b_i}_c{comp}_d{d}"
                    g_row.append(gc)
                    c_subs[coeff._block_grad_syms[b_i][comp][d]] = sp.Symbol(gc, real=True)
                gn.append(g_row)
            b_vnames.append(vn)
            b_gnames.append(gn)
        coeff_val_cnames[coeff.count()] = b_vnames
        coeff_grad_cnames[coeff.count()] = b_gnames

    cl_calls = _extract_cl_calls([ex for _, ex in expr_entries])
    used_syms: set = set()
    for _, ex in expr_entries:
        used_syms |= ex.free_symbols
    used_syms |= _cl_call_input_symbols(cl_calls)

    needs_x = any(mesh._x_syms[d] in used_syms for d in range(dim))
    needs_h = mesh._h_sym in used_syms
    needs_G = any(mesh._G_syms[gi][gj] in used_syms for gi in range(dim) for gj in range(gi, dim))
    needed_gp_reads = [
        (st_idx, ci, st.offset + ci)
        for st_idx, st in enumerate(gp_states)
        for ci in range(st.size)
        if st._syms[ci] in used_syms
    ]
    needs_state_ptr = bool(needed_gp_reads) or bool(cl_calls)

    needed_coeff_vals: set = set()
    needed_coeff_grads: set = set()
    for coeff in ordered_coeffs:
        cid = coeff.count()
        for b_i, blk in enumerate(coeff.space.blocks):
            for comp in range(blk.value_size):
                if coeff._block_val_syms[b_i][comp] in used_syms:
                    needed_coeff_vals.add((cid, b_i, comp))
                for d in range(dim):
                    if coeff._block_grad_syms[b_i][comp][d] in used_syms:
                        needed_coeff_grads.add((cid, b_i, comp, d))

    needed_grad_geoms: set = {gname}
    for cid, b_i, _, _ in needed_coeff_grads:
        for c_obj in ordered_coeffs:
            if c_obj.count() == cid:
                needed_grad_geoms.add(c_obj.space.blocks[b_i].geometry_name)
    for i in range(M):
        if any(r1[i][m] != 0 for m in range(dim)):
            needed_grad_geoms.add(v_comps[i][4].geometry_name)

    qpts, qwts = make_cell_quadrature(gname, quad_degree)
    nq = int(qpts.shape[0])
    tab_N: Dict[str, np.ndarray] = {}
    tab_dN: Dict[str, np.ndarray] = {}
    for sg in space_geoms:
        N_q, dN_q = evaluate_shape_functions(sg, qpts)
        tab_N[sg] = N_q
        tab_dN[sg] = dN_q

    cl_lines, no_cl_exprs = _emit_cl_calls_and_replace(
        cl_calls, [ex for _, ex in expr_entries], c_subs
    )
    subbed = [unwrap_stop_grad(ex.xreplace(c_subs)) for ex in no_cl_exprs]
    cse_repls, cse_reduced = sp.cse(subbed, symbols=sp.numbered_symbols("t"))
    reduced_map = {k: red for (k, _), red in zip(expr_entries, cse_reduced)}

    lines = [
        f"void {fn_name}(double* A, const double* w, const double* c,",
        "    const double* coordinate_dofs, const int* entity_local_index,",
        "    const uint8_t* quadrature_permutation, void* custom_data) {",
        "  (void)A; (void)w; (void)c; (void)entity_local_index; (void)quadrature_permutation; (void)custom_data;",
        f"  static const double QW[{nq}] = {_format_c_array_1d(qwts)};",
    ]
    for sg, nn_s in space_geoms.items():
        lines.append(f"  static const double N_{sg}[{nq}][{nn_s}] = {_format_c_array_2d(tab_N[sg])};")
        if sg == gname or sg in needed_grad_geoms:
            lines.append(f"  static const double DN_{sg}[{nq}][{nn_s}][{tdim}] = {_format_c_array_3d(tab_dN[sg])};")
    for b_idx, blk_map in enumerate(dof_map_per_block):
        nn_b = len(blk_map)
        vs_b = len(blk_map[0])
        rows_str = ", ".join("{" + ", ".join(str(x) for x in r) + "}" for r in blk_map)
        lines.append(f"  static const int DMAP_{b_idx}[{nn_b}][{vs_b}] = {{{rows_str}}};")

    if needs_h:
        lines.extend(_emit_cell_diameter_c(dim, spec.num_vertices))
    if needs_state_ptr:
        lines.append("  const SandboxElementStateC* sb_st = (const SandboxElementStateC*)custom_data;")

    lines.append(f"  for (int q = 0; q < {nq}; ++q) {{")
    lines.extend(_emit_jacobian_and_grad_c(dim, tdim, nn_geom, f"DN_{gname}[q]"))
    if needs_G:
        lines.extend(_emit_metric_tensor_c(dim, tdim))
    lines.append("    const double wq = fabs(detJ) * QW[q];")

    for st_idx, ci, slot in needed_gp_reads:
        lines.append(
            f"    const double gps_{st_idx}_{ci} = (sb_st && sb_st->committed_state && (size_t)q < sb_st->num_gauss_points) "
            f"? sb_st->committed_state[(size_t)q * sb_st->state_stride + {slot}] : 0.0;"
        )
    if needs_x:
        lines.append(f"    double xq[{dim}] = {{0}};")
        lines.append(f"    for (int a = 0; a < {nn_geom}; ++a) {{")
        lines.append(f"      const double na = N_{gname}[q][a];")
        for d in range(dim):
            lines.append(f"      xq[{d}] += na * coordinate_dofs[3 * a + {d}];")
        lines.append("    }")

    for sg in sorted(needed_grad_geoms):
        nn_s = space_geoms[sg]
        lines.append(f"    double dNdx_{sg}[{nn_s}][{dim}];")
        lines.append(f"    for (int a = 0; a < {nn_s}; ++a) {{")
        for r in range(dim):
            terms = " + ".join(f"iJT[{r}][{s}] * DN_{sg}[q][a][{s}]" for s in range(tdim))
            lines.append(f"      dNdx_{sg}[a][{r}] = {terms};")
        lines.append("    }")

    for coeff in ordered_coeffs:
        cid = coeff.count()
        off = coeff_w_offsets[cid]
        for b_i, blk in enumerate(coeff.space.blocks):
            sg = blk.geometry_name
            nn_b = blk.num_nodes
            dofs_pn = blk.dofs_per_node
            for comp in range(blk.value_size):
                if (cid, b_i, comp) in needed_coeff_vals:
                    vname = coeff_val_cnames[cid][b_i][comp]
                    lines.append(f"    double {vname} = 0.0;")
                    lines.append(
                        f"    for (int a = 0; a < {nn_b}; ++a) {vname} += N_{sg}[q][a] * w[{off} + a * {dofs_pn} + {comp}];"
                    )
                for d in range(dim):
                    if (cid, b_i, comp, d) in needed_coeff_grads:
                        gname_c = coeff_grad_cnames[cid][b_i][comp][d]
                        lines.append(f"    double {gname_c} = 0.0;")
                        lines.append(
                            f"    for (int a = 0; a < {nn_b}; ++a) {gname_c} += dNdx_{sg}[a][{d}] * w[{off} + a * {dofs_pn} + {comp}];"
                        )
            off += nn_b * dofs_pn

    lines.extend(cl_lines)
    for sym, ex in cse_repls:
        lines.append(f"    const double {sym} = {sp.ccode(ex)};")
    for k, red_ex in reduced_map.items():
        lines.append(f"    const double s_{k} = {sp.ccode(red_ex)};")

    # Loop over geometry node a_g and coordinate direction d_g
    lines.append(f"    for (int ag = 0; ag < {nn_geom}; ++ag) {{")
    lines.append(f"      const double ng = N_{gname}[q][ag];")
    lines.append("      (void)ng;")
    for d_g in range(dim):
        lines.append(f"      const double gn_{d_g} = dNdx_{gname}[ag][{d_g}];")
    for d_g in range(dim):
        lines.append(f"      {{")
        lines.append(f"        const int row_base = (ag * {dim} + {d_g}) * {num_scalar_dofs};")
        for i in range(M):
            b_i, c_i, _, _, blk_i = v_comps[i]
            sg_i = blk_i.geometry_name
            nn_i = blk_i.num_nodes

            # Build scalar v0 factor for (i, d_g)
            v0_terms = []
            if f"r0_{i}" in reduced_map:
                v0_terms.append(f"s_r0_{i} * gn_{d_g}")
            if f"dr0x_{i}_{d_g}" in reduced_map:
                v0_terms.append(f"s_dr0x_{i}_{d_g} * ng")
            for n in range(dim):
                if f"m0_{i}_{d_g}_{n}" in reduced_map:
                    v0_terms.append(f"(-s_m0_{i}_{d_g}_{n} * gn_{n})")

            # Build v1[m] factors for (i, d_g)
            v1_active: Dict[int, List[str]] = {}
            for m in range(dim):
                m_terms = []
                if f"r1_{i}_{m}" in reduced_map:
                    m_terms.append(f"s_r1_{i}_{m} * gn_{d_g}")
                if f"dr1x_{i}_{m}_{d_g}" in reduced_map:
                    m_terms.append(f"s_dr1x_{i}_{m}_{d_g} * ng")
                for n in range(dim):
                    if f"m1_{i}_{m}_{d_g}_{n}" in reduced_map:
                        m_terms.append(f"(-s_m1_{i}_{m}_{d_g}_{n} * gn_{n})")
                if m == d_g:
                    # Term 2: -sum_k r1[i][k] * gn_k multiplied by dNdx[a_v][d_g]
                    for k in range(dim):
                        if f"r1_{i}_{k}" in reduced_map:
                            m_terms.append(f"(-s_r1_{i}_{k} * gn_{k})")
                if m_terms:
                    v1_active[m] = m_terms

            if not v0_terms and not v1_active:
                continue

            if v0_terms:
                lines.append(f"        const double cv0_{i} = wq * ({' + '.join(v0_terms)});")
            for m, m_terms in v1_active.items():
                lines.append(f"        const double cv1_{i}_{m} = wq * ({' + '.join(m_terms)});")
            lines.append(f"        for (int av = 0; av < {nn_i}; ++av) {{")
            acc_terms = []
            if v0_terms:
                acc_terms.append(f"cv0_{i} * N_{sg_i}[q][av]")
            for m in v1_active:
                acc_terms.append(f"cv1_{i}_{m} * dNdx_{sg_i}[av][{m}]")
            lines.append(f"          A[row_base + DMAP_{b_i}[av][{c_i}]] += {' + '.join(acc_terms)};")
            lines.append("        }")
        lines.append("      }")
    lines.append("    }")
    lines.append("  }")
    lines.append("}")
    return "\n".join(lines)


def _generate_scalar_shape_derivative_c_kernel(
    fn_name: str,
    integrand: sp.Expr,
    spec: GeometryMapSpec,
    mesh,
    ordered_coeffs: List[Coefficient],
    coeff_w_offsets: Dict[int, int],
    ordered_consts: List[Constant],
    const_c_offsets: Dict[int, int],
    quad_degree: int,
    gp_states: Optional[List[GaussPointState]] = None,
) -> str:
    """Emit an exact analytical C99 kernel for `dJ / dX` of a scalar cell functional `J = int j dx`.

    Writes `A[ag * dim + d_g]` for each geometry node `ag` (0..num_nodes-1) and coordinate `d_g`.
    """
    dim = spec.dim
    tdim = spec.topological_dim
    gname = spec.kratos_name
    nn_geom = spec.num_nodes
    gp_states = list(gp_states or [])

    j_expr = unwrap_stop_grad(_to_sympy(integrand))
    if isinstance(j_expr, sp.MatrixBase):
        j_expr = j_expr[0, 0]

    space_geoms: Dict[str, int] = {gname: nn_geom}
    all_coeff_grad_tuples: List[Tuple[sp.Symbol, ...]] = []
    for c in ordered_coeffs:
        for b_i, blk in enumerate(c.space.blocks):
            space_geoms[blk.geometry_name] = blk.num_nodes
            for comp in range(blk.value_size):
                all_coeff_grad_tuples.append(tuple(c._block_grad_syms[b_i][comp]))

    expr_entries: List[Tuple[str, sp.Expr]] = []
    if j_expr != 0:
        expr_entries.append(("j0", j_expr))
        jfree = j_expr.free_symbols
        for d_g in range(dim):
            if mesh._x_syms[d_g] in jfree:
                dx_e = sp.diff(j_expr, mesh._x_syms[d_g])
                if dx_e != 0:
                    expr_entries.append((f"djx_{d_g}", dx_e))
        mat = [[sp.S.Zero for _ in range(dim)] for _ in range(dim)]
        for g_tup in all_coeff_grad_tuples:
            for n in range(dim):
                if g_tup[n] in jfree:
                    dn = sp.diff(j_expr, g_tup[n])
                    if dn != 0:
                        for d_g in range(dim):
                            mat[d_g][n] = mat[d_g][n] + dn * g_tup[d_g]
        for d_g in range(dim):
            for n in range(dim):
                if mat[d_g][n] != 0:
                    expr_entries.append((f"mj_{d_g}_{n}", mat[d_g][n]))

    if not expr_entries:
        return (
            f"void {fn_name}(double* A, const double* w, const double* c,\n"
            "    const double* coordinate_dofs, const int* entity_local_index,\n"
            "    const uint8_t* quadrature_permutation, void* custom_data) {\n"
            "  (void)A; (void)w; (void)c; (void)coordinate_dofs;\n"
            "  (void)entity_local_index; (void)quadrature_permutation; (void)custom_data;\n"
            "}"
        )

    c_subs: Dict[sp.Symbol, sp.Expr] = {}
    for d in range(dim):
        c_subs[mesh._x_syms[d]] = sp.Symbol(f"xq[{d}]", real=True)
    c_subs[mesh._h_sym] = sp.Symbol("h_cell", real=True)
    for const in ordered_consts:
        off = const_c_offsets[const.count()]
        for i, ks in enumerate(const._syms):
            c_subs[ks] = sp.Symbol(f"c[{off + i}]", real=True)
    for st_idx, st in enumerate(gp_states):
        for ci, ss in enumerate(st._syms):
            c_subs[ss] = sp.Symbol(f"gps_{st_idx}_{ci}", real=True)

    coeff_val_cnames: Dict[int, List[List[str]]] = {}
    coeff_grad_cnames: Dict[int, List[List[List[str]]]] = {}
    for c_idx, coeff in enumerate(ordered_coeffs):
        b_vnames, b_gnames = [], []
        for b_i, blk in enumerate(coeff.space.blocks):
            vn, gn = [], []
            for comp in range(blk.value_size):
                vname = f"cf{c_idx}_b{b_i}_c{comp}"
                vn.append(vname)
                c_subs[coeff._block_val_syms[b_i][comp]] = sp.Symbol(vname, real=True)
                g_row = []
                for d in range(dim):
                    gc = f"gcf{c_idx}_b{b_i}_c{comp}_d{d}"
                    g_row.append(gc)
                    c_subs[coeff._block_grad_syms[b_i][comp][d]] = sp.Symbol(gc, real=True)
                gn.append(g_row)
            b_vnames.append(vn)
            b_gnames.append(gn)
        coeff_val_cnames[coeff.count()] = b_vnames
        coeff_grad_cnames[coeff.count()] = b_gnames

    used_syms: set = set()
    for _, ex in expr_entries:
        used_syms |= ex.free_symbols
    needs_x = any(mesh._x_syms[d] in used_syms for d in range(dim))
    needs_h = mesh._h_sym in used_syms
    needed_coeff_vals: set = set()
    needed_coeff_grads: set = set()
    for coeff in ordered_coeffs:
        cid = coeff.count()
        for b_i, blk in enumerate(coeff.space.blocks):
            for comp in range(blk.value_size):
                if coeff._block_val_syms[b_i][comp] in used_syms:
                    needed_coeff_vals.add((cid, b_i, comp))
                for d in range(dim):
                    if coeff._block_grad_syms[b_i][comp][d] in used_syms:
                        needed_coeff_grads.add((cid, b_i, comp, d))
    needed_grad_geoms: set = {gname}
    for cid, b_i, _, _ in needed_coeff_grads:
        for c_obj in ordered_coeffs:
            if c_obj.count() == cid:
                needed_grad_geoms.add(c_obj.space.blocks[b_i].geometry_name)

    qpts, qwts = make_cell_quadrature(gname, quad_degree)
    nq = int(qpts.shape[0])
    tab_N, tab_dN = {}, {}
    for sg in space_geoms:
        N_q, dN_q = evaluate_shape_functions(sg, qpts)
        tab_N[sg] = N_q
        tab_dN[sg] = dN_q

    subbed = [unwrap_stop_grad(ex.xreplace(c_subs)) for _, ex in expr_entries]
    cse_repls, cse_reduced = sp.cse(subbed, symbols=sp.numbered_symbols("t"))
    reduced_map = {k: red for (k, _), red in zip(expr_entries, cse_reduced)}

    lines = [
        f"void {fn_name}(double* A, const double* w, const double* c,",
        "    const double* coordinate_dofs, const int* entity_local_index,",
        "    const uint8_t* quadrature_permutation, void* custom_data) {",
        "  (void)A; (void)w; (void)c; (void)entity_local_index; (void)quadrature_permutation; (void)custom_data;",
        f"  static const double QW[{nq}] = {_format_c_array_1d(qwts)};",
    ]
    for sg, nn_s in space_geoms.items():
        lines.append(f"  static const double N_{sg}[{nq}][{nn_s}] = {_format_c_array_2d(tab_N[sg])};")
        if sg == gname or sg in needed_grad_geoms:
            lines.append(f"  static const double DN_{sg}[{nq}][{nn_s}][{tdim}] = {_format_c_array_3d(tab_dN[sg])};")
    if needs_h:
        lines.extend(_emit_cell_diameter_c(dim, spec.num_vertices))
    lines.append(f"  for (int q = 0; q < {nq}; ++q) {{")
    lines.extend(_emit_jacobian_and_grad_c(dim, tdim, nn_geom, f"DN_{gname}[q]"))
    lines.append("    const double wq = fabs(detJ) * QW[q];")
    if needs_x:
        lines.append(f"    double xq[{dim}] = {{0}};")
        lines.append(f"    for (int a = 0; a < {nn_geom}; ++a) {{")
        lines.append(f"      const double na = N_{gname}[q][a];")
        for d in range(dim):
            lines.append(f"      xq[{d}] += na * coordinate_dofs[3 * a + {d}];")
        lines.append("    }")
    for sg in sorted(needed_grad_geoms):
        nn_s = space_geoms[sg]
        lines.append(f"    double dNdx_{sg}[{nn_s}][{dim}];")
        lines.append(f"    for (int a = 0; a < {nn_s}; ++a) {{")
        for r in range(dim):
            terms = " + ".join(f"iJT[{r}][{s}] * DN_{sg}[q][a][{s}]" for s in range(tdim))
            lines.append(f"      dNdx_{sg}[a][{r}] = {terms};")
        lines.append("    }")
    for coeff in ordered_coeffs:
        cid = coeff.count()
        off = coeff_w_offsets[cid]
        for b_i, blk in enumerate(coeff.space.blocks):
            sg = blk.geometry_name
            nn_b = blk.num_nodes
            dofs_pn = blk.dofs_per_node
            for comp in range(blk.value_size):
                if (cid, b_i, comp) in needed_coeff_vals:
                    vname = coeff_val_cnames[cid][b_i][comp]
                    lines.append(f"    double {vname} = 0.0;")
                    lines.append(
                        f"    for (int a = 0; a < {nn_b}; ++a) {vname} += N_{sg}[q][a] * w[{off} + a * {dofs_pn} + {comp}];"
                    )
                for d in range(dim):
                    if (cid, b_i, comp, d) in needed_coeff_grads:
                        gname_c = coeff_grad_cnames[cid][b_i][comp][d]
                        lines.append(f"    double {gname_c} = 0.0;")
                        lines.append(
                            f"    for (int a = 0; a < {nn_b}; ++a) {gname_c} += dNdx_{sg}[a][{d}] * w[{off} + a * {dofs_pn} + {comp}];"
                        )
            off += nn_b * dofs_pn
    for sym, ex in cse_repls:
        lines.append(f"    const double {sym} = {sp.ccode(ex)};")
    for k, red_ex in reduced_map.items():
        lines.append(f"    const double s_{k} = {sp.ccode(red_ex)};")
    lines.append(f"    for (int ag = 0; ag < {nn_geom}; ++ag) {{")
    lines.append(f"      const double ng = N_{gname}[q][ag];")
    lines.append("      (void)ng;")
    for d_g in range(dim):
        lines.append(f"      const double gn_{d_g} = dNdx_{gname}[ag][{d_g}];")
    for d_g in range(dim):
        terms = []
        if "j0" in reduced_map:
            terms.append(f"s_j0 * gn_{d_g}")
        if f"djx_{d_g}" in reduced_map:
            terms.append(f"s_djx_{d_g} * ng")
        for n in range(dim):
            if f"mj_{d_g}_{n}" in reduced_map:
                terms.append(f"(-s_mj_{d_g}_{n} * gn_{n})")
        if terms:
            lines.append(f"      A[ag * {dim} + {d_g}] += wq * ({' + '.join(terms)});")
    lines.append("    }")
    lines.append("  }")
    lines.append("}")
    return "\n".join(lines)


def compile_native_form_to_bundle(
    F: Form,
    unknown: Coefficient,
    variables: Dict[Any, Any],
    constants: Optional[Dict[Any, Any]] = None,
    mass_form: Optional[Form] = None,
    damping_form: Optional[Form] = None,
    first_derivative_variables=None,
    second_derivative_variables=None,
    metadata: Optional[Dict[str, Any]] = None,
    use_current_coordinates: bool = False,
    scalar_type: str = "float64",
    num_gauss_points: int = 0,
    state_stride: int = 0,
    use_constitutive_law: bool = False,
    gp_state_updates: Optional[Dict[GaussPointState, Any]] = None,
    postprocess: Optional[Dict[Any, Any]] = None,
    postprocess_integration_method: Optional[Any] = None,
    parameter_sensitivities: Optional[Any] = None,
    shape_sensitivity: bool = False,
    assemble_transposed_lhs: bool = False,
    allow_custom_quadrature: bool = False,
    cache_dir: Optional[Path] = None,
    data_communicator=None,
    form_name: str = "",
) -> Tuple[Sandbox.SandboxKernelBundle, GeometryMapSpec, Dict[str, Any]]:
    """Compile a pure BSD `dsl.Form` (plus optional mass/damping/postprocess/sensitivities) into a `SandboxKernelBundle`."""
    if not isinstance(F, Form):
        raise TypeError("compile_native_form_to_bundle expects a dsl.Form.")
    if mass_form is not None and not isinstance(mass_form, Form):
        raise TypeError("mass_form must be a dsl.Form.")
    if damping_form is not None and not isinstance(damping_form, Form):
        raise TypeError("damping_form must be a dsl.Form.")
    if scalar_type not in ("float64", "complex128"):
        raise ValueError(f"Unsupported scalar_type '{scalar_type}'. Use 'float64' or 'complex128'.")
    is_complex = scalar_type == "complex128"
    if is_complex and (mass_form is not None or damping_form is not None):
        raise NotImplementedError("Separate mass_form/damping_form with complex128 is not supported.")

    constants = constants or {}
    metadata = dict(metadata or {})
    gp_state_updates = dict(gp_state_updates or {})
    postprocess = dict(postprocess or {})
    pp_im_idx = _resolve_integration_method(postprocess_integration_method)
    normalized_param_sens = _normalize_parameter_sensitivities(parameter_sensitivities, constants)
    if is_complex and (normalized_param_sens or shape_sensitivity):
        raise NotImplementedError("Residual sensitivity kernels with complex128 are not supported.")

    mesh = F.mesh
    spec = mesh.spec
    default_qdeg = int(metadata.get("quadrature_degree", 2 * spec.degree + 2))
    tests = F.test_functions()
    if len(tests) != 1:
        raise ValueError(f"Expected exactly 1 dsl.TestFunction in form, found {len(tests)}.")
    test_fn = tests[0]

    if unknown not in variables:
        raise ValueError("The `unknown` dsl.Coefficient must be present in `variables`.")

    # Flatten gp_state_updates -> [(slot_index, scalar_sympy_expr), ...]
    gp_update_slots: List[Tuple[int, sp.Expr]] = []
    gp_states_map: Dict[int, GaussPointState] = {st.count(): st for st in F.gp_states()}
    extra_update_syms: set = set()
    for st_obj, upd_expr in gp_state_updates.items():
        if not isinstance(st_obj, GaussPointState):
            raise TypeError(f"gp_state_updates keys must be dsl.GaussPointState, got {type(st_obj).__name__}.")
        gp_states_map[st_obj.count()] = st_obj
        ue = _to_sympy(upd_expr)
        if st_obj.size == 1:
            if isinstance(ue, sp.MatrixBase):
                if ue.shape != (1, 1):
                    raise ValueError(f"GaussPointState '{st_obj.name}' is scalar but update has shape {ue.shape}.")
                ue = ue[0, 0]
            gp_update_slots.append((st_obj.offset, ue))
            extra_update_syms |= _collect_expr_free_symbols(ue)
        else:
            if not isinstance(ue, sp.MatrixBase):
                raise ValueError(
                    f"GaussPointState '{st_obj.name}' has shape {st_obj.shape}, expected vector/matrix update."
                )
            flat_entries = [ue[r, c] for r in range(ue.rows) for c in range(ue.cols)]
            if len(flat_entries) != st_obj.size:
                raise ValueError(
                    f"GaussPointState '{st_obj.name}' size {st_obj.size} != update size {len(flat_entries)}."
                )
            for ci, fe in enumerate(flat_entries):
                gp_update_slots.append((st_obj.offset + ci, fe))
                extra_update_syms |= _collect_expr_free_symbols(fe)

    # Normalize optional postprocess entries: [(var_name, kind, flat_exprs, rows, cols, pp_qdeg), ...]
    normalized_postprocess: List[Tuple[str, str, List[sp.Expr], int, int, int]] = []
    if postprocess:
        if is_complex:
            raise NotImplementedError("Post-processing kernels with complex128 are not yet supported.")
        for raw_k, raw_v in sorted(
            postprocess.items(),
            key=lambda kv: kv[0].Name() if hasattr(kv[0], "Name") else str(kv[0]),
        ):
            var_name = raw_k.Name() if hasattr(raw_k, "Name") else str(raw_k)
            pp_kind, pp_flat, pp_rows, pp_cols, pp_qdeg = _normalize_postprocess_item(raw_v, default_qdeg)
            normalized_postprocess.append((var_name, pp_kind, pp_flat, pp_rows, pp_cols, pp_qdeg))
            for ex in pp_flat:
                extra_update_syms |= _collect_expr_free_symbols(ex)

    for sym in extra_update_syms:
        owner = _SYMBOL_OWNER_MAP.get(sym)
        if isinstance(owner, GaussPointState):
            gp_states_map[owner.count()] = owner
    ordered_gp_states = [gp_states_map[k] for k in sorted(gp_states_map.keys())]
    effective_state_stride = max(
        int(state_stride),
        max((st.offset + st.size for st in ordered_gp_states), default=0),
    )
    has_cl_calls = (
        F.has_constitutive_law()
        or any(hasattr(uex, "has") and uex.has(_ConstitutiveStressComp) for _, uex in gp_update_slots)
        or any(
            hasattr(ex, "has") and ex.has(_ConstitutiveStressComp)
            for _, _, pflat, _, _, _ in normalized_postprocess
            for ex in pflat
        )
    )
    effective_use_cl = bool(use_constitutive_law or has_cl_calls)

    # Build Kratos DOF table (equal-order fast path, mixed-order / Piola / complex128 dof_entries)
    u_blocks = unknown.space.blocks
    _, raw_u_vars, _ = _parse_var_spec(variables[unknown])
    per_block_u_vars = [raw_u_vars] if len(u_blocks) == 1 else list(raw_u_vars)
    if len(per_block_u_vars) != len(u_blocks):
        raise ValueError(f"Expected {len(u_blocks)} Kratos variables for unknown, got {len(per_block_u_vars)}.")

    # Resolve optional 1st and 2nd time-derivative Kratos variables (for Kratos::Future & legacy dynamic schemes)
    per_blk_d1 = (
        [[None] * blk.dofs_per_node for blk in u_blocks]
        if is_complex
        else _resolve_block_derivative_vars(u_blocks, per_block_u_vars, first_derivative_variables, order=1)
    )
    per_blk_d2 = (
        [[None] * blk.dofs_per_node for blk in u_blocks]
        if is_complex
        else _resolve_block_derivative_vars(u_blocks, per_block_u_vars, second_derivative_variables, order=2)
    )

    has_piola = any(blk.is_piola for blk in u_blocks)
    is_equal_order_full = (
        (not is_complex)
        and (not has_piola)
        and all(blk.degree == mesh.degree and blk.num_nodes == spec.num_nodes for blk in u_blocks)
    )

    dof_vars: List[Any] = []
    dof_first_deriv_vars: List[Any] = []
    dof_second_deriv_vars: List[Any] = []
    dof_entries: List[Tuple[int, Any]] = []
    dof_entry_d1: List[Any] = []
    dof_entry_d2: List[Any] = []
    dof_map_per_block: List[List[List[int]]] = []

    if is_equal_order_full:
        slot_starts: List[int] = []
        for blk, kvar, d1_list, d2_list in zip(u_blocks, per_block_u_vars, per_blk_d1, per_blk_d2):
            slot_starts.append(len(dof_vars))
            dof_vars.extend(_split_kratos_var_components(kvar, blk.value_size, is_complex=False))
            dof_first_deriv_vars.extend(d1_list)
            dof_second_deriv_vars.extend(d2_list)
        n_per_node = len(dof_vars)
        num_dofs = spec.num_nodes * n_per_node
        num_scalar_dofs = num_dofs
        for blk, s0 in zip(u_blocks, slot_starts):
            bmap = [
                [a * n_per_node + s0 + c for c in range(blk.value_size)]
                for a in range(blk.num_nodes)
            ]
            dof_map_per_block.append(bmap)
    elif not is_complex:
        per_blk_comps = [
            _split_kratos_var_components(kvar, blk.dofs_per_node, is_complex=False)
            for blk, kvar in zip(u_blocks, per_block_u_vars)
        ]
        if has_piola:
            # Preserve exact edge order (blk.kratos_nodes) so mDofSigns[0..2] aligns 1:1 with edges 0..2
            for b_idx, (blk, comp_vars, d1_list, d2_list) in enumerate(
                zip(u_blocks, per_blk_comps, per_blk_d1, per_blk_d2)
            ):
                bmap = []
                for k_node in blk.kratos_nodes:
                    row = []
                    for cv, d1v, d2v in zip(comp_vars, d1_list, d2_list):
                        row.append(len(dof_entries))
                        dof_entries.append((k_node, cv))
                        dof_entry_d1.append(d1v)
                        dof_entry_d2.append(d2v)
                    bmap.append(row)
                dof_map_per_block.append(bmap)
            num_dofs = len(dof_entries)
            num_scalar_dofs = num_dofs
        else:
            lookup: Dict[Tuple[int, int, int], int] = {}
            for k_node in range(spec.num_nodes):
                for b_idx, (blk, comp_vars, d1_list, d2_list) in enumerate(
                    zip(u_blocks, per_blk_comps, per_blk_d1, per_blk_d2)
                ):
                    if k_node in blk.kratos_nodes:
                        for c, (cv, d1v, d2v) in enumerate(zip(comp_vars, d1_list, d2_list)):
                            lookup[(b_idx, k_node, c)] = len(dof_entries)
                            dof_entries.append((k_node, cv))
                            dof_entry_d1.append(d1v)
                            dof_entry_d2.append(d2v)
            num_dofs = len(dof_entries)
            num_scalar_dofs = num_dofs
            for b_idx, blk in enumerate(u_blocks):
                bmap = [
                    [lookup[(b_idx, k_node, c)] for c in range(blk.dofs_per_node)]
                    for k_node in blk.kratos_nodes
                ]
                dof_map_per_block.append(bmap)
    else:
        # Complex128: each complex DOF maps to paired (re_var, im_var) entries in dof_entries
        per_blk_cplx = [
            _split_kratos_var_components(kvar, blk.dofs_per_node, is_complex=True)
            for blk, kvar in zip(u_blocks, per_block_u_vars)
        ]
        pair_lookup: Dict[Tuple[int, int, int], int] = {}
        pair_count = 0
        for k_node in range(spec.num_nodes):
            for b_idx, (blk, cplx_vars) in enumerate(zip(u_blocks, per_blk_cplx)):
                if k_node in blk.kratos_nodes:
                    for c in range(blk.dofs_per_node):
                        pair_lookup[(b_idx, k_node, c)] = pair_count
                        dof_entries.append((k_node, cplx_vars[2 * c + 0]))
                        dof_entries.append((k_node, cplx_vars[2 * c + 1]))
                        dof_entry_d1.extend([None, None])
                        dof_entry_d2.extend([None, None])
                        pair_count += 1
        num_dofs = len(dof_entries)  # 2 * n_cdofs
        num_scalar_dofs = pair_count
        for b_idx, blk in enumerate(u_blocks):
            bmap = [
                [pair_lookup[(b_idx, k_node, c)] for c in range(blk.dofs_per_node)]
                for k_node in blk.kratos_nodes
            ]
            dof_map_per_block.append(bmap)

    # Build coefficient and constant packing specs across F, mass_form, damping_form, and gp_state_updates
    all_forms = [fm for fm in (F, mass_form, damping_form) if fm is not None]
    coeffs_map: Dict[int, Coefficient] = {}
    consts_map: Dict[int, Constant] = {}
    for fm in all_forms:
        for c in fm.coefficients():
            coeffs_map[c.count()] = c
        for k in fm.constants():
            consts_map[k.count()] = k
    for sym in extra_update_syms:
        owner = _SYMBOL_OWNER_MAP.get(sym)
        if isinstance(owner, Coefficient):
            coeffs_map[owner.count()] = owner
        elif isinstance(owner, Constant):
            consts_map[owner.count()] = owner
    for _, p_const in normalized_param_sens:
        consts_map[p_const.count()] = p_const
    ordered_coeffs = [coeffs_map[k] for k in sorted(coeffs_map.keys())]
    ordered_consts = [consts_map[k] for k in sorted(consts_map.keys())]

    in_spec = Sandbox.SandboxKernelInputSpec()
    meta_coeffs = []
    coeff_w_offsets: Dict[int, int] = {}
    w_off = 0
    for coeff in ordered_coeffs:
        if coeff not in variables:
            raise ValueError(f"dsl.Coefficient '{coeff.name}' is used in form but missing from `variables`.")
        coeff_w_offsets[coeff.count()] = w_off
        cb, cm, w_off = _build_coeff_binding(coeff, variables[coeff], w_off, is_complex=is_complex)
        in_spec.add_coeff(cb)
        meta_coeffs.append(cm)
    in_spec.num_w = w_off

    meta_consts = []
    const_c_offsets: Dict[int, int] = {}
    c_off = 0
    for const in ordered_consts:
        if const not in constants:
            raise ValueError(f"dsl.Constant '{const.name}' is used in form but missing from `constants`.")
        const_c_offsets[const.count()] = c_off
        kb, km, c_off = _build_const_binding(const, constants[const], c_off, is_complex=is_complex)
        in_spec.add_const(kb)
        meta_consts.append(km)
    in_spec.num_c = c_off
    input_meta = {"num_w": int(w_off), "num_c": int(c_off), "coeffs": meta_coeffs, "constants": meta_consts}

    # Pre-SymPy metadata cache check (~1-3 ms on warm hit!)
    t0 = time.perf_counter()
    pkg_versions = {"sympy": str(sp.__version__), "numpy": str(np.__version__)}
    resolved_cache_dir = Path(cache_dir) if cache_dir is not None else get_default_cache_dir()
    _ensure_secure_cache_dir(resolved_cache_dir)

    # Canonical signature for gp_state_updates and postprocess (if any)
    gp_upd_sig = ""
    pp_sig = ""
    if gp_update_slots or normalized_postprocess:
        upd_subs: Dict[sp.Symbol, sp.Symbol] = {}
        for new_i, c in enumerate(ordered_coeffs):
            for b_i, (vs_l, gs_l, hs_l) in enumerate(zip(c._block_val_syms, c._block_grad_syms, c._block_hess_syms)):
                for ci, vs in enumerate(vs_l):
                    upd_subs[vs] = sp.Symbol(f"UC{new_i}_b{b_i}_c{ci}", real=True)
                for ci, gs in enumerate(gs_l):
                    for d, gsym in enumerate(gs):
                        upd_subs[gsym] = sp.Symbol(f"UGC{new_i}_b{b_i}_c{ci}_d{d}", real=True)
                for ci, hs in enumerate(hs_l):
                    for d1 in range(spec.dim):
                        for d2 in range(d1, spec.dim):
                            upd_subs[hs[d1][d2]] = sp.Symbol(f"UHC{new_i}_b{b_i}_c{ci}_d{d1}_{d2}", real=True)
        for new_i, k in enumerate(ordered_consts):
            for ci, ks in enumerate(k._syms):
                upd_subs[ks] = sp.Symbol(f"UK{new_i}_{ci}", real=True)
        for new_i, st in enumerate(ordered_gp_states):
            for ci, ss in enumerate(st._syms):
                upd_subs[ss] = sp.Symbol(f"US{new_i}_off{st.offset}_{ci}", real=True)
        if gp_update_slots:
            cl_map_u: Dict[int, int] = {}
            cl_meta_u: List[str] = []
            u_parts = [
                f"{slot}:{sp.srepr(_canonicalize_cl_expr(uex, upd_subs, cl_map_u, cl_meta_u))}"
                for slot, uex in gp_update_slots
            ]
            if cl_meta_u:
                u_parts.append("cl=" + ";".join(cl_meta_u))
            gp_upd_sig = hashlib.sha256("|".join(u_parts).encode("utf-8")).hexdigest()
        if normalized_postprocess:
            pp_parts = []
            cl_map_p: Dict[int, int] = {}
            cl_meta_p: List[str] = []
            for vname, pkind, pflat, prows, pcols, pqdeg in normalized_postprocess:
                ex_str = ",".join(
                    sp.srepr(_canonicalize_cl_expr(ex, upd_subs, cl_map_p, cl_meta_p))
                    for ex in pflat
                )
                pp_parts.append(f"{vname}:{pkind}:{prows}x{pcols}:q{pqdeg}:{ex_str}")
            if cl_meta_p:
                pp_parts.append("cl=" + ";".join(cl_meta_p))
            pp_sig = hashlib.sha256("|".join(pp_parts).encode("utf-8")).hexdigest()

    sig_payload = json.dumps(
        {
            "abi_version": int(Sandbox.SANDBOX_KERNEL_ABI_VERSION),
            "backend": "native_bsd_v10",
            "scalar_type": scalar_type,
            "F_sig": F.signature(),
            "M_sig": mass_form.signature() if mass_form is not None else "",
            "D_sig": damping_form.signature() if damping_form is not None else "",
            "gp_upd_sig": gp_upd_sig,
            "pp_sig": pp_sig,
            "pp_im_idx": int(pp_im_idx),
            "param_sens": [dname for dname, _ in normalized_param_sens],
            "shape_sens": bool(shape_sensitivity),
            "allow_custom_quadrature": bool(allow_custom_quadrature),
            "use_constitutive_law": bool(effective_use_cl),
            "metadata": metadata,
            "unknown_blocks": [(b.family, b.geometry_name, b.value_size) for b in u_blocks],
            "dof_map": dof_map_per_block,
            "versions": pkg_versions,
        },
        sort_keys=True,
        default=str,
    ).encode("utf-8")
    sig_hash = hashlib.sha256(sig_payload).hexdigest()
    meta_path = resolved_cache_dir / f"native_meta_{sig_hash}.json"

    kernel_syms = None
    so_path = None
    cache_key = None
    cache_hit = False
    compile_time = 0.0
    cell_nq = 0

    if meta_path.is_file():
        try:
            cached = json.loads(meta_path.read_text(encoding="utf-8"))
            so_name = cached.get("so_filename") or Path(cached["so_path"]).name
            rel_cand = resolved_cache_dir / so_name
            cand_so = rel_cand if rel_cand.is_file() else Path(cached["so_path"])
            if _verify_cached_so(cand_so, cand_so.with_suffix(".sha256")):
                kernel_syms = cached["kernel_syms"]
                so_path = cand_so
                cache_key = cached["cache_key"]
                cell_nq = int(cached.get("cell_nq", 0))
                cache_hit = True
                _touch_best_effort(cand_so)
                _touch_best_effort(meta_path)
                compile_time = time.perf_counter() - t0
        except (KeyError, ValueError, OSError):
            kernel_syms = None

    if kernel_syms is None and is_aot_only():
        raise SandboxCompileError(
            f"AOT-only mode enabled (KRATOS_SANDBOX_AOT_ONLY=1) and native kernel cache miss for '{form_name or '<unnamed>'}'.\n"
            f"Expected metadata: {meta_path}\n"
            f"Pre-compile on a login node using `aot_cli precompile` before running on compute nodes."
        )

    def _group_integrals(form_obj: Form) -> Dict[Tuple[str, int], Tuple[sp.Expr, Dict[str, Any]]]:
        grp: Dict[Tuple[str, int], Tuple[sp.Expr, Dict[str, Any]]] = {}
        for itg in form_obj.integrals():
            key = (itg.integral_type, int(itg.subdomain_id))
            merged_md = dict(metadata)
            merged_md.update(itg.metadata)
            if key in grp:
                prev_ex, prev_md = grp[key]
                prev_md.update(merged_md)
                grp[key] = (prev_ex + itg.integrand, prev_md)
            else:
                grp[key] = (itg.integrand, merged_md)
        return grp

    if kernel_syms is None:
        grouped = _group_integrals(F)

        c_parts = [
            "#include <math.h>",
            "#include <stddef.h>",
            "#include <stdint.h>",
        ]
        if ordered_gp_states or gp_update_slots or effective_use_cl or allow_custom_quadrature:
            c_parts.append(
                "typedef void (*SandboxConstitutiveLawEvalFnC)(\n"
                "  void*, size_t, int, size_t, const double*, const double*,\n"
                "  size_t, double, int, double*, double*);\n"
                "typedef struct {\n"
                "  size_t num_gauss_points;\n"
                "  size_t state_stride;\n"
                "  double* trial_state;\n"
                "  const double* committed_state;\n"
                "  void* constitutive_laws;\n"
                "  SandboxConstitutiveLawEvalFnC eval_constitutive_law;\n"
                "  void* constitutive_law_context;\n"
                "  int use_custom_quadrature;\n"
                "  size_t custom_num_qpts;\n"
                "  const double* custom_qpts_plus;\n"
                "  const double* custom_qpts_minus;\n"
                "  const double* custom_qwts;\n"
                "  const double* custom_normals;\n"
                "} SandboxElementStateC;"
            )
        if allow_custom_quadrature:
            emitted_geoms = {spec.kratos_name}
            for blk in unknown.space.blocks:
                if not blk.is_piola:
                    emitted_geoms.add(blk.geometry_name)
            for c_obj in ordered_coeffs:
                for blk in c_obj.space.blocks:
                    if not blk.is_piola:
                        emitted_geoms.add(blk.geometry_name)
            for sg in sorted(emitted_geoms):
                c_parts.append(_emit_runtime_shape_eval_c(sg, spec.topological_dim))
        export_syms: List[str] = []
        cell_res_sym = None
        cell_jac_sym = None
        cell_batch_res_sym = None
        cell_batch_jac_sym = None
        cell_mass_sym = None
        cell_damp_sym = None
        facet_res_syms: Dict[str, str] = {}
        facet_jac_syms: Dict[str, str] = {}
        facet_mass_syms: Dict[str, str] = {}
        facet_damp_syms: Dict[str, str] = {}
        int_facet_res_syms: Dict[str, str] = {}
        int_facet_jac_syms: Dict[str, str] = {}
        int_facet_mass_syms: Dict[str, str] = {}
        int_facet_damp_syms: Dict[str, str] = {}

        default_qdeg = 2 * spec.degree + 2

        for (itype, sid), (expr, imd) in sorted(grouped.items()):
            qdeg = int(imd.get("quadrature_degree", default_qdeg))
            if itype == "cell":
                rname = "sandbox_native_cell_residual"
                jname = "sandbox_native_cell_jacobian"
                code, has_r, has_j, nq_c = _generate_integral_c_kernels(
                    rname, jname, itype, expr, spec, unknown, test_fn,
                    ordered_coeffs, coeff_w_offsets, ordered_consts, const_c_offsets,
                    dof_map_per_block, num_scalar_dofs, qdeg, is_complex=is_complex,
                    gp_states=ordered_gp_states, gp_update_slots=gp_update_slots,
                    allow_custom_quadrature=allow_custom_quadrature,
                )
                cell_nq = nq_c
                if code:
                    c_parts.append(code)
                if has_r:
                    cell_res_sym = rname
                    export_syms.append(rname)
                if has_j:
                    cell_jac_sym = jname
                    export_syms.append(jname)
                # Emit vectorized SandboxBatchTabulateTensorFloat64 wrappers for stateless float64 cells
                can_batch = (
                    (not is_complex)
                    and (effective_state_stride == 0)
                    and (not effective_use_cl)
                    and (not allow_custom_quadrature)
                )
                if can_batch and has_r:
                    brname = "sandbox_native_cell_residual_batch"
                    c_parts.append(
                        f"void {brname}(size_t num_cells, double* restrict A_batch,\n"
                        "    const double* restrict w_batch, const double* restrict c_batch,\n"
                        "    const double* restrict coords_batch, void* custom_data) {\n"
                        "  for (size_t e = 0; e < num_cells; ++e) {\n"
                        f"    {rname}(\n"
                        f"      A_batch + e * {num_scalar_dofs},\n"
                        f"      w_batch ? w_batch + e * {w_off} : NULL,\n"
                        f"      c_batch ? c_batch + e * {c_off} : NULL,\n"
                        f"      coords_batch + e * {3 * spec.num_nodes},\n"
                        "      NULL, NULL, custom_data);\n"
                        "  }\n"
                        "}"
                    )
                    cell_batch_res_sym = brname
                    export_syms.append(brname)
                if can_batch and has_j:
                    bjname = "sandbox_native_cell_jacobian_batch"
                    c_parts.append(
                        f"void {bjname}(size_t num_cells, double* restrict A_batch,\n"
                        "    const double* restrict w_batch, const double* restrict c_batch,\n"
                        "    const double* restrict coords_batch, void* custom_data) {\n"
                        "  for (size_t e = 0; e < num_cells; ++e) {\n"
                        f"    {jname}(\n"
                        f"      A_batch + e * {num_scalar_dofs * num_scalar_dofs},\n"
                        f"      w_batch ? w_batch + e * {w_off} : NULL,\n"
                        f"      c_batch ? c_batch + e * {c_off} : NULL,\n"
                        f"      coords_batch + e * {3 * spec.num_nodes},\n"
                        "      NULL, NULL, custom_data);\n"
                        "  }\n"
                        "}"
                    )
                    cell_batch_jac_sym = bjname
                    export_syms.append(bjname)
            elif itype == "exterior_facet":
                tsuf = "default" if sid == -1 else f"tag_{sid}"
                rname = f"sandbox_native_facet_residual_{tsuf}"
                jname = f"sandbox_native_facet_jacobian_{tsuf}"
                code, has_r, has_j, _ = _generate_integral_c_kernels(
                    rname, jname, itype, expr, spec, unknown, test_fn,
                    ordered_coeffs, coeff_w_offsets, ordered_consts, const_c_offsets,
                    dof_map_per_block, num_scalar_dofs, qdeg, is_complex=is_complex,
                    allow_custom_quadrature=allow_custom_quadrature,
                )
                if code:
                    c_parts.append(code)
                if has_r:
                    facet_res_syms[str(sid)] = rname
                    export_syms.append(rname)
                if has_j:
                    facet_jac_syms[str(sid)] = jname
                    export_syms.append(jname)
            elif itype == "interior_facet":
                if is_complex:
                    raise NotImplementedError("Native BSD interior_facet (dS) with complex128 is not yet supported.")
                tsuf = "default" if sid == -1 else f"tag_{sid}"
                rname = f"sandbox_native_ifacet_residual_{tsuf}"
                jname = f"sandbox_native_ifacet_jacobian_{tsuf}"
                code, has_r, has_j = _generate_interior_facet_c_kernels(
                    rname, jname, expr, spec, unknown, test_fn,
                    ordered_coeffs, coeff_w_offsets, w_off, ordered_consts, const_c_offsets,
                    dof_map_per_block, num_scalar_dofs, qdeg,
                    allow_custom_quadrature=allow_custom_quadrature,
                )
                if code:
                    c_parts.append(code)
                if has_r:
                    int_facet_res_syms[str(sid)] = rname
                    export_syms.append(rname)
                if has_j:
                    int_facet_jac_syms[str(sid)] = jname
                    export_syms.append(jname)
            else:
                raise ValueError(f"Unsupported integral type '{itype}' in native BSD backend.")

        # Optional separate Mass (M) and Damping (D) matrix-only kernels (dx, ds, dS)
        for kind, mform in (("mass", mass_form), ("damping", damping_form)):
            if mform is None:
                continue
            m_tests = mform.test_functions()
            if len(m_tests) != 1:
                raise ValueError(f"Expected exactly 1 dsl.TestFunction in {kind}_form, found {len(m_tests)}.")
            m_test = m_tests[0]
            m_trial = _find_trial_function(mform)
            m_diff_target = m_trial if m_trial is not None else unknown
            for (itype, sid), (expr, imd) in sorted(_group_integrals(mform).items()):
                qdeg = int(imd.get("quadrature_degree", default_qdeg))
                if itype == "cell":
                    kname = f"sandbox_native_cell_{kind}"
                    code, _, has_k, _ = _generate_integral_c_kernels(
                        f"_unused_{kname}", kname, itype, expr, spec, m_diff_target, m_test,
                        ordered_coeffs, coeff_w_offsets, ordered_consts, const_c_offsets,
                        dof_map_per_block, num_scalar_dofs, qdeg, is_complex=False,
                        emit_residual=False,
                    )
                    if code:
                        c_parts.append(code)
                    if has_k:
                        if kind == "mass":
                            cell_mass_sym = kname
                        else:
                            cell_damp_sym = kname
                        export_syms.append(kname)
                elif itype == "exterior_facet":
                    tsuf = "default" if sid == -1 else f"tag_{sid}"
                    kname = f"sandbox_native_facet_{kind}_{tsuf}"
                    code, _, has_k, _ = _generate_integral_c_kernels(
                        f"_unused_{kname}", kname, itype, expr, spec, m_diff_target, m_test,
                        ordered_coeffs, coeff_w_offsets, ordered_consts, const_c_offsets,
                        dof_map_per_block, num_scalar_dofs, qdeg, is_complex=False,
                        emit_residual=False,
                    )
                    if code:
                        c_parts.append(code)
                    if has_k:
                        (facet_mass_syms if kind == "mass" else facet_damp_syms)[str(sid)] = kname
                        export_syms.append(kname)
                elif itype == "interior_facet":
                    tsuf = "default" if sid == -1 else f"tag_{sid}"
                    kname = f"sandbox_native_ifacet_{kind}_{tsuf}"
                    code, _, has_k = _generate_interior_facet_c_kernels(
                        f"_unused_{kname}", kname, expr, spec, m_diff_target, m_test,
                        ordered_coeffs, coeff_w_offsets, w_off, ordered_consts, const_c_offsets,
                        dof_map_per_block, num_scalar_dofs, qdeg,
                        emit_residual=False,
                    )
                    if code:
                        c_parts.append(code)
                    if has_k:
                        (int_facet_mass_syms if kind == "mass" else int_facet_damp_syms)[str(sid)] = kname
                        export_syms.append(kname)
                else:
                    raise ValueError(f"Unsupported integral type '{itype}' in {kind}_form.")

        # Optional post-processing kernels (CalculateOnIntegrationPoints / Calculate)
        postprocess_meta_list: List[Dict[str, Any]] = []
        if normalized_postprocess:
            kratos_qpts: Optional[np.ndarray] = None
            kratos_qwts: Optional[np.ndarray] = None
            for var_name, pp_kind, pp_flat, pp_rows, pp_cols, pp_qdeg in normalized_postprocess:
                pp_sym = f"sandbox_native_post_{_sanitize_c_ident(var_name)}"
                if pp_kind == "gauss_points":
                    if kratos_qpts is None:
                        gp_raw = np.array(
                            Sandbox.get_geometry_integration_points(spec.kratos_name, pp_im_idx),
                            dtype=np.float64,
                        )
                        kratos_qpts = gp_raw[:, : spec.topological_dim]
                        kratos_qwts = gp_raw[:, 3]
                    qpts_pp, qwts_pp = kratos_qpts, kratos_qwts
                    n_pts = int(kratos_qpts.shape[0])
                else:
                    qpts_pp, qwts_pp = make_cell_quadrature(spec.kratos_name, pp_qdeg)
                    n_pts = 1
                pp_code = _generate_postprocess_c_kernel(
                    pp_sym, pp_kind, pp_flat, spec, mesh, qpts_pp, qwts_pp,
                    ordered_coeffs, coeff_w_offsets, ordered_consts, const_c_offsets,
                    ordered_gp_states,
                )
                c_parts.append(pp_code)
                export_syms.append(pp_sym)
                postprocess_meta_list.append({
                    "variable_name": var_name,
                    "symbol": pp_sym,
                    "kind": pp_kind,
                    "num_points": n_pts,
                    "rows": int(pp_rows),
                    "cols": int(pp_cols),
                })

        # Optional residual sensitivity kernels (CalculateSensitivityMatrix)
        sensitivity_meta_list: List[Dict[str, Any]] = []
        cell_itg_entry = grouped.get(("cell", -1))
        if (normalized_param_sens or shape_sensitivity) and cell_itg_entry is not None:
            cell_expr, cell_imd = cell_itg_entry
            cell_qdeg = int(cell_imd.get("quadrature_degree", default_qdeg))
            for dname, const_obj in normalized_param_sens:
                sens_sym = f"sandbox_native_sens_param_{_sanitize_c_ident(dname)}"
                p_sym = const_obj._syms[0]
                dF_dp = sp.diff(unwrap_stop_grad(cell_expr), p_sym)
                if dF_dp == 0:
                    s_code = (
                        f"void {sens_sym}(double* A, const double* w, const double* c,\n"
                        "    const double* coordinate_dofs, const int* entity_local_index,\n"
                        "    const uint8_t* quadrature_permutation, void* custom_data) {\n"
                        "  (void)A; (void)w; (void)c; (void)coordinate_dofs;\n"
                        "  (void)entity_local_index; (void)quadrature_permutation; (void)custom_data;\n"
                        "}"
                    )
                else:
                    s_code, has_s, _, _ = _generate_integral_c_kernels(
                        sens_sym, f"_unused_{sens_sym}", "cell", dF_dp, spec, unknown, test_fn,
                        ordered_coeffs, coeff_w_offsets, ordered_consts, const_c_offsets,
                        dof_map_per_block, num_scalar_dofs, cell_qdeg, is_complex=False,
                        gp_states=ordered_gp_states, emit_residual=True, emit_jacobian=False,
                    )
                    if not has_s:
                        s_code = (
                            f"void {sens_sym}(double* A, const double* w, const double* c,\n"
                            "    const double* coordinate_dofs, const int* entity_local_index,\n"
                            "    const uint8_t* quadrature_permutation, void* custom_data) {\n"
                            "  (void)A; (void)w; (void)c; (void)coordinate_dofs;\n"
                            "  (void)entity_local_index; (void)quadrature_permutation; (void)custom_data;\n"
                            "}"
                        )
                c_parts.append(s_code)
                export_syms.append(sens_sym)
                sensitivity_meta_list.append({
                    "design_variable_name": dname,
                    "symbol": sens_sym,
                    "num_rows": 1,
                    "num_cols": int(num_scalar_dofs),
                })

            if shape_sensitivity:
                shape_sym = "sandbox_native_sens_shape"
                shape_code = _generate_shape_sensitivity_c_kernel(
                    shape_sym, cell_expr, spec, unknown, test_fn,
                    ordered_coeffs, coeff_w_offsets, ordered_consts, const_c_offsets,
                    dof_map_per_block, num_scalar_dofs, cell_qdeg,
                    gp_states=ordered_gp_states,
                )
                c_parts.append(shape_code)
                export_syms.append(shape_sym)
                sensitivity_meta_list.append({
                    "design_variable_name": KM.SHAPE_SENSITIVITY.Name(),
                    "symbol": shape_sym,
                    "num_rows": int(spec.num_nodes * spec.dim),
                    "num_cols": int(num_scalar_dofs),
                })

        c_source = "\n\n".join(c_parts) + "\n"
        so_path, cache_key, cache_hit, _ = compile_c_library(
            c_source=c_source,
            backend_name="native_bsd",
            package_versions=pkg_versions,
            cache_dir=resolved_cache_dir,
            form_description=form_name or f"native_{spec.kratos_name}",
            data_communicator=data_communicator,
            export_symbols=sorted(set(export_syms)),
        )
        compile_time = time.perf_counter() - t0

        kernel_syms = {
            "cell_residual": cell_res_sym,
            "cell_jacobian": cell_jac_sym,
            "cell_batch_residual": cell_batch_res_sym,
            "cell_batch_jacobian": cell_batch_jac_sym,
            "cell_mass": cell_mass_sym,
            "cell_damping": cell_damp_sym,
            "facet_residual": facet_res_syms,
            "facet_jacobian": facet_jac_syms,
            "facet_mass": facet_mass_syms,
            "facet_damping": facet_damp_syms,
            "interior_facet_residual": int_facet_res_syms,
            "interior_facet_jacobian": int_facet_jac_syms,
            "interior_facet_mass": int_facet_mass_syms,
            "interior_facet_damping": int_facet_damp_syms,
            "postprocess": postprocess_meta_list,
            "sensitivities": sensitivity_meta_list,
        }
        rank = data_communicator.Rank() if data_communicator is not None else 0
        if rank == 0:
            tmp_meta = resolved_cache_dir / f".native_meta_{sig_hash}.{os.getpid()}.tmp"
            tmp_meta.write_text(
                json.dumps({
                    "cache_key": cache_key,
                    "so_path": str(so_path),
                    "so_filename": so_path.name,
                    "kernel_syms": kernel_syms,
                    "cell_nq": int(cell_nq),
                }),
                encoding="utf-8",
            )
            os.replace(tmp_meta, meta_path)
        if data_communicator is not None:
            data_communicator.Barrier()

    dyn_lib = Sandbox.SandboxDynamicLibrary(str(so_path))

    pp_entries_meta = list(kernel_syms.get("postprocess", []))
    sens_entries_meta = list(kernel_syms.get("sensitivities", []))
    max_pp_nq = max(
        (int(ppm["num_points"]) for ppm in pp_entries_meta if ppm["kind"] == "gauss_points"),
        default=0,
    )
    effective_num_gps = max(
        int(num_gauss_points),
        cell_nq if (effective_state_stride > 0 or effective_use_cl) else 0,
        max_pp_nq if effective_use_cl else 0,
    )

    bundle = Sandbox.SandboxKernelBundle()
    bundle.key = f"native_{cache_key}"
    bundle.geometry_name = spec.kratos_name
    bundle.num_nodes = spec.num_nodes
    bundle.num_dofs = num_dofs
    bundle.use_current_coordinates = bool(use_current_coordinates)
    bundle.is_complex = bool(is_complex)
    bundle.assemble_transposed_lhs = bool(assemble_transposed_lhs)
    bundle.integration_method = int(pp_im_idx)
    bundle.num_gauss_points = effective_num_gps
    bundle.state_stride = effective_state_stride
    bundle.use_constitutive_law = effective_use_cl

    for dv in dof_vars:
        bundle.add_dof_variable(dv)
    for d1v in dof_first_deriv_vars:
        bundle.add_dof_first_derivative_variable(d1v)
    for d2v in dof_second_deriv_vars:
        bundle.add_dof_second_derivative_variable(d2v)
    for (kn, dvar), d1v, d2v in zip(dof_entries, dof_entry_d1, dof_entry_d2):
        bundle.add_dof_entry(kn, dvar, d1v, d2v)

    # Native backend uses Kratos node order and Kratos DOF order directly (identity maps)
    bundle.geom_basix_to_kratos = list(range(spec.num_nodes))
    bundle.ufc_to_kratos_dof = list(range(num_scalar_dofs))
    bundle.set_library(dyn_lib)

    if kernel_syms["cell_residual"] is not None:
        ptr = dyn_lib.get_kernel_ptr(kernel_syms["cell_residual"])
        if is_complex:
            bundle.set_cell_residual_complex_ptr(ptr)
        else:
            bundle.set_cell_residual_ptr(ptr)
        bundle.cell_residual_inputs = in_spec
    if kernel_syms["cell_jacobian"] is not None:
        ptr = dyn_lib.get_kernel_ptr(kernel_syms["cell_jacobian"])
        if is_complex:
            bundle.set_cell_jacobian_complex_ptr(ptr)
        else:
            bundle.set_cell_jacobian_ptr(ptr)
        bundle.cell_jacobian_inputs = in_spec
    if kernel_syms.get("cell_batch_residual") is not None:
        bundle.set_cell_batch_residual_ptr(dyn_lib.get_kernel_ptr(kernel_syms["cell_batch_residual"]))
    if kernel_syms.get("cell_batch_jacobian") is not None:
        bundle.set_cell_batch_jacobian_ptr(dyn_lib.get_kernel_ptr(kernel_syms["cell_batch_jacobian"]))
    if kernel_syms.get("cell_mass") is not None:
        bundle.set_cell_mass_ptr(dyn_lib.get_kernel_ptr(kernel_syms["cell_mass"]))
        bundle.cell_mass_inputs = in_spec
    if kernel_syms.get("cell_damping") is not None:
        bundle.set_cell_damping_ptr(dyn_lib.get_kernel_ptr(kernel_syms["cell_damping"]))
        bundle.cell_damping_inputs = in_spec

    f_res_map = {int(k): v for k, v in kernel_syms.get("facet_residual", {}).items()}
    f_jac_map = {int(k): v for k, v in kernel_syms.get("facet_jacobian", {}).items()}
    f_mass_map = {int(k): v for k, v in kernel_syms.get("facet_mass", {}).items()}
    f_damp_map = {int(k): v for k, v in kernel_syms.get("facet_damping", {}).items()}
    for tag in sorted(set(f_res_map.keys()) | set(f_jac_map.keys()) | set(f_mass_map.keys()) | set(f_damp_map.keys())):
        fpair = Sandbox.SandboxFacetKernelPair()
        fpair.subdomain_id = int(tag)
        if tag in f_res_map:
            ptr = dyn_lib.get_kernel_ptr(f_res_map[tag])
            if is_complex:
                fpair.set_residual_complex_ptr(ptr)
            else:
                fpair.set_residual_ptr(ptr)
            fpair.residual_inputs = in_spec
        if tag in f_jac_map:
            ptr = dyn_lib.get_kernel_ptr(f_jac_map[tag])
            if is_complex:
                fpair.set_jacobian_complex_ptr(ptr)
            else:
                fpair.set_jacobian_ptr(ptr)
            fpair.jacobian_inputs = in_spec
        if tag in f_mass_map:
            fpair.set_mass_ptr(dyn_lib.get_kernel_ptr(f_mass_map[tag]))
            fpair.mass_inputs = in_spec
        if tag in f_damp_map:
            fpair.set_damping_ptr(dyn_lib.get_kernel_ptr(f_damp_map[tag]))
            fpair.damping_inputs = in_spec
        bundle.add_facet_kernel(fpair)

    if_res_map = {int(k): v for k, v in kernel_syms.get("interior_facet_residual", {}).items()}
    if_jac_map = {int(k): v for k, v in kernel_syms.get("interior_facet_jacobian", {}).items()}
    if_mass_map = {int(k): v for k, v in kernel_syms.get("interior_facet_mass", {}).items()}
    if_damp_map = {int(k): v for k, v in kernel_syms.get("interior_facet_damping", {}).items()}
    all_int_tags = sorted(set(if_res_map.keys()) | set(if_jac_map.keys()) | set(if_mass_map.keys()) | set(if_damp_map.keys()))
    for tag in all_int_tags:
        ipair = Sandbox.SandboxFacetKernelPair()
        ipair.subdomain_id = int(tag)
        if tag in if_res_map:
            ipair.set_residual_ptr(dyn_lib.get_kernel_ptr(if_res_map[tag]))
            ipair.residual_inputs = in_spec
        if tag in if_jac_map:
            ipair.set_jacobian_ptr(dyn_lib.get_kernel_ptr(if_jac_map[tag]))
            ipair.jacobian_inputs = in_spec
        if tag in if_mass_map:
            ipair.set_mass_ptr(dyn_lib.get_kernel_ptr(if_mass_map[tag]))
            ipair.mass_inputs = in_spec
        if tag in if_damp_map:
            ipair.set_damping_ptr(dyn_lib.get_kernel_ptr(if_damp_map[tag]))
            ipair.damping_inputs = in_spec
        bundle.add_interior_facet_kernel(ipair)

    for ppm in pp_entries_meta:
        pp_entry = Sandbox.SandboxPostprocessEntry()
        pp_entry.variable_name = str(ppm["variable_name"])
        pp_entry.kind = (
            Sandbox.SandboxPostprocessKind.GaussPoints
            if ppm["kind"] == "gauss_points"
            else Sandbox.SandboxPostprocessKind.ElementalIntegral
        )
        pp_entry.num_points = int(ppm["num_points"])
        pp_entry.rows = int(ppm["rows"])
        pp_entry.cols = int(ppm["cols"])
        pp_entry.set_fn_ptr(dyn_lib.get_kernel_ptr(ppm["symbol"]))
        pp_entry.inputs = in_spec
        bundle.add_postprocess_kernel(pp_entry)

    for sm in sens_entries_meta:
        s_entry = Sandbox.SandboxSensitivityEntry()
        s_entry.design_variable_name = str(sm["design_variable_name"])
        s_entry.num_rows = int(sm["num_rows"])
        s_entry.num_cols = int(sm["num_cols"])
        s_entry.set_fn_ptr(dyn_lib.get_kernel_ptr(sm["symbol"]))
        s_entry.inputs = in_spec
        bundle.add_sensitivity_kernel(s_entry)

    c_path = Path(so_path).with_suffix(".c")
    export_meta = {
        "backend": "native",
        "geometry_name": spec.kratos_name,
        "boundary_geometry_name": spec.boundary_geometry_name,
        "dim": int(spec.dim),
        "num_nodes": int(spec.num_nodes),
        "num_dofs": int(num_dofs),
        "use_current_coordinates": bool(use_current_coordinates),
        "is_complex": bool(is_complex),
        "integration_method": int(pp_im_idx),
        "use_constitutive_law": bool(effective_use_cl),
        "num_gauss_points": int(effective_num_gps),
        "dof_vars": [dv.Name() for dv in dof_vars],
        "dof_first_deriv_vars": [dv.Name() if dv is not None else None for dv in dof_first_deriv_vars],
        "dof_second_deriv_vars": [dv.Name() if dv is not None else None for dv in dof_second_deriv_vars],
        "dof_entries": [(int(kn), dv.Name()) for kn, dv in dof_entries],
        "dof_entry_first_derivs": [dv.Name() if dv is not None else None for dv in dof_entry_d1],
        "dof_entry_second_derivs": [dv.Name() if dv is not None else None for dv in dof_entry_d2],
        "geom_basix_to_kratos": list(range(spec.num_nodes)),
        "ufc_to_kratos_dof": list(range(num_scalar_dofs)),
        "c_path": str(c_path),
        "cell_residual_sym": kernel_syms["cell_residual"],
        "cell_jacobian_sym": kernel_syms["cell_jacobian"],
        "cell_mass_sym": kernel_syms.get("cell_mass"),
        "cell_damping_sym": kernel_syms.get("cell_damping"),
        "cell_residual_inputs": input_meta,
        "cell_jacobian_inputs": input_meta,
        "cell_mass_inputs": input_meta,
        "cell_damping_inputs": input_meta,
        "facet_residual_syms": f_res_map,
        "facet_jacobian_syms": f_jac_map,
        "facet_mass_syms": f_mass_map,
        "facet_damping_syms": f_damp_map,
        "facet_residual_inputs": input_meta,
        "facet_jacobian_inputs": input_meta,
        "facet_mass_inputs": input_meta,
        "facet_damping_inputs": input_meta,
        "postprocess_entries": pp_entries_meta,
        "postprocess_inputs": input_meta,
        "sensitivity_entries": sens_entries_meta,
    }

    stats = {
        "backend": "native",
        "cache_key": cache_key,
        "cache_hit": cache_hit,
        "compile_time_s": compile_time,
        "so_path": str(so_path),
        "c_path": str(c_path),
        "scalar_type": scalar_type,
        "has_interior_facets": bool(all_int_tags),
        "has_mass": bool(kernel_syms.get("cell_mass") or f_mass_map or if_mass_map),
        "has_damping": bool(kernel_syms.get("cell_damping") or f_damp_map or if_damp_map),
        "has_postprocess": bool(pp_entries_meta),
        "has_sensitivities": bool(sens_entries_meta),
        "use_constitutive_law": bool(effective_use_cl),
        "needs_dof_transform": any(b.needs_dof_transform for b in u_blocks),
        "export_meta": export_meta,
    }
    return bundle, spec, stats
