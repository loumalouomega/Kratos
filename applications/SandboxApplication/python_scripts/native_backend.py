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
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import sympy as sp

import KratosMultiphysics as KM
import KratosMultiphysics.SandboxApplication as Sandbox

from .compile_cache import (
    _ensure_secure_cache_dir,
    _verify_cached_so,
    compile_c_library,
    get_default_cache_dir,
)
from .dsl import Coefficient, Constant, Form, Integral, SubSpaceSpec, TestFunction
from .geometry_maps import GeometryMapSpec
from .reference_elements import (
    evaluate_piola_basis,
    evaluate_shape_functions,
    make_cell_quadrature,
    make_facet_quadrature_tables,
    make_interior_facet_quadrature_tables,
)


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
) -> Tuple[str, bool, bool]:
    """Generate C99 residual & Jacobian functions for one cell or exterior_facet integral.

    Supports float64, complex128 (interleaved real/imag double arrays), Lagrange/DG/DG0,
    and Piola vector bases (RT1, N1curl). Returns `(c_code, has_residual, has_jacobian)`.
    """
    dim = spec.dim
    tdim = spec.topological_dim
    gname = spec.kratos_name
    nn_geom = spec.num_nodes
    is_facet = integral_type == "exterior_facet"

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
    v_comps: List[Tuple[int, int, sp.Symbol, Tuple[sp.Symbol, ...], SubSpaceSpec]] = []
    u_comps: List[Tuple[int, int, sp.Symbol, Tuple[sp.Symbol, ...], SubSpaceSpec]] = []
    for b_idx, blk in enumerate(unknown.space.blocks):
        for c_idx in range(blk.value_size):
            v_comps.append((
                b_idx, c_idx,
                test_fn._block_val_syms[b_idx][c_idx],
                test_fn._block_grad_syms[b_idx][c_idx],
                blk,
            ))
            u_comps.append((
                b_idx, c_idx,
                unknown._block_val_syms[b_idx][c_idx],
                unknown._block_grad_syms[b_idx][c_idx],
                blk,
            ))
    M = len(v_comps)

    # Pointwise variational differentiation:
    #   I(u, gu; v, gv) = sum_i r0[i]*v_i + sum_{i,d} r1[i,d]*gv_{i,d}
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

    K00 = [[sp.S.Zero for _ in range(M)] for _ in range(M)]
    K01 = [[[sp.S.Zero for _ in range(dim)] for _ in range(M)] for _ in range(M)]
    K10 = [[[sp.S.Zero for _ in range(M)] for _ in range(dim)] for _ in range(M)]
    K11 = [[[[sp.S.Zero for _ in range(dim)] for _ in range(M)] for _ in range(dim)] for _ in range(M)]

    for i in range(M):
        if r0[i] != 0:
            f0 = r0[i].free_symbols
            for j in range(M):
                if u_comps[j][2] in f0:
                    K00[i][j] = sp.diff(r0[i], u_comps[j][2])
                for d2 in range(dim):
                    if u_comps[j][3][d2] in f0:
                        K01[i][j][d2] = sp.diff(r0[i], u_comps[j][3][d2])
        for d1 in range(dim):
            if r1[i][d1] != 0:
                f1 = r1[i][d1].free_symbols
                for j in range(M):
                    if u_comps[j][2] in f1:
                        K10[i][d1][j] = sp.diff(r1[i][d1], u_comps[j][2])
                    for d2 in range(dim):
                        if u_comps[j][3][d2] in f1:
                            K11[i][d1][j][d2] = sp.diff(r1[i][d1], u_comps[j][3][d2])

    # Build symbol -> C variable substitution map
    mesh = unknown.mesh
    c_subs: Dict[sp.Symbol, sp.Expr] = {}
    for d in range(dim):
        c_subs[mesh._x_syms[d]] = sp.Symbol(f"xq[{d}]", real=True)
        c_subs[mesh._n_syms[d]] = sp.Symbol(f"nf[{d}]", real=True)
    c_subs[mesh._h_sym] = sp.Symbol("h_cell", real=True)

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

    # Track per-coefficient C variable names for pointwise value and gradient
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
            b_vnames.append(vn)
            b_gnames.append(gn)
        coeff_val_cnames[coeff.count()] = b_vnames
        coeff_grad_cnames[coeff.count()] = b_gnames

    # Build quadrature tables
    tab_N: Dict[str, np.ndarray] = {}
    tab_dN: Dict[str, np.ndarray] = {}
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

    def _emit_one_kernel(fn_name: str, expr_entries: List[Tuple[str, sp.Expr]], is_jacobian: bool) -> str:
        nonzero_entries = [(k, ex) for k, ex in expr_entries if ex != 0]
        if not nonzero_entries:
            return ""

        used_syms = set()
        for _, ex in nonzero_entries:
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

        needed_grad_geoms: set = set()
        for cid, b_i, _, _ in needed_coeff_grads:
            for c_obj in ordered_coeffs:
                if c_obj.count() == cid and not c_obj.space.blocks[b_i].is_piola:
                    needed_grad_geoms.add(c_obj.space.blocks[b_i].geometry_name)
        if not is_jacobian:
            for i in range(M):
                if not v_comps[i][4].is_piola and any(r1[i][d] != 0 for d in range(dim)):
                    needed_grad_geoms.add(v_comps[i][4].geometry_name)
        else:
            for i in range(M):
                for j in range(M):
                    if not u_comps[j][4].is_piola and any(K01[i][j][d] != 0 for d in range(dim)):
                        needed_grad_geoms.add(u_comps[j][4].geometry_name)
                    if not v_comps[i][4].is_piola and any(K10[i][d][j] != 0 for d in range(dim)):
                        needed_grad_geoms.add(v_comps[i][4].geometry_name)
                    if any(K11[i][d1][j][d2] != 0 for d1 in range(dim) for d2 in range(dim)):
                        if not v_comps[i][4].is_piola:
                            needed_grad_geoms.add(v_comps[i][4].geometry_name)
                        if not u_comps[j][4].is_piola:
                            needed_grad_geoms.add(u_comps[j][4].geometry_name)

        # Substitute DSL symbols -> C names, split Re/Im when complex, and run CSE
        if is_complex:
            split_keys: List[str] = []
            split_exprs: List[sp.Expr] = []
            for k, ex in nonzero_entries:
                subbed = sp.expand(ex.xreplace(c_subs), complex=True)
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
            subbed_exprs = [ex.xreplace(c_subs) for _, ex in nonzero_entries]
            cse_repls, cse_reduced = sp.cse(subbed_exprs, symbols=sp.numbered_symbols("t"))
            reduced_map = {k: red for (k, _), red in zip(nonzero_entries, cse_reduced)}

        lines = [
            f"void {fn_name}(double* A, const double* w, const double* c,",
            "    const double* coordinate_dofs, const int* entity_local_index,",
            "    const uint8_t* quadrature_permutation, void* custom_data) {",
            "  (void)w; (void)c; (void)entity_local_index; (void)quadrature_permutation; (void)custom_data;",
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

        # Quadrature loop
        lines.append(f"  for (int q = 0; q < {nq}; ++q) {{")
        dn_geom_expr = f"DN_{gname}[fi][q]" if is_facet else f"DN_{gname}[q]"
        n_geom_expr = f"N_{gname}[fi][q]" if is_facet else f"N_{gname}[q]"
        lines.extend(_emit_jacobian_and_grad_c(dim, tdim, nn_geom, dn_geom_expr))

        if not is_facet:
            lines.append("    const double wq = fabs(detJ) * QW[q];")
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
            dn_s_expr = f"DN_{sg}[fi][q]" if is_facet else f"DN_{sg}[q]"
            lines.append(f"    double dNdx_{sg}[{nn_s}][{dim}];")
            lines.append(f"    for (int a = 0; a < {nn_s}; ++a) {{")
            for r in range(dim):
                terms = " + ".join(f"iJT[{r}][{s}] * {dn_s_expr}[a][{s}]" for s in range(tdim))
                lines.append(f"      dNdx_{sg}[a][{r}] = {terms};")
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
            return f"N_{blk.geometry_name}[fi][q][{idx_var}]" if is_facet else f"N_{blk.geometry_name}[q][{idx_var}]"

        def _grad_b(blk: SubSpaceSpec, idx_var: str, comp_idx: int, d_idx: int) -> str:
            if blk.is_piola:
                return f"DPHI_{blk.family}[{idx_var}][{comp_idx}][{d_idx}]"
            return f"dNdx_{blk.geometry_name}[{idx_var}][{d_idx}]"

        def _dmap_e(b_idx: int, idx_var: str, comp_idx: int, blk: SubSpaceSpec) -> str:
            slot = 0 if blk.is_piola else comp_idx
            return f"DMAP_{b_idx}[{idx_var}][{slot}]"

        # Interpolate needed coefficient values & gradients at Gauss point q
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
                off += nn_b * dofs_pn * stride

        # CSE temporaries
        for sym, ex in cse_repls:
            lines.append(f"    const double {sym} = {sp.ccode(ex)};")

        # Pointwise evaluation & contraction into A[]
        part_tags = ("__re", "__im") if is_complex else ("",)
        if not is_jacobian:
            for i in range(M):
                b_i, c_i, _, _, blk_i = v_comps[i]
                nn_i = blk_i.num_nodes
                for p_idx, ptag in enumerate(part_tags):
                    r0_k = f"r0_{i}{ptag}"
                    has_r0 = r0_k in reduced_map
                    r1_dims = [d for d in range(dim) if f"r1_{i}_{d}{ptag}" in reduced_map]
                    if not has_r0 and not r1_dims:
                        continue
                    if has_r0:
                        lines.append(f"    const double val_r0_{i}_{p_idx} = wq * ({sp.ccode(reduced_map[r0_k])});")
                    for d in r1_dims:
                        lines.append(
                            f"    const double val_r1_{i}_{d}_{p_idx} = wq * ({sp.ccode(reduced_map[f'r1_{i}_{d}{ptag}'])});"
                        )
                    lines.append(f"    for (int a = 0; a < {nn_i}; ++a) {{")
                    terms = []
                    if has_r0:
                        terms.append(f"val_r0_{i}_{p_idx} * {_val_b(blk_i, 'a', c_i)}")
                    for d in r1_dims:
                        terms.append(f"val_r1_{i}_{d}_{p_idx} * {_grad_b(blk_i, 'a', c_i, d)}")
                    dm = _dmap_e(b_i, "a", c_i, blk_i)
                    target = f"A[2 * ({dm}) + {p_idx}]" if is_complex else f"A[{dm}]"
                    lines.append(f"      {target} += {' + '.join(terms)};")
                    lines.append("    }")
        else:
            for i in range(M):
                b_i, c_i, _, _, blk_i = v_comps[i]
                nn_i = blk_i.num_nodes
                for j in range(M):
                    b_j, c_j, _, _, blk_j = u_comps[j]
                    nn_j = blk_j.num_nodes
                    for p_idx, ptag in enumerate(part_tags):
                        k00_k = f"k00_{i}_{j}{ptag}"
                        has_00 = k00_k in reduced_map
                        d01_list = [d2 for d2 in range(dim) if f"k01_{i}_{j}_{d2}{ptag}" in reduced_map]
                        d10_list = [d1 for d1 in range(dim) if f"k10_{i}_{d1}_{j}{ptag}" in reduced_map]
                        d11_list = [
                            (d1, d2) for d1 in range(dim) for d2 in range(dim)
                            if f"k11_{i}_{d1}_{j}_{d2}{ptag}" in reduced_map
                        ]
                        if not (has_00 or d01_list or d10_list or d11_list):
                            continue

                        if has_00:
                            lines.append(f"    const double v00_{i}_{j}_{p_idx} = wq * ({sp.ccode(reduced_map[k00_k])});")
                        for d2 in d01_list:
                            lines.append(
                                f"    const double v01_{i}_{j}_{d2}_{p_idx} = wq * ({sp.ccode(reduced_map[f'k01_{i}_{j}_{d2}{ptag}'])});"
                            )
                        for d1 in d10_list:
                            lines.append(
                                f"    const double v10_{i}_{d1}_{j}_{p_idx} = wq * ({sp.ccode(reduced_map[f'k10_{i}_{d1}_{j}{ptag}'])});"
                            )
                        for d1, d2 in d11_list:
                            lines.append(
                                f"    const double v11_{i}_{d1}_{j}_{d2}_{p_idx} = wq * ({sp.ccode(reduced_map[f'k11_{i}_{d1}_{j}_{d2}{ptag}'])});"
                            )

                        lines.append(f"    for (int a = 0; a < {nn_i}; ++a) {{")
                        dm_i = _dmap_e(b_i, "a", c_i, blk_i)
                        lines.append(f"      const int row_a = ({dm_i}) * {num_scalar_dofs};")
                        if has_00 or d10_list:
                            p_terms = []
                            if has_00:
                                p_terms.append(f"v00_{i}_{j}_{p_idx} * {_val_b(blk_i, 'a', c_i)}")
                            for d1 in d10_list:
                                p_terms.append(f"v10_{i}_{d1}_{j}_{p_idx} * {_grad_b(blk_i, 'a', c_i, d1)}")
                            lines.append(f"      const double fa_u = {' + '.join(p_terms)};")
                        g_d2s = sorted(set(d01_list) | {d2 for _, d2 in d11_list})
                        for d2 in g_d2s:
                            g_terms = []
                            if d2 in d01_list:
                                g_terms.append(f"v01_{i}_{j}_{d2}_{p_idx} * {_val_b(blk_i, 'a', c_i)}")
                            for d1, d2_ in d11_list:
                                if d2_ == d2:
                                    g_terms.append(f"v11_{i}_{d1}_{j}_{d2}_{p_idx} * {_grad_b(blk_i, 'a', c_i, d1)}")
                            lines.append(f"      const double fa_g{d2} = {' + '.join(g_terms)};")
                        lines.append(f"      for (int b = 0; b < {nn_j}; ++b) {{")
                        b_terms = []
                        if has_00 or d10_list:
                            b_terms.append(f"fa_u * {_val_b(blk_j, 'b', c_j)}")
                        for d2 in g_d2s:
                            b_terms.append(f"fa_g{d2} * {_grad_b(blk_j, 'b', c_j, d2)}")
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

    jac_entries: List[Tuple[str, sp.Expr]] = []
    for i in range(M):
        for j in range(M):
            jac_entries.append((f"k00_{i}_{j}", K00[i][j]))
            for d2 in range(dim):
                jac_entries.append((f"k01_{i}_{j}_{d2}", K01[i][j][d2]))
            for d1 in range(dim):
                jac_entries.append((f"k10_{i}_{d1}_{j}", K10[i][d1][j]))
                for d2 in range(dim):
                    jac_entries.append((f"k11_{i}_{d1}_{j}_{d2}", K11[i][d1][j][d2]))

    c_res = _emit_one_kernel(fn_res_name, res_entries, is_jacobian=False)
    c_jac = _emit_one_kernel(fn_jac_name, jac_entries, is_jacobian=True)
    code = "\n\n".join(part for part in (c_res, c_jac) if part)
    return code, bool(c_res), bool(c_jac)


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

        subbed = [ex.xreplace(c_subs) for _, ex in nonzero]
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

        lines.append(f"  for (int q = 0; q < {nq}; ++q) {{")
        lines.extend(_emit_jacobian_and_grad_c(dim, spec.topological_dim, nn_geom, f"DN_{gname}[fp][pp][q]", "coords_p", "_p"))
        if needed_grad_geoms_side["-"]:
            lines.extend(_emit_jacobian_and_grad_c(dim, spec.topological_dim, nn_geom, f"DN_{gname}[fm][pm][q]", "coords_m", "_m"))

        if dim == 2:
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
            lines.append(f"      const double na = N_{gname}[fp][pp][q][a];")
            for d in range(dim):
                lines.append(f"      xq[{d}] += na * coords_p[3 * a + {d}];")
            lines.append("    }")

        for side, stag, fvar, pvar in (("+", "p", "fp", "pp"), ("-", "m", "fm", "pm")):
            for sg in sorted(needed_grad_geoms_side[side]):
                nn_s = space_geoms[sg]
                lines.append(f"    double dNdx_{stag}_{sg}[{nn_s}][{dim}];")
                lines.append(f"    for (int a = 0; a < {nn_s}; ++a) {{")
                for r in range(dim):
                    terms = " + ".join(
                        f"iJT_{stag}[{r}][{s}] * DN_{sg}[{fvar}][{pvar}][q][a][{s}]" for s in range(dim)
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
                    for comp in range(vs_b):
                        if (cid, side, b_i, comp) in needed_cvals:
                            vname = coeff_val_cnames[(cid, side)][b_i][comp]
                            lines.append(f"    double {vname} = 0.0;")
                            lines.append(
                                f"    for (int a = 0; a < {nn_b}; ++a) {vname} += N_{sg}[{fvar}][{pvar}][q][a] * {wvar}[{off} + a * {vs_b} + {comp}];"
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

    c_res = _emit_one(fn_res_name, res_entries, is_jacobian=False)
    c_jac = _emit_one(fn_jac_name, jac_entries, is_jacobian=True)
    code = "\n\n".join(part for part in (c_res, c_jac) if part)
    return code, bool(c_res), bool(c_jac)


def compile_native_form_to_bundle(
    F: Form,
    unknown: Coefficient,
    variables: Dict[Any, Any],
    constants: Optional[Dict[Any, Any]] = None,
    metadata: Optional[Dict[str, Any]] = None,
    use_current_coordinates: bool = False,
    scalar_type: str = "float64",
    num_gauss_points: int = 0,
    state_stride: int = 0,
    use_constitutive_law: bool = False,
    cache_dir: Optional[Path] = None,
    data_communicator=None,
    form_name: str = "",
) -> Tuple[Sandbox.SandboxKernelBundle, GeometryMapSpec, Dict[str, Any]]:
    """Compile a pure BSD `dsl.Form` into a `SandboxKernelBundle` (zero FEniCSx dependency)."""
    if not isinstance(F, Form):
        raise TypeError("compile_native_form_to_bundle expects a dsl.Form.")
    if scalar_type not in ("float64", "complex128"):
        raise ValueError(f"Unsupported scalar_type '{scalar_type}'. Use 'float64' or 'complex128'.")
    is_complex = scalar_type == "complex128"

    constants = constants or {}
    metadata = dict(metadata or {})

    mesh = F.mesh
    spec = mesh.spec
    tests = F.test_functions()
    if len(tests) != 1:
        raise ValueError(f"Expected exactly 1 dsl.TestFunction in form, found {len(tests)}.")
    test_fn = tests[0]

    if unknown not in variables:
        raise ValueError("The `unknown` dsl.Coefficient must be present in `variables`.")

    # Build Kratos DOF table (equal-order fast path, mixed-order / Piola / complex128 dof_entries)
    u_blocks = unknown.space.blocks
    _, raw_u_vars, _ = _parse_var_spec(variables[unknown])
    per_block_u_vars = [raw_u_vars] if len(u_blocks) == 1 else list(raw_u_vars)
    if len(per_block_u_vars) != len(u_blocks):
        raise ValueError(f"Expected {len(u_blocks)} Kratos variables for unknown, got {len(per_block_u_vars)}.")

    has_piola = any(blk.is_piola for blk in u_blocks)
    is_equal_order_full = (
        (not is_complex)
        and (not has_piola)
        and all(blk.degree == mesh.degree and blk.num_nodes == spec.num_nodes for blk in u_blocks)
    )

    dof_vars: List[Any] = []
    dof_entries: List[Tuple[int, Any]] = []
    dof_map_per_block: List[List[List[int]]] = []

    if is_equal_order_full:
        slot_starts: List[int] = []
        for blk, kvar in zip(u_blocks, per_block_u_vars):
            slot_starts.append(len(dof_vars))
            dof_vars.extend(_split_kratos_var_components(kvar, blk.value_size, is_complex=False))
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
            for b_idx, (blk, comp_vars) in enumerate(zip(u_blocks, per_blk_comps)):
                bmap = []
                for k_node in blk.kratos_nodes:
                    row = []
                    for cv in comp_vars:
                        row.append(len(dof_entries))
                        dof_entries.append((k_node, cv))
                    bmap.append(row)
                dof_map_per_block.append(bmap)
            num_dofs = len(dof_entries)
            num_scalar_dofs = num_dofs
        else:
            lookup: Dict[Tuple[int, int, int], int] = {}
            for k_node in range(spec.num_nodes):
                for b_idx, (blk, comp_vars) in enumerate(zip(u_blocks, per_blk_comps)):
                    if k_node in blk.kratos_nodes:
                        for c, cv in enumerate(comp_vars):
                            lookup[(b_idx, k_node, c)] = len(dof_entries)
                            dof_entries.append((k_node, cv))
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
                        pair_count += 1
        num_dofs = len(dof_entries)  # 2 * n_cdofs
        num_scalar_dofs = pair_count
        for b_idx, blk in enumerate(u_blocks):
            bmap = [
                [pair_lookup[(b_idx, k_node, c)] for c in range(blk.dofs_per_node)]
                for k_node in blk.kratos_nodes
            ]
            dof_map_per_block.append(bmap)

    # Build coefficient and constant packing specs
    ordered_coeffs = F.coefficients()
    ordered_consts = F.constants()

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

    sig_payload = json.dumps(
        {
            "abi_version": int(Sandbox.SANDBOX_KERNEL_ABI_VERSION),
            "backend": "native_bsd_v3",
            "scalar_type": scalar_type,
            "F_sig": F.signature(),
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

    if meta_path.is_file():
        try:
            cached = json.loads(meta_path.read_text(encoding="utf-8"))
            cand_so = Path(cached["so_path"])
            if _verify_cached_so(cand_so, cand_so.with_suffix(".sha256")):
                kernel_syms = cached["kernel_syms"]
                so_path = cand_so
                cache_key = cached["cache_key"]
                cache_hit = True
                compile_time = time.perf_counter() - t0
        except (KeyError, ValueError, OSError):
            kernel_syms = None

    if kernel_syms is None:
        # Group integrals by (integral_type, subdomain_id)
        grouped: Dict[Tuple[str, int], Tuple[sp.Expr, Dict[str, Any]]] = {}
        for itg in F.integrals():
            key = (itg.integral_type, int(itg.subdomain_id))
            merged_md = dict(metadata)
            merged_md.update(itg.metadata)
            if key in grouped:
                prev_ex, prev_md = grouped[key]
                prev_md.update(merged_md)
                grouped[key] = (prev_ex + itg.integrand, prev_md)
            else:
                grouped[key] = (itg.integrand, merged_md)

        c_parts = ["#include <math.h>", "#include <stdint.h>"]
        export_syms: List[str] = []
        cell_res_sym = None
        cell_jac_sym = None
        facet_res_syms: Dict[str, str] = {}
        facet_jac_syms: Dict[str, str] = {}
        int_facet_res_syms: Dict[str, str] = {}
        int_facet_jac_syms: Dict[str, str] = {}

        default_qdeg = 2 * spec.degree + 2

        for (itype, sid), (expr, imd) in sorted(grouped.items()):
            qdeg = int(imd.get("quadrature_degree", default_qdeg))
            if itype == "cell":
                rname = "sandbox_native_cell_residual"
                jname = "sandbox_native_cell_jacobian"
                code, has_r, has_j = _generate_integral_c_kernels(
                    rname, jname, itype, expr, spec, unknown, test_fn,
                    ordered_coeffs, coeff_w_offsets, ordered_consts, const_c_offsets,
                    dof_map_per_block, num_scalar_dofs, qdeg, is_complex=is_complex,
                )
                if code:
                    c_parts.append(code)
                if has_r:
                    cell_res_sym = rname
                    export_syms.append(rname)
                if has_j:
                    cell_jac_sym = jname
                    export_syms.append(jname)
            elif itype == "exterior_facet":
                tsuf = "default" if sid == -1 else f"tag_{sid}"
                rname = f"sandbox_native_facet_residual_{tsuf}"
                jname = f"sandbox_native_facet_jacobian_{tsuf}"
                code, has_r, has_j = _generate_integral_c_kernels(
                    rname, jname, itype, expr, spec, unknown, test_fn,
                    ordered_coeffs, coeff_w_offsets, ordered_consts, const_c_offsets,
                    dof_map_per_block, num_scalar_dofs, qdeg, is_complex=is_complex,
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
            "facet_residual": facet_res_syms,
            "facet_jacobian": facet_jac_syms,
            "interior_facet_residual": int_facet_res_syms,
            "interior_facet_jacobian": int_facet_jac_syms,
        }
        rank = data_communicator.Rank() if data_communicator is not None else 0
        if rank == 0:
            tmp_meta = resolved_cache_dir / f".native_meta_{sig_hash}.{os.getpid()}.tmp"
            tmp_meta.write_text(
                json.dumps({"cache_key": cache_key, "so_path": str(so_path), "kernel_syms": kernel_syms}),
                encoding="utf-8",
            )
            os.replace(tmp_meta, meta_path)
        if data_communicator is not None:
            data_communicator.Barrier()

    dyn_lib = Sandbox.SandboxDynamicLibrary(str(so_path))

    bundle = Sandbox.SandboxKernelBundle()
    bundle.key = f"native_{cache_key}"
    bundle.geometry_name = spec.kratos_name
    bundle.num_nodes = spec.num_nodes
    bundle.num_dofs = num_dofs
    bundle.use_current_coordinates = bool(use_current_coordinates)
    bundle.is_complex = bool(is_complex)
    bundle.num_gauss_points = int(num_gauss_points)
    bundle.state_stride = int(state_stride)
    bundle.use_constitutive_law = bool(use_constitutive_law)

    for dv in dof_vars:
        bundle.add_dof_variable(dv)
    for kn, dvar in dof_entries:
        bundle.add_dof_entry(kn, dvar)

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

    f_res_map = {int(k): v for k, v in kernel_syms.get("facet_residual", {}).items()}
    f_jac_map = {int(k): v for k, v in kernel_syms.get("facet_jacobian", {}).items()}
    for tag in sorted(set(f_res_map.keys()) | set(f_jac_map.keys())):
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
        bundle.add_facet_kernel(fpair)

    if_res_map = {int(k): v for k, v in kernel_syms.get("interior_facet_residual", {}).items()}
    if_jac_map = {int(k): v for k, v in kernel_syms.get("interior_facet_jacobian", {}).items()}
    all_int_tags = sorted(set(if_res_map.keys()) | set(if_jac_map.keys()))
    for tag in all_int_tags:
        ipair = Sandbox.SandboxFacetKernelPair()
        ipair.subdomain_id = int(tag)
        if tag in if_res_map:
            ipair.set_residual_ptr(dyn_lib.get_kernel_ptr(if_res_map[tag]))
            ipair.residual_inputs = in_spec
        if tag in if_jac_map:
            ipair.set_jacobian_ptr(dyn_lib.get_kernel_ptr(if_jac_map[tag]))
            ipair.jacobian_inputs = in_spec
        bundle.add_interior_facet_kernel(ipair)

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
        "dof_vars": [dv.Name() for dv in dof_vars],
        "dof_entries": [(int(kn), dv.Name()) for kn, dv in dof_entries],
        "geom_basix_to_kratos": list(range(spec.num_nodes)),
        "ufc_to_kratos_dof": list(range(num_scalar_dofs)),
        "c_path": str(c_path),
        "cell_residual_sym": kernel_syms["cell_residual"],
        "cell_jacobian_sym": kernel_syms["cell_jacobian"],
        "cell_residual_inputs": input_meta,
        "cell_jacobian_inputs": input_meta,
        "facet_residual_syms": f_res_map,
        "facet_jacobian_syms": f_jac_map,
        "facet_residual_inputs": input_meta,
        "facet_jacobian_inputs": input_meta,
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
        "needs_dof_transform": any(b.needs_dof_transform for b in u_blocks),
        "export_meta": export_meta,
    }
    return bundle, spec, stats
