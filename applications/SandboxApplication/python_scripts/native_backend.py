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
    evaluate_shape_functions,
    make_cell_quadrature,
    make_facet_quadrature_tables,
)


def _split_kratos_var_components(kratos_var, n_comp: int) -> List[Any]:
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

    meta_blocks = []
    total = 0
    for blk, kvar in zip(blocks, per_block_vars):
        comp_vars = _split_kratos_var_components(kvar, blk.value_size)
        cb = Sandbox.SandboxCoeffBlock()
        for cv in comp_vars:
            cb.add_variable(cv)
        cb.basix_to_kratos = list(blk.kratos_nodes)
        binding.add_block(cb)
        meta_blocks.append({
            "scalar_vars": [cv.Name() for cv in comp_vars],
            "basix_to_kratos": list(blk.kratos_nodes),
        })
        total += blk.num_nodes * blk.value_size

    meta = {
        "source": "NodalHistorical" if source == Sandbox.SandboxCoeffSource.NodalHistorical else "NodalNonHistorical",
        "buffer_step": int(step),
        "w_offset": int(w_offset),
        "blocks": meta_blocks,
    }
    return binding, meta, w_offset + total


def _build_const_binding(
    const: Constant,
    const_entry,
    c_offset: int,
) -> Tuple[Sandbox.SandboxConstBinding, Dict[str, Any], int]:
    size = const.size
    binding = Sandbox.SandboxConstBinding()
    binding.c_offset = c_offset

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


def _emit_jacobian_and_grad_c(dim: int, nn_geom: int, dn_expr: str) -> List[str]:
    """Emit C99 code computing J, detJ, invJT at quadrature point `q`."""
    lines: List[str] = []
    if dim == 2:
        lines.extend([
            "    double J00 = 0.0, J01 = 0.0, J10 = 0.0, J11 = 0.0;",
            f"    for (int a = 0; a < {nn_geom}; ++a) {{",
            "      const double xa = coordinate_dofs[3 * a + 0];",
            "      const double ya = coordinate_dofs[3 * a + 1];",
            f"      const double d0 = {dn_expr}[a][0];",
            f"      const double d1 = {dn_expr}[a][1];",
            "      J00 += xa * d0; J01 += xa * d1;",
            "      J10 += ya * d0; J11 += ya * d1;",
            "    }",
            "    const double detJ = J00 * J11 - J01 * J10;",
            "    const double inv_det = 1.0 / detJ;",
            "    const double iJT[2][2] = {{ J11 * inv_det, -J10 * inv_det }, { -J01 * inv_det, J00 * inv_det }};",
        ])
    else:
        lines.extend([
            "    double J[3][3] = {{0}};",
            f"    for (int a = 0; a < {nn_geom}; ++a) {{",
            "      const double xa = coordinate_dofs[3 * a + 0];",
            "      const double ya = coordinate_dofs[3 * a + 1];",
            "      const double za = coordinate_dofs[3 * a + 2];",
            "      for (int s = 0; s < 3; ++s) {",
            f"        const double ds = {dn_expr}[a][s];",
            "        J[0][s] += xa * ds; J[1][s] += ya * ds; J[2][s] += za * ds;",
            "      }",
            "    }",
            "    const double c00 = J[1][1]*J[2][2] - J[1][2]*J[2][1];",
            "    const double c01 = -(J[1][0]*J[2][2] - J[1][2]*J[2][0]);",
            "    const double c02 = J[1][0]*J[2][1] - J[1][1]*J[2][0];",
            "    const double c10 = -(J[0][1]*J[2][2] - J[0][2]*J[2][1]);",
            "    const double c11 = J[0][0]*J[2][2] - J[0][2]*J[2][0];",
            "    const double c12 = -(J[0][0]*J[2][1] - J[0][1]*J[2][0]);",
            "    const double c20 = J[0][1]*J[1][2] - J[0][2]*J[1][1];",
            "    const double c21 = -(J[0][0]*J[1][2] - J[0][2]*J[1][0]);",
            "    const double c22 = J[0][0]*J[1][1] - J[0][1]*J[1][0];",
            "    const double detJ = J[0][0]*c00 + J[0][1]*c01 + J[0][2]*c02;",
            "    const double inv_det = 1.0 / detJ;",
            "    const double iJT[3][3] = {",
            "      {c00 * inv_det, c01 * inv_det, c02 * inv_det},",
            "      {c10 * inv_det, c11 * inv_det, c12 * inv_det},",
            "      {c20 * inv_det, c21 * inv_det, c22 * inv_det}",
            "    };",
        ])
    return lines


def _emit_cell_diameter_c(dim: int, n_verts: int) -> List[str]:
    lines = [
        "  double h_cell = 0.0;",
        f"  for (int va = 0; va < {n_verts}; ++va) {{",
        f"    for (int vb = va + 1; vb < {n_verts}; ++vb) {{",
        "      const double dx0 = coordinate_dofs[3*vb + 0] - coordinate_dofs[3*va + 0];",
        "      const double dx1 = coordinate_dofs[3*vb + 1] - coordinate_dofs[3*va + 1];",
    ]
    if dim == 3:
        lines.append("      const double dx2 = coordinate_dofs[3*vb + 2] - coordinate_dofs[3*va + 2];")
        lines.append("      const double d2 = dx0*dx0 + dx1*dx1 + dx2*dx2;")
    else:
        lines.append("      const double d2 = dx0*dx0 + dx1*dx1;")
    lines.extend([
        "      if (d2 > h_cell) h_cell = d2;",
        "    }",
        "  }",
        "  h_cell = sqrt(h_cell);",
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
    num_dofs: int,
    quad_degree: int,
) -> Tuple[str, bool, bool]:
    """Generate C99 residual & Jacobian functions for one cell or exterior_facet integral.

    Returns `(c_code, has_residual, has_jacobian)`.
    """
    dim = spec.dim
    gname = spec.kratos_name
    nn_geom = spec.num_nodes
    is_facet = integral_type == "exterior_facet"

    # Collect unique space geometries used across geometry + all coefficients + unknown
    space_geoms: Dict[str, int] = {gname: nn_geom}
    for blk in unknown.space.blocks:
        space_geoms[blk.geometry_name] = blk.num_nodes
    for c in ordered_coeffs:
        for blk in c.space.blocks:
            space_geoms[blk.geometry_name] = blk.num_nodes

    # Flatten pointwise test and unknown component descriptors
    # Each entry: (block_idx, comp_in_block, val_sym, grad_syms_tuple, blk_spec)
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
    c_subs: Dict[sp.Symbol, sp.Symbol] = {}
    for d in range(dim):
        c_subs[mesh._x_syms[d]] = sp.Symbol(f"xq[{d}]", real=True)
        c_subs[mesh._n_syms[d]] = sp.Symbol(f"nf[{d}]", real=True)
    c_subs[mesh._h_sym] = sp.Symbol("h_cell", real=True)

    for const in ordered_consts:
        off = const_c_offsets[const.count()]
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
                c_subs[coeff._block_val_syms[b_i][comp]] = sp.Symbol(vname, real=True)
                g_row = []
                for d in range(dim):
                    grad_cname = f"gcf{c_idx}_b{b_i}_c{comp}_d{d}"
                    g_row.append(grad_cname)
                    c_subs[coeff._block_grad_syms[b_i][comp][d]] = sp.Symbol(grad_cname, real=True)
                gn.append(g_row)
            b_vnames.append(vn)
            b_gnames.append(gn)
        coeff_val_cnames[coeff.count()] = b_vnames
        coeff_grad_cnames[coeff.count()] = b_gnames

    # Build quadrature tables
    if not is_facet:
        qpts, qwts = make_cell_quadrature(gname, quad_degree)
        nq = len(qwts)
        tab_N: Dict[str, np.ndarray] = {}
        tab_dN: Dict[str, np.ndarray] = {}
        for sg in space_geoms:
            N_s, dN_s = evaluate_shape_functions(sg, qpts)
            tab_N[sg] = N_s
            tab_dN[sg] = dN_s
        facet_tbl = None
    else:
        facet_tbl = make_facet_quadrature_tables(gname, quad_degree)
        nq = facet_tbl.num_qpts
        nf = facet_tbl.num_facets
        tab_N = {}
        tab_dN = {}
        for sg, nn_s in space_geoms.items():
            N_all = np.zeros((nf, nq, nn_s), dtype=np.float64)
            dN_all = np.zeros((nf, nq, nn_s, dim), dtype=np.float64)
            for f_i in range(nf):
                Nf, dNf = evaluate_shape_functions(sg, facet_tbl.xi_pts[f_i])
                N_all[f_i] = Nf
                dN_all[f_i] = dNf
            tab_N[sg] = N_all
            tab_dN[sg] = dN_all

    # Helper emitting one kernel function (either residual or Jacobian)
    def _emit_one_kernel(fn_name: str, expr_entries: List[Tuple[str, sp.Expr]], is_jacobian: bool) -> str:
        nonzero_entries = [(k, ex) for k, ex in expr_entries if ex != 0]
        if not nonzero_entries:
            return ""

        used_syms = set()
        for _, ex in nonzero_entries:
            used_syms |= ex.free_symbols

        needs_x = any(mesh._x_syms[d] in used_syms for d in range(dim))
        needs_h = mesh._h_sym in used_syms

        # Determine which coefficients and which sub-block gradients are actually needed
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

        # Determine which space geometries need physical dN_dx computed inside the q-loop
        needed_grad_geoms: set = set()
        for cid, b_i, _, _ in needed_coeff_grads:
            for c_obj in ordered_coeffs:
                if c_obj.count() == cid:
                    needed_grad_geoms.add(c_obj.space.blocks[b_i].geometry_name)
        if not is_jacobian:
            for i in range(M):
                if any(r1[i][d] != 0 for d in range(dim)):
                    needed_grad_geoms.add(v_comps[i][4].geometry_name)
        else:
            for i in range(M):
                for j in range(M):
                    if any(K01[i][j][d] != 0 for d in range(dim)):
                        needed_grad_geoms.add(u_comps[j][4].geometry_name)
                    if any(K10[i][d][j] != 0 for d in range(dim)):
                        needed_grad_geoms.add(v_comps[i][4].geometry_name)
                    if any(K11[i][d1][j][d2] != 0 for d1 in range(dim) for d2 in range(dim)):
                        needed_grad_geoms.add(v_comps[i][4].geometry_name)
                        needed_grad_geoms.add(u_comps[j][4].geometry_name)

        # Substitute DSL symbols -> C names and run CSE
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
                        f"  static const double DN_{sg}[{nq}][{nn_s}][{dim}] = {_format_c_array_3d(tab_dN[sg])};"
                    )
        else:
            assert facet_tbl is not None
            nf_cnt = facet_tbl.num_facets
            lines.append(f"  const int fi = entity_local_index[0];")
            lines.append(f"  static const double RW[{nf_cnt}][{nq}] = {_format_c_array_2d(facet_tbl.ref_weights)};")
            lines.append(f"  static const double RN[{nf_cnt}][{dim}] = {_format_c_array_2d(facet_tbl.ref_normals)};")
            for sg, nn_s in space_geoms.items():
                lines.append(
                    f"  static const double N_{sg}[{nf_cnt}][{nq}][{nn_s}] = {_format_c_array_3d(tab_N[sg])};"
                )
                if sg == gname or sg in needed_grad_geoms:
                    lines.append(
                        f"  static const double DN_{sg}[{nf_cnt}][{nq}][{nn_s}][{dim}] = {_format_c_array_4d(tab_dN[sg])};"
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
        lines.extend(_emit_jacobian_and_grad_c(dim, nn_geom, dn_geom_expr))

        if not is_facet:
            lines.append("    const double wq = fabs(detJ) * QW[q];")
        else:
            if dim == 2:
                lines.extend([
                    "    const double mn0 = iJT[0][0]*RN[fi][0] + iJT[0][1]*RN[fi][1];",
                    "    const double mn1 = iJT[1][0]*RN[fi][0] + iJT[1][1]*RN[fi][1];",
                    "    const double mnorm = sqrt(mn0*mn0 + mn1*mn1);",
                    "    const double nf[2] = { mn0 / mnorm, mn1 / mnorm };",
                    "    (void)nf;",
                    "    const double wq = fabs(detJ) * mnorm * RW[fi][q];",
                ])
            else:
                lines.extend([
                    "    const double mn0 = iJT[0][0]*RN[fi][0] + iJT[0][1]*RN[fi][1] + iJT[0][2]*RN[fi][2];",
                    "    const double mn1 = iJT[1][0]*RN[fi][0] + iJT[1][1]*RN[fi][1] + iJT[1][2]*RN[fi][2];",
                    "    const double mn2 = iJT[2][0]*RN[fi][0] + iJT[2][1]*RN[fi][1] + iJT[2][2]*RN[fi][2];",
                    "    const double mnorm = sqrt(mn0*mn0 + mn1*mn1 + mn2*mn2);",
                    "    const double nf[3] = { mn0 / mnorm, mn1 / mnorm, mn2 / mnorm };",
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

        # Physical gradients dN_dx for each needed space geometry
        for sg in sorted(needed_grad_geoms):
            nn_s = space_geoms[sg]
            dn_s_expr = f"DN_{sg}[fi][q]" if is_facet else f"DN_{sg}[q]"
            lines.append(f"    double dNdx_{sg}[{nn_s}][{dim}];")
            lines.append(f"    for (int a = 0; a < {nn_s}; ++a) {{")
            for r in range(dim):
                terms = " + ".join(f"iJT[{r}][{s}] * {dn_s_expr}[a][{s}]" for s in range(dim))
                lines.append(f"      dNdx_{sg}[a][{r}] = {terms};")
            lines.append("    }")

        # Interpolate needed coefficient values & gradients at Gauss point q
        for coeff in ordered_coeffs:
            cid = coeff.count()
            off = coeff_w_offsets[cid]
            for b_i, blk in enumerate(coeff.space.blocks):
                sg = blk.geometry_name
                nn_b = blk.num_nodes
                vs_b = blk.value_size
                n_s_expr = f"N_{sg}[fi][q]" if is_facet else f"N_{sg}[q]"
                for comp in range(vs_b):
                    if (cid, b_i, comp) in needed_coeff_vals:
                        vname = coeff_val_cnames[cid][b_i][comp]
                        lines.append(f"    double {vname} = 0.0;")
                        lines.append(
                            f"    for (int a = 0; a < {nn_b}; ++a) {vname} += {n_s_expr}[a] * w[{off} + a * {vs_b} + {comp}];"
                        )
                    for d in range(dim):
                        if (cid, b_i, comp, d) in needed_coeff_grads:
                            gname_c = coeff_grad_cnames[cid][b_i][comp][d]
                            lines.append(f"    double {gname_c} = 0.0;")
                            lines.append(
                                f"    for (int a = 0; a < {nn_b}; ++a) {gname_c} += dNdx_{sg}[a][{d}] * w[{off} + a * {vs_b} + {comp}];"
                            )
                off += nn_b * vs_b

        # CSE temporaries
        for sym, ex in cse_repls:
            lines.append(f"    const double {sym} = {sp.ccode(ex)};")

        # Pointwise evaluation & contraction into A[]
        if not is_jacobian:
            for i in range(M):
                b_i, c_i, _, _, blk_i = v_comps[i]
                sg_i = blk_i.geometry_name
                nn_i = blk_i.num_nodes
                n_i_expr = f"N_{sg_i}[fi][q]" if is_facet else f"N_{sg_i}[q]"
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
                    terms.append(f"val_r0_{i} * {n_i_expr}[a]")
                for d in r1_dims:
                    terms.append(f"val_r1_{i}_{d} * dNdx_{sg_i}[a][{d}]")
                lines.append(f"      A[DMAP_{b_i}[a][{c_i}]] += {' + '.join(terms)};")
                lines.append("    }")
        else:
            for i in range(M):
                b_i, c_i, _, _, blk_i = v_comps[i]
                sg_i = blk_i.geometry_name
                nn_i = blk_i.num_nodes
                n_i_expr = f"N_{sg_i}[fi][q]" if is_facet else f"N_{sg_i}[q]"
                for j in range(M):
                    b_j, c_j, _, _, blk_j = u_comps[j]
                    sg_j = blk_j.geometry_name
                    nn_j = blk_j.num_nodes
                    n_j_expr = f"N_{sg_j}[fi][q]" if is_facet else f"N_{sg_j}[q]"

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
                    lines.append(f"      const int row_a = DMAP_{b_i}[a][{c_i}] * {num_dofs};")
                    # Pre-multiply test basis factors for row a
                    if has_00 or d10_list:
                        p_terms = []
                        if has_00:
                            p_terms.append(f"v00_{i}_{j} * {n_i_expr}[a]")
                        for d1 in d10_list:
                            p_terms.append(f"v10_{i}_{d1}_{j} * dNdx_{sg_i}[a][{d1}]")
                        lines.append(f"      const double fa_u = {' + '.join(p_terms)};")
                    g_d2s = sorted(set(d01_list) | {d2 for _, d2 in d11_list})
                    for d2 in g_d2s:
                        g_terms = []
                        if d2 in d01_list:
                            g_terms.append(f"v01_{i}_{j}_{d2} * {n_i_expr}[a]")
                        for d1, d2_ in d11_list:
                            if d2_ == d2:
                                g_terms.append(f"v11_{i}_{d1}_{j}_{d2} * dNdx_{sg_i}[a][{d1}]")
                        lines.append(f"      const double fa_g{d2} = {' + '.join(g_terms)};")
                    lines.append(f"      for (int b = 0; b < {nn_j}; ++b) {{")
                    b_terms = []
                    if has_00 or d10_list:
                        b_terms.append(f"fa_u * {n_j_expr}[b]")
                    for d2 in g_d2s:
                        b_terms.append(f"fa_g{d2} * dNdx_{sg_j}[b][{d2}]")
                    lines.append(f"        A[row_a + DMAP_{b_j}[b][{c_j}]] += {' + '.join(b_terms)};")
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


def compile_native_form_to_bundle(
    F: Form,
    unknown: Coefficient,
    variables: Dict[Any, Any],
    constants: Optional[Dict[Any, Any]] = None,
    metadata: Optional[Dict[str, Any]] = None,
    use_current_coordinates: bool = False,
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

    # Build Kratos DOF table (equal-order fast path or explicit dof_entries for mixed-order Taylor-Hood)
    u_blocks = unknown.space.blocks
    _, raw_u_vars, _ = _parse_var_spec(variables[unknown])
    per_block_u_vars = [raw_u_vars] if len(u_blocks) == 1 else list(raw_u_vars)
    if len(per_block_u_vars) != len(u_blocks):
        raise ValueError(f"Expected {len(u_blocks)} Kratos variables for unknown, got {len(per_block_u_vars)}.")

    is_equal_order_full = all(blk.degree == mesh.degree for blk in u_blocks)
    dof_vars: List[Any] = []
    dof_entries: List[Tuple[int, Any]] = []
    dof_map_per_block: List[List[List[int]]] = []

    if is_equal_order_full:
        slot_starts: List[int] = []
        for blk, kvar in zip(u_blocks, per_block_u_vars):
            slot_starts.append(len(dof_vars))
            dof_vars.extend(_split_kratos_var_components(kvar, blk.value_size))
        n_per_node = len(dof_vars)
        num_dofs = spec.num_nodes * n_per_node
        for blk, s0 in zip(u_blocks, slot_starts):
            bmap = [
                [a * n_per_node + s0 + c for c in range(blk.value_size)]
                for a in range(blk.num_nodes)
            ]
            dof_map_per_block.append(bmap)
    else:
        per_blk_comps = [
            _split_kratos_var_components(kvar, blk.value_size)
            for blk, kvar in zip(u_blocks, per_block_u_vars)
        ]
        lookup: Dict[Tuple[int, int, int], int] = {}
        for k_node in range(spec.num_nodes):
            for b_idx, (blk, comp_vars) in enumerate(zip(u_blocks, per_blk_comps)):
                if k_node in blk.kratos_nodes:
                    for c, cv in enumerate(comp_vars):
                        lookup[(b_idx, k_node, c)] = len(dof_entries)
                        dof_entries.append((k_node, cv))
        num_dofs = len(dof_entries)
        for b_idx, blk in enumerate(u_blocks):
            bmap = [
                [lookup[(b_idx, k_node, c)] for c in range(blk.value_size)]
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
        cb, cm, w_off = _build_coeff_binding(coeff, variables[coeff], w_off)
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
        kb, km, c_off = _build_const_binding(const, constants[const], c_off)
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
            "backend": "native_bsd_v1",
            "F_sig": F.signature(),
            "metadata": metadata,
            "unknown_blocks": [(b.geometry_name, b.value_size) for b in u_blocks],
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

        default_qdeg = 2 * spec.degree + 2

        for (itype, sid), (expr, imd) in sorted(grouped.items()):
            qdeg = int(imd.get("quadrature_degree", default_qdeg))
            if itype == "cell":
                rname = "sandbox_native_cell_residual"
                jname = "sandbox_native_cell_jacobian"
                code, has_r, has_j = _generate_integral_c_kernels(
                    rname, jname, itype, expr, spec, unknown, test_fn,
                    ordered_coeffs, coeff_w_offsets, ordered_consts, const_c_offsets,
                    dof_map_per_block, num_dofs, qdeg,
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
                    dof_map_per_block, num_dofs, qdeg,
                )
                if code:
                    c_parts.append(code)
                if has_r:
                    facet_res_syms[str(sid)] = rname
                    export_syms.append(rname)
                if has_j:
                    facet_jac_syms[str(sid)] = jname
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
    bundle.num_gauss_points = int(num_gauss_points)
    bundle.state_stride = int(state_stride)
    bundle.use_constitutive_law = bool(use_constitutive_law)

    for dv in dof_vars:
        bundle.add_dof_variable(dv)
    for kn, dvar in dof_entries:
        bundle.add_dof_entry(kn, dvar)

    # Native backend uses Kratos node order and Kratos DOF order directly (identity maps)
    bundle.geom_basix_to_kratos = list(range(spec.num_nodes))
    bundle.ufc_to_kratos_dof = list(range(num_dofs))
    bundle.set_library(dyn_lib)

    if kernel_syms["cell_residual"] is not None:
        bundle.set_cell_residual_ptr(dyn_lib.get_kernel_ptr(kernel_syms["cell_residual"]))
        bundle.cell_residual_inputs = in_spec
    if kernel_syms["cell_jacobian"] is not None:
        bundle.set_cell_jacobian_ptr(dyn_lib.get_kernel_ptr(kernel_syms["cell_jacobian"]))
        bundle.cell_jacobian_inputs = in_spec

    f_res_map = {int(k): v for k, v in kernel_syms["facet_residual"].items()}
    f_jac_map = {int(k): v for k, v in kernel_syms["facet_jacobian"].items()}
    for tag in sorted(set(f_res_map.keys()) | set(f_jac_map.keys())):
        fpair = Sandbox.SandboxFacetKernelPair()
        fpair.subdomain_id = int(tag)
        if tag in f_res_map:
            fpair.set_residual_ptr(dyn_lib.get_kernel_ptr(f_res_map[tag]))
            fpair.residual_inputs = in_spec
        if tag in f_jac_map:
            fpair.set_jacobian_ptr(dyn_lib.get_kernel_ptr(f_jac_map[tag]))
            fpair.jacobian_inputs = in_spec
        bundle.add_facet_kernel(fpair)

    c_path = Path(so_path).with_suffix(".c")
    export_meta = {
        "backend": "native",
        "geometry_name": spec.kratos_name,
        "boundary_geometry_name": spec.boundary_geometry_name,
        "dim": int(spec.dim),
        "num_nodes": int(spec.num_nodes),
        "num_dofs": int(num_dofs),
        "use_current_coordinates": bool(use_current_coordinates),
        "is_complex": False,
        "dof_vars": [dv.Name() for dv in dof_vars],
        "dof_entries": [(int(kn), dv.Name()) for kn, dv in dof_entries],
        "geom_basix_to_kratos": list(range(spec.num_nodes)),
        "ufc_to_kratos_dof": list(range(num_dofs)),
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
        "scalar_type": "float64",
        "has_interior_facets": False,
        "needs_dof_transform": False,
        "export_meta": export_meta,
    }
    return bundle, spec, stats
