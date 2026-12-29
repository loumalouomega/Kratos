"""Lazy-imported UFL / FFCx / Basix backend for SandboxApplication.

UFL, FFCx, and Basix are optional runtime dependencies and are imported strictly
inside functions so that SandboxApplication remains BSD-clean and usable without
FEniCSx installed.
"""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
import json
import os
import re
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import KratosMultiphysics as KM
import KratosMultiphysics.SandboxApplication as Sandbox

from .compile_cache import (
    _ensure_secure_cache_dir,
    _verify_cached_so,
    compile_c_library,
    get_default_cache_dir,
)
from .geometry_maps import GeometryMapSpec, get_geometry_spec_for_basix


@dataclass(frozen=True)
class _ElementBlockSpec:
    basix_to_kratos: Tuple[int, ...]
    val_size: int
    needs_dof_transform: bool = False
    family_name: str = "P"
    degree: int = 1


_EDGE_SCALAR_FAMILIES = {
    "RT",
    "N1E",
    "Raviart-Thomas",
    "N1curl",
    "Nedelec 1st kind H(curl)",
}


def _import_fenicsx():
    try:
        import basix
        import basix.ufl
        import ffcx
        import ffcx.codegeneration
        import ffcx.compiler
        import ffcx.options
        import ufl
    except ImportError as exc:
        raise ImportError(
            "The FFCx backend requires optional runtime packages 'fenics-ufl', "
            "'fenics-ffcx', and 'fenics-basix'. Install them with:\n"
            "  pip install fenics-ufl fenics-ffcx fenics-basix"
        ) from exc
    return ufl, basix, ffcx


def _split_kratos_var_components(kratos_var, n_comp: int, is_complex: bool = False) -> List[Any]:
    """Resolve a Kratos variable (scalar or 3D vector) into scalar Variable<double>s.

    When `is_complex=True`, `kratos_var` must be a 2-tuple `(real_var, imag_var)` and
    the returned list interleaves `[re_0, im_0, re_1, im_1, ...]` matching C99 `double _Complex`.
    """
    if is_complex:
        if not isinstance(kratos_var, (list, tuple)) or len(kratos_var) != 2:
            raise ValueError(
                f"Complex128 variable binding requires a (real_var, imag_var) 2-tuple, got {kratos_var!r}."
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

    # If user already passed an explicit list/tuple of scalar component variables
    if isinstance(kratos_var, (list, tuple)):
        if len(kratos_var) != n_comp:
            raise ValueError(
                f"Expected {n_comp} component variables, got {len(kratos_var)}."
            )
        return list(kratos_var)

    # Otherwise expect a Kratos 3D vector variable (e.g. DISPLACEMENT, VELOCITY)
    base_name = kratos_var.Name()
    suffixes = ("X", "Y", "Z")[:n_comp]
    comps = []
    for s in suffixes:
        comp_name = f"{base_name}_{s}"
        if not KM.KratosGlobals.HasVariable(comp_name):
            raise ValueError(
                f"Kratos variable '{base_name}' has no component variable '{comp_name}'."
            )
        comps.append(KM.KratosGlobals.GetVariable(comp_name))
    return comps


def _extract_element_blocks(ufl_element, spec: GeometryMapSpec) -> List[_ElementBlockSpec]:
    """Return list of `_ElementBlockSpec` describing each sub-element block.

    Supports:
    - Equal-order Lagrange / DG spaces (P1/P2/Q1/Q2)
    - Mixed-order spaces (e.g. Taylor-Hood P2-P1 on Triangle2D6/Tetrahedra3D10,
      Q2-Q1 on Quadrilateral2D9/Hexahedra3D27) and DG0 cell-constant blocks
    - H(div) RT1 and H(curl) N1curl1 edge-DOF spaces on Triangle2D6
    """
    sub_elements = ufl_element.sub_elements
    if sub_elements:
        cls_name = type(ufl_element).__name__
        if "Mixed" in cls_name:
            blocks: List[_ElementBlockSpec] = []
            for sub in sub_elements:
                blocks.extend(_extract_element_blocks(sub, spec))
            return blocks

    leaf_el = sub_elements[0] if sub_elements else ufl_element
    family_name = str(getattr(leaf_el, "family_name", "P"))
    deg = int(leaf_el.degree)

    if family_name in _EDGE_SCALAR_FAMILIES:
        if spec.basix_cell == "triangle" and spec.degree == 2 and deg == 1:
            # Basix edges 0, 1, 2 map to Triangle2D6 mid-edge nodes basix_to_kratos[3:6] = (4, 5, 3).
            return [
                _ElementBlockSpec(
                    basix_to_kratos=tuple(spec.basix_to_kratos[3:6]),
                    val_size=1,
                    needs_dof_transform=True,
                    family_name=family_name,
                    degree=deg,
                )
            ]
        raise ValueError(
            f"Edge-based {family_name} (degree {deg}) currently requires a degree-2 "
            f"triangular mesh (Triangle2D6) so each edge has a Kratos mid-edge node; "
            f"got {spec.kratos_name}."
        )

    shape = ufl_element.reference_value_shape
    val_size = 1
    for dim in shape:
        val_size *= int(dim)

    if deg == 0:
        return [
            _ElementBlockSpec(
                basix_to_kratos=(0,),
                val_size=val_size,
                needs_dof_transform=False,
                family_name=family_name,
                degree=0,
            )
        ]

    if deg == spec.degree:
        return [
            _ElementBlockSpec(
                basix_to_kratos=tuple(spec.basix_to_kratos),
                val_size=val_size,
                needs_dof_transform=False,
                family_name=family_name,
                degree=deg,
            )
        ]

    if deg < spec.degree:
        sub_spec = get_geometry_spec_for_basix(spec.basix_cell, deg)
        return [
            _ElementBlockSpec(
                basix_to_kratos=tuple(sub_spec.basix_to_kratos),
                val_size=val_size,
                needs_dof_transform=False,
                family_name=family_name,
                degree=deg,
            )
        ]

    raise ValueError(
        f"Finite element degree {deg} exceeds mesh geometry degree {spec.degree} "
        f"({spec.kratos_name}). Use a higher-order Kratos mesh geometry (e.g. Triangle2D6/Quadrilateral2D9)."
    )


def _parse_var_spec(var_entry) -> Tuple[Any, Any, int]:
    """Parse a user variable specification into (source_enum, kratos_var_or_list, buffer_step)."""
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
    ufl_coeff,
    var_entry,
    w_offset: int,
    spec: GeometryMapSpec,
    is_complex: bool = False,
) -> Tuple[Sandbox.SandboxCoeffBinding, int]:
    """Build a SandboxCoeffBinding for one UFL Coefficient and return (binding, next_w_offset)."""
    elem = ufl_coeff.ufl_element()
    block_specs = _extract_element_blocks(elem, spec)
    source, raw_vars, step = _parse_var_spec(var_entry)

    if len(block_specs) == 1:
        per_block_vars = [raw_vars]
    else:
        if not isinstance(raw_vars, (list, tuple)) or len(raw_vars) != len(block_specs):
            raise ValueError(
                f"Mixed coefficient requires a tuple/list of {len(block_specs)} Kratos variables "
                f"(one per sub-element), got: {raw_vars!r}"
            )
        per_block_vars = list(raw_vars)

    binding = Sandbox.SandboxCoeffBinding()
    binding.source = source
    binding.buffer_step = step
    binding.w_offset = w_offset
    binding.apply_dof_transform = any(b.needs_dof_transform for b in block_specs)

    total_doubles = 0
    for bspec, kvar in zip(block_specs, per_block_vars):
        comp_vars = _split_kratos_var_components(kvar, bspec.val_size, is_complex=is_complex)
        blk = Sandbox.SandboxCoeffBlock()
        for cv in comp_vars:
            blk.add_variable(cv)
        blk.basix_to_kratos = list(bspec.basix_to_kratos)
        binding.add_block(blk)
        total_doubles += len(bspec.basix_to_kratos) * len(comp_vars)

    return binding, w_offset + total_doubles


def _build_const_bindings(
    ufl_const,
    const_entry,
    c_offset: int,
    is_complex: bool = False,
) -> Tuple[List[Sandbox.SandboxConstBinding], int]:
    """Build one or more SandboxConstBinding objects for a UFL Constant and return (bindings, next_c_offset)."""
    shape = ufl_const.ufl_shape
    size = 1
    for d in shape:
        size *= int(d)

    if is_complex:
        if isinstance(const_entry, (int, float, complex)):
            if size != 1:
                raise ValueError(f"Scalar literal provided for constant of shape {shape}.")
            z = complex(const_entry)
            binding = Sandbox.SandboxConstBinding()
            binding.c_offset = c_offset
            binding.source = Sandbox.SandboxConstSource.Literal
            binding.size = 2
            binding.literal_values = [float(z.real), float(z.imag)]
            return [binding], c_offset + 2

        if isinstance(const_entry, (list, tuple)) and not (
            len(const_entry) == 2 and isinstance(const_entry[0], str)
        ):
            if len(const_entry) != size:
                raise ValueError(f"Literal length {len(const_entry)} != constant size {size}.")
            flat: List[float] = []
            for x in const_entry:
                z = complex(x)
                flat.extend([float(z.real), float(z.imag)])
            binding = Sandbox.SandboxConstBinding()
            binding.c_offset = c_offset
            binding.source = Sandbox.SandboxConstSource.Literal
            binding.size = 2 * size
            binding.literal_values = flat
            return [binding], c_offset + 2 * size

        if isinstance(const_entry, tuple) and len(const_entry) == 2 and isinstance(const_entry[0], str):
            src_name, kvar = const_entry
            src_low = src_name.lower()
            if src_low == "properties":
                src_enum = Sandbox.SandboxConstSource.Properties
            elif src_low in ("processinfo", "process_info"):
                src_enum = Sandbox.SandboxConstSource.ProcessInfo
            else:
                raise ValueError(f"Unknown constant source '{src_name}'. Use 'Properties' or 'ProcessInfo'.")

            if size != 1:
                raise ValueError("Complex variable-backed constants currently support scalar constants.")

            if isinstance(kvar, (list, tuple)) and len(kvar) == 2:
                b_re = Sandbox.SandboxConstBinding()
                b_re.source = src_enum
                b_re.c_offset = c_offset
                b_re.set_double_variable(kvar[0])
                b_im = Sandbox.SandboxConstBinding()
                b_im.source = src_enum
                b_im.c_offset = c_offset + 1
                b_im.set_double_variable(kvar[1])
                return [b_re, b_im], c_offset + 2

            b_re = Sandbox.SandboxConstBinding()
            b_re.source = src_enum
            b_re.c_offset = c_offset
            b_re.set_double_variable(kvar)
            return [b_re], c_offset + 2

        raise ValueError(f"Unsupported complex constant binding {const_entry!r}.")

    binding = Sandbox.SandboxConstBinding()
    binding.c_offset = c_offset

    if isinstance(const_entry, (int, float)):
        if size != 1:
            raise ValueError(f"Scalar literal provided for constant of shape {shape}.")
        binding.source = Sandbox.SandboxConstSource.Literal
        binding.size = 1
        binding.literal_values = [float(const_entry)]
        return [binding], c_offset + 1

    if isinstance(const_entry, (list, tuple)) and not (
        len(const_entry) == 2 and isinstance(const_entry[0], str)
    ):
        flat = [float(x) for x in const_entry]
        if len(flat) != size:
            raise ValueError(f"Literal length {len(flat)} != constant size {size}.")
        binding.source = Sandbox.SandboxConstSource.Literal
        binding.size = size
        binding.literal_values = flat
        return [binding], c_offset + size

    if isinstance(const_entry, tuple) and len(const_entry) == 2 and isinstance(const_entry[0], str):
        src_name, kvar = const_entry
        src_low = src_name.lower()
        if src_low == "properties":
            binding.source = Sandbox.SandboxConstSource.Properties
        elif src_low == "processinfo" or src_low == "process_info":
            binding.source = Sandbox.SandboxConstSource.ProcessInfo
        else:
            raise ValueError(f"Unknown constant source '{src_name}'. Use 'Properties' or 'ProcessInfo'.")

        if size == 1:
            binding.set_double_variable(kvar)
        else:
            var_type_name = type(kvar).__name__
            if "Array1D" in var_type_name or "Array3" in var_type_name or size <= 3:
                try:
                    binding.set_array3_variable(kvar, size)
                except TypeError:
                    binding.set_vector_variable(kvar, size)
            else:
                binding.set_vector_variable(kvar, size)
        return [binding], c_offset + size

    raise ValueError(
        f"Unsupported constant binding {const_entry!r}. Expected ('Properties', VAR), "
        f"('ProcessInfo', VAR), or a numeric literal."
    )


def _parse_ffcx_generated_c(
    code_c: str,
    num_forms: int,
    namespace: str,
    scalar_type: str = "float64",
) -> List[Dict[str, Any]]:
    """Parse FFCx-generated C source to recover per-form metadata and integral symbol names."""
    fn_field = f"tabulate_tensor_{scalar_type}"
    integral_fn_map: Dict[str, str] = {}
    integral_perm_map: Dict[str, bool] = {}
    for m in re.finditer(r"ufcx_integral\s+(\w+)\s*=\s*\{(.*?)\};", code_c, re.S):
        iname, body = m.group(1), m.group(2)
        fn_m = re.search(rf"\.{re.escape(fn_field)}\s*=\s*(\w+)", body)
        if fn_m and fn_m.group(1) != "NULL":
            integral_fn_map[iname] = fn_m.group(1)
        perm_m = re.search(r"\.needs_facet_permutations\s*=\s*(true|false)", body)
        integral_perm_map[iname] = bool(perm_m and perm_m.group(1) == "true")

    int_arrays: Dict[str, List[int]] = {}
    for m in re.finditer(r"int\s+(\w+)\s*\[\d+\]\s*=\s*\{([^}]*)\};", code_c):
        vals = [int(x.strip()) for x in m.group(2).split(",") if x.strip()]
        int_arrays[m.group(1)] = vals

    ptr_arrays: Dict[str, List[str]] = {}
    for m in re.finditer(r"ufcx_integral\*\s+(\w+)\s*\[\d+\]\s*=\s*\{([^}]*)\};", code_c):
        names = [x.strip().lstrip("&") for x in m.group(2).split(",") if x.strip()]
        ptr_arrays[m.group(1)] = names

    form_struct_by_idx: Dict[int, str] = {}
    for m in re.finditer(
        rf"ufcx_form\*\s+form_{re.escape(namespace)}_(\d+)\s*=\s*&(\w+)\s*;", code_c
    ):
        form_struct_by_idx[int(m.group(1))] = m.group(2)

    form_bodies: Dict[str, str] = {}
    for m in re.finditer(r"ufcx_form\s+(\w+)\s*=\s*\{(.*?)\};", code_c, re.S):
        form_bodies[m.group(1)] = m.group(2)

    parsed_forms: List[Dict[str, Any]] = []
    for idx in range(num_forms):
        fname = form_struct_by_idx[idx]
        body = form_bodies[fname]

        def _get_field(field: str) -> str:
            fm = re.search(rf"\.{field}\s*=\s*([^\s,]+)", body)
            return fm.group(1) if fm else "NULL"

        orig_pos_sym = _get_field("original_coefficient_positions")
        orig_coeff_pos = int_arrays.get(orig_pos_sym, []) if orig_pos_sym != "NULL" else []

        offsets_sym = _get_field("form_integral_offsets")
        offsets = int_arrays.get(offsets_sym, [0, 0, 0, 0, 0, 0])

        ids_sym = _get_field("form_integral_ids")
        integral_ids = int_arrays.get(ids_sym, []) if ids_sym != "NULL" else []

        integrals_sym = _get_field("form_integrals")
        integral_structs = ptr_arrays.get(integrals_sym, []) if integrals_sym != "NULL" else []

        needs_perm = False

        cell_integrals: Dict[int, str] = {}
        for k in range(offsets[0], offsets[1]):
            sname = integral_structs[k]
            cell_integrals[integral_ids[k]] = integral_fn_map[sname]
            needs_perm = needs_perm or integral_perm_map.get(sname, False)

        facet_integrals: Dict[int, str] = {}
        for k in range(offsets[1], offsets[2]):
            sname = integral_structs[k]
            facet_integrals[integral_ids[k]] = integral_fn_map[sname]
            needs_perm = needs_perm or integral_perm_map.get(sname, False)

        interior_facet_integrals: Dict[int, str] = {}
        if len(offsets) >= 4:
            for k in range(offsets[2], offsets[3]):
                sname = integral_structs[k]
                interior_facet_integrals[integral_ids[k]] = integral_fn_map[sname]
                needs_perm = needs_perm or integral_perm_map.get(sname, False)

        parsed_forms.append({
            "form_name": fname,
            "original_coefficient_positions": orig_coeff_pos,
            "cell_integrals": cell_integrals,
            "facet_integrals": facet_integrals,
            "interior_facet_integrals": interior_facet_integrals,
            "needs_facet_permutations": needs_perm,
        })
    return parsed_forms


def compile_ufl_form_to_bundle(
    F,
    unknown,
    variables: Dict[Any, Any],
    constants: Optional[Dict[Any, Any]] = None,
    J=None,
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
    """Compile a UFL residual form F (and Jacobian J) via FFCx into a SandboxKernelBundle."""
    ufl, basix, ffcx = _import_fenicsx()
    constants = constants or {}
    scalar_type = str(scalar_type).lower()
    if scalar_type not in ("float64", "complex128"):
        raise ValueError(f"Unsupported scalar_type '{scalar_type}'. Use 'float64' or 'complex128'.")
    is_complex = scalar_type == "complex128"

    if J is None:
        J = ufl.derivative(F, unknown)

    if metadata:
        new_integrals = []
        for itg in F.integrals():
            merged = dict(itg.metadata() or {})
            merged.update(metadata)
            new_integrals.append(itg.reconstruct(metadata=merged))
        F = ufl.Form(new_integrals)
        if not J.empty():
            new_j_integrals = []
            for itg in J.integrals():
                merged = dict(itg.metadata() or {})
                merged.update(metadata)
                new_j_integrals.append(itg.reconstruct(metadata=merged))
            J = ufl.Form(new_j_integrals)

    domains = F.ufl_domains()
    if len(domains) != 1:
        raise ValueError(f"Expected exactly 1 UFL domain in form, found {len(domains)}.")
    mesh = domains[0]
    coord_el = mesh.ufl_coordinate_element()
    cell_name = mesh.ufl_cell().cellname
    geom_degree = int(coord_el.degree)
    spec = get_geometry_spec_for_basix(cell_name, geom_degree)

    unknown_el = unknown.ufl_element()
    unknown_blocks = _extract_element_blocks(unknown_el, spec)
    if unknown not in variables:
        raise ValueError("The `unknown` UFL Coefficient must be present in `variables`.")

    _, raw_unknown_vars, _ = _parse_var_spec(variables[unknown])
    if len(unknown_blocks) == 1:
        per_block_unknown_vars = [raw_unknown_vars]
    else:
        if not isinstance(raw_unknown_vars, (list, tuple)) or len(raw_unknown_vars) != len(unknown_blocks):
            raise ValueError(
                f"Mixed unknown requires a tuple/list of {len(unknown_blocks)} Kratos variables, "
                f"got {raw_unknown_vars!r}."
            )
        per_block_unknown_vars = list(raw_unknown_vars)

    is_equal_order_full = (not is_complex) and all(
        b.basix_to_kratos == tuple(spec.basix_to_kratos) for b in unknown_blocks
    )

    dof_vars: List[Any] = []
    dof_entries: List[Tuple[int, Any]] = []
    ufc_to_kratos_dof: List[int] = []

    if is_equal_order_full:
        block_slot_starts: List[int] = []
        for bspec, kvar in zip(unknown_blocks, per_block_unknown_vars):
            block_slot_starts.append(len(dof_vars))
            dof_vars.extend(_split_kratos_var_components(kvar, bspec.val_size, is_complex=False))

        n_dofs_per_node = len(dof_vars)
        num_dofs = spec.num_nodes * n_dofs_per_node

        for bspec, slot_start in zip(unknown_blocks, block_slot_starts):
            for b_node in range(spec.num_nodes):
                k_node = spec.basix_to_kratos[b_node]
                for c in range(bspec.val_size):
                    ufc_to_kratos_dof.append(k_node * n_dofs_per_node + slot_start + c)
    elif not is_complex:
        # Mixed-order (e.g. Taylor-Hood P2-P1, Q2-Q1) or edge-DOF (RT1, N1curl) real space
        per_block_comp_vars = [
            _split_kratos_var_components(kvar, bspec.val_size, is_complex=False)
            for bspec, kvar in zip(unknown_blocks, per_block_unknown_vars)
        ]
        # Build explicit Kratos DOF table grouped by Kratos node index ascending
        entry_lookup: Dict[Tuple[int, int, int], int] = {}
        for k_node in range(spec.num_nodes):
            for blk_idx, (bspec, comp_vars) in enumerate(zip(unknown_blocks, per_block_comp_vars)):
                if k_node in bspec.basix_to_kratos:
                    for c, cv in enumerate(comp_vars):
                        entry_lookup[(blk_idx, k_node, c)] = len(dof_entries)
                        dof_entries.append((k_node, cv))
        num_dofs = len(dof_entries)
        for blk_idx, bspec in enumerate(unknown_blocks):
            for k_node in bspec.basix_to_kratos:
                for c in range(bspec.val_size):
                    ufc_to_kratos_dof.append(entry_lookup[(blk_idx, k_node, c)])
    else:
        # Complex128 space: each complex DOF maps to a paired (re_var, im_var) entry in dof_entries
        per_block_cplx_vars = [
            _split_kratos_var_components(kvar, bspec.val_size, is_complex=True)
            for bspec, kvar in zip(unknown_blocks, per_block_unknown_vars)
        ]
        pair_lookup: Dict[Tuple[int, int, int], int] = {}
        pair_count = 0
        for k_node in range(spec.num_nodes):
            for blk_idx, (bspec, cplx_vars) in enumerate(zip(unknown_blocks, per_block_cplx_vars)):
                if k_node in bspec.basix_to_kratos:
                    for c in range(bspec.val_size):
                        pair_lookup[(blk_idx, k_node, c)] = pair_count
                        dof_entries.append((k_node, cplx_vars[2 * c + 0]))
                        dof_entries.append((k_node, cplx_vars[2 * c + 1]))
                        pair_count += 1
        num_dofs = len(dof_entries)  # 2 * n_cdofs
        for blk_idx, bspec in enumerate(unknown_blocks):
            for k_node in bspec.basix_to_kratos:
                for c in range(bspec.val_size):
                    ufc_to_kratos_dof.append(pair_lookup[(blk_idx, k_node, c)])

    # Check form-signature cache BEFORE invoking FFCx codegen so cache hits take ~1 ms
    t0 = time.perf_counter()
    has_j = not J.empty()
    ufl_forms = [F, J] if has_j else [F]
    pkg_versions = {
        "ufl": str(ufl.__version__),
        "ffcx": str(ffcx.__version__),
        "basix": str(basix.__version__),
    }
    resolved_cache_dir = Path(cache_dir) if cache_dir is not None else get_default_cache_dir()
    _ensure_secure_cache_dir(resolved_cache_dir)

    form_sig_payload = json.dumps(
        {
            "abi_version": int(Sandbox.SANDBOX_KERNEL_ABI_VERSION),
            "scalar_type": scalar_type,
            "F_sig": F.signature(),
            "J_sig": J.signature() if has_j else "",
            "metadata": metadata or {},
            "versions": pkg_versions,
        },
        sort_keys=True,
        default=str,
    ).encode("utf-8")
    form_sig_hash = hashlib.sha256(form_sig_payload).hexdigest()
    meta_path = resolved_cache_dir / f"ffcx_meta_{form_sig_hash}.json"

    parsed = None
    so_path = None
    cache_key = None
    cache_hit = False
    compile_time = 0.0

    if meta_path.is_file():
        try:
            meta = json.loads(meta_path.read_text(encoding="utf-8"))
            cand_so = Path(meta["so_path"])
            cand_digest = cand_so.with_suffix(".sha256")
            if _verify_cached_so(cand_so, cand_digest):
                parsed = meta["parsed"]
                so_path = cand_so
                cache_key = meta["cache_key"]
                cache_hit = True
                compile_time = time.perf_counter() - t0
        except (KeyError, ValueError, OSError):
            parsed = None

    if parsed is None:
        ffcx_opts = ffcx.options.get_options({"scalar_type": scalar_type})
        namespace = "sb"
        (_, code_c), _ = ffcx.compiler.compile_ufl_objects(
            ufl_forms, namespace=namespace, options=ffcx_opts
        )
        parsed = _parse_ffcx_generated_c(code_c, len(ufl_forms), namespace, scalar_type=scalar_type)

        export_syms = []
        for pm in parsed:
            export_syms.extend(pm["cell_integrals"].values())
            export_syms.extend(pm["facet_integrals"].values())
            export_syms.extend(pm.get("interior_facet_integrals", {}).values())

        so_path, cache_key, cache_hit, _ = compile_c_library(
            c_source=code_c,
            backend_name=f"ffcx_{scalar_type}",
            package_versions=pkg_versions,
            include_dirs=[ffcx.codegeneration.get_include_path()],
            cache_dir=resolved_cache_dir,
            form_description=form_name or str(F),
            data_communicator=data_communicator,
            export_symbols=sorted(set(export_syms)),
        )
        compile_time = time.perf_counter() - t0

        rank = data_communicator.Rank() if data_communicator is not None else 0
        if rank == 0:
            tmp_meta = resolved_cache_dir / f".ffcx_meta_{form_sig_hash}.{os.getpid()}.tmp"
            tmp_meta.write_text(
                json.dumps(
                    {
                        "cache_key": cache_key,
                        "so_path": str(so_path),
                        "parsed": parsed,
                    }
                ),
                encoding="utf-8",
            )
            os.replace(tmp_meta, meta_path)
        if data_communicator is not None:
            data_communicator.Barrier()

    dyn_lib = Sandbox.SandboxDynamicLibrary(str(so_path))

    def _build_input_spec(ufl_form, orig_coeff_pos: List[int]):
        in_spec = Sandbox.SandboxKernelInputSpec()
        meta_coeffs: List[Dict[str, Any]] = []
        form_coeffs = ufl_form.coefficients()
        w_off = 0
        for pos in orig_coeff_pos:
            coeff = form_coeffs[pos]
            if coeff not in variables:
                raise ValueError(
                    f"UFL Coefficient #{coeff.count()} is used in the form but missing from `variables`."
                )
            cb, next_w_off = _build_coeff_binding(
                coeff, variables[coeff], w_off, spec, is_complex=is_complex
            )
            in_spec.add_coeff(cb)

            # Plain-Python mirror for C++ exporter
            c_blocks = _extract_element_blocks(coeff.ufl_element(), spec)
            c_src, c_raw_vars, c_step = _parse_var_spec(variables[coeff])
            c_per_blk = [c_raw_vars] if len(c_blocks) == 1 else list(c_raw_vars)
            meta_blocks = []
            for bspec, kvar in zip(c_blocks, c_per_blk):
                comp_vars = _split_kratos_var_components(kvar, bspec.val_size, is_complex=is_complex)
                meta_blocks.append({
                    "scalar_vars": [cv.Name() for cv in comp_vars],
                    "basix_to_kratos": list(bspec.basix_to_kratos),
                })
            meta_coeffs.append({
                "source": "NodalHistorical" if c_src == Sandbox.SandboxCoeffSource.NodalHistorical else "NodalNonHistorical",
                "buffer_step": int(c_step),
                "w_offset": int(w_off),
                "blocks": meta_blocks,
            })
            w_off = next_w_off
        in_spec.num_w = w_off

        meta_consts: List[Dict[str, Any]] = []
        c_off = 0
        for const in ufl_form.constants():
            if const not in constants:
                raise ValueError(
                    f"UFL Constant #{const.count()} is used in the form but missing from `constants`."
                )
            kbs, next_c_off = _build_const_bindings(
                const, constants[const], c_off, is_complex=is_complex
            )
            for kb in kbs:
                in_spec.add_const(kb)
                src_str = (
                    "Literal" if kb.source == Sandbox.SandboxConstSource.Literal
                    else ("Properties" if kb.source == Sandbox.SandboxConstSource.Properties else "ProcessInfo")
                )
                vt_str = (
                    "Double" if kb.value_type == Sandbox.SandboxConstValueType.Double
                    else ("Array3" if kb.value_type == Sandbox.SandboxConstValueType.Array3 else "Vector")
                )
                meta_consts.append({
                    "source": src_str,
                    "value_type": vt_str,
                    "var_name": str(kb.var_name),
                    "c_offset": int(kb.c_offset),
                    "size": int(kb.size),
                    "literal_values": [float(v) for v in kb.literal_values],
                })
            c_off = next_c_off
        in_spec.num_c = c_off
        return in_spec, {"num_w": int(w_off), "num_c": int(c_off), "coeffs": meta_coeffs, "constants": meta_consts}

    f_meta = parsed[0]
    f_input_spec, f_input_meta = _build_input_spec(F, f_meta["original_coefficient_positions"])

    if has_j:
        j_meta = parsed[1]
        j_input_spec, j_input_meta = _build_input_spec(J, j_meta["original_coefficient_positions"])
    else:
        j_meta = {
            "cell_integrals": {},
            "facet_integrals": {},
            "interior_facet_integrals": {},
            "needs_facet_permutations": False,
        }
        j_input_spec = Sandbox.SandboxKernelInputSpec()
        j_input_meta = {"num_w": 0, "num_c": 0, "coeffs": [], "constants": []}

    # Assemble SandboxKernelBundle
    bundle = Sandbox.SandboxKernelBundle()
    bundle.key = f"ffcx_{cache_key}"
    bundle.geometry_name = spec.kratos_name
    bundle.num_nodes = spec.num_nodes
    bundle.num_dofs = num_dofs
    bundle.use_current_coordinates = bool(use_current_coordinates)
    bundle.is_complex = is_complex
    bundle.needs_facet_permutations = bool(
        f_meta.get("needs_facet_permutations", False)
        or j_meta.get("needs_facet_permutations", False)
    )
    bundle.num_gauss_points = int(num_gauss_points)
    bundle.state_stride = int(state_stride)
    bundle.use_constitutive_law = bool(use_constitutive_law)

    for dv in dof_vars:
        bundle.add_dof_variable(dv)
    for k_node, dvar in dof_entries:
        bundle.add_dof_entry(k_node, dvar)

    bundle.geom_basix_to_kratos = list(spec.basix_to_kratos)
    bundle.ufc_to_kratos_dof = ufc_to_kratos_dof
    bundle.set_library(dyn_lib)

    # Cell integrals (default subdomain_id = -1)
    cell_res_sym = None
    if -1 in f_meta["cell_integrals"]:
        cell_res_sym = f_meta["cell_integrals"][-1]
    elif len(f_meta["cell_integrals"]) == 1:
        cell_res_sym = next(iter(f_meta["cell_integrals"].values()))
    if cell_res_sym is not None:
        if is_complex:
            bundle.set_cell_residual_complex_ptr(dyn_lib.get_kernel_ptr(cell_res_sym))
        else:
            bundle.set_cell_residual_ptr(dyn_lib.get_kernel_ptr(cell_res_sym))
        bundle.cell_residual_inputs = f_input_spec

    cell_jac_sym = None
    if -1 in j_meta["cell_integrals"]:
        cell_jac_sym = j_meta["cell_integrals"][-1]
    elif len(j_meta["cell_integrals"]) == 1:
        cell_jac_sym = next(iter(j_meta["cell_integrals"].values()))
    if cell_jac_sym is not None:
        if is_complex:
            bundle.set_cell_jacobian_complex_ptr(dyn_lib.get_kernel_ptr(cell_jac_sym))
        else:
            bundle.set_cell_jacobian_ptr(dyn_lib.get_kernel_ptr(cell_jac_sym))
        bundle.cell_jacobian_inputs = j_input_spec

    # Exterior facet integrals (ds, keyed by subdomain_id)
    all_facet_tags = set(f_meta["facet_integrals"].keys()) | set(j_meta["facet_integrals"].keys())
    for tag in sorted(all_facet_tags):
        fpair = Sandbox.SandboxFacetKernelPair()
        fpair.subdomain_id = int(tag)
        if tag in f_meta["facet_integrals"]:
            ptr = dyn_lib.get_kernel_ptr(f_meta["facet_integrals"][tag])
            if is_complex:
                fpair.set_residual_complex_ptr(ptr)
            else:
                fpair.set_residual_ptr(ptr)
            fpair.residual_inputs = f_input_spec
        if tag in j_meta["facet_integrals"]:
            ptr = dyn_lib.get_kernel_ptr(j_meta["facet_integrals"][tag])
            if is_complex:
                fpair.set_jacobian_complex_ptr(ptr)
            else:
                fpair.set_jacobian_ptr(ptr)
            fpair.jacobian_inputs = j_input_spec
        bundle.add_facet_kernel(fpair)

    # Interior facet integrals (dS, keyed by subdomain_id)
    f_int_facets = f_meta.get("interior_facet_integrals", {})
    j_int_facets = j_meta.get("interior_facet_integrals", {})
    all_int_tags = set(f_int_facets.keys()) | set(j_int_facets.keys())
    for tag in sorted(all_int_tags):
        ipair = Sandbox.SandboxFacetKernelPair()
        ipair.subdomain_id = int(tag)
        if tag in f_int_facets:
            ptr = dyn_lib.get_kernel_ptr(f_int_facets[tag])
            if is_complex:
                ipair.set_residual_complex_ptr(ptr)
            else:
                ipair.set_residual_ptr(ptr)
            ipair.residual_inputs = f_input_spec
        if tag in j_int_facets:
            ptr = dyn_lib.get_kernel_ptr(j_int_facets[tag])
            if is_complex:
                ipair.set_jacobian_complex_ptr(ptr)
            else:
                ipair.set_jacobian_ptr(ptr)
            ipair.jacobian_inputs = j_input_spec
        bundle.add_interior_facet_kernel(ipair)

    c_path = Path(so_path).with_suffix(".c")
    export_meta = {
        "backend": "ffcx",
        "geometry_name": spec.kratos_name,
        "boundary_geometry_name": spec.boundary_geometry_name,
        "dim": int(spec.dim),
        "num_nodes": int(spec.num_nodes),
        "num_dofs": int(num_dofs),
        "use_current_coordinates": bool(use_current_coordinates),
        "is_complex": bool(is_complex),
        "dof_vars": [dv.Name() for dv in dof_vars],
        "dof_entries": [(int(kn), dv.Name()) for kn, dv in dof_entries],
        "geom_basix_to_kratos": list(spec.basix_to_kratos),
        "ufc_to_kratos_dof": list(ufc_to_kratos_dof),
        "c_path": str(c_path),
        "cell_residual_sym": cell_res_sym,
        "cell_jacobian_sym": cell_jac_sym,
        "cell_residual_inputs": f_input_meta,
        "cell_jacobian_inputs": j_input_meta,
        "facet_residual_syms": {int(k): v for k, v in f_meta["facet_integrals"].items()},
        "facet_jacobian_syms": {int(k): v for k, v in j_meta["facet_integrals"].items()},
        "facet_residual_inputs": f_input_meta,
        "facet_jacobian_inputs": j_input_meta,
    }

    stats = {
        "backend": "ffcx",
        "cache_key": cache_key,
        "cache_hit": cache_hit,
        "compile_time_s": compile_time,
        "so_path": str(so_path),
        "c_path": str(c_path),
        "scalar_type": scalar_type,
        "has_interior_facets": bool(all_int_tags),
        "needs_dof_transform": any(b.needs_dof_transform for b in unknown_blocks),
        "export_meta": export_meta,
    }
    return bundle, spec, stats
